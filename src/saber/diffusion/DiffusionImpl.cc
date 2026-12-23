/*
 * (C) Copyright 2023-2024 UCAR
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 */

#include "saber/diffusion/DiffusionImpl.h"

#include <algorithm>
#include <limits>
#include <string>
#include <utility>
#include <vector>

#include "eckit/exception/Exceptions.h"

#include "oops/util/FieldSetHelpers.h"
#include "oops/util/FieldSetOperations.h"
#include "oops/util/Logger.h"

namespace saber {
namespace diffusion {

// --------------------------------------------------------------------------------------
/// helper class to print stats about fields

class FieldStats {
 public:
  FieldStats(const atlas::Field & field, const eckit::mpi::Comm & comm) {
    bool skipZero = true;
    int count = 0;
    double sum = 0.0;
    min = std::numeric_limits<double>::max();
    max = std::numeric_limits<double>::min();

    const auto & view = atlas::array::make_view<double, 2>(field);
    for (atlas::idx_t i = 0; i < field.shape(0); i++) {
      for (atlas::idx_t lvl = 0; lvl < field.shape(1); lvl++) {
        double val = view(i, lvl);
        if (skipZero && val == 0.0) continue;
        min = std::min(min, val);
        max = std::max(max, val);
        sum += val;
        count++;
      }
    }

    comm.allReduceInPlace(count, eckit::mpi::sum());
    comm.allReduceInPlace(min, eckit::mpi::min());
    comm.allReduceInPlace(max, eckit::mpi::max());
    comm.allReduceInPlace(sum, eckit::mpi::sum());
    mean = count > 0 ? sum / count : 0.0;
  }

  void print(std::ostream &os) const {
    os << "min: " << min << "  mean: " << mean << "  max: " << max;
  }

 private:
  double min, max, mean;
};
std::ostream &operator<< (std::ostream &os, const FieldStats &fs) {fs.print(os); return os;}

// --------------------------------------------------------------------------------
/// Builds the oops::Diffusion configuration from the "horizontal:" and "vertical:" blocks.
/// A block's `scheme:` sub-block is passed to oops::Diffusion unchanged (keys on the oops
/// Diffusion page of jedi-docs). A block without one falls back to its flat `method` and
/// `iterations` keys (backward compatibility); with neither, that direction is explicit.
/// The other keys of the blocks are saber's and are not passed. For example:
///    horizontal:
///      fixed value: 300.0e3
///      scheme:
///        method: explicit
///    vertical:
///      fixed value: 5
///      scheme:
///        method: implicit
///        iterations: 4
/// gives the oops::Diffusion configuration
///    horizontal: {method: explicit}
///    vertical: {method: implicit, iterations: 4}
///
/// The input length scale is interpreted as the Daley length scale of the
/// output kernel. createScales() applies the optional GC-half-width to Daley
/// length conversion (1/3.67) beforehand when "as gaussian: false" (the
/// default), so this routine can be shape-agnostic.
eckit::LocalConfiguration diffusionConfig(
    const oops::OptionalParameter<eckit::LocalConfiguration> & hzConf,
    const oops::OptionalParameter<eckit::LocalConfiguration> & vtConf) {
  eckit::LocalConfiguration config;
  for (const auto & [name, conf] : {std::make_pair("horizontal", &hzConf),
                                    std::make_pair("vertical", &vtConf)}) {
    if (conf->value() == boost::none) continue;
    const eckit::LocalConfiguration & block = *conf->value();
    eckit::LocalConfiguration section;
    if (block.has("scheme")) {
      if (block.has("method") || block.has("iterations")) {
        throw eckit::BadParameter(std::string("saber::Diffusion: the ") + name + " block gives"
                                  " `scheme` and the flat `method` / `iterations`; use `scheme`",
                                  Here());
      }
      section = block.getSubConfiguration("scheme");
    } else {
      // The flat keys are here for backward compatibility with the existing yamls.
      // TODO(Travis) drop them once the yamls use `scheme`.
      for (const std::string key : {"method", "iterations"}) {
        // copied as a sub-configuration, so any value type
        if (block.has(key)) section.set(key, block.getSubConfiguration(key));
      }
    }
    if (!section.keys().empty()) {
      oops::Log::info() << "  " << name << " scheme: " << section << std::endl;
      config.set(name, section);
    }
  }
  return config;
}

// --------------------------------------------------------------------------------
// helper function to read / generate scales. The method of specifying scales is the
// same for horizontal and vertical scales

void createScales(const oops::GeometryData & geom,
                  std::queue<atlas::Field> & calibrateReadFields,
                  const std::string & scaleName,
                  const eckit::LocalConfiguration & conf,
                  atlas::FieldSet & scales) {
  const size_t levels = conf.getInt("levels", 1);

  // generate or read the length scales
  atlas::Field localScales;
  if (conf.has("fixed value")) {
    // generate scales from a fixed value
    localScales = geom.functionSpace().createField<double>(
      atlas::option::levels(levels) | atlas::option::name(scaleName));
    auto v_localScales = atlas::array::make_view<double, 2>(localScales);
    const double val = conf.getDouble("fixed value");
    v_localScales.assign(val);
    oops::Log::info() << "  fixed value: " << val << std::endl;

  } else if (conf.has("model file")) {
    oops::Log::info() << "  Reading from file" << std::endl;
    localScales = calibrateReadFields.front();
    calibrateReadFields.pop();
    localScales.haloExchange();
    localScales.rename(scaleName);
  } else {
    throw eckit::Exception("createScales: either \"fixed value\" or \"model file\""
                           " should be set.");
  }

  // apply optional masking.
  // scales are simply set to 0.0 where the mask is
  const std::string maskName = conf.getString("mask", "");
  oops::Log::info() << "  mask: " << (maskName == "" ? "NONE" : maskName) << std::endl;
  if (maskName != "") {
    const auto & v_mask = atlas::array::make_view<double, 2>(geom.getField(maskName));
    auto v_field = atlas::array::make_view<double, 2>(localScales);
    for (atlas::idx_t i = 0; i < localScales.shape(0); i++) {
      if (!v_mask(i, 0)) {
        for (size_t level = 0; level < levels; level++) {
          v_field(i, level) = 0.0;
        }
      }
    }
  }

  // apply optional conversion from GC half width to Daley length scale.
  // oops::Diffusion (both explicit and implicit methods) interprets the scale
  // it receives as the Daley length scale of the output kernel. Input to
  // saber::Diffusion, by default, assumes a Gaspari-Cohn compact half-width
  // instead; the 1/3.67 factor converts that to a Daley length, which is then
  // a shape-agnostic length parameter that works for both Gaussian-like
  // (explicit) and Matern-like (implicit) output kernels. The factor is an
  // empirical match rather than an exact conversion -- the kernel shape is
  // never actually GC, just tuned to a similar effective range.
  const bool isGaussian = conf.getBool("as gaussian", false);
  oops::Log::info() << "  scale type: " << (isGaussian ? "Gaussian / Daley" : "Gaspari-Cohn")
                      << std::endl;
  if (!isGaussian) {
    atlas::FieldSet fset;
    fset.add(localScales);
    util::multiplyFieldSet(fset, 1.0/3.67);
  }

  // all done
  scales.add(localScales);
}

// --------------------------------------------------------------------------------------

void addConf(const oops::OptionalParameter<eckit::LocalConfiguration> & conf,
             std::vector<std::pair<std::string, eckit::LocalConfiguration>> & confs) {
  const std::string MODEL_FILE_PARAM = "model file";
  if (conf.value() != boost::none) {
    const auto & confVal = (*conf.value());
    if (confVal.has(MODEL_FILE_PARAM)) {
      confs.push_back(std::pair<std::string, eckit::LocalConfiguration>(
        confVal.getString("model variable"),
        confVal.getSubConfiguration(MODEL_FILE_PARAM)));
    }
  }
}

// --------------------------------------------------------------------------------------

void randomize(const oops::GeometryData & geom,
               const std::vector<Group> & groups,
               oops::FieldSet3D & fset) {
  for (const auto & group : groups) {
    for (const auto & var : group.vars.variables()) {
      if (!fset.has(var)) continue;

      // create random field
      const size_t levels = fset[var].shape(1);
      atlas::FieldSet rand = util::createRandomFieldSet(
        geom.comm(), geom.functionSpace(),
        std::vector<size_t>{levels}, std::vector<std::string>{var});
      fset[var] = rand[var];

      // apply diffusion square root, then normalization.
      group.diffusion->multiplySqrt(rand);
    }
  }
}

// --------------------------------------------------------------------------------------

void multiply(const oops::GeometryData & geom,
              const std::vector<Group> & groups,
              oops::FieldSet3D & fset) {
  const atlas::FunctionSpace & fs = geom.functionSpace();

  // iterate through the list of groups
  for (const auto & group : groups) {
    // ----------------------------------------------------------------------------------

    // get the subset of fields, or create a common field if doing duplicated variable
    // strategy
    atlas::FieldSet fieldSubset;
    if (group.varDuplicated) {
      // "duplicated" multivariate strategy.
      // find the number of levels needed for a common field.
      atlas::idx_t levels = 1;
      for (const auto & var : group.vars.variables()) {
        levels = std::max(levels, fset[var].shape(1));
      }

      // create a new 3d field that is a summation of all the variable in this group
      atlas::Field common = geom.functionSpace().createField<double>(
        atlas::option::levels(levels) | atlas::option::name("COMMON"));
      fieldSubset.add(common);
      auto v_common = atlas::array::make_view<double, 2>(common);
      v_common.assign(0.0);
      for (const auto & var : group.vars.variables()) {
        const atlas::Field & field = fset[var];
        field.haloExchange();
        const auto & v_field = atlas::array::make_view<double, 2> (field);
        for (atlas::idx_t i = 0; i < fs.size(); i++) {
          for (atlas::idx_t lvl = 0; lvl < field.shape(1); lvl++) {
            v_common(i, lvl) += v_field(i, lvl);
          }
        }
      }
    } else {
      for (const auto & var : group.vars.variables()) {
        // TODO(Travis) make sure the variables in the active var list
        fieldSubset.add(fset[var]);
      }
    }

    // Do the diffusion for each field
    for (auto & field : fieldSubset) {
      atlas::FieldSet fset;
      if (group.vtDuplicated) {
        // merge vertical levels
        atlas::Field common = fs.createField<double>(atlas::option::levels(1));
        auto v_common = atlas::array::make_view<double, 2>(common);
        auto v_field = atlas::array::make_view<double, 2>(field);
        v_common.assign(0.0);
        for (atlas::idx_t i = 0; i < fs.size(); i++) {
          for (atlas::idx_t lvl = 0; lvl < field.shape(1); lvl++) {
            v_common(i, 0) += v_field(i, lvl);
          }
        }
        fset.add(common);

        // apply the normalized diffusion, symmetric (oops::NormalizedDiffusion::multiply)
        group.diffusion->multiply(fset);

        // put vertical levels back to source
        for (atlas::idx_t i = 0; i < fs.size(); i++) {
          for (atlas::idx_t lvl = 0; lvl < field.shape(1); lvl++) {
            v_field(i, lvl) = v_common(i, 0);
          }
        }
      } else {
        fset.add(field);
        group.diffusion->multiply(fset);
      }
    }

    // if a duplicated var strategy, copy back to the source fields
    if (group.varDuplicated) {
      const auto & v_common = atlas::array::make_view<double, 2>(fieldSubset["COMMON"]);
      // copy back into the separate input fields
      for (const auto & var : group.vars.variables()) {
        atlas::Field & field = fset[var];
        auto v_field = atlas::array::make_view<double, 2> (field);
        for (atlas::idx_t i = 0; i < fs.size(); i++) {
          for (atlas::idx_t lvl = 0; lvl < field.shape(1); lvl++) {
            v_field(i, lvl) = v_common(i, lvl);
          }
        }
      }
    }

    // end of group loop
  }
}

// --------------------------------------------------------------------------------------

void filter(const std::vector<Group> & groups,
            oops::FieldSet3D & fset) {
  // iterate through the list of groups
  for (const auto & group : groups) {
    // get the subset of fields, or create a common field if doing duplicated variable
    // strategy
    atlas::FieldSet fieldSubset;
    for (const auto & var : group.vars.variables()) {
      // TODO(Travis) make sure the variables in the active var list
      fieldSubset.add(fset[var]);
    }
    // Do the diffusion for each field
    for (auto & field : fieldSubset) {
      atlas::FieldSet fset;
      fset.add(field);
      // note: we call filter because we do NOT want symmetric multiply and we
      // do NOT want normalization applied here
      group.diffusion->filter(fset);
    }
    // end of group loop
  }
}

// --------------------------------------------------------------------------------------

void read(const oops::GeometryData & geom,
          std::vector<Group> & groups,
          const DiffusionParameters & params) {
  oops::Log::info()
    << "\n==================================================================================\n"
    << " saber::Diffusion read\n"
    << "----------------------------------------------------------------------------------\n";

  const DiffusionParameters::Read & readParams = *params.read.value();
  const std::vector<DiffusionParameters::Group> & paramGroups = readParams.groups.value();

  // process all of the listed groups
  int groupCount = 1;
  for (const DiffusionParameters::Group & groupConf : paramGroups) {
    if (groupCount > 1) {
      oops::Log::info()
        << "\n----------------------------------------------------------------------------------\n";
    }
    oops::Log::info() << "\ngroup " << groupCount++ << " of " << paramGroups.size() <<std::endl;

    Group & group = groups.emplace_back();

    // sanity check on input config
    if (groupConf.vertical.value() == boost::none && groupConf.horizontal.value() == boost::none) {
      throw eckit::Exception("Diffusion: At least 1 of \"horizontal\" or \"vertical\" must be"
                             " specified in a read group");
    }

    // get applicable vars
    if (groupConf.variables.value() != boost::none) {
      group.vars = oops::Variables(*groupConf.variables.value());
    }
    oops::Log::info() << "variables: " << group.vars.variables() << std::endl;

    // multivariate strategy
    group.varDuplicated = groupConf.multivariateStrategy.value() ==
                          DiffusionParameters::Strategy::DUPLICATED;
    oops::Log::info() << "multivariate strategy: "
                      << (group.varDuplicated ? "duplicated" : "univariate") << std::endl;

    // read scales and normalization.
    //
    // TODO(Travis) I really should be reading in the diffusion constants and number of
    // iterations, instead of the scales. Need to change oops::Diffusion for that
    eckit::LocalConfiguration files;
    if (groupConf.horizontal.value() != boost::none) {
      files.set("horizontal", *groupConf.horizontal.value());
    }
    if (groupConf.vertical.value() != boost::none) {
      const eckit::LocalConfiguration vtConf = *groupConf.vertical.value();
      std::string verticalStrategy = vtConf.getString("strategy", "normal");
      group.vtDuplicated = (verticalStrategy == "duplicated");
      oops::Log::info() << "  vertical strategy: " << verticalStrategy << std::endl;
      if (!group.vtDuplicated) files.set("vertical", vtConf);
    }
    group.diffusion = oops::NormalizedDiffusion::read(
      geom, files, diffusionConfig(groupConf.horizontal, groupConf.vertical));
    for (const auto & fset : {group.diffusion->scales(), group.diffusion->normalization()}) {
      for (const auto & field : fset) {
        oops::Log::info() << "  " << field.name() << ":  " << FieldStats(field, geom.comm())
                          << std::endl;
      }
    }
  }
  oops::Log::info()
    << "==================================================================================\n\n";
}

// --------------------------------------------------------------------------------------

std::vector<std::pair<std::string, eckit::LocalConfiguration>> getReadConfs(
  const DiffusionParameters & params) {
  // Set the config for the model files that are to be read during calibration.
  std::vector<std::pair<std::string, eckit::LocalConfiguration>> confs;

  if (params.calibration.value() != boost::none) {
    const auto & calibrationConf = (*params.calibration.value());

    // for each diffusion group...
    for (const auto & group : calibrationConf.groups.value()) {
      addConf(group.horizontal, confs);
      addConf(group.vertical, confs);
    }
  }
  return confs;
}

// --------------------------------------------------------------------------------------

void setReadFields(const std::vector<oops::FieldSet3D> & fvec,
                   std::queue<atlas::Field> & calibrateReadFields) {
  // Save the atlas fields needed for calibration. Note that for simplicity we
  // cram these fields into a queue because the fieldsets in fvec are going to
  // be in the read same order as the the eckit configuration used later in
  // directCalibration(). I'm lazy (but efficient?)
  for (const auto & fset : fvec) {
    calibrateReadFields.push(fset[fset.name()]);
  }
}

// --------------------------------------------------------------------------------------

void directCalibration(const oops::GeometryData & geom,
                       std::vector<Group> & groups,
                       std::queue<atlas::Field> & calibrateReadFields,
                       const DiffusionParameters & params) {
  oops::Log::info()
    << "\n==================================================================================\n"
    << " saber::Diffusion calibration\n"
    << "----------------------------------------------------------------------------------\n";

  // get relevant configuration
  const DiffusionParameters::Calibration & calibrationParams = *params.calibration.value();
  const std::vector<DiffusionParameters::Group> & paramGroups = calibrationParams.groups.value();

  // process all of the listed groups
  int groupCount = 1;
  for (const DiffusionParameters::Group & groupConf : paramGroups) {
    if (groupCount > 1) {
      oops::Log::info()
        << "\n----------------------------------------------------------------------------------\n";
    }
    oops::Log::info() << "\ngroup " << groupCount++ << " of " << paramGroups.size() <<std::endl;

    Group & group = groups.emplace_back();

    // get applicable vars
    if (groupConf.variables.value() != boost::none) {
      group.vars = oops::Variables(*groupConf.variables.value());
    }

    // ------------------------------------------------------------------------------------
    // read in or generate the scales
    // ------------------------------------------------------------------------------------
    atlas::FieldSet scales;
    // sanity check on input config
    if (groupConf.vertical.value() == boost::none &&
        groupConf.horizontal.value() == boost::none) {
      throw eckit::Exception("saber::Diffusion: At least 1 of \"horizontal\" or \"vertical\" "
                             "must be specified in a read group");
    }

    // --------------------------------------------------------------------------------

    // generate horizontal scales
    if (groupConf.horizontal.value() != boost::none) {
      oops::Log::info() << "Generating horizontal scales" << std::endl;
      const eckit::LocalConfiguration & hzConf = *groupConf.horizontal.value();
      createScales(geom, calibrateReadFields, "hzScales", hzConf, scales);
      oops::Log::info() << "  hzScales:  " << FieldStats(scales["hzScales"], geom.comm())
                        << std::endl;
    }

    // create vertical scales
    if (groupConf.vertical.value() != boost::none) {
      oops::Log::info() << "Generating vertical scales" << std::endl;
      const eckit::LocalConfiguration & vtConf = *groupConf.vertical.value();
      createScales(geom, calibrateReadFields, "vtScales", vtConf, scales);
      ASSERT(scales["vtScales"].shape(1) > 1);
      oops::Log::info() << "  vtScales:  " << FieldStats(scales["vtScales"], geom.comm())
                        << std::endl;
    }

    // build the normalized diffusion from the scales and the scheme keys
    group.diffusion = std::make_unique<oops::NormalizedDiffusion>(
      geom, scales, diffusionConfig(groupConf.horizontal, groupConf.vertical));

    // ------------------------------------------------------------------------------------
    // Calculate the normalization, as configured
    // ------------------------------------------------------------------------------------
    group.diffusion->calibrate(calibrationParams.normalization.value());

    // ------------------------------------------------------------------------------------
    // write out calibration parameters (scales and normalization)
    // TODO(travis) ideally the diffusion coefficients and number of iterations should be
    // directly saved, instead of re-calculated every time from the given scales
    // ------------------------------------------------------------------------------------
    if (groupConf.write.value() != boost::none) {
      group.diffusion->write(*groupConf.write.value());
    }
  }
  oops::Log::info()
    << "==================================================================================\n\n";
}

// --------------------------------------------------------------------------------------

}  // namespace diffusion
}  // namespace saber
