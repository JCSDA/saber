/*
 * (C) Copyright 2026 - Meteorologisk Institutt
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 */

#include "saber/blocks/Normalization.h"

#include <string>
#include <vector>

#include "oops/util/ParallelFieldSetIO.h"

#include "saber/util/CovarianceHelpers.h"

using atlas::array::make_view;

namespace saber {

// -----------------------------------------------------------------------------

Normalization::Normalization(const oops::GeometryData & geomData,
                             const oops::Variables & vars,
                             const oops::FieldSet4D & fset4dXb,
                             const eckit::Configuration & conf,
                             const BlockChainBase & blockChain) {
  oops::Log::trace() << "Normalization constructor starting" << std::endl;

  // Initialize normalization field
  normFset4d_ = std::make_unique<oops::FieldSet4D>(fset4dXb.times(),
                                                   fset4dXb.commTime(),
                                                   fset4dXb[0].commGeom(),
                                                   geomData.functionSpace(),
                                                   vars);

  // Get normalization configuration
  const eckit::LocalConfiguration normalizationConf(conf, "normalization");

  if (normalizationConf.has("read")) {
    // Read normalization factor
    oops::Log::info() << "Info     : Reading normalization factor" << std::endl;
    read(geomData, vars, normalizationConf);
  } else {
    // Get mode
    const std::string mode = normalizationConf.getString("mode");

    if (mode == "one factor per level and per variable") {
      // One factor test per level and per variable
      oops::Log::info() << "Info     : Normaliation mode: one factor per level and per variable"
        << std::endl;

      // Get base Dirac point configuration
      const eckit::LocalConfiguration mistDiracPointBaseConf(normalizationConf, "dirac");

      // Create FieldSet4D
      oops::FieldSet4D fset4d(*normFset4d_);
      oops::FieldSet4D fset4dDirac(*normFset4d_);

      for (size_t jj = 0; jj < fset4d.time_size(); ++jj) {
        for (const auto & var : vars) {
          // Create noramlization factor profile
          std::vector<double> normFactor(var.getLevels(), 0.0);

          for (size_t jlevel = 0; jlevel < var.getLevels(); ++jlevel) {
            // Prepare mist-compliant configuration
            std::vector<eckit::LocalConfiguration> mistDiracPointsConf;
            mistDiracPointsConf.push_back(mistDiracPointBaseConf);
            mistDiracPointsConf.back().set("variable", var.name());
            mistDiracPointsConf.back().set("level", jlevel+1);
            std::vector<eckit::LocalConfiguration> mistDiracItems;
            for (size_t jk = 0; jk < fset4d.time_size(); ++jk) {
              eckit::LocalConfiguration mistDiracItem;
              mistDiracItem.set("date", fset4d[jk].validTime().toString());
              if (jj == jk) {
                mistDiracItem.set("points", mistDiracPointsConf);
              } else {
                mistDiracItem.set("points", std::vector<eckit::LocalConfiguration>{});
              }
              mistDiracItems.push_back(mistDiracItem);
            }
            eckit::LocalConfiguration tmpConf;
            tmpConf.set("tmp", mistDiracItems);
            eckit::LocalConfiguration mistDiracConf(tmpConf, "tmp");

            // Assign Dirac point
            util::assignDirac(geomData, fset4dDirac, mistDiracConf);

            // Apply this block chain
            fset4d.deepCopy(fset4dDirac);
            blockChain.multiply(fset4d);

            // Compute normalization factor
            normFactor[jlevel] = fset4d.dot_product_with(fset4dDirac, vars);
            ASSERT(normFactor[jlevel] > 0.0);
            normFactor[jlevel] = 1.0/std::sqrt(normFactor[jlevel]);
          }

          // Get normalization field
          auto normField = (*normFset4d_)[jj][var.name()];

          // Get normalization view
          auto normView = atlas::array::make_view<double, 2>(normField);

          // Define normalization field
          for (int jnode = 0; jnode < normField.shape(0); ++jnode) {
            for (int jlevel = 0; jlevel < normField.shape(1); ++jlevel) {
              normView(jnode, jlevel) = normFactor[jlevel];
            }
          }
        }
      }
    } else if (mode == "randomization") {
      throw eckit::Exception("Normalization: randomization mode not implemented yet!", Here());
    } else {
      throw eckit::Exception("Normalization: unknown normalization mode:" + mode, Here());
    }

    if (normalizationConf.has("write")) {
      write(geomData, normalizationConf);
    }
  }

  // Print normalization factor norm
  oops::Log::test() << *this;

  oops::Log::trace() << "Normalization::Normalization done" << std::endl;
}

// -----------------------------------------------------------------------------

void Normalization::multiply(oops::FieldSet4D & fset4d) const {
  oops::Log::trace() << "Normalization::multiply starting" << std::endl;

  // Check normalization field
  ASSERT(normFset4d_);

  // Apply normalization field
  fset4d *= *normFset4d_;

  oops::Log::trace() << "Normalization::multiply done" << std::endl;
}

// -----------------------------------------------------------------------------

void Normalization::applyBackgroundVariance(oops::FieldSet3D & fset3d) const {
  oops::Log::trace() << "Normalization::applyBackgroundVariance starting" << std::endl;

  // Check normalization field
  ASSERT(normFset4d_);

  // Check time dimension
  ASSERT(normFset4d_->size() == 1);

  // Apply normalization field twice
  fset3d *= (*normFset4d_)[0];
  fset3d *= (*normFset4d_)[0];

  oops::Log::trace() << "Normalization::applyBackgroundVariance done" << std::endl;
}

// -----------------------------------------------------------------------------

void Normalization::read(const oops::GeometryData & geomData,
                         const oops::Variables & vars,
                         const eckit::Configuration & conf) {
  oops::Log::trace() << "Normalization::read starting" << std::endl;

  // Get parallel IO object
  std::unique_ptr<const util::ParallelFieldSetIO> io;
  if (conf.getBool("parallel IO", false)) {
#ifdef ATLAS_VERSION_46_OR_GREATER
    const auto gridName = geomData.functionSpace().grid().name();
    io = std::make_unique<util::ParallelFieldSetIO>(geomData.functionSpace(), gridName,
                                                    util::ParallelFieldSetIO::Mode::Read);
#else
    auto fsType = geomData.functionSpace().type();
    if (fsType == "StructuredColumns") {
      auto fs = atlas::functionspace::StructuredColumns(geomData.functionSpace());
      io = std::make_unique<util::ParallelFieldSetIO>(fs, fs.grid().name(),
                                                      util::ParallelFieldSetIO::Mode::Read);
    } else {
      // Error Trap
      throw eckit::NotImplemented("parallel IO only supporting StructuredColumns for now",
                                  Here());
    }
#endif
  }

  // Get read configurations
  const std::vector<eckit::LocalConfiguration> readConfs = conf.getSubConfigurations("read");

  // Read files
  ASSERT(readConfs.size() == normFset4d_->time_size());
  for (size_t jj = 0; jj < readConfs.size(); ++jj) {
    io ? (*normFset4d_)[jj].read(geomData.functionSpace(), vars, *io, readConfs[jj]) :
      (*normFset4d_)[jj].read(geomData.functionSpace(), vars, readConfs[jj]);
  }

  oops::Log::trace() << "Normalization::read done" << std::endl;
}

// -----------------------------------------------------------------------------

void Normalization::write(const oops::GeometryData & geomData,
                          const eckit::Configuration & conf) const {
  oops::Log::trace() << "Normalization::write starting" << std::endl;

  // Get parallel IO object
  std::unique_ptr<const util::ParallelFieldSetIO> io;
  if (conf.getBool("parallel IO", false)) {
#ifdef ATLAS_VERSION_46_OR_GREATER
    const auto gridName = geomData.functionSpace().grid().name();
    io = std::make_unique<util::ParallelFieldSetIO>(geomData.functionSpace(), gridName,
                                                    util::ParallelFieldSetIO::Mode::Write);
#else
    auto fsType = geomData.functionSpace().type();
    if (fsType == "StructuredColumns") {
      auto fs = atlas::functionspace::StructuredColumns(geomData.functionSpace());
      io = std::make_unique<util::ParallelFieldSetIO>(fs, fs.grid().name(),
                                                      util::ParallelFieldSetIO::Mode::Write);
    } else {
      // Error Trap
      throw eckit::NotImplemented("parallel IO only supporting StructuredColumns for now",
                                  Here());
    }
#endif
  }

  // Get write configurations
  const std::vector<eckit::LocalConfiguration> writeConfs = conf.getSubConfigurations("write");

  // Write files
  ASSERT(writeConfs.size() == normFset4d_->time_size());
  for (size_t jj = 0; jj < writeConfs.size(); ++jj) {
    io ? (*normFset4d_)[jj].write(writeConfs[jj], *io) :
      (*normFset4d_)[jj].write(writeConfs[jj]);
  }

  oops::Log::trace() << "Normalization::write done" << std::endl;
}

// -----------------------------------------------------------------------------

void Normalization::print(std::ostream & os) const {
  ASSERT(normFset4d_);
  os << "Normalization field norm: " << normFset4d_->norm() << std::endl;
}

// -----------------------------------------------------------------------------
}  // namespace saber

