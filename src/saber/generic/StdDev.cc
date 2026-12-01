/*
 * (C) Copyright 2021 UCAR
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 */

#include "saber/generic/StdDev.h"

#include <netcdf.h>

#include <algorithm>
#include <cmath>
#include <memory>
#include <string>
#include <vector>

#include "atlas/field.h"

#include "eckit/config/LocalConfiguration.h"
#include "eckit/exception/Exceptions.h"

#include "oops/base/GeometryData.h"
#include "oops/util/ConfigFunctions.h"
#include "oops/util/FieldSetHelpers.h"
#include "oops/util/FieldSetOperations.h"
#include "oops/util/Timer.h"

#include "saber/blocks/OuterBlockChain.h"
#include "saber/oops/ErrorCovarianceParameters.h"
#include "saber/oops/Utilities.h"

#define ERR(e, msg) {std::string s(nc_strerror(e)); \
  throw eckit::Exception(s + " : " + msg, Here());}

using atlas::array::make_view;

namespace saber {
namespace generic {

// -----------------------------------------------------------------------------

static OuterBlockMaker<StdDev> makerStdDev_("StdDev");

// -----------------------------------------------------------------------------

StdDev::StdDev(const oops::GeometryData & outerGeometryData,
               const oops::Variables & outerVars,
               const eckit::Configuration & covarConfig,
               const Parameters_ & params,
               const oops::FieldSet3D & xb,
               const oops::FieldSet3D & fg)
  : OuterBlockBase(params, xb.validTime(), outerGeometryData, outerVars),
    innerGeometryData_(outerGeometryData),
    innerVars_(outerVars),
    scaleFactor_(params.scaleFactor.value())
{
  oops::Log::trace() << classname() << "::StdDev starting" << std::endl;

  // Set parameters
  if (params.calibration.value()) {
    params_ = *params.calibration.value();
  } else if (params.read.value()) {
    params_ = *params.read.value();
  }

  // Prepare read parameters
  if (params.read.value()) {
    // Check input method
    int check = 0;
    if (params_.inputProfileFileConf.value()) {
      ++check;
    }
    if (params_.inputAtlasFileConf.value()) {
      ++check;
    }
    if (params_.inputModelFileConf.value()) {
      ++check;
    }
    if (check == 0) {
      throw eckit::UserError("at least one input method should be specified", Here());
    }
    if (check > 1) {
      throw eckit::UserError("only one input method allowed", Here());
    }

    // Create standard-deviation fieldset
    stdDevFset_ = std::make_unique<oops::FieldSet3D>(xb.validTime(), innerGeometryData_.comm());
  }

  // Prepare calibration parameters
  if (params.calibrationParams.value()) {
    if (params_.filterParams.value()) {
      // Save xb and fg for the filter constructor
      fset4dXb_ = std::make_unique<oops::FieldSet4D>(xb);
      fset4dFg_ = std::make_unique<oops::FieldSet4D>(fg);
    }
  }

  // Save scaling
  const eckit::LocalConfiguration & scalingConf = params.scalingConf.value();
  std::vector<eckit::LocalConfiguration> scales = scalingConf.getSubConfigurations();
  const bool scaleReadStdDev = (params_.inputProfileFileConf.value()
    || params_.inputAtlasFileConf.value() || params_.inputModelFileConf.value());
  for (const eckit::LocalConfiguration & scale : scales) {
    const std::string var = scale.getString("variable");
    if (scaleReadStdDev) {
      if (!scale.has("scale factor")) {
        throw eckit::UserError(
          "When using 'read' in StdDev, entries in 'standard deviations' "
          "must define 'scale factor'",
          Here());
      }
      scaling_[var] = scale.getDouble("scale factor");
    } else {
      if (!scale.has("stddev")) {
        throw eckit::UserError(
          "Without 'read' in StdDev, entries in 'standard deviations' "
          "must define 'stddev'",
          Here());
      }
      scaling_[var] = scale.getDouble("stddev");
    }
  }

  oops::Log::trace() << classname() << "::StdDev done" << std::endl;
}

// -----------------------------------------------------------------------------

void StdDev::multiply(oops::FieldSet3D & fset) const {
  oops::Log::trace() << classname() << "::multiply starting" << std::endl;

  if (stdDevFset_) {
    // Apply 3D standard-deviation
    fset *= *stdDevFset_;
  }

  // Apply scaling factors.
  for (auto & field : fset) {
    const std::string var = field.name();
    if (scaling_.find(var) != scaling_.end()) {
      const double fact = scaling_.at(var);
      auto view = make_view<double, 2>(field);
      for (int jnode = 0; jnode < field.shape(0); ++jnode) {
        for (int jlevel = 0; jlevel < field.shape(1); ++jlevel) {
          view(jnode, jlevel) *= fact;
        }
      }
    }
  }

  oops::Log::trace() << classname() << "::multiply done" << std::endl;
}

// -----------------------------------------------------------------------------

void StdDev::multiplyAD(oops::FieldSet3D & fset) const {
  oops::Log::trace() << classname() << "::multiplyAD starting" << std::endl;

  if (stdDevFset_) {
    // Apply 3D standard-deviation
    fset *= *stdDevFset_;
  }

  // Apply scaling factors.
  for (auto & field : fset) {
    const std::string var = field.name();
    if (scaling_.find(var) != scaling_.end()) {
      const double fact = scaling_.at(var);
      auto view = make_view<double, 2>(field);
      for (int jnode = 0; jnode < field.shape(0); ++jnode) {
        for (int jlevel = 0; jlevel < field.shape(1); ++jlevel) {
          view(jnode, jlevel) *= fact;
        }
      }
    }
  }

  oops::Log::trace() << classname() << "::multiplyAD done" << std::endl;
}

// -----------------------------------------------------------------------------

void StdDev::variance(oops::FieldSet3D & variance) const {
  oops::Log::trace() << classname() << "::variance starting" << std::endl;

  // Variance gets multiplied elementwise by sigma^2. Apply the same selection
  // logic as multiply: stored stdDevFset_ takes precedence over scalar scaling.
  if (stdDevFset_) {
    variance *= *stdDevFset_;
    variance *= *stdDevFset_;
  }

  // Apply scaling factors.
  for (auto & field : variance) {
    const std::string var = field.name();
    if (scaling_.find(var) != scaling_.end()) {
      const double fact = scaling_.at(var) * scaling_.at(var);
      auto view = make_view<double, 2>(field);
      for (int jnode = 0; jnode < field.shape(0); ++jnode) {
        for (int jlevel = 0; jlevel < field.shape(1); ++jlevel) {
          view(jnode, jlevel) *= fact;
        }
      }
    }
  }

  oops::Log::trace() << classname() << "::variance done" << std::endl;
}

// -----------------------------------------------------------------------------

std::vector<std::pair<std::string, eckit::LocalConfiguration>> StdDev::getReadConfs() const {
  oops::Log::trace() << classname() << "::getReadConfs starting" << std::endl;

  std::vector<std::pair<std::string, eckit::LocalConfiguration>> inputs;
  if (params_.inputModelFileConf.value()) {
    inputs.push_back(std::make_pair("StdDev", *params_.inputModelFileConf.value()));
  }

  oops::Log::trace() << classname() << "::getReadConfs done" << std::endl;
  return inputs;
}

// -----------------------------------------------------------------------------

void StdDev::setReadFields(const std::vector<oops::FieldSet3D> & fsetVec) {
  oops::Log::trace() << classname() << "::setReadFields starting" << std::endl;

  if (params_.inputModelFileConf.value()) {
    // Get standard-deviation from input file
    ASSERT(fsetVec.size() == 1);
    stdDevFset_->deepCopy(fsetVec[0]);

    // Apply scale factor (default = 1.0)
    *stdDevFset_ *= this->scaleFactor_;
  }

  oops::Log::trace() << classname() << "::setReadFields done" << std::endl;
}

// -----------------------------------------------------------------------------

void StdDev::read() {
  oops::Log::trace() << classname() << "::read starting" << std::endl;

  // Read standard-deviation profile from file
  const auto & profileConf = params_.inputProfileFileConf.value();
  if (profileConf) {
    for (const auto & var : innerVars_) {
      // Create profile vector
      std::vector<double> stdDevProfile(var.getLevels());

      if (innerGeometryData_.comm().rank() == 0) {
        // NetCDF file path
        const std::string ncFilePath = profileConf->getString("filepath");

        // NetCDF IDs
        int ncid, retval, varid;

        // Open NetCDF file
        if ((retval = nc_open(ncFilePath.c_str(), NC_NOWRITE, &ncid))) ERR(retval, ncFilePath);

        // Variable name
        std::string varName = var.name();
        varName = profileConf->getString("prefix", "") + varName
          + profileConf->getString("suffix", "");

        // Get variable ID
        if ((retval = nc_inq_varid(ncid, varName.c_str(), &varid))) ERR(retval, varName);

        // Read variable
        if ((retval = nc_get_var_double(ncid, varid, stdDevProfile.data()))) ERR(retval, varName);

        // Close file
        if ((retval = nc_close(ncid))) ERR(retval, ncFilePath);
      }

      // Broadcast profile vector
      innerGeometryData_.comm().broadcast(stdDevProfile.begin(), stdDevProfile.end(), 0);

      // Fill standard-deviation field
      auto field = innerGeometryData_.functionSpace().createField<double>(
        atlas::option::name(var.name()) | atlas::option::levels(var.getLevels()));
      auto view = make_view<double, 2>(field);
      for (int jnode = 0; jnode < field.shape(0); ++jnode) {
        for (int jlevel = 0; jlevel < field.shape(1); ++jlevel) {
          view(jnode, jlevel) = stdDevProfile[jlevel];
        }
      }
      stdDevFset_->add(field);
    }
  }

  // Read ATLAS standard-deviation file
  const auto & atlasConf = params_.inputAtlasFileConf.value();
  if (atlasConf) {
    stdDevFset_->read(innerGeometryData_.functionSpace(),
                      innerVars_,
                      *atlasConf);
  }

  if (profileConf || atlasConf) {
    // Apply scale factor (default = 1.0)
    *stdDevFset_ *= this->scaleFactor_;

    // Set name
    stdDevFset_->name() = "StdDev";

    // Print FieldSet norm
    oops::Log::test() << "Norm of input parameter StdDev: "
                      << stdDevFset_->norm(innerVars_)
                      << std::endl;
  }

  oops::Log::trace() << classname() << "::read done" << std::endl;
}

// -----------------------------------------------------------------------------

void StdDev::directCalibration(const oops::FieldSets & fsetEns) {
  oops::Log::trace() << classname() << "::directCalibration starting" << std::endl;

  // Initialization
  mean_ = std::make_unique<oops::FieldSet3D>(validTime_, innerGeometryData_.comm());
  var_ = std::make_unique<oops::FieldSet3D>(validTime_, innerGeometryData_.comm());
  if (params_.filterParams.value() && (!params_.gaussianApprox.value())) {
    m4_ = std::make_unique<oops::FieldSet3D>(validTime_, innerGeometryData_.comm());
  }
  for (const auto & innerVar : innerVars_) {
    mean_->add(innerGeometryData_.functionSpace().createField<double>(
             atlas::option::name(innerVar.name()) |
             atlas::option::levels(innerVar.getLevels())));
    var_->add(innerGeometryData_.functionSpace().createField<double>(
            atlas::option::name(innerVar.name()) |
            atlas::option::levels(innerVar.getLevels())));
    if (m4_) {
      m4_->add(innerGeometryData_.functionSpace().createField<double>(
             atlas::option::name(innerVar.name()) |
             atlas::option::levels(innerVar.getLevels())));
    }
  }

  // Ensemble size
  N_ = fsetEns.ens_size();

  // Compute mean
  mean_->zero();
  for (size_t jj = 0; jj < N_; ++jj) {
    *mean_ += fsetEns[jj];
  }
  *mean_ *= 1.0/static_cast<double>(N_);

  // Compute variance and fourth-order cetnered moment
  var_->zero();
  if (m4_) {
    m4_->zero();
  }
  for (size_t jj = 0; jj < N_; ++jj) {
    // Compute perturbation
    oops::FieldSet3D fset_pert(fsetEns[jj]);
    fset_pert -= *mean_;

    // Compute squared perturbation
    fset_pert *= fset_pert;

    // Update sum
    *var_ += fset_pert;

    if (m4_) {
      // Compute perturbation to the power of 4
      fset_pert *= fset_pert;

      // Update sum
      *m4_ += fset_pert;
    }
  }
  *var_ *= 1.0/static_cast<double>(N_-1);
  if (m4_) {
    *m4_ *= 1.0/static_cast<double>(N_);
  }

  // Filter variance
  filterVariance();

  // Get standard deviation
  stdDevFset_ = filtVar_ ? std::make_unique<oops::FieldSet3D>(*filtVar_)
    : std::make_unique<oops::FieldSet3D>(*var_);
  stdDevFset_->sqrt();

  // Set name
  stdDevFset_->name() = "StdDev";

  oops::Log::trace() << classname() << "::directCalibration done" << std::endl;
}

// -----------------------------------------------------------------------------

void StdDev::iterativeCalibrationInit() {
  oops::Log::trace() << classname() << "::iterativeCalibrationInit starting" << std::endl;

  // Initialize iterative counter
  N_ = 0;

  // Initialization
  mean_ = std::make_unique<oops::FieldSet3D>(validTime_, innerGeometryData_.comm());
  var_ = std::make_unique<oops::FieldSet3D>(validTime_, innerGeometryData_.comm());
  if (params_.filterParams.value() && (!params_.gaussianApprox.value())) {
    m3_ = std::make_unique<oops::FieldSet3D>(validTime_, innerGeometryData_.comm());
    m4_ = std::make_unique<oops::FieldSet3D>(validTime_, innerGeometryData_.comm());
  }
  for (const auto & innerVar : innerVars_) {
    mean_->add(innerGeometryData_.functionSpace().createField<double>(
             atlas::option::name(innerVar.name()) |
             atlas::option::levels(innerVar.getLevels())));
    var_->add(innerGeometryData_.functionSpace().createField<double>(
            atlas::option::name(innerVar.name()) |
            atlas::option::levels(innerVar.getLevels())));
    if (m3_ && m4_) {
      m3_->add(innerGeometryData_.functionSpace().createField<double>(
             atlas::option::name(innerVar.name()) |
             atlas::option::levels(innerVar.getLevels())));
      m4_->add(innerGeometryData_.functionSpace().createField<double>(
             atlas::option::name(innerVar.name()) |
             atlas::option::levels(innerVar.getLevels())));
    }
  }

  // Set mean, variance and fourth-order centered moment to zero
  mean_->zero();
  var_->zero();
  if (m3_ && m4_) {
    m3_->zero();
    m4_->zero();
  }

  oops::Log::trace() << classname() << "::iterativeCalibrationInit starting" << std::endl;
}

// -----------------------------------------------------------------------------

void StdDev::iterativeCalibrationUpdate(const oops::FieldSet3D & fset) {
  oops::Log::trace() << classname() << "::iterativeCalibrationUpdate starting" << std::endl;

  // Increment ensemble index
  // ie = ie + 1
  N_++;

  // Remove mean
  // pert = state - mean
  oops::FieldSet3D fset_pert(fset);
  fset_pert -= *mean_;

  // Current counter as double
  const double zN = static_cast<double>(N_);

  if (N_ > 1) {
    // Powers of the perturbation
    oops::FieldSet3D fset_pert_2(fset_pert);
    std::unique_ptr<oops::FieldSet3D> fset_pert_3;
    std::unique_ptr<oops::FieldSet3D> fset_pert_4;
    fset_pert_2 *= fset_pert;
    if (m3_ && m4_) {
      fset_pert_3 = std::make_unique<oops::FieldSet3D>(fset_pert);
      *fset_pert_3 *= fset_pert_2;
      fset_pert_4 = std::make_unique<oops::FieldSet3D>(fset_pert_2);
      *fset_pert_4 *= fset_pert_2;
    }

    // Update moments
    if (m3_ && m4_) {
      // Update m4
      // m4 = m4 - 4/ie*m3*pert + 6/ie^2*var*pert^2 + (ie-1)*(ie^2-3*ie+3)/ie^3*pert^4
      oops::FieldSet3D tmp1(fset_pert);
      tmp1 *= *m3_;
      m4_->axpy(-4.0/zN, tmp1);
      oops::FieldSet3D tmp2(fset_pert_2);
      tmp2 *= *var_;
      m4_->axpy(6.0/(zN*zN), tmp2);
      m4_->axpy((zN-1.0)*(zN*zN - 3.0*zN + 3.0)/(zN*zN*zN), *fset_pert_4);

      // Update m3
      // m3 = m3 - 3/ie*var*pert + (ie-1)*(ie-2)/ie^2*pert^3
      oops::FieldSet3D tmp3(fset_pert);
      tmp3 *= *var_;
      m3_->axpy(-3.0/zN, tmp3);
      m3_->axpy((zN-1.0)*(zN-2.0)/(zN*zN), *fset_pert_3);
    }

    // Update variance
    // var = var + (ie-1)/ie*pert^2
    var_->axpy((zN-1.0)/zN, fset_pert_2);
  }

  // Update mean
  // mean = mean + 1/ie*pert
  mean_->axpy(1.0/zN, fset_pert);

  oops::Log::trace() << classname() << "::iterativeCalibrationUpdate done" << std::endl;
}

// -----------------------------------------------------------------------------

void StdDev::iterativeCalibrationFinal() {
  oops::Log::trace() << classname() << "::iterativeCalibrationFinal starting" << std::endl;

  // Ensemble size as double
  const double zN = static_cast<double>(N_);

  // Normalize variance
  // var = 1/(N-1)*var
  *var_ *= 1.0/(zN-1.0);

  if (m4_) {
    // Normalize m4
    // m4 = 1/N*m4
    *m4_ *= 1.0/zN;
  }

  // Filter variance
  filterVariance();

  // Get standard deviation
  stdDevFset_ = filtVar_ ? std::make_unique<oops::FieldSet3D>(*filtVar_)
    : std::make_unique<oops::FieldSet3D>(*var_);
  stdDevFset_->sqrt();

  // Set name
  stdDevFset_->name() = "StdDev";

  oops::Log::trace() << classname() << "::iterativeCalibrationFinal done" << std::endl;
}

// -----------------------------------------------------------------------------

void StdDev::write() const {
  oops::Log::trace() << classname() << "::write starting" << std::endl;

  // Write standard-deviation in ATLAS file
  const auto & stdDevConf = params_.outputStdDevAtlasFileConf.value();
  if (stdDevConf) {
    // Print FieldSet norm
    oops::Log::test() << "Norm of output parameter standard-deviation: "
                      << stdDevFset_->norm(innerVars_)
                      << std::endl;

    // Write file
    stdDevFset_->write(*stdDevConf);
  }

  // Write variance in ATLAS file
  const auto & varConf = params_.outputVarAtlasFileConf.value();
  if (varConf) {
    // Print FieldSet norm
    oops::Log::test() << "Norm of output parameter variance: "
                      << var_->norm(innerVars_)
                      << std::endl;

    // Write file
    var_->write(*varConf);
  }

  // Write filtered variance in ATLAS file
  const auto & filtVarConf = params_.outputFiltVarAtlasFileConf.value();
  if (filtVarConf) {
    if (params_.filterParams.value()) {
      // Print FieldSet norm
      oops::Log::test() << "Norm of output parameter filtered variance: "
                        << filtVar_->norm(innerVars_)
                        << std::endl;

      // Write file
      filtVar_->write(*filtVarConf);
    } else {
      throw eckit::Exception("cannot write filtered variance if filter not specified", Here());
    }
  }

  oops::Log::trace() << classname() << "::write done" << std::endl;
}

// -----------------------------------------------------------------------------

std::vector<std::pair<eckit::LocalConfiguration, oops::FieldSet3D>> StdDev::fieldsToWrite() const {
  oops::Log::trace() << classname() << "::fieldsToWrite starting" << std::endl;

  std::vector<std::pair<eckit::LocalConfiguration, oops::FieldSet3D>> outputs;

  // Write standard-deviation in model file
  const auto & stdDevConf = params_.outputStdDevModelFileConf.value();
  if (stdDevConf) {
    outputs.push_back(std::make_pair(*stdDevConf, *stdDevFset_));
  }

  // Write variance in model file
  const auto & varConf = params_.outputVarModelFileConf.value();
  if (varConf) {
    outputs.push_back(std::make_pair(*varConf, *var_));
  }

  // Write filtered variance in model file
  const auto & filtVarConf = params_.outputFiltVarModelFileConf.value();
  if (filtVarConf) {
    outputs.push_back(std::make_pair(*filtVarConf, *filtVar_));
  }

  oops::Log::trace() << classname() << "::fieldsToWrite done" << std::endl;
  return outputs;
}

// -----------------------------------------------------------------------------

void StdDev::inverseMultiply(oops::FieldSet3D & fset) const {
  oops::Log::trace() << classname() << "::inverseMultiply starting" << std::endl;

  if (stdDevFset_) {
    // Apply 3D standard-deviation
    fset /= *stdDevFset_;
  }

  // Apply scaling factors.
  for (auto & field : fset) {
    const std::string var = field.name();
    if (scaling_.find(var) != scaling_.end()) {
      const double fact = 1.0 / scaling_.at(var);
      auto view = make_view<double, 2>(field);
      for (int jnode = 0; jnode < field.shape(0); ++jnode) {
        for (int jlevel = 0; jlevel < field.shape(1); ++jlevel) {
          view(jnode, jlevel) *= fact;
        }
      }
    }
  }

  oops::Log::trace() << classname() << "::inverseMultiply done" << std::endl;
}

// -----------------------------------------------------------------------------

void StdDev::filterVariance() {
  oops::Log::trace() << classname() << "::filter starting" << std::endl;

  // Check if filter is required
  const auto & filterConf = params_.filterParams.value();
  if (filterConf) {
    // Create FieldSet4D for filtered variance
    filtVar_ = std::make_unique<oops::FieldSet3D>(*var_);

    // Create configuration without tests for filter
    const ErrorCovarianceParametersBase defaultParamsBase;

    // Count number of variables/levels
    size_t nvz = 0;
    for (const auto & var : outerVars()) {
      nvz += var.getLevels();
    }

    // Function space
    const auto & fs = outerGeometryData().functionSpace();

    // Owned points
    const auto ownedView = make_view<int, 2>(outerGeometryData().fieldSet()["owned"]);

    // Compute initial variance product
    std::vector<double> initProd(nvz, 0.0);
    size_t jvz = 0;
    for (const auto & var : outerVars()) {
      const auto varView = make_view<double, 2>((*var_)[var.name()]);
      for (size_t jz = 0; jz < var.getLevels(); ++jz) {
        for (size_t jnode = 0; jnode < fs.size(); ++jnode) {
          if (ownedView(jnode, 0) == 1) {
            initProd[jvz] += varView(jnode, jz)*varView(jnode, jz);
          }
        }
        ++jvz;
      }
    }

    // Reduce product
    outerGeometryData().comm().allReduceInPlace(initProd.begin(), initProd.end(),
      eckit::mpi::sum());

    // Ensemble size as double
    const double zN = static_cast<double>(N_);

    // Compute target product
    std::vector<double> targetProd(nvz);
    if (params_.gaussianApprox.value()) {
      // Gaussian approximation
      // targetProd = (N-1)/(N+1)*initProd
      const double P21 = (zN-1.0)/(zN+1.0);
      for (size_t jvz = 0; jvz < nvz; ++jvz) {
        targetProd[jvz] = P21*initProd[jvz];
      }
    } else {
      // Using fourth-order centered moment
      ASSERT(N_ > 3);
      ASSERT(m4_);

      // Compute fourth-order centered moment sum
      std::vector<double> m4Sum(nvz, 0.0);
      jvz = 0;
      for (const auto & var : outerVars()) {
        const auto m4View = make_view<double, 2>((*m4_)[var.name()]);
        for (size_t jz = 0; jz < var.getLevels(); ++jz) {
          for (size_t jnode = 0; jnode < fs.size(); ++jnode) {
            if (ownedView(jnode, 0) == 1) {
              m4Sum[jvz] += m4View(jnode, jz);
            }
          }
          ++jvz;
        }
      }

      // Reduce product
      outerGeometryData().comm().allReduceInPlace(m4Sum.begin(), m4Sum.end(), eckit::mpi::sum());

      // General case
      // targetProd = (N-1)*(N^2-3N+3)/(N(N-2)(N-3))*initProd - N/((N-2)(N-3))*m4Sum
      const double P20 = (zN-1.0)*(zN*zN-3.0*zN+3.0)/(zN*(zN-2.0)*(zN-3.0));
      const double P9 = -zN/((zN-2.0)*(zN-3.0));
      for (size_t jvz = 0; jvz < nvz; ++jvz) {
        targetProd[jvz] = P20*initProd[jvz] + P9*m4Sum[jvz];
      }
    }

    // Compute absolute difference between target and initial product
    std::vector<double> diffAbsMin(nvz);
    for (size_t jvz = 0; jvz < nvz; ++jvz) {
      diffAbsMin[jvz] = std::abs(initProd[jvz]-targetProd[jvz]);
    }

    // Number of iterations
    const size_t nbIter = params_.nbIter.value();

    // Initialize optimization vectors
    std::vector<double> f(nvz, 1.0);
    std::vector<double> df(nvz, 1.0);
    std::vector<bool> dichotomy(nvz, false);

    // Print setup
    oops::Log::info() << "Info     : Variance filtering with " << nbIter << " iteration(s)";
    if (params_.gaussianApprox.value()) {
      oops::Log::info() << " with the Gaussian approximation:" << std::endl;
    } else {
      oops::Log::info() << " with the general formulation:" << std::endl;
    }

    // Iterative filtering
    for (size_t iter = 0; iter < nbIter; ++iter) {
      oops::Log::info() << "Info     : - Iteration " << (iter+1) << ":" << std::endl;

      // Factor configuration
      eckit::LocalConfiguration factorConf;
      jvz = 0;
      for (const auto & var : outerVars()) {
        std::vector<double> profile(var.getLevels());
        for (size_t jz = 0; jz < var.getLevels(); ++jz) {
          profile[jz] = f[jvz];
          ++jvz;
        }
        factorConf.set(var.name(), profile);
      }

      // Update covariance configuration
      eckit::LocalConfiguration covarConf = defaultParamsBase.toConfiguration();
      covarConf.set("variance filtering factor", factorConf);

      // Initialize filter outer block chain
      const OuterBlockChain filter(outerGeometryData(),
                                   outerVars(),
                                   *fset4dXb_,
                                   *fset4dFg_,
                                   covarConf,
                                   *filterConf);

      // Filter variance
      oops::FieldSet4D fset4dVar(*var_);
      filter.applyOuterBlocks(fset4dVar);

      // Compute filtered product
      std::vector<double> filtProd(nvz, 0.0);
      jvz = 0;
      for (const auto & var : outerVars()) {
        const auto varView = make_view<double, 2>((*var_)[var.name()]);
        auto filtVarView = make_view<double, 2>(fset4dVar[0][var.name()]);
        for (size_t jz = 0; jz < var.getLevels(); ++jz) {
          for (size_t jnode = 0; jnode < fs.size(); ++jnode) {
            filtVarView(jnode, jz) = std::max(filtVarView(jnode, jz), 0.0);
            if (ownedView(jnode, 0) == 1) {
              filtProd[jvz] += filtVarView(jnode, jz)*varView(jnode, jz);
            }
          }
          ++jvz;
        }
      }

      // Reduce product
      outerGeometryData().comm().allReduceInPlace(filtProd.begin(), filtProd.end(),
        eckit::mpi::sum());

      // Update optimization vectors
      jvz = 0;
      for (const auto & var : outerVars()) {
        for (size_t jz = 0; jz < var.getLevels(); ++jz) {
          const double diff = filtProd[jvz]-targetProd[jvz];
          if ((std::abs(diff) < diffAbsMin[jvz]) || (nbIter == 1)) {
            // Copy better result
            diffAbsMin[jvz] = std::abs(diff);
            const auto varView = make_view<double, 2>(fset4dVar[0][var.name()]);
            auto filtVarView = make_view<double, 2>((*filtVar_)[var.name()]);
            for (size_t jnode = 0; jnode < fs.size(); ++jnode) {
              filtVarView(jnode, jz) = varView(jnode, jz);
            }
          }
          if (iter < nbIter-1) {
            if (diff > 0.0) {
              // Increase filtering
              if (dichotomy[jvz]) {
                // Dichotomy activated
                df[jvz] *= 0.5;
                f[jvz] += df[jvz];
              } else {
                // Dichotomy not activated yet
                f[jvz] += df[jvz];
                df[jvz] *= 2.0;
              }
            } else {
              if (!dichotomy[jvz]) {
                // Change dichotomy status
                dichotomy[jvz] = true;
                df[jvz] *= 0.5;
              }

              // Decrease filtering
              df[jvz] *= 0.5;
              f[jvz] -= df[jvz];
            }
          }
          ++jvz;
        }
      }
    }

    // Print results
    oops::Log::test() << "Final filtering factor:" << std::endl;
    jvz = 0;
    const std::ios_base::fmtflags testFlags = oops::Log::test().flags();
    const std::streamsize testPrecision = oops::Log::test().precision();
    for (const auto & var : outerVars()) {
      oops::Log::test() << "- " << var.name() << ": " << std::fixed << std::setprecision(1);
      for (size_t jz = 0; jz < var.getLevels(); ++jz) {
        oops::Log::test() << f[jvz] << " ";
        ++jvz;
      }
      oops::Log::test() << std::endl;
    }
    oops::Log::test().flags(testFlags);
    oops::Log::test().precision(testPrecision);
  }

  oops::Log::trace() << classname() << "::filter done" << std::endl;
}

// -----------------------------------------------------------------------------

void StdDev::print(std::ostream & os) const {
  os << classname();
}

// -----------------------------------------------------------------------------

}  // namespace generic
}  // namespace saber
