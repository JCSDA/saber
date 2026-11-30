/*
 * (C) Copyright 2023- UCAR
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 */

#include <tuple>

#include "saber/blocks/ParametricBlockChain.h"

#include "saber/oops/Utilities.h"

namespace saber {

// Generic constructor for the ParametricBlockChain, not templated on
// MODEL. This constructor is only used for localization matrices, when the
// outer geometry cannot be a MODEL geometry.
ParametricBlockChain::ParametricBlockChain(const oops::GeometryData & outerGeometryData,
                                           const oops::Variables & outerVars,
                                           oops::FieldSet4D & fset4dXb,
                                           oops::FieldSet4D & fset4dFg,
                                           const eckit::Configuration & conf)
  : outerFunctionSpace_(outerGeometryData.functionSpace()),
    outerVariables_(outerVars),
    timeComm_(fset4dXb.commTime()),
    size4D_(fset4dXb.size()) {
  oops::Log::trace() << "ParametricBlockChain generic ctor starting" << std::endl;

  // Deserialize parameters and fill configuration with missing values
  ParametricBlockChainParameters params;
  params.deserialize(conf);
  eckit::LocalConfiguration fullConf;
  params.serialize(fullConf);

  // Set cross-time covariance flag
  crossTimeCov_ = (params.timeCovariance.value() == "multivariate duplicated");

  // Add time communicator information into fullConf for possible usage in blocks I/O
  fullConf.set("time communicator rank", fset4dXb.commTime().rank());
  fullConf.set("time communicator size", fset4dXb.commTime().size());

  // If needed create generic outer block chain
  if (params.saberOuterBlocksParams.value()) {
    outerBlockChain_ = std::make_shared<OuterBlockChain>(outerGeometryData,
                                                         outerVariables_,
                                                         fset4dXb,
                                                         fset4dFg,
                                                         fullConf,
                                                         *params.saberOuterBlocksParams.value());
  }

  // Set outer geometry data for central block
  const oops::GeometryData & currentOuterGeom = outerBlockChain_ ?
                             outerBlockChain_->innerGeometryData() : outerGeometryData;

  // Create central block
  oops::Log::info() << "Info     : Creating central block: " << std::endl;

  const auto currentOuterVars = initCentralBlock(currentOuterGeom,
                                                 fullConf,
                                                 params.saberCentralBlockParams.value(),
                                                 fset4dXb,
                                                 fset4dFg);

  if (centralBlock_) {
    if (centralBlock_->doCalibration()) {
      // Calibration, without ensemble
      centralBlock_->calibrateBlock(fset4dXb);
    }

    if (centralBlock_->doRead()) {
      // Read data
      oops::Log::info() << "Info     : Read data" << std::endl;
      centralBlock_->read();
    }

    if (centralBlock_->forceWrite() || centralBlock_->doCalibration()) {
      // Write data
      oops::Log::info() << "Info     : Write data" << std::endl;
      centralBlock_->write();
    }
  }

  // Test central block
  testCentralBlock(fullConf);

  // Normalization
  if (fullConf.has("normalization")) {
    normalization_ = std::make_unique<Normalization>(outerGeometryData,
                                                     outerVariables_,
                                                     fset4dXb,
                                                     fullConf,
                                                     *this);
  }

  oops::Log::trace() << "ParametricBlockChain generic ctor done" << std::endl;
}

// -----------------------------------------------------------------------------

oops::Variables ParametricBlockChain::initCentralBlock(
        const oops::GeometryData & outerGeom,
        const eckit::Configuration & conf,
        const CentralBlockWrapperParameters & saberCentralBlockParams,
        const oops::FieldSet4D & fset4dXb,
        const oops::FieldSet4D & fset4dFg) {
  oops::Log::trace() << "ParametricBlockChain::initCentralBlock starting" << std::endl;
  // Set outer variables for central block
  const oops::Variables currentOuterVars = outerBlockChain_ ?
                             outerBlockChain_->innerVars() : outerVariables_;

  // Get active variables
  oops::Variables activeVars = saberCentralBlockParams.getActiveVars(currentOuterVars);

  // Check that active variables are present in variables
  for (const auto & var : activeVars) {
    if (!currentOuterVars.has(var)) {
      throw eckit::UserError("Active variable " + var.name() + " is not present in "
                             "outer variables", Here());
    }
  }

  // Create central block
  if ((!crossTimeCov_) || (timeComm_.rank() == 0)) {
    centralBlock_ = std::make_unique<CentralBlockWrapper>(outerGeom,
                                                          activeVars,
                                                          conf,
                                                          saberCentralBlockParams,
                                                          fset4dXb[0],
                                                          fset4dFg[0]);
  }

  // Save central function space and variables
  centralFunctionSpace_ = outerGeom.functionSpace();
  centralVars_ = activeVars;

  // Save per-field metadata of xb so that variance() can add it to variance
  // fields.
  for (const auto & var : activeVars) {
    if (fset4dXb[0].fieldSet().has(var.name())) {
      centralXbMetadata_[var.name()] = fset4dXb[0].fieldSet()[var.name()].metadata();
    }
  }

  oops::Log::trace() << "ParametricBlockChain::initCentralBlock exiting..." << std::endl;
  return currentOuterVars;
}

// -----------------------------------------------------------------------------

void ParametricBlockChain::testCentralBlock(const eckit::Configuration & conf) const {
  oops::Log::trace() << "ParametricBlockChain::testCentralBlock starting" << std::endl;

  if (centralBlock_) {
    // Adjoint test
    if (conf.getBool("adjoint test")) {
      // Get tolerance (can be overridden from central block parameters)
      const double adjointTolerance = conf.getDouble("adjoint tolerance");
      // Run test
      centralBlock_->adjointTest(adjointTolerance);
    }

    // Square-root test
    if (conf.getBool("square-root test")) {
      // Get tolerance (can be overridden from central block parameters)
      const double sqrtTolerance = conf.getDouble("square-root tolerance");
      // Run test
      centralBlock_->sqrtTest(sqrtTolerance);
    }
  }

  oops::Log::trace() << "ParametricBlockChain::testCentralBlock done" << std::endl;
}

// -----------------------------------------------------------------------------

void ParametricBlockChain::multiply(oops::FieldSet4D & fset4d) const {
  // Normalization
  if (normalization_) {
    normalization_->multiply(fset4d);
  }

  // Outer blocks adjoint multiplication
  if (outerBlockChain_) {
    outerBlockChain_->applyOuterBlocksAD(fset4d);
  }

  // Central block multiplication
  if (crossTimeCov_) {
    // Duplicated cross-time covariances.
    // Use Mark Buehner's trick to save CPU when applying the same 3D cov/loc for all
    // 3D blocks of the 4D cov/loc matrix:
    // C_4D = ( C_3D C_3D C_3D ) = ( Id ) C_3D ( Id Id Id )
    //        ( C_3D C_3D C_3D )   ( Id )
    //        ( C_3D C_3D C_3D )   ( Id )
    // so if :
    // x_4D = ( x_1 )
    //        ( x_2 )
    //        ( x_3 )
    // then:
    // C_4D x_4D = (Id) C_3D (Id Id Id) (x_1) = (Id) C_3D (x_1+x_2+x_3) = (C_3D ( x_1 + x_2 + x_3 ))
    //             (Id)                 (x_2)   (Id)                      (C_3D ( x_1 + x_2 + x_3 ))
    //             (Id)                 (x_3)   (Id)                      (C_3D ( x_1 + x_2 + x_3 ))
    // Reference in section 3.4.2. of https://rmets.onlinelibrary.wiley.com/doi/full/10.1002/qj.2325.
    // Local sum of x1, x2, ...
    for (size_t jtime = 1; jtime < size4D_; ++jtime) {
      fset4d[0] += fset4d[jtime];
    }
    if (timeComm_.rank() > 0) {
      oops::mpi::send(timeComm_, fset4d[0], 0, 0);
    } else {
      // On rank 0 receive other local sums and compute global sum of x1, x2, ...
      oops::FieldSet3D fset3d_tmp = oops::initFieldSet3D(fset4d[0]);
      for (size_t jj = 1; jj < timeComm_.size(); ++jj) {
        oops::mpi::receive(timeComm_, fset3d_tmp, jj, 0);
        fset4d[0] += fset3d_tmp;
      }
      // Compute C * (x1+x2+...)
      centralBlock_->multiply(fset4d[0]);
    }
    // Broadcast the result to all tasks
    oops::mpi::broadcast(timeComm_, fset4d[0], 0);
    // Deep copy of the result to all the local time slots
    for (size_t jt = 1; jt < fset4d.local_time_size(); ++jt) {
      fset4d[jt].deepCopy(fset4d[0].fieldSet());
    }
  } else {
    // No cross-time covariances: apply central block to each of the
    // time slots.
    for (size_t jtime = 0; jtime < size4D_; ++jtime) {
      centralBlock_->multiply(fset4d[jtime]);
    }
  }

  // Outer blocks forward multiplication
  if (outerBlockChain_) {
    outerBlockChain_->applyOuterBlocks(fset4d);
  }

  // Normalization
  if (normalization_) {
    normalization_->multiply(fset4d);
  }
}


// -----------------------------------------------------------------------------

void ParametricBlockChain::randomize(oops::FieldSet4D & fset4d) const {
  // Create central FieldSet4D
  for (size_t jtime = 0; jtime < size4D_; ++jtime) {
    fset4d[jtime].init(centralFunctionSpace_, centralVars_);
  }

  // Central block randomization
  if (crossTimeCov_) {
    // Duplicated cross-time covariances
    if (timeComm_.rank() == 0) {
      centralBlock_->randomize(fset4d[0]);
    }
    // Broadcast the result to all tasks
    oops::mpi::broadcast(timeComm_, fset4d[0], 0);
    // Deep copy of the result to all the local time slots
    for (size_t jt = 1; jt < fset4d.local_time_size(); ++jt) {
      fset4d[jt].deepCopy(fset4d[0].fieldSet());
    }
  } else {
    // No cross-time covariances
    for (size_t jtime = 0; jtime < size4D_; ++jtime) {
      centralBlock_->randomize(fset4d[jtime]);
    }
  }

  // Copy metadata to the new fields so that outer blocks (e.g.
  // Interpolation) can read field-level metadata such as "interp_type".
  for (size_t jtime = 0; jtime < fset4d.size(); ++jtime) {
    for (auto & field : fset4d[jtime].fieldSet()) {
      auto it = centralXbMetadata_.find(field.name());
      if (it != centralXbMetadata_.end()) {
        field.metadata() = it->second;
      }
    }
  }

  // Outer blocks forward multiplication
  if (outerBlockChain_) {
    outerBlockChain_->applyOuterBlocks(fset4d);
  }

  // Normalization
  if (normalization_) {
    normalization_->multiply(fset4d);
  }
}

// -----------------------------------------------------------------------------

size_t ParametricBlockChain::ctlVecSize() const {
  if (crossTimeCov_) {
    // Duplicated cross-time covariances
    if (timeComm_.rank() == 0) {
      // Central block square-root for rank 0
      return centralBlock_->ctlVecSize();
    } else {
      // No control vector
      return 0;
    }
  } else {
    // No cross-time covariances
    return centralBlock_->ctlVecSize()*size4D_;
  }
}

// -----------------------------------------------------------------------------

void ParametricBlockChain::randomCtlVec(atlas::Field & cv,
                                        const size_t & offset) const {
  if (crossTimeCov_) {
    // Duplicated cross-time covariances
    if (timeComm_.rank() == 0) {
      // Central block square-root for rank 0
      centralBlock_->randomCtlVec(cv, offset);
    }
  } else {
    // No cross-time covariances
    size_t index = offset;
    for (size_t jtime = 0; jtime < size4D_; ++jtime) {
      centralBlock_->randomCtlVec(cv, index);
      index += centralBlock_->ctlVecSize();
    }
  }
}

// -----------------------------------------------------------------------------

void ParametricBlockChain::multiplySqrt(const atlas::Field & cv,
                                        oops::FieldSet4D & fset4d,
                                        const size_t & offset) const {
  // Create central FieldSet4D
  for (size_t jtime = 0; jtime < size4D_; ++jtime) {
    fset4d[jtime].init(centralFunctionSpace_, centralVars_);
  }

  // Central block square-root
  if (crossTimeCov_) {
    // Duplicated cross-time covariances
    if (timeComm_.rank() == 0) {
      // Central block square-root for rank 0
      centralBlock_->multiplySqrt(cv, fset4d[0], offset);
    }
    // Broadcast the result to all tasks
    oops::mpi::broadcast(timeComm_, fset4d[0], 0);
    // Deep copy of the result to all the local time slots
    for (size_t jt = 1; jt < fset4d.local_time_size(); ++jt) {
      fset4d[jt].deepCopy(fset4d[0].fieldSet());
    }
  } else {
    // No cross-time covariances
    size_t index = offset;
    for (size_t jtime = 0; jtime < size4D_; ++jtime) {
      centralBlock_->multiplySqrt(cv, fset4d[jtime], index);
      index += centralBlock_->ctlVecSize();
    }
  }

  // Copy metadata to the new fields so that outer blocks (e.g.
  // Interpolation) can read field-level metadata such as "interp_type".
  for (size_t jtime = 0; jtime < fset4d.size(); ++jtime) {
    for (auto & field : fset4d[jtime].fieldSet()) {
      auto it = centralXbMetadata_.find(field.name());
      if (it != centralXbMetadata_.end()) {
        field.metadata() = it->second;
      }
    }
  }

  // Outer blocks forward multiplication
  if (outerBlockChain_) {
    outerBlockChain_->applyOuterBlocks(fset4d);
  }

  // Normalization
  if (normalization_) {
    normalization_->multiply(fset4d);
  }
}

// -----------------------------------------------------------------------------

void ParametricBlockChain::multiplySqrtAD(const oops::FieldSet4D & fset4d,
                                          atlas::Field & cv,
                                          const size_t & offset) const {
  // Initialization
  oops::FieldSet4D fset4dCopy = oops::copyFieldSet4D(fset4d);

  // Normalization
  if (normalization_) {
    normalization_->multiply(fset4dCopy);
  }

  // Outer blocks adjoint multiplication
  if (outerBlockChain_) {
    outerBlockChain_->applyOuterBlocksAD(fset4dCopy);
  }

  // Central block square-root adjoint
  if (crossTimeCov_) {
    // Duplicated cross-time covariances
    for (size_t jtime = 1; jtime < size4D_; ++jtime) {
      fset4dCopy[0] += fset4dCopy[jtime];
    }
    if (timeComm_.rank() > 0) {
      oops::mpi::send(timeComm_, fset4dCopy[0], 0, 0);
    } else {
      // On rank 0 receive other local sums and compute global sum of x1, x2, ...
      oops::FieldSet3D fset3d_tmp = oops::initFieldSet3D(fset4dCopy[0]);
      for (size_t jj = 1; jj < timeComm_.size(); ++jj) {
        oops::mpi::receive(timeComm_, fset3d_tmp, jj, 0);
        fset4dCopy[0] += fset3d_tmp;
      }

      // Central block square-root adjoint for rank 0
      centralBlock_->multiplySqrtAD(fset4dCopy[0], cv, offset);
    }
  } else {
    // No cross-time covariances
    size_t index = offset;
    for (size_t jtime = 0; jtime < size4D_; ++jtime) {
      centralBlock_->multiplySqrtAD(fset4dCopy[jtime], cv, index);
      index += centralBlock_->ctlVecSize();
    }
  }
}

// -----------------------------------------------------------------------------

oops::FieldSet3D ParametricBlockChain::variance() const {
  oops::Log::trace() << "ParametricBlockChain::variance starting" << std::endl;
  // Start from the central block's diagonal variance
  oops::FieldSet3D variance = centralBlock_->variance();
  // Copy metadata to the new fields so that outer blocks (e.g.
  // Interpolation) can read field-level metadata such as "interp_type".
  for (auto & field : variance.fieldSet()) {
    auto it = centralXbMetadata_.find(field.name());
    if (it != centralXbMetadata_.end()) {
      field.metadata() = it->second;
    }
  }
  // Propagate through the outer blocks in forward (innermost-first) order.
  if (outerBlockChain_) {
    outerBlockChain_->applyBackgroundVariance(variance);
  }
  // Normalization
  if (normalization_) {
    normalization_->applyBackgroundVariance(variance);
  }
  oops::Log::trace() << "ParametricBlockChain::variance done" << std::endl;
  return variance;
}

// -----------------------------------------------------------------------------

}  // namespace saber
