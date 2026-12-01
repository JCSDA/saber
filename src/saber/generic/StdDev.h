/*
 * (C) Copyright 2021 UCAR
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 */

#pragma once

#include <map>
#include <memory>
#include <string>
#include <utility>
#include <vector>

#include "atlas/field.h"

#include "oops/base/FieldSet4D.h"
#include "oops/base/GeometryData.h"
#include "oops/base/Variables.h"
#include "oops/util/parameters/Parameters.h"

#include "saber/blocks/BlockParametersBase.h"
#include "saber/blocks/OuterBlockBase.h"

namespace saber {
namespace generic {

// -----------------------------------------------------------------------------

class StdDevParametersBase : public oops::Parameters {
  OOPS_CONCRETE_PARAMETERS(StdDevParametersBase, Parameters)

 public:
  // Standard-deviation profile configuration
  oops::OptionalParameter<eckit::LocalConfiguration> inputProfileFileConf{"profile file",
    this};

  // ATLAS standard-deviation file
  oops::OptionalParameter<eckit::LocalConfiguration> inputAtlasFileConf{"atlas file", this};

  // Model standard-deviation file
  oops::OptionalParameter<eckit::LocalConfiguration> inputModelFileConf{"model file", this};

  // Variance filtering outer block chain configuration
  oops::OptionalParameter<std::vector<OuterBlockParametersWrapper>> filterParams{
    "filter", this};

  // Number of filtering iterations
  oops::Parameter<size_t> nbIter{"number of iterations", 1, this};

  // Gaussian approximation to compute the asymptotic variance product
  oops::Parameter<bool> gaussianApprox{"gaussian approximation", false, this};

  // ATLAS standard-deviation file
  oops::OptionalParameter<eckit::LocalConfiguration> outputStdDevAtlasFileConf{
    "output stddev atlas file", this};

  // ATLAS variance file
  oops::OptionalParameter<eckit::LocalConfiguration> outputVarAtlasFileConf{
    "output variance atlas file", this};

  // ATLAS filtered variance file
  oops::OptionalParameter<eckit::LocalConfiguration> outputFiltVarAtlasFileConf{
    "output filtered variance atlas file", this};

  // Model standard-deviation file
  oops::OptionalParameter<eckit::LocalConfiguration> outputStdDevModelFileConf{
    "output stddev model file", this};

  // Model variance file
  oops::OptionalParameter<eckit::LocalConfiguration> outputVarModelFileConf{
    "output variance model file", this};

  // Model filtered variance file
  oops::OptionalParameter<eckit::LocalConfiguration> outputFiltVarModelFileConf{
    "output filtered variance model file", this};
};

// -----------------------------------------------------------------------------

class StdDevParameters : public BlockParametersBase {
  OOPS_CONCRETE_PARAMETERS(StdDevParameters, BlockParametersBase)

 public:
  // Read parameters
  oops::OptionalParameter<StdDevParametersBase> read{"read", this};

  // Calibration of block parameters
  oops::OptionalParameter<StdDevParametersBase> calibration{"calibration", this};

  // Scaling parameter
  oops::Parameter<double> scaleFactor{"scale factor",
                                      "multiplicative factor applied to StdDev block",
                                      1.0, this, {oops::exclusiveMinConstraint(0.)}};

  // Scaling configuration
  oops::Parameter<eckit::LocalConfiguration> scalingConf{"standard deviations",
                                                         eckit::LocalConfiguration(), this};

  oops::Variables mandatoryActiveVars() const override {return oops::Variables();}
};

// -----------------------------------------------------------------------------

class StdDev : public OuterBlockBase {
 public:
  static const std::string classname() {return "saber::generic::StdDev";}

  typedef StdDevParameters Parameters_;

  StdDev(const oops::GeometryData &,
         const oops::Variables &,
         const eckit::Configuration &,
         const Parameters_ &,
         const oops::FieldSet3D &,
         const oops::FieldSet3D &);
  virtual ~StdDev() = default;

  const oops::GeometryData & innerGeometryData() const override {return innerGeometryData_;}
  const oops::Variables & innerVars() const override {return innerVars_;}

  void multiply(oops::FieldSet3D &) const override;
  void multiplyAD(oops::FieldSet3D &) const override;
  void leftInverseMultiply(oops::FieldSet3D & fset) const override
    {inverseMultiply(fset);}
  void rightInverseMultiply(oops::FieldSet3D & fset) const override
    {inverseMultiply(fset);}
  void variance(oops::FieldSet3D &) const override;

  std::vector<std::pair<std::string, eckit::LocalConfiguration>> getReadConfs() const override;
  void setReadFields(const std::vector<oops::FieldSet3D> &) override;

  void read() override;

  void directCalibration(const oops::FieldSets &) override;

  void iterativeCalibrationInit() override;
  void iterativeCalibrationUpdate(const oops::FieldSet3D &) override;
  void iterativeCalibrationFinal() override;

  std::vector<std::pair<eckit::LocalConfiguration, oops::FieldSet3D>> fieldsToWrite() const
    override;

  void write() const override;

 private:
  void inverseMultiply(oops::FieldSet3D &) const;
  void filterVariance();
  void print(std::ostream &) const override;
  const oops::GeometryData & innerGeometryData_;
  oops::Variables innerVars_;
  StdDevParametersBase params_;
  double scaleFactor_;
  std::map<std::string, double> scaling_;

  // Background and first guess for the filter constructor
  std::unique_ptr<oops::FieldSet4D> fset4dXb_;
  std::unique_ptr<oops::FieldSet4D> fset4dFg_;

  // Ensemble size
  size_t N_;

  // Mean
  std::unique_ptr<oops::FieldSet3D> mean_;

  // Variance
  std::unique_ptr<oops::FieldSet3D> var_;

  // Filtered variance
  std::unique_ptr<oops::FieldSet3D> filtVar_;

  // Standard-deviation
  std::unique_ptr<oops::FieldSet3D> stdDevFset_;

  // Third and fourth-order centered moments
  std::unique_ptr<oops::FieldSet3D> m3_;
  std::unique_ptr<oops::FieldSet3D> m4_;
};

// -----------------------------------------------------------------------------

}  // namespace generic
}  // namespace saber
