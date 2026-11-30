/*
 * (C) Copyright 2026 - Meteorologisk Institutt
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 */

#pragma once

#include <memory>

#include "eckit/config/Configuration.h"
#include "eckit/exception/Exceptions.h"

#include "oops/base/FieldSet4D.h"
#include "oops/util/Logger.h"

#include "saber/blocks/BlockChainBase.h"

namespace oops {
  class GeometryData;
  class Variables;
}

namespace saber {

// -----------------------------------------------------------------------------
/// Normalization class for block chains
class Normalization : public util::Printable {
 public:
  Normalization(const oops::GeometryData &,
                const oops::Variables &,
                const oops::FieldSet4D &,
                const eckit::Configuration &,
                const BlockChainBase &);
  ~Normalization() = default;

  // Normalization multiplication
  void multiply(oops::FieldSet4D &) const;

  // Normalization multiplication for variance
  void applyBackgroundVariance(oops::FieldSet3D &) const;

 private:
  // Normalization factor FieldSet4D
  std::unique_ptr<oops::FieldSet4D> normFset4d_;

  // Read normalization factor
  void read(const oops::GeometryData &,
            const oops::Variables &,
            const eckit::Configuration &);

  // Write normalization factor
  void write(const oops::GeometryData &,
             const eckit::Configuration &) const;

  // Print normalization factor norm
  void print(std::ostream &) const;
};

}  // namespace saber
