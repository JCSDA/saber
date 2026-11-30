/*
 * (C) Copyright 2026 Meteorologisk Institutt
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 */

#pragma once

#include <algorithm>
#include <limits>
#include <string>
#include <tuple>
#include <vector>

#include "atlas/field.h"
#include "atlas/functionspace.h"

#include "eckit/config/Configuration.h"
#include "eckit/mpi/Comm.h"

#include "oops/base/FieldSet3D.h"
#include "oops/base/FieldSet4D.h"
#include "oops/base/Increment.h"
#include "oops/base/Increment4D.h"
#include "oops/util/FieldSetHelpers.h"

namespace util {

// -----------------------------------------------------------------------------

/// \brief Assign dirac increment from a mist-compliant configuration
void assignDirac(const oops::GeometryData &,
                 oops::FieldSet4D &,
                 const eckit::LocalConfiguration &);

// -----------------------------------------------------------------------------

}  // namespace util
