/*
 * (C) Copyright 2026 UCAR
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 */

#include <string>

#include "oops/base/ModelSpaceCovarianceBase.h"
#include "oops/interface/ErrorCovariance.h"

#include "src/Covariance.h"
#include "src/Traits.h"

namespace quench {

void Traits::registerCovariances() {
  static oops::CovarMaker<Traits, oops::ErrorCovariance<Traits, Covariance> >
      makerCovar_("quenchCovariance");
}

void Traits2::registerCovariances() {
  static oops::CovarMaker<Traits2, oops::ErrorCovariance<Traits2, Covariance> >
      makerCovar2_("quenchCovariance2");
}

}  // namespace quench
