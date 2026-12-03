/*
 * (C) Copyright 2026 UCAR
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 */

#include <string>

#include "oops/base/ModelBase.h"
#include "oops/interface/Model.h"

#include "fv3jedi/Model/ModelWrapper.h"
#include "fv3jedi/Utilities/Traits.h"

namespace fv3jedi {

void Traits::registerModels() {
  static oops::ModelMaker<Traits, oops::interface::Model<Traits, ModelWrapper> > makerL_("FV3LM");
  static oops::ModelMaker<Traits, oops::interface::Model<Traits, ModelWrapper> > makerG_("GEOS");
  static oops::ModelMaker<Traits, oops::interface::Model<Traits, ModelWrapper> > makerP_("PSEUDO");
  static oops::ModelMaker<Traits, oops::interface::Model<Traits, ModelWrapper> > makerU_("UFS");
}

}  // namespace fv3jedi

