/* +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
   Copyright (c) 2026 The plumed team
   (see the PEOPLE file at the root of the distribution for a list of names)

   See http://www.plumed.org for more information.

   This file is part of plumed, version 2.

   plumed is free software: you can redistribute it and/or modify
   it under the terms of the GNU Lesser General Public License as published by
   the Free Software Foundation, either version 3 of the License, or
   (at your option) any later version.

   plumed is distributed in the hope that it will be useful,
   but WITHOUT ANY WARRANTY; without even the implied warranty of
   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
   GNU Lesser General Public License for more details.

   You should have received a copy of the GNU Lesser General Public License
   along with plumed.  If not, see <http://www.gnu.org/licenses/>.
+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++ */
#include "NeighborListSkin.h"

#include <algorithm>

namespace PLMD {

void NeighborListSkin::setSkin(double skin,double interactionCutoff) {
  skin_=skin;
  interactionCutoff_=interactionCutoff;
  hasReference_=false;
}

void NeighborListSkin::save(const std::vector<Vector>& positions,const Pbc* pbc) {
  reference_=positions;
  if(pbc && pbc->isSet()) {
    referencePbc_=*pbc;
  } else {
    referencePbc_.reset();
  }
  hasReference_=true;
}

bool NeighborListSkin::exceeded(const std::vector<Vector>& positions,const Pbc* pbc) const {
  const bool periodic=pbc && pbc->isSet();
  if(!hasReference_ || positions.size()!=reference_.size() || periodic!=referencePbc_.has_value()) {
    return true;
  }
  Tensor deformation;
  double maxDisplacement=0.5*skin_;
  bool boxChanged=false;
  if(periodic) {
    const Tensor& box=pbc->getBox();
    const Tensor& referenceBox=referencePbc_->getBox();
    boxChanged=!std::equal(box.data(),box.data()+9,referenceBox.data());
    if(boxChanged) {
      // A-I, with A mapping Cartesian vectors from the current to the reference box.
      deformation=transpose(matmul(pbc->getInvBox(),referenceBox-box));
      maxDisplacement-=0.5*interactionCutoff_*frobeniusNorm(deformation);
    }
  }
  if(!(maxDisplacement>0.0)) {
    return true;
  }
  const double maxDisplacement2=maxDisplacement*maxDisplacement;
  // Check raw displacements first. Only atoms exceeding the threshold need a
  // minimum-image calculation, for example after wrapping by the MD engine.
  const Vector zero;
  for(unsigned i=0; i<positions.size(); ++i) {
    Vector d=delta(reference_[i],positions[i]);
    if(boxChanged) {
      d+=matmul(deformation,positions[i]);
    }
    if(d.modulo2()>maxDisplacement2 &&
        (!periodic || referencePbc_->distance(zero,d).modulo2()>maxDisplacement2)) {
      return true;
    }
  }
  return false;
}

}
