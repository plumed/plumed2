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
#include "Pbc.h"

namespace PLMD {

void NeighborListSkin::setSkin(double skin) {
  skin_=skin;
  hasReference_=false;
}

void NeighborListSkin::save(const std::vector<Vector>& positions,const Pbc* pbc) {
  reference_=positions;
  if(pbc) {
    referenceBox_=pbc->getBox();
  }
  hasReference_=true;
}

bool NeighborListSkin::exceeded(const std::vector<Vector>& positions,const Pbc* pbc) const {
  if(!hasReference_ || positions.size()!=reference_.size()) {
    return true;
  }
  double boxChange=0.0;
  if(pbc) {
    const Tensor & box=pbc->getBox();
    for(unsigned k=0; k<3; ++k) {
      boxChange+=(box.getRow(k)-referenceBox_.getRow(k)).modulo();
    }
  }
  const double maxDisplacement=0.5*(skin_-boxChange);
  if(maxDisplacement<=0.0) {
    return true;
  }
  const double maxDisplacement2=maxDisplacement*maxDisplacement;
  // The cheap raw displacement is checked first; an atom that has been wrapped in the box
  // by the MD code has a large raw displacement but a small physical one: only for those
  // few atoms the minimum image displacement is computed, so that the wrapping does not
  // trigger an update. The list is exact as long as the physical displacements are smaller
  // than maxDisplacement, so the minimum image criterion is as rigorous.
  for(unsigned i=0; i<positions.size(); ++i) {
    const Vector d=delta(reference_[i],positions[i]);
    if(d.modulo2()>maxDisplacement2) {
      if(!pbc || pbc->distance(reference_[i],positions[i]).modulo2()>maxDisplacement2) {
        return true;
      }
    }
  }
  return false;
}

}
