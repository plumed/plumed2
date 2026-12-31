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
#include "OpenMP.h"

#include <algorithm>
#include <atomic>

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
  const Vector* const reference=reference_.data();
  const Vector* const current=positions.data();
  const Pbc* const referencePbc=periodic ? &referencePbc_.value() : nullptr;
  const auto anyMoved=[=](const std::size_t first,const std::size_t last) {
    for(std::size_t i=first; i<last; ++i) {
      Vector d=delta(reference[i],current[i]);
      if(boxChanged) {
        d+=matmul(deformation,current[i]);
      }
      if(d.modulo2()>maxDisplacement2 &&
          (!referencePbc || referencePbc->distance(Vector(),d).modulo2()>maxDisplacement2)) {
        return true;
      }
    }
    return false;
  };
  const std::size_t n=positions.size();
  // blocks of a few microseconds
  constexpr std::size_t blockSize=2048;
  const unsigned nt=OpenMP::getGoodNumThreads(n,blockSize);
  if(nt==1) {
    return anyMoved(0,n);
  }
  std::atomic<bool> moved(false);
  OpenMP::parallelFor((n+blockSize-1)/blockSize,nt,[&](const std::size_t block) {
    if(!moved && anyMoved(block*blockSize,std::min(n,(block+1)*blockSize))) {
      moved=true;
    }
  });
  return moved;
}

}
