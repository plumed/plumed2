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
#ifndef __PLUMED_tools_PbcImages_h
#define __PLUMED_tools_PbcImages_h
// PLUMED_HEADER_ONLY

#include "Pbc.h"
#include "CubicLattice.h"
#include "HostDevice.h"

#include <cmath>
#include <limits>

/// \file
/// The minimum image in the boxes that are not orthorhombic: the functions of Pbc that Pbc.h only declares.
/// Pbc.cpp compiles them for all the other files. The compilers for the GPUs need the source
/// of what a kernel calls: for them Pbc.h includes this file, and the functions are inline.

#ifdef PLUMED_DEVICE_COMPILER
#define PLUMED_PBC_DEFINITION PLUMED_HOST_DEVICE inline
#else
#define PLUMED_PBC_DEFINITION
#endif

namespace PLMD {

namespace PbcImages {
/// Same value as Tools::pbc in double precision, without the branch on the sign of the
/// shifted argument: a loop over many values can then be vectorized by the compiler.
/// In scalar code (e.g. the scaled coordinates of generic boxes) the branch is faster.
PLUMED_HOST_DEVICE inline double pbcNoBranch(double x) {
  if constexpr (std::numeric_limits<int>::round_style == std::round_toward_zero) {
    x+=100.0;
    return x-int(x+std::copysign(0.5,x));
  } else {
    return Tools::pbc(x);
  }
}
}

// The search of the minimum image is written once and used by all the versions of
// distance and by apply. It must be inlined in them: a call for each vector of apply
// costs 5-10% (clang does not inline it by itself), and the results do not depend on it.
template <typename T>
PLUMED_HOST_DEVICE PLUMED_PBC_INLINE bool Pbc::fccLatticeVector(const VectorTyped<T,3>& d, int& n0, int& n1, int& n2) const {
  const VectorTyped<T,3> u=matmul(d,toCubic);
  return CubicLattice::fccLatticeVector<double>(u,n0,n1,n2);
}

template <typename T>
PLUMED_HOST_DEVICE PLUMED_PBC_INLINE bool Pbc::bccLatticeVector(const VectorTyped<T,3>& d, int& n0, int& n1, int& n2) const {
  const VectorTyped<T,3> u=matmul(d,toCubic);
  return CubicLattice::bccLatticeVector<double>(u,n0,n1,n2);
}

template <typename T>
PLUMED_HOST_DEVICE PLUMED_PBC_INLINE VectorTyped<T,3> Pbc::searchImage(const VectorTyped<T,3>& d, int* nshifts) const {
  if(cubic!=notCubic) {
    int n0, n1, n2;
    if(cubic==fcc ? fccLatticeVector(d,n0,n1,n2) : bccLatticeVector(d,n0,n1,n2)) {
      // a vector that is already the minimum image, as most of the short ones, is not changed
      if((n0|n1|n2)==0) {
        return d;
      }
      return d-matmul(VectorTyped<T,3>(n0,n1,n2),cubicHalf);
    }
  }
  VectorTyped<T,3> s=matmul(d,invReduced);
  // bring to -0.5,+0.5 region in scaled coordinates
  // (also the vectors that are already there, and for which no shift is attempted:
  // skipping them would change the results in the last digits)
  for(int i=0; i<3; ++i) {
    s[i]=Tools::pbc(s[i]);
  }
  VectorTyped<T,3> best(matmul(s,reduced));
  // check if shifts have to be attempted:
  if((std::fabs(s[0])+std::fabs(s[1])+std::fabs(s[2])>0.5)) {
    // list of shifts is specific for that "octant" (depends on signs of s[i]):
    const unsigned o0=(s[0]>0?1:0), o1=(s[1]>0?1:0), o2=(s[2]>0?1:0);
    const Vector* myshifts=shifts[o0][o1][o2];
    const unsigned nmyshifts=nShiftsPerOctant[o0][o1][o2];
    const VectorTyped<T,3> reference(best);
    double lbest(modulo2(best));
    if(nshifts) {
      *nshifts+=nmyshifts;
    }
    // loop over possible shifts:
    for(unsigned i=0; i<nmyshifts; ++i) {
      const VectorTyped<T,3> trial=sumT(reference,myshifts[i]);
      const double ltrial=modulo2(trial);
      if(ltrial<lbest) {
        lbest=ltrial;
        best=trial;
      }
    }
  }
  return best;
}

PLUMED_PBC_DEFINITION Vector Pbc::distanceNotOrthorhombic(const Vector& v1, const Vector& v2) const {
  Vector d=delta(v1,v2);
  if(type==generic) {
    d=searchImage(d,nullptr);
  }
  return d;
}

PLUMED_PBC_DEFINITION Vector3f Pbc::distanceNotOrthorhombic(const Vector3f& v1, const Vector3f& v2) const {
  Vector3f d=delta(v1,v2);
  if(type==generic) {
    d=searchImage(d,nullptr);
  }
  return d;
}

PLUMED_PBC_DEFINITION void Pbc::apply(VectorView dlist, unsigned max_index) const {
  if (max_index==0) {
    max_index=dlist.size();
  }
  if(type==orthorombic) {
    // Keep invariant box values independent of writes through the distance view.
    const Vector inverseDiagonal(invBox(0,0),invBox(1,1),invBox(2,2));
    const Vector diagonal(box(0,0),box(1,1),box(2,2));
    // VectorView has exactly three components per row. Express the fixed
    // stride directly so the compiler can prove that rows do not overlap.
    double* const values=dlist.data();
    for(unsigned k=0; k<max_index; ++k) {
      for(int i=0; i<3; i++) {
        double& value=values[std::size_t(k)*3+i];
        value=PbcImages::pbcNoBranch(value*inverseDiagonal[i])*diagonal[i];
      }
    }
  } else if(type==generic) {
    for(unsigned k=0; k<max_index; ++k) {
      const Vector best=searchImage(Vector{dlist[k][0],dlist[k][1],dlist[k][2]},nullptr);
      dlist[k][0]  = best[0];
      dlist[k][1]  = best[1];
      dlist[k][2]  = best[2];
    }
  }
  // nothing to do if the box is not set
}

}

#undef PLUMED_PBC_DEFINITION

#endif
