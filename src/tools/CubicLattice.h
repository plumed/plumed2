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
// PLUMED_HEADER_ONLY
#ifndef __PLUMED_tools_CubicLattice_h
#define __PLUMED_tools_CubicLattice_h
#include "HostDevice.h"

#include <cmath>

#if defined(__GNUC__)
#define PLUMED_PBC_INLINE inline __attribute__((always_inline))
#elif defined(_MSC_VER)
#define PLUMED_PBC_INLINE __forceinline
#else
#define PLUMED_PBC_INLINE inline
#endif

namespace PLMD {

/// The closest vector of a face centered (rhombic dodecahedron box) or body centered (truncated octahedron box) cubic lattice.
/// The only implementation, for the CPU (see Pbc) and for the kernels of gpu_cuda_hip
namespace CubicLattice {

/// The vectors for which another image is longer by less than this (in squared length, units of 2 cubicHalf^2,
/// see Pbc) are left to the general search.
/// It is much larger than the tolerance with which Pbc takes a lattice as cubic, so the image is the minimum one also for a lattice
/// that is cubic only within the tolerance, and the vectors with two images at the same
/// distance are treated as in the other boxes
constexpr double margin=1e-3;

/// Round to nearest without branches or library calls. With this offset the conversion
/// to int is valid up to 2^30 (as in the other boxes, there is no check: a vector
/// that is longer than a billion boxes is not expected), and the integer can be wrong
/// only for values that are within 2e-7 from a half integer, that are not accepted below
template <typename T>
PLUMED_HOST_DEVICE PLUMED_PBC_INLINE int roundToInt(T x) {
#if defined(__CUDACC__) || defined(__HIPCC__)
  return static_cast<int>(std::floor(x+T(0.5)));
#else
  constexpr double offset=1073741824.0;
  return static_cast<int>(x+(offset+0.5))-1073741824;
#endif
}

/// For a vector with coordinates u (an array of 3 numbers) in units of half of the edges of the cubic cell, finds the coefficients of the
/// lattice vector to be subtracted to have its minimum image. It returns false in the rare cases that must be left to the
/// general search. R is the type used in the calculation
template <typename R, typename U>
PLUMED_HOST_DEVICE PLUMED_PBC_INLINE bool fccLatticeVector(const U& u, int& m0, int& m1, int& m2) {
  int n0=roundToInt(u[0]);
  int n1=roundToInt(u[1]);
  int n2=roundToInt(u[2]);
  const R f0=u[0]-n0, f1=u[1]-n1, f2=u[2]-n2;
  const R a0=std::fabs(f0), a1=std::fabs(f1), a2=std::fabs(f2);
  // The image is accepted if the second closest lattice point is farther by more than
  // 2*margin in squared length. No minimum or maximum is used, since compilers
  // may turn them into branches that cannot be predicted
  const R limit=R(1.0-margin);
  bool ok;
  if((n0+n1+n2)&1) {
    // odd sum: the worst coordinate is rounded the other way. The second closest point
    // has another coordinate, or all of them, rounded the other way
    if(a0>=a1 && a0>=a2) {
      n0+=(f0>=0?1:-1);
      ok=(a0-a1>R(margin)) & (a0-a2>R(margin)) & (a1+a2<limit);
    } else if(a1>=a2) {
      n1+=(f1>=0?1:-1);
      ok=(a1-a0>R(margin)) & (a1-a2>R(margin)) & (a0+a2<limit);
    } else {
      n2+=(f2>=0?1:-1);
      ok=(a2-a0>R(margin)) & (a2-a1>R(margin)) & (a0+a1<limit);
    }
  } else {
    // even sum: the second closest point has two coordinates rounded the other way
    ok=(a0+a1<limit) & (a0+a2<limit) & (a1+a2<limit);
  }
  m0=n0;
  m1=n1;
  m2=n2;
  return ok;
}

/// The same for a bcc lattice
template <typename R, typename U>
PLUMED_HOST_DEVICE PLUMED_PBC_INLINE bool bccLatticeVector(const U& u, int& m0, int& m1, int& m2) {
  // the closest even integers, rounding as in fccLatticeVector
  int n0=2*roundToInt(R(0.5)*u[0]);
  int n1=2*roundToInt(R(0.5)*u[1]);
  int n2=2*roundToInt(R(0.5)*u[2]);
  const R f0=u[0]-n0, f1=u[1]-n1, f2=u[2]-n2;
  // distances from the even integers, between 0 and 1: those from the closest odd integers are 1-a
  const R a0=std::fabs(f0), a1=std::fabs(f1), a2=std::fabs(f2);
  const R sum=a0+a1+a2;
  // The squared distance of the odd point is larger than that of the even one by 3-2*sum.
  // The second closest lattice point is the other of the two, or the chosen one with a
  // coordinate moved by two: the image is accepted as in fccLatticeVector
  bool ok;
  if(sum<R(1.5)) {
    const R limit=R(1.0-0.5*margin);
    ok=(sum<R(1.5-margin)) & (a0<limit) & (a1<limit) & (a2<limit);
  } else {
    n0+=(f0>=0?1:-1);
    n1+=(f1>=0?1:-1);
    n2+=(f2>=0?1:-1);
    const R limit=R(0.5*margin);
    ok=(sum>R(1.5+margin)) & (a0>limit) & (a1>limit) & (a2>limit);
  }
  m0=n0;
  m1=n1;
  m2=n2;
  return ok;
}

}
}

#endif
