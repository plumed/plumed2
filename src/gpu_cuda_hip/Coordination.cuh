/* +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
   Copyright (c) 2024 Daniele Rapetti, The plumed team

   See http://www.plumed.org for more information.

   This file is part of plumed, version 2.

   cudaOnPlumed is free software: you can redistribute it and/or modify
   it under the terms of the GNU Lesser General Public License as published by
   the Free Software Foundation, either version 3 of the License, or
   (at your option) any later version.

   cudaOnPlumed is distributed in the hope that it will be useful,
   but WITHOUT ANY WARRANTY; without even the implied warranty of
   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
   GNU Lesser General Public License for more details.

   You should have received a copy of the GNU Lesser General Public License
   along with plumed.  If not, see <http://www.gnu.org/licenses/>.
+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++ */

#include "cuda_to_hip.cuh"
#ifndef __HIP__
#include "device_launch_parameters.h"
#endif

#include <cmath>
#include <iostream>

namespace PLMD {
namespace GPU {

template <typename T>
struct invData {
  T val = 1.0;
  T inv = 1.0;
  // this makes the `X = x;` work like "X.val=x;X.inv=1/x;"
  // and the compiler will do some inline magic for you
  invData (T const v) : val{v}, inv{T (1.0) / v} {}
  invData &operator= (T const v) {
    val = v;
    inv = T (1.0) / v;
    return *this;
  }
};

/// The periodic box as seen by the kernels
///
/// The box vectors are the rows of `box` (the PLMD::Tensor convention, stored
/// row-major) and `invBox` is its inverse. When the box vectors are along the
/// cartesian axes (`ortho`) the kernels use the cheaper per-component
/// minimum image with the lengths in X, Y and Z; otherwise the minimum image
/// is taken in scaled coordinates, which is exact for a box of any
/// orientation (e.g. after FIT_TO_TEMPLATE, that rotates the box) and, for a
/// skewed box, for distances smaller than half the smallest box height.
template <typename calculateFloat>
struct pbcData {
  calculateFloat box[9] = {1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0};
  calculateFloat invBox[9] = {1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0};
  invData<calculateFloat> X{1.0};
  invData<calculateFloat> Y{1.0};
  invData<calculateFloat> Z{1.0};
  bool ortho = true;
};

template <typename T>
std::ostream& operator<<(std::ostream& os, const pbcData<T>& pbc) {
  os << "box:\n";
  for (unsigned i = 0; i < 3; ++i) {
    os << "  " << pbc.box[3*i] << " " << pbc.box[3*i+1] << " " << pbc.box[3*i+2] << "\n";
  }
  os << "orthorhombic: " << (pbc.ortho ? "yes" : "no") << "\n";
  return os;
}

template <typename calculateFloat>
__device__ calculateFloat pbcClamp (calculateFloat x) {
  return 0.0;
}

template <>
__device__ __forceinline__ double pbcClamp<double> (double x) {
  // convert a double to a signed int in round-to-nearest-even mode.
  // return __double2int_rn (x) - x;
  // return x - floor (x + 0.5);
  // Round argument x to an integer value in single precision floating-point
  // format.
  // Uses round to nearest rounding, with ties rounding to even.
  return x - nearbyint (x);
}

template <>
__device__ __forceinline__ float pbcClamp<float> (float x) {
  // convert a double to a signed int in round-to-nearest-even mode.
  // return __float2int_rn (x) - x;
  // return x - floorf (x + 0.5f);
  return x - nearbyintf (x);
}

} // namespace GPU
} // namespace PLMD
