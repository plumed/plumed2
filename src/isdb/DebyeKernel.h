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
#ifndef __PLUMED_isdb_DebyeKernel_h
#define __PLUMED_isdb_DebyeKernel_h

// PLUMED_HEADER_ONLY

#include "tools/HostDevice.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <type_traits>
#include <vector>

namespace PLMD {

namespace isdb {

/// How the GPU versions of the Debye sum compute sin(q_k r) and cos(q_k r) for consecutive q values, see DebyeGrid
enum class DebyeVariant {
/// by angle addition on the uniform grid, that has the q values themselves
  uniform,
/// by angle addition on the uniform grid, with a Taylor correction for the deviations of the q values from it
  taylor,
/// directly
  exact
};

/// The q values as a uniform grid q0+k*dq plus the deviations eps_k=q_k-q0-k*dq (as in SAXS::sincos_q)
struct DebyeGrid {
  double q0=0.0;
  double dq=0.0;
  std::vector<double> eps;
  double maxeps=0.0;
/// Each deviation is a rounding error of its own q value: at small q r the derivatives are differences
/// of nearly equal terms, a deviation that is small only in comparison with the largest q value is not enough
  bool evenlySpaced=true;
/// The deviations are smaller than their own q values. Otherwise sin(q r) would be the small difference of large terms,
/// with few correct digits (none in single precision): this happens with a tiny q value among much larger ones
  bool wellConditioned=true;
  explicit DebyeGrid(const std::vector<double>& q):
    eps(q.size()) {
    const std::size_t numq=q.size();
    if(numq==0) {
      return;
    }
    q0=q[0];
    dq = numq>1 ? (q[numq-1]-q[0])/static_cast<double>(numq-1) : 0.0;
    for(std::size_t k=0; k<numq; ++k) {
      eps[k]=q[k]-(q0+k*dq);
      maxeps=std::max(maxeps,std::fabs(eps[k]));
      evenlySpaced = evenlySpaced && std::fabs(eps[k])<=1e-12*std::fabs(q[k]);
      wellConditioned = wellConditioned && std::fabs(eps[k])<=0.5*std::fabs(q[k]);
    }
  }
/// The cheapest variant that is accurate for all the pairs, with distances up to rmax
  DebyeVariant variant(const double rmax) const {
    if(eps.size()<4 || !wellConditioned || maxeps*rmax>0.1) {
      return DebyeVariant::exact;
    }
    // evenly spaced q values are on the grid but for their last digits, which
    // change the arguments of sin and cos by no more than their own rounding
    return evenlySpaced && maxeps*rmax<=1e-13 ? DebyeVariant::uniform : DebyeVariant::taylor;
  }
};

/// If the Debye sum can be computed in single precision with these form factors (ff[i*numq+k] for the particle i and the q value k).
/// The error of an intensity is up to about 2e-8 (sum_i |f_i|)^2. At small q values the intensity is close to (sum_i f_i)^2,
/// that can be much smaller if there are form factors of both signs, as for SANS near a contrast match.
/// With the limit used here the relative error is less than about 1e-5
inline bool debyeSinglePrecisionIsEnough(const std::vector<double>& ff,const std::size_t numq) {
  std::vector<double> sum(numq,0.0);
  std::vector<double> absolute(numq,0.0);
  for(std::size_t i=0; i+numq<=ff.size(); i+=numq) {
    for(std::size_t k=0; k<numq; ++k) {
      sum[k]+=ff[i+k];
      absolute[k]+=std::fabs(ff[i+k]);
    }
  }
  for(std::size_t k=0; k<numq; ++k) {
    if(!(sum[k]*sum[k]>=1e-3*absolute[k]*absolute[k])) {
      return false;
    }
  }
  return true;
}

/// The sine and the cosine of x: with CUDA and HIP it is cheaper to compute them together
template<typename T>
PLUMED_HOST_DEVICE inline void debyeSinCos(const T x,T& s,T& c) {
#if defined(__CUDACC__) || defined(__HIPCC__)
  if constexpr(std::is_same<T,float>::value) {
    sincosf(x,&s,&c);
  } else {
    sincos(x,&s,&c);
  }
#else
  s=std::sin(x);
  c=std::cos(x);
#endif
}

/// The contributions to the intensities I_k, and to their derivatives with respect to r_i, of the pairs
/// of a particle i with the particles j, for nq consecutive q values: the inner loop of the Debye sum on a GPU
/// (see SAXSDebyeBackend.h). Each thread has one of these objects.
///
/// The loops over the q values have a fixed length and contain no branches or function calls that depend on k,
/// so that the compilers unroll them and keep everything in registers: a kernel where this does not
/// happen is much slower.
///
/// With T=float the relative errors of the terms are about 1e-6, also at small q r, where the derivatives are
/// differences of nearly equal terms and a series is used in place of them. For the sum see debyeSinglePrecisionIsEnough.
template<typename T,std::size_t nq,DebyeVariant variant>
class DebyeSums {
  static constexpr bool single=std::is_same<T,float>::value;
  /// the q values that are used: the others (at the end of the list) have a form factor equal to zero
  std::size_t nk;
  /// the first point of the grid, and its step
  T qbase;
  T dq;
  T fi[nq];
  T invq[nq];
  /// the q values with DebyeVariant::exact, otherwise their deviations from the grid
  T qk[nq];
  /// the squares of the q values, only in single precision
  T q2[nq];
public:
  T intensity[nq];
  T gx[nq];
  T gy[nq];
  T gz[nq];
/// @param ffi the form factors of particle i, for all the q values
/// @param q the q values
/// @param eps DebyeGrid::eps
/// @param k0 the first of the q values of this object
/// @param q0 DebyeGrid::q0
  PLUMED_HOST_DEVICE DebyeSums(const T* ffi,const T* q,const T* eps,const std::size_t numq,const std::size_t k0,const T q0,const T dq_):
    nk(numq-k0<nq ? numq-k0 : nq),
    qbase(q0+k0*dq_),
    dq(dq_) {
    for(std::size_t l=0; l<nq; ++l) {
      const std::size_t k = l<nk ? k0+l : k0;
      fi[l] = l<nk ? ffi[k] : T(0.0);
      // the same q value in sin(q r), cos(q r) and 1/(q r): their differences are small when q r is small
      const T qvalue = variant==DebyeVariant::uniform ? q0+k*dq_ : q[k];
      invq[l]=T(1.0)/qvalue;
      q2[l]=qvalue*qvalue;
      qk[l] = variant==DebyeVariant::exact ? q[k] : eps[k];
      intensity[l]=T(0.0);
      gx[l]=T(0.0);
      gy[l]=T(0.0);
      gz[l]=T(0.0);
    }
  }
/// Adds the pair with a particle j
/// @param dx,dy,dz r_j-r_i, not zero
/// @param ffj the form factors of particle j, from the q value k0
  PLUMED_HOST_DEVICE void add(const T dx,const T dy,const T dz,const T* ffj) {
    T r2=dx*dx+dy*dy+dz*dz;
    if constexpr(single) {
      // the positions of two particles can become the same in single precision: sinc is 1 and the derivatives are zero
      r2 = r2>T(1e-20) ? r2 : T(1e-20);
    }
    const T r=std::sqrt(r2);
    const T invr=T(1.0)/r;
    const T twoinvr2=T(2.0)*invr*invr;
    T sk[nq];
    T ck[nq];
    if constexpr(variant==DebyeVariant::exact) {
      for(std::size_t l=0; l<nq; ++l) {
        debyeSinCos(qk[l]*r,sk[l],ck[l]);
      }
    } else {
      T sg;
      T cg;
      debyeSinCos(qbase*r,sg,cg);
      T sd;
      T cd;
      debyeSinCos(dq*r,sd,cd);
      for(std::size_t l=0; l<nq; ++l) {
        if constexpr(variant==DebyeVariant::taylor) {
          // |x|<=0.1, error smaller than 1e-16 (2e-9 in single precision)
          const T x=qk[l]*r;
          const T x2=x*x;
          T cx;
          T sx;
          if constexpr(single) {
            cx=T(1.0)-x2*(T(1.0/2)-x2*T(1.0/24));
            sx=x*(T(1.0)-x2*(T(1.0/6)-x2*T(1.0/120)));
          } else {
            cx=T(1.0)-x2*(T(1.0/2)-x2*(T(1.0/24)-x2*(T(1.0/720)-x2*T(1.0/40320))));
            sx=x*(T(1.0)-x2*(T(1.0/6)-x2*(T(1.0/120)-x2*(T(1.0/5040)-x2*T(1.0/362880)))));
          }
          sk[l]=sg*cx+cg*sx;
          ck[l]=cg*cx-sg*sx;
        } else {
          sk[l]=sg;
          ck[l]=cg;
        }
        const T s2=sg*cd+cg*sd;
        cg=cg*cd-sg*sd;
        sg=s2;
      }
    }
    for(std::size_t l=0; l<nq; ++l) {
      const T sinc=sk[l]*invq[l]*invr;
      const T weight=fi[l]*ffj[l<nk ? l : 0];
      intensity[l]+=weight*sinc;
      // d/dr_i of 2 f_i f_j sinc(q r_ij): the pair appears twice in the sum
      T difference=sinc-ck[l];
      if constexpr(single) {
        // sinc(x)-cos(x) for x<0.5, where the difference would lose digits
        const T x2=q2[l]*r2;
        const T series=x2*(T(1.0/3)-x2*(T(1.0/30)-x2*T(1.0/840)));
        difference = x2<T(0.25) ? series : difference;
      }
      const T scale=weight*difference*twoinvr2;
      gx[l]+=dx*scale;
      gy[l]+=dy*scale;
      gz[l]+=dz*scale;
    }
  }
/// Sets the sums to zero. In single precision a sum of many terms loses digits: the threads add their sums
/// to a total in double precision every pairsInSinglePrecision pairs
  PLUMED_HOST_DEVICE void clear() {
    for(std::size_t l=0; l<nq; ++l) {
      intensity[l]=T(0.0);
      gx[l]=T(0.0);
      gy[l]=T(0.0);
      gz[l]=T(0.0);
    }
  }
  static constexpr std::size_t pairsInSinglePrecision=256;
/// The number of q values that are used
  PLUMED_HOST_DEVICE std::size_t size() const {
    return nk;
  }
};

}
}

#endif
