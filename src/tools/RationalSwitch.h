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
#ifndef __PLUMED_tools_RationalSwitch_h
#define __PLUMED_tools_RationalSwitch_h

// PLUMED_HEADER_ONLY

#include "HostDevice.h"
#include "Tools.h"
#include <cfloat>
#include <cmath>
#include <type_traits>

namespace PLMD {
namespace switchContainers {

/*
The rational switching functions, for the CPU and for the GPU: SwitchingFunction and
SwitchingFunctionAccelerable call the functions of this file, and RationalSwitch is a plain copy
of the parameters that can be used in the loops over the pairs and passed to a GPU.

With x=(r-d0)/r0, the forms are
- RationalFixed<N>: 1/(1+x^N), with N even and known by the compiler, d0=0
- RationalGeneral<true>: 1/(1+x^N), that is (1-x^N)/(1-x^M) with M=2N
- RationalGeneral<false>: (1-x^N)/(1-x^M)
Each form has
- value(p,x,dfunc)
- valueSqr(p,x2,dfunc), a function of x2=x^2 with half the powers (N and M even, d0=0): no square root
where dfunc is the derivative with respect to the argument. p has the parameters, named as in
switchContainers::Data.
*/

/// Half width of the window around x=1 where, in double precision, (1-x^N)/(1-x^M) is computed with its second order
/// Taylor expansion, since the numerator and the denominator go both to zero.
/// (not numeric_limits, whose functions cannot be called on the GPU)
inline constexpr double rationalWindow=5.0e10*DBL_EPSILON;

/// z/(1-exp(-z))-1-z/2, which is z^2/12 for small z
PLUMED_HOST_DEVICE inline float rationalNearOneTerm(const float z) {
  if(std::fabs(z)<1.0f) {
    const float z2=z*z;
    return z2*(1.0f/12.0f-z2*(1.0f/720.0f-z2*(1.0f/30240.0f)));
  }
  return z/(-std::expm1(-z))-1.0f-0.5f*z;
}

/// (1-x^N)/(1-x^M) and its derivative around x=1 in single precision, where no window is good for the expansion and for the
/// direct formula. With L=log(x) the value is expm1(N*L)/expm1(M*L), and the derivative is the value times
/// (N-M)/2+(h(N*L)-h(M*L))/L, divided by x, where h is rationalNearOneTerm: nothing is lost in the differences, whatever the powers
PLUMED_HOST_DEVICE inline float rationalNearOne(const float x, const int N, const int M, float& dfunc) {
  const float t=x-1.0f;
  if(t==0.0f) {
    dfunc=0.5f*N*(N-M)/M;
    return static_cast<float>(N)/M;
  }
  const float L=std::log1p(t);
  const float result=std::expm1(N*L)/std::expm1(M*L);
  dfunc=result/x*(0.5f*(N-M)+(rationalNearOneTerm(N*L)-rationalNearOneTerm(M*L))/L);
  return result;
}

/// In single precision x^M can overflow where the function is still representable (x^16 at x=256), and the results would be
/// NaN: beyond x=1 RationalGeneral uses the powers of 1/x. Not in double precision, to keep the results and the speed.
/// RationalFixed limits x instead, that is faster
template<typename T>
PLUMED_HOST_DEVICE constexpr bool rationalInverse(const T x) {
  if constexpr (std::is_same_v<T,float>) {
    return x>1.0f;
  } else {
    return false;
  }
}

template<int N>
struct RationalFixed {
  static_assert(N>0 && N%2==0,"RationalFixed is for even powers");
  /// The largest power of two whose power POW is not too large for single precision
  template<int POW>
  PLUMED_HOST_DEVICE static constexpr float largest() {
    float x=1.0f;
    for(int i=0; i<126/POW; ++i) {
      x*=2.0f;
    }
    return x;
  }
  template<int POW,typename T>
  PLUMED_HOST_DEVICE static T compute(T x, T& dfunc) {
    if constexpr (std::is_same_v<T,float>) {
      // beyond it the value and the derivative are negligible: with the overflow the derivative would be NaN
      constexpr float limit=largest<POW>();
      x=(x>limit ? limit : x);
    }
    const T xNm1=Tools::fastpow<POW-1>(x);
    const T result=T(1.0)/(T(1.0)+xNm1*x);
    dfunc=-POW*xNm1*result*result;
    return result;
  }
  template<class Parameters,typename T>
  PLUMED_HOST_DEVICE static T value(const Parameters&, const T x, T& dfunc) {
    return compute<N>(x,dfunc);
  }
  template<class Parameters,typename T>
  PLUMED_HOST_DEVICE static T valueSqr(const Parameters&, const T x2, T& dfunc) {
    return compute<N/2>(x2,dfunc);
  }
};

template<bool simplified>
struct RationalGeneral {
  /// res1, dfunc1 and secDev1 are the value and the first and second derivatives at x=1
  template<typename T>
  PLUMED_HOST_DEVICE static T compute(const T x, const int N, const int M,
                                      const T res1, const T dfunc1, const T secDev1, T& dfunc) {
    if constexpr (simplified) {
      if(rationalInverse(x)) {
        const T y=T(1.0)/x;
        const T yN=Tools::fastpow(y,N);
        const T iden=T(1.0)/(T(1.0)+yN);
        const T result=yN*iden;
        dfunc=-N*y*result*iden;
        return result;
      }
      const T xNm1=Tools::fastpow(x,N-1);
      const T result=T(1.0)/(T(1.0)+xNm1*x);
      dfunc=-N*xNm1*result*result;
      return result;
    } else {
      if constexpr (std::is_same_v<T,float>) {
        // the errors of the direct formula at the border of this region are less than 2e-4
        if(std::fabs(x-1.0f)*(50+(N>M ? N : M))<1.0f) {
          return rationalNearOne(x,N,M,dfunc);
        }
      } else if(x>T(1.0)-rationalWindow && x<T(1.0)+rationalWindow) {
        const T t=x-T(1.0);
        dfunc=dfunc1+t*secDev1;
        return res1+t*(dfunc1+T(0.5)*t*secDev1);
      }
      if(rationalInverse(x)) {
        const T y=T(1.0)/x;
        const T yN=Tools::fastpow(y,N);
        const T yMmN=Tools::fastpow(y,M-N);
        const T iden=T(1.0)/(T(1.0)-yN*yMmN);
        const T result=yMmN*(T(1.0)-yN)*iden;
        dfunc=(N*yMmN-M*result)*y*iden;
        return result;
      }
      const T xNm1=Tools::fastpow(x,N-1);
      const T xMm1=Tools::fastpow(x,M-1);
      const T num=T(1.0)-xNm1*x;
      const T iden=T(1.0)/(T(1.0)-xMm1*x);
      const T result=num*iden;
      dfunc=((M*result*xMm1)-(N*xNm1))*iden;
      return result;
    }
  }
  template<class Parameters,typename T>
  PLUMED_HOST_DEVICE static T value(const Parameters& p, const T x, T& dfunc) {
    return compute(x,p.nn,p.mm,p.preRes,p.preDfunc,p.preSecDev,dfunc);
  }
  template<class Parameters,typename T>
  PLUMED_HOST_DEVICE static T valueSqr(const Parameters& p, const T x2, T& dfunc) {
    return compute(x2,p.nnf,p.mmf,p.preRes,p.preDfuncF,p.preSecDevF,dfunc);
  }
};

/// The switching function, with d0, dmax and the stretch, at a distance.
/// As in SwitchingFunction, dfunc is the derivative divided by the distance
template<class Form,class Parameters,typename T>
PLUMED_HOST_DEVICE inline T rationalCalculate(const Parameters& p, const T distance, T& dfunc) {
  dfunc=T(0.0);
  if(distance>p.dmax) {
    return T(0.0);
  }
  const T x=(distance-p.d0)*p.invr0;
  if(!(x>T(0.0))) {
    return p.stretch+p.shift;
  }
  const T result=Form::value(p,x,dfunc);
  dfunc*=p.stretch;
  dfunc*=p.invr0;
  dfunc/=distance;
  return result*p.stretch+p.shift;
}

/// The same from the square of the distance, without the square root (only with even powers and d0=0)
template<class Form,class Parameters,typename T>
PLUMED_HOST_DEVICE inline T rationalCalculateSqr(const Parameters& p, const T distance2, T& dfunc) {
  dfunc=T(0.0);
  if(!(distance2<=p.dmax_2)) {
    return T(0.0);
  }
  const T result=Form::valueSqr(p,distance2*p.invr0_2,dfunc);
  dfunc*=2*p.invr0_2;
  dfunc*=p.stretch;
  return result*p.stretch+p.shift;
}

/// A rational switching function as plain data, made by SwitchingFunction::getRational
template<typename T>
struct RationalSwitch {
  T d0=0.0;
  T dmax=0.0;
  T dmax_2=0.0;
  T invr0=0.0;
  T invr0_2=0.0;
  T stretch=1.0;
  T shift=0.0;
  T preRes=0.0;
  T preDfunc=0.0;
  T preSecDev=0.0;
  T preDfuncF=0.0;
  T preSecDevF=0.0;
  int nn=6;
  int mm=12;
  int nnf=3;
  int mmf=6;
  /// N if the form is RationalFixed<N>, otherwise zero
  int fixedPower=0;
  /// M=2N
  bool simplified=false;
  /// even powers and d0=0: computed from the square of the distance
  bool fast=false;

  /// The same function in another precision
  template<typename U>
  RationalSwitch<U> convert() const {
    return {U(d0),U(dmax),U(dmax_2),U(invr0),U(invr0_2),U(stretch),U(shift),
            U(preRes),U(preDfunc),U(preSecDev),U(preDfuncF),U(preSecDevF),
            nn,mm,nnf,mmf,fixedPower,simplified,fast};
  }

  PLUMED_HOST_DEVICE T calculateSqr(const T distance2, T& dfunc) const {
    switch(fixedPower) {
    case 12:
      return rationalCalculateSqr<RationalFixed<12>>(*this,distance2,dfunc);
    case 10:
      return rationalCalculateSqr<RationalFixed<10>>(*this,distance2,dfunc);
    case 8:
      return rationalCalculateSqr<RationalFixed<8>>(*this,distance2,dfunc);
    case 6:
      return rationalCalculateSqr<RationalFixed<6>>(*this,distance2,dfunc);
    case 4:
      return rationalCalculateSqr<RationalFixed<4>>(*this,distance2,dfunc);
    case 2:
      return rationalCalculateSqr<RationalFixed<2>>(*this,distance2,dfunc);
    default:
      break;
    }
    if(fast) {
      return simplified ? rationalCalculateSqr<RationalGeneral<true>>(*this,distance2,dfunc)
             : rationalCalculateSqr<RationalGeneral<false>>(*this,distance2,dfunc);
    }
    const T distance=std::sqrt(distance2);
    return simplified ? rationalCalculate<RationalGeneral<true>>(*this,distance,dfunc)
           : rationalCalculate<RationalGeneral<false>>(*this,distance,dfunc);
  }
};

} // namespace switchContainers
} // namespace PLMD

#endif
