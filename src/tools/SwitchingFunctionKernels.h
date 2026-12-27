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
#ifndef __PLUMED_tools_SwitchingFunctionKernels_h
#define __PLUMED_tools_SwitchingFunctionKernels_h
// PLUMED_HEADER_ONLY

#include "SwitchingFunction.h"
#include "HostDevice.h"
#include "RationalSwitch.h"
#include "Tools.h"

#include <cmath>
#include <type_traits>
#include <utility>

/// \file
/// The switching functions, but CUSTOM: they are used by SwitchingFunction (through its virtual functions) and by
/// SwitchingFunctionAccelerable, on the CPU and on the GPU

namespace PLMD {
namespace switchContainers {

namespace switchContainersUtils {
template<class, class = void>
constexpr bool has_function_data = false;

//this verifies that T has a method gatherForces_custom that can be called with this signature
template<class T>
constexpr bool has_function_data <T, std::void_t<
decltype(T::function(
           std::declval<const Data& >(),
           std::declval<double >()
         ))> > = true;
} //namespace switchContainersUtils

using ValueDerivative=std::pair<double,double>;

PLUMED_HOST_DEVICE inline ValueDerivative applystretch(const Data&data,double distance,ValueDerivative in) {
  in.first=in.first*data.stretch+data.shift;
  in.second*=data.stretch;
  in.second *= data.invr0;
  in.second /= distance;
  return in;
}

/// container for the actual switching function used by PLMD::SwitchingFunction
template<typename switching>
struct baseSwitch {
  PLUMED_HOST_DEVICE static ValueDerivative calculate(const Data&data, const double distance) {
    const double rdist = (distance-data.d0)*data.invr0;
    if constexpr (switchContainersUtils::has_function_data<switching>) {
      return (distance > data.dmax) ? ValueDerivative{0.0,0.0}
             :
             (rdist > 0.0) ?
             applystretch(data,distance,switching::function(data,rdist))
             : ValueDerivative{data.stretch+data.shift,0.0};
    } else {
      return  (distance > data.dmax) ? ValueDerivative{0.0,0.0}
              :
              (rdist > 0.0) ?
              applystretch(data,distance,switching::function(rdist))
              : ValueDerivative{data.stretch+data.shift,0.0};
    }
    /* //not branchless (legacy) implementation
        double res = 0.0;
        double dfunc = 0.0;

        if(distance <= data.dmax) {
          res = 1.0;
          const double rdist = (distance-data.d0)*data.invr0;
          if(rdist > 0.0) {
            if constexpr (switchContainersUtils::has_function_data<switching>) {
              std::tie(res,dfunc) = switching::function(data,rdist);
            } else {
              std::tie(res,dfunc) = switching::function(rdist);
            }
            //the following comments came from the original
            // this is for the chain rule (derivative of rdist):
            dfunc *= data.invr0;
            // for any future switching functions, be aware that multiplying invr0 is only
            // correct for functions of rdist = (r-d0)/r0.

            // this is because calculate() sets dfunc to the derivative divided times the
            // distance.
            // (I think this is misleading and I would like to modify it - GB)
            dfunc /= distance;
          }
          res=res*data.stretch+data.shift;
          dfunc*=data.stretch;
        }
    return {res,dfunc};
    */
  }

  PLUMED_HOST_DEVICE static ValueDerivative calculateSqr(const Data&data, double distance2) {
    return switching::calculate(data,std::sqrt(distance2));
  }
};

/// (1-x^N)/(1-x^2N) with N even and d0=0, see RationalSwitch.h
template<int N>
struct fixedRational {
  // the powers are known by the compiler: they are stored for those that read them with get_data() (CUDACOORDINATION)
  static Data init(const double D0,const double DMAX, const double R0) {
    Data data=Data::init(D0,DMAX,R0);
    data.nn=N;
    data.mm=2*N;
    data.nnf=N/2;
    data.mmf=N;
    return data;
  }
  PLUMED_HOST_DEVICE static ValueDerivative calculate(const Data& data, const double distance) {
    double dfunc;
    const double result=rationalCalculate<RationalFixed<N>>(data,distance,dfunc);
    return {result,dfunc};
  }
  PLUMED_HOST_DEVICE static ValueDerivative calculateSqr(const Data& data, const double distance2) {
    double dfunc;
    const double result=rationalCalculateSqr<RationalFixed<N>>(data,distance2,dfunc);
    return {result,dfunc};
  }
};

//these enums are useful for clarifying the settings in the factory
//and the code is autodocumented ;)
enum class rationalPow:bool {standard, fast};
enum class rationalForm:bool {standard, simplified};
/// (1-x^N)/(1-x^M) with the powers known at runtime, see RationalSwitch.h
template<rationalPow isFast, rationalForm nis2m>
struct rational {
  using form=RationalGeneral<nis2m==rationalForm::simplified>;
  static std::pair <switchType,Data> init(double D0,double DMAX, double R0, int N, int M) {
    auto data= Data::init(D0,DMAX,R0);
    data.nn=N;
    data.mm = (M==0) ? N*2 : M;
    data.preRes=static_cast<double>(data.nn)/data.mm;
    data.preDfunc=0.5*data.nn*(data.nn-data.mm)/static_cast<double>(data.mm);
    //wolfram <3:lim_(x->1) d^2/(dx^2) (1 - x^N)/(1 - x^M) = (N (M^2 - 3 M (-1 + N) + N (-3 + 2 N)))/(6 M);
    data.preSecDev = (data.nn * (data.mm * data.mm - 3.0* data.mm * (-1 + data.nn ) + data.nn *(-3 + 2* data.nn )))/(6.0* data.mm );
    data.nnf = data.nn/2;
    data.mmf = data.mm/2;
    data.preDfuncF = 0.5*data.nnf*(data.nnf-data.mmf)/static_cast<double>(data.mmf);
    data.preSecDevF = (data.nnf* (data.mmf*data.mmf - 3.0* data.mmf* (-1 + data.nnf) + data.nnf*(-3 + 2* data.nnf)))/(6.0* data.mmf);

    const bool fast = N%2==0 && M%2==0 && D0==0.0;
    if(2*N==M || M == 0) {
      if(fast) {
        return {switchType::rationalSimpleFast,data};
      }
      return {switchType::rationalSimple,data};
    }
    if(fast) {
      return {switchType::rationalFast,data};
    }
    return {switchType::rational,data};
  }

  PLUMED_HOST_DEVICE static ValueDerivative calculate(const Data& data, const double distance) {
    double dfunc;
    const double result=rationalCalculate<form>(data,distance,dfunc);
    return {result,dfunc};
  }

  PLUMED_HOST_DEVICE static ValueDerivative calculateSqr(const Data& data, const double distance2) {
    if constexpr (isFast==rationalPow::fast) {
      double dfunc;
      const double result=rationalCalculateSqr<form>(data,distance2,dfunc);
      return {result,dfunc};
    } else {
      return calculate(data,std::sqrt(distance2));
    }
  }
};

struct exponentialSwitch: public baseSwitch<exponentialSwitch> {
  static std::pair <switchType,Data> init(
    const double D0,
    const double DMAX,
    const double R0) {
    return{switchType::exponential,
           Data::init(D0,DMAX,R0)};
  }
  PLUMED_HOST_DEVICE static inline ValueDerivative function(const double rdist) {
    double result = std::exp(-rdist);
    return {result,-result};
  }
};

struct gaussianSwitch: public baseSwitch<gaussianSwitch> {
  static std::pair <switchType,Data> init(
    const double D0,
    const double DMAX,
    const double R0) {
    return{switchType::gaussian,
           Data::init(D0,DMAX,R0)};
  }
  PLUMED_HOST_DEVICE static inline ValueDerivative function(const double rdist) {
    double result = std::exp(-0.5*rdist*rdist);
    return {result,-rdist*result};
  }
};

struct fastgaussianSwitch: public baseSwitch<fastgaussianSwitch> {
  static std::pair <switchType,Data> init(
    const double DMAX) {
    return{switchType::fastgaussian,
           Data::init(0.0,DMAX,1.0)};
  }
  PLUMED_HOST_DEVICE static inline ValueDerivative function(const double rdist) {
    double result = std::exp(-0.5*rdist*rdist);
    return {result,-rdist*result};
  }
  PLUMED_HOST_DEVICE static inline ValueDerivative calculateSqr(const Data& data,const double distance2) {
    double result = 0.0;
    double dfunc = 0.0;
    if(distance2<data.dmax_2) {
      result=1.0;
      if(distance2 >0.0) {
        result = exp(-0.5*distance2);
        dfunc = -result;
        //I have to multiply and then divide dfunc by sqrt(distance2)
        //by omitting that I get a funny wrong value of the derivative in 0
        //by not omitting that I get a funny nan because I divide by 0
        //hence the extra if
        // stretch:
        result=result*data.stretch+data.shift;
        dfunc*=data.stretch;
      }
    }
    return {result,dfunc};
  }
};

struct smapSwitch: public baseSwitch<smapSwitch> {
  static std::pair <switchType,Data> init(
    const double D0,
    const double DMAX,
    const double R0,
    const int A,
    const int B) {
    auto data =Data::init(D0,DMAX,R0);
    data.a= A;
    data.b= B;
    data.c= std::pow(2., static_cast<double>(data.a)/static_cast<double>(data.b) ) - 1.0;
    data.d= -static_cast<double>(data.b) / static_cast<double>(data.a);
    return{switchType::smap,data};
  }

  PLUMED_HOST_DEVICE static inline ValueDerivative function(const Data& data,const double rdist) {
    const double sx=data.c*Tools::fastpow( rdist, data.a );
    double result=std::pow( 1.0 + sx, data.d );
    double dfunc=-data.b*sx/rdist*result/(1.0+sx);
    return {result,dfunc};
  }
};

struct cubicSwitch: public baseSwitch<cubicSwitch> {
  static std::pair <switchType,Data> init(const double D0, const double DMAX) {
    return{switchType::cubic,
           Data::init(D0,DMAX,DMAX-D0)};
  }
  PLUMED_HOST_DEVICE static inline ValueDerivative function(const double rdist) {
    const double tmp1 = rdist - 1.0;
    const double tmp2 = 1.0+2.0*rdist;
    double dfunc = 2*tmp1*tmp2 + 2*tmp1*tmp1;
    return {tmp1*tmp1*tmp2,dfunc};
  }
};

struct tanhSwitch: public baseSwitch<tanhSwitch> {
  static std::pair <switchType,Data> init(
    const double D0,
    const double DMAX,
    const double R0) {
    return{switchType::tanh,
           Data::init(D0,DMAX,R0)};
  }
  PLUMED_HOST_DEVICE static inline ValueDerivative function(const double rdist) {
    const double tmp1 = std::tanh(rdist);
    double dfunc = tmp1 * tmp1 - 1.0;
    return {1.0 - tmp1,dfunc };
  }
};

struct cosinusSwitch: public baseSwitch<cosinusSwitch> {
  static std::pair <switchType,Data> init(
    const double D0,
    const double DMAX,
    const double R0) {
    return{switchType::cosinus,
           Data::init(D0,DMAX,R0)};
  }
  PLUMED_HOST_DEVICE static inline ValueDerivative function(const Data& data,const double rdist) {
    double result = 0.0;
    double dfunc=0.0;
    if(rdist<=1.0) {
// rdist = (r-r1)/(r2-r1) ; 0.0<=rdist<=1.0 if r1 <= r <=r2; (r2-r1)/(r2-r1)=1
      double rdistPI = rdist * PLMD::pi;
      result = 0.5 * (std::cos ( rdistPI ) + 1.0);
      dfunc = -0.5 * PLMD::pi * std::sin ( rdistPI );
    }
    return {result,dfunc};
  }
};

struct nativeqSwitch: public baseSwitch<nativeqSwitch> {
  static std::pair <switchType,Data> init(
    const double D0,
    const double DMAX,
    const double R0,
    const double BETA, // nm-1
    const double LAMBDA,// unitless
    const double REF) {
    auto data=Data::init(D0,DMAX,R0);
    data.beta=BETA;
    data.lambda=LAMBDA;
    data.ref=REF;
    return{switchType::nativeq,data};
  }
  PLUMED_HOST_DEVICE static inline ValueDerivative calculate(const Data& data,const double distance) {
    double res = 0.0;
    double dfunc = 0.0;
    if(distance<=data.dmax) {
      res = 1.0;
      if(distance > data.d0) {
        const double rdist = data.beta*(distance - data.lambda * data.ref);
        double exprdist=std::exp(rdist);
        res=1.0/(1.0+exprdist);
        /*2.9
        //need to see if this (5op+assign)
        //double exprmdist=1.0 + exprdist;
        //dfunc = - (beta *exprdist)/(exprmdist*exprmdist);
        //or this (5op but 2 divisions) is faster
        dfunc = - beta /(exprdist+ 2.0 +1.0/exprdist);
        //this cames from - beta * exprdist/(exprdist*exprdist+ 2.0 *exprdist +1.0)
        //dfunc *= invr0;
        dfunc /= distance;
        */
        //2.10
        dfunc = - data.beta /(exprdist+ 2.0 +1.0/exprdist) /distance;

        dfunc*=data.stretch;
      }
      res=res*data.stretch+data.shift;
    }
    return {res,dfunc};
  }
};

//call to calculate with no inheritance
PLUMED_HOST_DEVICE
inline ValueDerivative calculate(const switchType type,
                                 const Data& data,
                                 const double rdist) {
#define SWITCHCALL(x) case switchType::x: return x##Switch::calculate(data, rdist);
#define RATCALL(x) case switchType::rationalfix##x:return fixedRational<x>::calculate(data, rdist);
  switch (type) {
    RATCALL(12)
    RATCALL(10)
    RATCALL(8)
    RATCALL(6)
    RATCALL(4)
    RATCALL(2)
  case switchType::rational:
    return rational<rationalPow::standard,rationalForm::standard>::calculate(data, rdist);
  case switchType::rationalFast:
    return rational<rationalPow::fast,rationalForm::standard>::calculate(data, rdist);
  case switchType::rationalSimple:
    return rational<rationalPow::standard,rationalForm::simplified>::calculate(data, rdist);
  case switchType::rationalSimpleFast:
    return rational<rationalPow::fast,rationalForm::simplified>::calculate(data, rdist);
    SWITCHCALL(exponential)
    SWITCHCALL(gaussian)
    SWITCHCALL(fastgaussian)
    SWITCHCALL(smap)
    SWITCHCALL(cubic)
    SWITCHCALL(tanh)
    SWITCHCALL(cosinus)
    SWITCHCALL(nativeq)
  default:
    break;
  }
#undef SWITCHCALL
#undef RATCALL
  return {0.0,0.0};
}

//call to calculateSqr with no inheritance
PLUMED_HOST_DEVICE
inline ValueDerivative calculateSqr(const switchType type,
                                    const Data& data,
                                    const double rdist2) {
#define SWITCHCALL(x) case switchType::x: return x##Switch::calculateSqr(data, rdist2);
#define RATCALL(x) case switchType::rationalfix##x:return fixedRational<x>::calculateSqr(data, rdist2);
  switch (type) {
    RATCALL(12)
    RATCALL(10)
    RATCALL(8)
    RATCALL(6)
    RATCALL(4)
    RATCALL(2)
  case switchType::rational:
    return rational<rationalPow::standard,rationalForm::standard>::calculateSqr(data, rdist2);
  case switchType::rationalFast:
    return rational<rationalPow::fast,rationalForm::standard>::calculateSqr(data, rdist2);
  case switchType::rationalSimple:
    return rational<rationalPow::standard,rationalForm::simplified>::calculateSqr(data, rdist2);
  case switchType::rationalSimpleFast:
    return rational<rationalPow::fast,rationalForm::simplified>::calculateSqr(data, rdist2);
    SWITCHCALL(exponential)
    SWITCHCALL(gaussian)
    SWITCHCALL(fastgaussian)
    SWITCHCALL(smap)
    SWITCHCALL(cubic)
    SWITCHCALL(tanh)
    SWITCHCALL(cosinus)
    SWITCHCALL(nativeq)
  default:
    break;
  }
#undef SWITCHCALL
#undef RATCALL
  return {0.0,0.0};
}

} // namespace switchContainers

inline
PLUMED_HOST_DEVICE double SwitchingFunctionAccelerable::calculateSqr(double distance2,double&dfunc)const {
  const auto result = switchContainers::calculateSqr(type,switchData,distance2);
  dfunc = result.second;
  return result.first;
}

inline
PLUMED_HOST_DEVICE double SwitchingFunctionAccelerable::calculate(double distance,double&dfunc)const {
  const auto result = switchContainers::calculate(type,switchData,distance);
  dfunc = result.second;
  return result.first;
}

} // namespace PLMD

#endif
