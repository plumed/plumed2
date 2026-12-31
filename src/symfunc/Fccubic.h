/* +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
   Copyright (c) 2014-2026 The plumed team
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
#ifndef __PLUMED_symfunc_Fccubic_h
#define __PLUMED_symfunc_Fccubic_h
#include "function/FunctionSetup.h"
#include "tools/HostDevice.h"
#include "tools/Tensor.h"
#include "tools/Vector.h"

#include <string>
#include <cmath>

namespace PLMD {
namespace symfunc {

template<typename T=double>
struct Fccubic {
  using precision=T;
  precision alpha;
  precision a1;
  precision b1;
  /// Scaling factors such that '1' corresponds to fcc lattice and '0' corresponds to isotropic (liquid)
  void setup( const precision a ) {
    alpha = a;
    a1 = 80080. / (2717. + 16*alpha);
    b1 = 16.*(alpha-143)/(2717+16*alpha);
  }
  /// The function of a vector, and its derivatives
#pragma acc routine seq
  PLUMED_HOST_DEVICE precision evaluate( const VectorTyped<precision,3>& d, VectorTyped<precision,3>& derivs ) const;
  static void registerKeywords( Keywords& keys );
  static void read( Fccubic& func,
                    ActionWithArguments* action,
                    function::FunctionOptions& funcout );
  PLUMED_HOST_DEVICE
  static void calc( const Fccubic& func,
                    bool noderiv,
                    View<const precision> args,
                    function::FunctionOutput& funcout );

#ifdef _OPENACC
  void toACCDevice() const {
#pragma acc enter data copyin(this[0:1], alpha,a1,b1)
  }
  void removeFromACCDevice() const {
#pragma acc exit data delete(b1,a1,alpha,this[0:1])
  }
#endif // _OPENACC
};

template <typename T>
void Fccubic<T>::registerKeywords( Keywords& keys ) {
  keys.add("compulsory","ALPHA","3.0",
           "The alpha parameter of the angular function");
  keys.setValueDescription("matrix",
                           "a function that measures the similarity with an fcc environment");
}

template <typename T>
void Fccubic<T>::read( Fccubic& func,
                       ActionWithArguments* action,
                       function::FunctionOptions& funcout ) {
  precision alpha;
  action->parse("ALPHA",alpha);
  func.setup( alpha );
  action->log.printf("  setting alpha paramter equal to %f \n",func.alpha);
}

template <typename T>
PLUMED_HOST_DEVICE
inline T Fccubic<T>::evaluate( const VectorTyped<T,3>& d, VectorTyped<T,3>& derivs ) const {
  const precision x2 = d[0]*d[0];
  const precision x4 = x2*x2;

  const precision y2 = d[1]*d[1];
  const precision y4 = y2*y2;

  const precision z2 = d[2]*d[2];
  const precision z4 = z2*z2;

  precision d2 = x2 + y2 + z2;
  if( d2 < epsilon ) {
    d2 = 1;
  }
  const precision r4 = d2*d2;
  const precision r8 = r4*r4;
  const precision r12 = r8*r4;

  const precision tmp = ((x4*y4)+(x4*z4)+(y4*z4))/r8-alpha*x4*y4*z4/r12;

  const precision t0 = (x2*y4+x2*z4)/r8-alpha*x2*y4*z4/r12;
  const precision t1 = (y2*x4+y2*z4)/r8-alpha*y2*x4*z4/r12;
  const precision t2 = (z2*x4+z2*y4)/r8-alpha*z2*x4*y4/r12;
  const precision t3 = (2*tmp-alpha*x4*y4*z4/r12)/d2;

  derivs[0]=4*a1*d[0]*(t0-t3);
  derivs[1]=4*a1*d[1]*(t1-t3);
  derivs[2]=4*a1*d[2]*(t2-t3);
  return a1*tmp+b1;
}

template <typename T>
PLUMED_HOST_DEVICE
void Fccubic<T>::calc( const Fccubic& func,
                       bool noderiv,
                       const View<const precision> args,
                       function::FunctionOutput& funcout ) {
  VectorTyped<precision,3> derivs;
  funcout.values[0] = func.evaluate( VectorTyped<precision,3>( args[0], args[1], args[2] ), derivs );
  if( !noderiv ) {
    funcout.derivs[0][0]=derivs[0];
    funcout.derivs[0][1]=derivs[1];
    funcout.derivs[0][2]=derivs[2];
  }
}

/// The rotation matrix of the Euler angles (http://mathworld.wolfram.com/EulerAngles.html), to be applied to the bond vectors
inline Tensor eulerRotation( const double phi, const double theta, const double psi ) {
  return Tensor(
           std::cos(psi)*std::cos(phi) - std::cos(theta)*std::sin(phi)*std::sin(psi),
           std::cos(psi)*std::sin(phi) + std::cos(theta)*std::cos(phi)*std::sin(psi),
           std::sin(psi)*std::sin(theta),
           -std::sin(psi)*std::cos(phi) - std::cos(theta)*std::sin(phi)*std::cos(psi),
           -std::sin(psi)*std::sin(phi) + std::cos(theta)*std::cos(phi)*std::cos(psi),
           std::cos(psi)*std::sin(theta),
           std::sin(theta)*std::sin(phi),
           -std::sin(theta)*std::cos(phi),
           std::cos(theta)
         );
}

}
}

#endif //__PLUMED_symfunc_Fccubic_h
