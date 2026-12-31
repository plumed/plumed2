/* +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
   Copyright (c) 2012-2026 The plumed team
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
#ifndef __PLUMED_symfunc_SphericalHarmonic_h
#define __PLUMED_symfunc_SphericalHarmonic_h
#include "SphericalHarmonicPolynomials.h"
#include "function/FunctionSetup.h"
#include "function/FunctionOfMatrix.h"
#include "tools/HostDevice.h"

#include <cmath>
#include <vector>

namespace PLMD {
namespace symfunc {

class SphericalHarmonic : public SphericalHarmonicPolynomials {
public:
  static void registerKeywords( Keywords& keys );
  static void read( SphericalHarmonic& func,
                    ActionWithArguments* action,
                    function::FunctionOptions& options );
  PLUMED_HOST_DEVICE
  static void calc( const SphericalHarmonic& func,
                    bool noderiv,
                    View<const double> args,
                    function::FunctionOutput funcout );
  static inline void addVectorDerivatives( unsigned ival,
      const Vector& der,
      View2D<double> derivatives );
#ifdef _OPENACC
  void toACCDevice() const {
#pragma acc enter data copyin(this[0:1])
  }
  void removeFromACCDevice() const {
#pragma acc exit data delete(this[0:1])
  }
#endif // _OPENACC
};

inline void SphericalHarmonic::registerKeywords( Keywords& keys ) {
  keys.add("compulsory","L","the value of the angular momentum");
  keys.addOutputComponent("rm","default",
                          "matrix","the real parts of the spherical harmonic values with the m value given");
  keys.addOutputComponent("im","default",
                          "matrix","the real parts of the spherical harmonic values with the m value given");
  keys.add("hidden","MASKED_INPUT_ALLOWED",
           "turns on that you are allowed to use masked inputs");
}

inline void SphericalHarmonic::read( SphericalHarmonic& func,
                                     ActionWithArguments* action,
                                     function::FunctionOptions& options ) {
  action->parse("L",func.tmom);
  if( action->getNumberOfArguments()<3 ) {
    action->error("the x, y and z components of the vectors (and optionally a weight) should be given with ARG");
  }
  action->log.printf("  calculating %dth order spherical harmonic with %s, %s and %s as input \n",
                     func.tmom,
                     action->getPntrToArgument(0)->getName().c_str(),
                     action->getPntrToArgument(1)->getName().c_str(),
                     action->getPntrToArgument(2)->getName().c_str() );
  if( action->getNumberOfArguments()==4 ) {
    action->log.printf("  multiplying cylindrical harmonic by weight from %s \n",
                       action->getPntrToArgument(3)->getName().c_str() );
  }

  if( !setup( func, func.tmom ) ) {
    action->error("Insert Legendre polynomial coefficients into SphericalHarmonics code");
  }

  std::string num;
  for(int i=-func.tmom; i<=func.tmom; ++i) {
    Tools::convert(abs(i),num);
    if( i<0 ) {
      options.multipleValuesForEachRegisteredComponent.push_back( "-n" + num );
    } else if( i>0 ) {
      options.multipleValuesForEachRegisteredComponent.push_back( "-p" + num );
    } else {
      options.multipleValuesForEachRegisteredComponent.push_back( "-0");
    }
  }
  options.derivativeZeroIfValueIsZero = (action->getNumberOfArguments()==4
                                         && action->getPntrToArgument(3)
                                         ->isDerivativeZeroWhenValueIsZero() );
}

PLUMED_HOST_DEVICE
inline void SphericalHarmonic::calc( const SphericalHarmonic& func,
                                     bool noderiv,
                                     const View<const double> args,
                                     function::FunctionOutput funcout ) {
  double weight=1;
  if( args.size()==4 ) {
    weight = args[3];
  }
  if( weight<epsilon ) {
    if( !noderiv ) {
      const unsigned imbase = 2*func.tmom+1;
      for(int m=-func.tmom; m<=func.tmom; ++m) {
        auto pos = func.tmom+m;
        funcout.derivs[pos][0] = 0.0;
        funcout.derivs[pos][1] = 0.0;
        funcout.derivs[pos][2] = 0.0;
        funcout.derivs[pos][3] = 0.0;
        funcout.derivs[pos + imbase][0] = 0.0;
        funcout.derivs[pos + imbase][1] = 0.0;
        funcout.derivs[pos + imbase][2] = 0.0;
        if( args.size()==4 ) {
          funcout.derivs[pos + imbase][3] = 0.0;
        }
      }
    }
    return;
  }

  const double dlen2 = args[0]*args[0] + args[1]*args[1] + args[2]*args[2];
  const double dlen  = sqrt( dlen2 );
  const double dleninv = 1.0/dlen;
  const double dlen3 = dlen2*dlen;
  const double dlen3inv = 1.0/dlen3;
  double dpoly_ass;
  double poly_ass=func.deriv_poly( 0, args[2]*dleninv, dpoly_ass );
  // Accumulate for m=0
  funcout.values[func.tmom] = weight*poly_ass;
  // Derivatives of z/r wrt x, y, z
  Vector dz;
  if( !noderiv ) {
    dz[0] = -( args[2] * dlen3inv )*args[0];
    dz[1] = -( args[2] * dlen3inv )*args[1];
    dz[2] = -( args[2] * dlen3inv )*args[2] + (1.0 * dleninv);
    funcout.derivs[func.tmom] = weight*dpoly_ass*dz ;
    if( args.size()==4 ) {
      funcout.derivs[func.tmom][3] = poly_ass;
    }
  }

  // The complex number of which we have to take powers
  const ComplexNumber com1{args[0]*dleninv, args[1]*dleninv};
  ComplexNumber powered{1.0, 0.0};
  Vector myrealvec;
  Vector myimagvec;
  Vector real_dz;
  Vector imag_dz;
  // Do stuff for all other m values
  const unsigned imbase = 3*func.tmom+1;
  // The imaginary part for m=0 is always zero, but it is a component like the
  // others and its derivatives are read when the forces are applied: set them
  // here rather than relying on the buffer being zero (on the GPU it is not)
  funcout.values[imbase] = 0.0;
  if( !noderiv ) {
    funcout.derivs[imbase][0] = 0.0;
    funcout.derivs[imbase][1] = 0.0;
    funcout.derivs[imbase][2] = 0.0;
    if( args.size()==4 ) {
      funcout.derivs[imbase][3] = 0.0;
    }
  }
  double pref = -1.0;
  for(decltype(func.tmom) m=1; m<=func.tmom; ++m) {
    // Calculate Legendre Polynomial
    poly_ass=func.deriv_poly( m, args[2]*dleninv, dpoly_ass );
    // Real and imaginary parts of z
    const ComplexNumber next = com1*powered;
    double real_z = next.re;
    double imag_z = next.im;

    // Calculate steinhardt parameter
    double tq6 =poly_ass*real_z;  // Real part of steinhardt parameter
    double itq6=poly_ass*imag_z;  // Imaginary part of steinhardt parameter

    // Real part
    funcout.values[func.tmom + m] = weight* tq6;
    // Imaginary part
    funcout.values[imbase    + m] = weight*itq6;
    // Store -m part of vector
    // -m part of vector is just +m part multiplied by (-1.0)**m and multiplied by complex
    // conjugate of Legendre polynomial
    // Real part
    funcout.values[func.tmom - m] =  pref*funcout.values[func.tmom+m];
    // Imaginary part
    funcout.values[imbase    - m] = -pref*funcout.values[imbase + m];
    if( !noderiv ) {
      // Derivatives wrt ( x/r + iy )^m
      double md=static_cast<double>(m);
      const ComplexNumber dp = md*powered;
      const ComplexNumber dp_x = dp*ComplexNumber{dleninv-(args[0]*args[0])*dlen3inv, -(args[0]*args[1])*dlen3inv};
      const ComplexNumber dp_y = dp*ComplexNumber{-(args[0]*args[1])*dlen3inv, dleninv-(args[1]*args[1])*dlen3inv};
      const ComplexNumber dp_z = dp*ComplexNumber{-(args[0]*args[2])*dlen3inv, -(args[1]*args[2])*dlen3inv};
      // Derivatives of real and imaginary parts of above
      real_dz[0] = dp_x.re;
      real_dz[1] = dp_y.re;
      real_dz[2] = dp_z.re;
      imag_dz[0] = dp_x.im;
      imag_dz[1] = dp_y.im;
      imag_dz[2] = dp_z.im;
      // Complete derivative of steinhardt parameter
      myrealvec = weight*(dpoly_ass*real_z*dz + poly_ass*real_dz);
      myimagvec = weight*(dpoly_ass*imag_z*dz + poly_ass*imag_dz);
      funcout.derivs[func.tmom+m] = myrealvec;
      funcout.derivs[imbase   +m] = myimagvec;

      funcout.derivs[func.tmom-m] = pref*myrealvec;
      funcout.derivs[imbase   -m] = -pref*myimagvec;
      if( args.size()==4 ) {
        funcout.derivs[func.tmom + m][3]=  tq6;
        funcout.derivs[imbase    + m][3]= itq6;
        funcout.derivs[func.tmom - m][3]= pref* tq6;
        funcout.derivs[imbase    - m][3]=-pref*itq6;
      }
    }
    // Calculate next power of complex number
    powered = next;
    //hopefully the compiler will optimize with bitflipping the sign here
    pref = -pref;
  }
}

}
}

#endif //__PLUMED_symfunc_SphericalHarmonic_h
