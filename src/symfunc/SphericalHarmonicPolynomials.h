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
#ifndef __PLUMED_symfunc_SphericalHarmonicPolynomials_h
#define __PLUMED_symfunc_SphericalHarmonicPolynomials_h

// PLUMED_HEADER_ONLY

#include "tools/HostDevice.h"
#include "tools/Tools.h"

#include <cmath>

namespace PLMD {
namespace symfunc {

/// The few operations on complex numbers of the spherical harmonics: nvcc cannot use those of std::complex on the GPU
struct ComplexNumber {
  double re=0.0;
  double im=0.0;
};

PLUMED_HOST_DEVICE inline ComplexNumber operator*( const ComplexNumber& a, const ComplexNumber& b ) {
  return {a.re*b.re-a.im*b.im, a.re*b.im+a.im*b.re};
}

PLUMED_HOST_DEVICE inline ComplexNumber operator*( const double a, const ComplexNumber& b ) {
  return {a*b.re, a*b.im};
}

/// The polynomials of the spherical harmonics of an angular momentum. It has no pointers: a copy of its bytes can be used
/// on a GPU. The code for the GPU includes this file, and not SphericalHarmonic.h, which needs OpenMP
class SphericalHarmonicPolynomials {
protected:
/// The largest angular momentum (see setup)
  static constexpr int maxL=6;
  int tmom=0;
  double coeff_poly[maxL+1]= {};
  double normaliz[maxL+1]= {};
public:
  static unsigned factorial( unsigned n );
/// The angular momentum l
  PLUMED_HOST_DEVICE int getL() const {
    return tmom;
  }
/// Sets up the coefficients for the angular momentum l (1 to 6); returns false for other values
  static bool setup( SphericalHarmonicPolynomials& func, int l );
  PLUMED_HOST_DEVICE
  double deriv_poly( unsigned m, double val, double& df ) const;
};

inline unsigned SphericalHarmonicPolynomials::factorial( unsigned n ) {
  return (n == 1 || n == 0) ? 1 : factorial(n - 1) * n;
}

inline bool SphericalHarmonicPolynomials::setup( SphericalHarmonicPolynomials& func, const int l ) {
  func.tmom = l;
  if( l<1 || l>maxL ) {
    return false;
  }

  for(decltype(func.tmom) i=0; i<=func.tmom; ++i) {
    func.normaliz[i] = ( i%2==0 ? 1.0 : -1.0 )
                       * sqrt( (2*func.tmom+1)
                               * factorial(func.tmom-i)
                               /(4*PLMD::pi*factorial(func.tmom+i)) );
  }

  switch (func.tmom) {
  case 1:
    // Legendre polynomial coefficients of order one
    func.coeff_poly[0]=0;
    func.coeff_poly[1]=1.0;
    break;
  case 2:
    // Legendre polynomial coefficients of order two
    func.coeff_poly[0]=-0.5;
    func.coeff_poly[1]=0.0;
    func.coeff_poly[2]=1.5;
    break;
  case 3:
    // Legendre polynomial coefficients of order three
    func.coeff_poly[0]=0.0;
    func.coeff_poly[1]=-1.5;
    func.coeff_poly[2]=0.0;
    func.coeff_poly[3]=2.5;
    break;
  case 4:
    // Legendre polynomial coefficients of order four
    func.coeff_poly[0]=0.375;
    func.coeff_poly[1]=0.0;
    func.coeff_poly[2]=-3.75;
    func.coeff_poly[3]=0.0;
    func.coeff_poly[4]=4.375;
    break;
  case 5:
    // Legendre polynomial coefficients of order five
    func.coeff_poly[0]=0.0;
    func.coeff_poly[1]=1.875;
    func.coeff_poly[2]=0.0;
    func.coeff_poly[3]=-8.75;
    func.coeff_poly[4]=0.0;
    func.coeff_poly[5]=7.875;
    break;
  case 6:
    // Legendre polynomial coefficients of order six
    func.coeff_poly[0]=-0.3125;
    func.coeff_poly[1]=0.0;
    func.coeff_poly[2]=6.5625;
    func.coeff_poly[3]=0.0;
    func.coeff_poly[4]=-19.6875;
    func.coeff_poly[5]=0.0;
    func.coeff_poly[6]=14.4375;
    break;
  default:
    return false;
  }
  return true;
}

PLUMED_HOST_DEVICE
inline double SphericalHarmonicPolynomials::deriv_poly( const unsigned m,
    const double val,
    double& df ) const {
  double fact=1.0;
  for(unsigned j=2; j<=m; ++j) {
    fact *= j;
  }
  double res=coeff_poly[m]*fact;

  double pow=1.0;
  double xi=val;
  double dxi=1.0;
  df=0.0;
  for(int i=m+1; i<=tmom; ++i) {
    fact = 1.0;
    for(int j=i-m+1; j<=i; ++j) {
      fact *= j;
    }
    res += coeff_poly[i]*fact*xi;
    df  += pow*coeff_poly[i]*fact*dxi;
    xi  *= val;
    dxi *= val;
    pow += 1.0;
  }
  df *= normaliz[m];
  return normaliz[m]*res;
}

}
}

#endif
