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
#ifndef __PLUMED_symfunc_NeighborSums_h
#define __PLUMED_symfunc_NeighborSums_h
/** \file
Sums over the neighbours of each atom, computed in one pass without building the contact matrix.

For each atom \f$i\f$ of the rows (GROUP, or GROUPA) these actions compute the vectors
\f$S_k(i) = \sum_j f_k(\mathbf{d}_{ij})\f$, where \f$\mathbf{d}_{ij}\f$ is the minimum image of
\f$\mathbf{r}_j-\mathbf{r}_i\f$, \f$j\f$ runs over the columns (GROUP, or GROUPB), and \f$f_k\f$ is a
function of the pair:

- ContactPairs (COORDINATIONNUMBER_SUMS, Qn_DENOM_SUMS): \f$f = w(|\mathbf{d}|)\f$, the switching function.
  \f$S\f$ is the coordination number, as MATRIX_VECTOR_PRODUCT of CONTACT_MATRIX with a vector of ones.
- MomentPairs (COORDINATION_MOMENTS_SUMS): \f$f = w\,|\mathbf{d}|^p\f$.
- SphericalHarmonicPairs (Qn_SUMS): the components rm-[m] and im-[m] are
  \f$w\,\mathrm{Re}\,Y_{lm}(\mathbf{d})\f$ and \f$w\,\mathrm{Im}\,Y_{lm}(\mathbf{d})\f$, as computed
  by SPHERICAL_HARMONIC: as MATRIX_VECTOR_PRODUCT of the SPHERICAL_HARMONIC of a CONTACT_MATRIX
  with COMPONENTS with a vector of ones.
- FccubicPairs (FCCUBIC_SUMS): \f$f = w\,c(\mathbf{d})\f$, with the cubic harmonic \f$c\f$ of FCCUBIC_FUNC.
- VectorPairs (LOCAL_Qn_SUMS): \f$f = w\,\mathbf{n}_i\cdot\mathbf{n}_j\f$, where \f$\mathbf{n}_i\f$ is a vector given for each
  atom: the normalised sums of the spherical harmonics of Q1,...,Q6.

With MASK only the rows of the active atoms are computed, and the sums of the others are zero. Their atoms change at every step:
they are copied before the columns, and the calculation is that of GROUPA (the active atoms) and GROUPB (see selectRows
in NeighborSums.cpp). The functions below, and the GPU modules, do not need to know it.

This file has the functions
that compute a row (neighborSumsRow, neighborForcesRow): the actions are in NeighborSums.cpp, and the
GPU modules run the same functions on the GPU (see NeighborSumsBackend.h).

The neighbours are found with the link cells (LinkCellsView, forEachCandidate): the minimum image
of the neighbours comes from the cells, without Pbc. When the box is too small for that
(LinkCells::cellsFixImages is false), or without D_MAX, all the pairs are computed with Pbc::distance.

Forces: for the force \f$G_k(i)\f$ on \f$S_k(i)\f$, the pair \f$(i,j)\f$ contributes
\f$\mathbf{g} = \sum_k G_k(i)\,\partial f_k/\partial\mathbf{d}\f$ to the force on \f$j\f$,
\f$-\mathbf{g}\f$ to the force on \f$i\f$ and \f$-\mathbf{d}\otimes\mathbf{g}\f$ to the derivative
with respect to the box.
With GROUP (the rows are the columns) the force on atom \f$i\f$ is instead gathered from its own
neighbours: \f$f_k(-\mathbf{d}) = p\,f_k(\mathbf{d})\f$, with parity \f$p=1\f$ for \f$w\f$ and
\f$p=(-1)^l\f$ for \f$w\,Y_{lm}\f$, so the terms of the rows of \f$i\f$ and of its neighbour \f$j\f$ are
\f$-\sum_k [G_k(i) + p\,G_k(j)]\,\partial f_k(\mathbf{d}_{ij})/\partial\mathbf{d}\f$. Every thread
(or GPU thread) writes only the force on its own atom: no atomics and no buffers, and the result
does not depend on the number of threads. Each directed pair is then counted from both ends, so
its contribution to the virial is half of \f$-\mathbf{d}\otimes\mathbf{g}\f$. The sums over \f$k\f$ are
contracted pair by pair (PF::contract), without storing the derivatives of all the components.

With few rows (without GROUP) the cells are not built: sorting all the columns into cells costs
more than one distance per column. The columns are then split in blocks (parts of the search,
nslices), shared between the threads (and the MPI processes, and the GPU threads); the partial
results of each row are summed in order, so they do not depend on the number of threads.
This is not done for VectorPairs: the vectors of all the columns had to be computed before, which costs much more.

Without GROUP the force on a column can also be gathered from the rows around it (neighborForcesColumn): the
pairs are computed twice, but each thread writes only its own atom, as with GROUP. The forces on the vectors of
VectorPairs, 26 numbers for each atom with l=6, are always computed in this way.
*/
#include "core/Action.h"
#include "tools/SwitchingFunction.h"
#include "tools/LinkCellsView.h"
#include "tools/HostDevice.h"
#include "tools/Pbc.h"
#include "tools/Tensor.h"
#include "Fccubic.h"
#include "SphericalHarmonicPolynomials.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <string>
#include <vector>

namespace PLMD {
namespace symfunc {

/// The pairs of COORDINATIONNUMBER_SUMS (and Qn_DENOM_SUMS): \f$f = w\f$
struct ContactPairs {
  /// the largest number of components
  static constexpr unsigned maxComponents=1;
  /// true if no pair contributes a negative number: then a sum that is zero has derivatives that are zero
  static constexpr bool notNegative=true;
  /// the size of the vector of an atom, and its largest value, only for the pairs that need one (VectorPairs)
  static constexpr unsigned maxFeatures=0;
  static constexpr unsigned nfeatures=0;
  SwitchingFunctionAccelerable switchingFunction;
  unsigned ncomponents=1;
  /// \f$f(-\mathbf{d}) = p\,f(\mathbf{d})\f$, with \f$p\f$ = parity
  double parity=1.0;
  /// the coordination number as one more sum: not available (it is the sum)
  bool addDenominator() {
    return false;
  }
  static void registerKeywords( Keywords& keys ) {
    keys.setValueDescription("vector","the sum of the switching function over the neighbours of each atom (its coordination number)");
  }
  void read( Action* ) {}
  /// the names of the components, in order (none: a single value)
  std::vector<std::string> componentNames() const {
    return {};
  }
  /// Adds to sum the values of the pair of a row and a column (their indices are used only by VectorPairs) with vector
  /// \f$\mathbf{d}\f$ (and d2 \f$=|\mathbf{d}|^2\f$). Returns false if the pair does not contribute
#pragma acc routine seq
  PLUMED_HOST_DEVICE bool addValues( const std::size_t, const std::size_t, const Vector&, const double d2, double* sum ) const {
    double dfunc;
    const double w = switchingFunction.calculateSqr( d2, dfunc );
    if( std::fabs(w)<epsilon ) {
      return false;
    }
    sum[0] += w;
    return true;
  }
  /// \f$\mathbf{g} = \sum_k a_k\,\partial f_k/\partial\mathbf{d}\f$, with \f$a_k\f$ = A[k] + p B[k] (\f$a_k\f$ = A[k] if B is null).
  /// The forces on the vectors of the row and of the column are added to the last two arguments, if they are not null
  /// (only VectorPairs). Returns false if the pair does not contribute
#pragma acc routine seq
  PLUMED_HOST_DEVICE bool contract( const std::size_t, const std::size_t, const Vector& d, const double d2, const double* A, const double* B, const double p,
                                    Vector& g, double*, double* ) const {
    double dfunc;
    const double w = switchingFunction.calculateSqr( d2, dfunc );
    if( std::fabs(w)<epsilon ) {
      return false;
    }
    const double a = B ? A[0]+p*B[0] : A[0];
    g = a*(dfunc*d);
    return true;
  }
#ifdef _OPENACC
  void toACCDevice() const {
#pragma acc enter data copyin(this[0:1])
    switchingFunction.toACCDevice();
  }
  void removeFromACCDevice() const {
    switchingFunction.removeFromACCDevice();
#pragma acc exit data delete(this[0:1])
  }
#endif // _OPENACC
};

/// The pairs of COORDINATION_MOMENTS_SUMS: \f$f = w\,|\mathbf{d}|^p\f$
struct MomentPairs {
  static constexpr unsigned maxComponents=1;
  static constexpr bool notNegative=true;
  static constexpr unsigned maxFeatures=0;
  static constexpr unsigned nfeatures=0;
  SwitchingFunctionAccelerable switchingFunction;
  /// the exponent of the distance
  double power=1.0;
  unsigned ncomponents=1;
  double parity=1.0;
  /// not available: the shortcut does not need the coordination numbers
  bool addDenominator() {
    return false;
  }
  static void registerKeywords( Keywords& keys ) {
    keys.add("compulsory","R_POWER","the power to which you want to raise the distance");
    keys.setValueDescription("vector","the sum of the switching function multiplied by a power of the distance over the neighbours of each atom");
  }
  void read( Action* action ) {
    action->parse("R_POWER",power);
    action->log.printf("  the switching function is multiplied by the distance to the power %f\n",power);
  }
  std::vector<std::string> componentNames() const {
    return {};
  }
#pragma acc routine seq
  PLUMED_HOST_DEVICE bool addValues( const std::size_t, const std::size_t, const Vector&, const double d2, double* sum ) const {
    double dfunc;
    const double w = switchingFunction.calculateSqr( d2, dfunc );
    if( std::fabs(w)<epsilon ) {
      return false;
    }
    sum[0] += w*std::pow( d2, 0.5*power );
    return true;
  }
#pragma acc routine seq
  PLUMED_HOST_DEVICE bool contract( const std::size_t, const std::size_t, const Vector& d, const double d2, const double* A, const double* B, const double p,
                                    Vector& g, double*, double* ) const {
    double dfunc;
    const double w = switchingFunction.calculateSqr( d2, dfunc );
    if( std::fabs(w)<epsilon ) {
      return false;
    }
    const double a = B ? A[0]+p*B[0] : A[0];
    // the distance is never zero: d2 is at least epsilon
    const double rp = std::pow( d2, 0.5*power );
    g = (a*rp*(dfunc+w*power/d2))*d;
    return true;
  }
#ifdef _OPENACC
  void toACCDevice() const {
#pragma acc enter data copyin(this[0:1])
    switchingFunction.toACCDevice();
  }
  void removeFromACCDevice() const {
    switchingFunction.removeFromACCDevice();
#pragma acc exit data delete(this[0:1])
  }
#endif // _OPENACC
};

/// The pairs of Q1_SUMS,...,Q6_SUMS: \f$f = w\,\mathrm{Re}\,Y_{lm}(\mathbf{d})\f$ and \f$w\,\mathrm{Im}\,Y_{lm}(\mathbf{d})\f$, with \f$l\f$ from the name of the action
struct SphericalHarmonicPairs {
  /// the largest number of components: l=6, with the denominator
  static constexpr unsigned maxComponents=27;
  static constexpr bool notNegative=false;
  static constexpr unsigned maxFeatures=0;
  static constexpr unsigned nfeatures=0;
  SwitchingFunctionAccelerable switchingFunction;
  SphericalHarmonicPolynomials harmonic;
  /// number of spherical harmonic components, \f$2(2l+1)\f$
  unsigned nharmonics=0;
  /// the harmonics, and the switching function (the coordination number) if withDenominator
  unsigned ncomponents=0;
  bool withDenominator=false;
  /// \f$f(-\mathbf{d}) = p\,f(\mathbf{d})\f$, with \f$p\f$ = parity, for the harmonics: \f$Y_{lm}(-\mathbf{r}) = (-1)^l\,Y_{lm}(\mathbf{r})\f$ (the switching function has parity 1)
  double parity=1.0;
  /// the coordination number as one more sum, after the harmonics (the denominator of Q1,...,Q6)
  bool addDenominator() {
    withDenominator=true;
    ncomponents=nharmonics+1;
    return true;
  }
  static void registerKeywords( Keywords& keys ) {
    keys.addOutputComponent("rm","default","vector","the sums over the neighbours of the real parts of the spherical harmonics, weighted by the switching function, with the m value given");
    keys.addOutputComponent("im","default","vector","the sums over the neighbours of the imaginary parts of the spherical harmonics, weighted by the switching function, with the m value given");
  }
  void read( Action* action ) {
    // Q<l>_SUMS, the name of the shortcut and a suffix
    const int l = action->getName()[1]-'0';
    if( !SphericalHarmonicPolynomials::setup( harmonic, l ) ) {
      action->error("the angular momentum should be between 1 and 6");
    }
    nharmonics = 2*(2*l+1);
    ncomponents = nharmonics;
    parity = (l%2==0) ? 1.0 : -1.0;
    action->log.printf("  spherical harmonics with l=%d\n",l);
  }
  static std::string symbol( const int m ) {
    if( m<0 ) {
      return "n" + std::to_string(-m);
    } else if( m>0 ) {
      return "p" + std::to_string(m);
    }
    return "0";
  }
  std::vector<std::string> componentNames() const {
    const int l = (nharmonics/2-1)/2;
    std::vector<std::string> names;
    // in the order of the values of SphericalHarmonic::calc
    for(const std::string part : {
          "rm-","im-"
        }) {
      for(int m=-l; m<=l; ++m) {
        names.push_back( part + symbol(m) );
      }
    }
    return names;
  }
  /// Adds the values of the pair with vector \f$\mathbf{d}\f$ (and d2 \f$=|\mathbf{d}|^2\f$) to sum, as SphericalHarmonic::calc
  /// computes them. Returns false if the pair does not contribute
#pragma acc routine seq
  PLUMED_HOST_DEVICE bool addValues( const std::size_t, const std::size_t, const Vector& d, const double d2, double* sum ) const {
    double dfunc;
    const double w = switchingFunction.calculateSqr( d2, dfunc );
    if( std::fabs(w)<epsilon ) {
      return false;
    }
    if( withDenominator ) {
      sum[nharmonics] += w;
    }
    // as SPHERICAL_HARMONIC, whose value is zero when the weight is below epsilon
    if( w<epsilon ) {
      return true;
    }
    const int l = harmonic.getL();
    const int imbase = 3*l+1;
    const double dlen2 = d[0]*d[0] + d[1]*d[1] + d[2]*d[2];
    const double dleninv = 1.0/std::sqrt( dlen2 );
    double dpoly;
    sum[l] += w*harmonic.deriv_poly( 0, d[2]*dleninv, dpoly );
    // the imaginary part for m=0 is zero
    const ComplexNumber com1{d[0]*dleninv, d[1]*dleninv};
    ComplexNumber powered{1.0, 0.0};
    double pref = -1.0;
    for(int m=1; m<=l; ++m) {
      const double poly = harmonic.deriv_poly( m, d[2]*dleninv, dpoly );
      const ComplexNumber next = com1*powered;
      const double fr = w*(poly*next.re);
      const double fi = w*(poly*next.im);
      sum[l+m] += fr;
      sum[imbase+m] += fi;
      sum[l-m] += pref*fr;
      sum[imbase-m] += -pref*fi;
      powered = next;
      pref = -pref;
    }
    return true;
  }
  /// \f$\mathbf{g} = \sum_k a_k\,\partial f_k/\partial\mathbf{d}\f$, with \f$a_k\f$ = A[k] + p B[k] (\f$a_k\f$ = A[k] if B is null),
  /// computed one \f$m\f$ at a time without storing the derivatives of the components. As in SphericalHarmonic::calc,
  /// with \f$f_k = w\,Y_k\f$: \f$\partial f_k/\partial\mathbf{d} = w\,\partial Y_k/\partial\mathbf{d} + Y_k\,\partial w/\partial\mathbf{d}\f$.
  /// With the denominator \f$f = w\f$ has parity 1: its \f$a\f$ is A + B. Returns false if the pair does not contribute
#pragma acc routine seq
  PLUMED_HOST_DEVICE bool contract( const std::size_t, const std::size_t, const Vector& d, const double d2, const double* A, const double* B, const double p,
                                    Vector& g, double*, double* ) const {
    double dfunc;
    const double w = switchingFunction.calculateSqr( d2, dfunc );
    if( std::fabs(w)<epsilon ) {
      return false;
    }
    // the coordination number
    const double aden = withDenominator ? (B ? A[nharmonics]+B[nharmonics] : A[nharmonics]) : 0.0;
    // the derivatives of SPHERICAL_HARMONIC are zero when the weight is below epsilon
    if( w<epsilon ) {
      g = aden*(dfunc*d);
      return true;
    }
    const int l = harmonic.getL();
    const int imbase = 3*l+1;
    const double dlen2 = d[0]*d[0] + d[1]*d[1] + d[2]*d[2];
    const double dlen = std::sqrt( dlen2 );
    const double dleninv = 1.0/dlen;
    const double dlen3inv = 1.0/(dlen2*dlen);
    // the derivatives of z/r
    const Vector dz( -(d[2]*dlen3inv)*d[0], -(d[2]*dlen3inv)*d[1], -(d[2]*dlen3inv)*d[2] + dleninv );
    double dpoly;
    double poly = harmonic.deriv_poly( 0, d[2]*dleninv, dpoly );
    // s = sum_k a_k Y_k, gy = sum_k a_k dY_k/dd
    double a = B ? A[l]+p*B[l] : A[l];
    double s = a*poly;
    Vector gy = (a*dpoly)*dz;
    const ComplexNumber com1{d[0]*dleninv, d[1]*dleninv};
    ComplexNumber powered{1.0, 0.0};
    double pref = -1.0;
    for(int m=1; m<=l; ++m) {
      poly = harmonic.deriv_poly( m, d[2]*dleninv, dpoly );
      const ComplexNumber next = com1*powered;
      const double real_z = next.re;
      const double imag_z = next.im;
      const double md = static_cast<double>(m);
      // the derivatives of (x/r + i y/r)^m
      const ComplexNumber dp = md*powered;
      const ComplexNumber dp_x = dp*ComplexNumber{dleninv-(d[0]*d[0])*dlen3inv, -(d[0]*d[1])*dlen3inv};
      const ComplexNumber dp_y = dp*ComplexNumber{-(d[0]*d[1])*dlen3inv, dleninv-(d[1]*d[1])*dlen3inv};
      const ComplexNumber dp_z = dp*ComplexNumber{-(d[0]*d[2])*dlen3inv, -(d[1]*d[2])*dlen3inv};
      const Vector real_dz( dp_x.re, dp_y.re, dp_z.re );
      const Vector imag_dz( dp_x.im, dp_y.im, dp_z.im );
      // the components +m and -m: Y_{-m} = pref Re Y_m - i pref Im Y_m
      const double ar = B ? (A[l+m]+p*B[l+m]) + pref*(A[l-m]+p*B[l-m]) : A[l+m] + pref*A[l-m];
      const double ai = B ? (A[imbase+m]+p*B[imbase+m]) - pref*(A[imbase-m]+p*B[imbase-m]) : A[imbase+m] - pref*A[imbase-m];
      s += ar*(poly*real_z) + ai*(poly*imag_z);
      gy += (ar*dpoly*real_z + ai*dpoly*imag_z)*dz + (ar*poly)*real_dz + (ai*poly)*imag_dz;
      powered = next;
      pref = -pref;
    }
    g = w*gy + ((s+aden)*dfunc)*d;
    return true;
  }
#ifdef _OPENACC
  void toACCDevice() const {
#pragma acc enter data copyin(this[0:1])
    switchingFunction.toACCDevice();
  }
  void removeFromACCDevice() const {
    switchingFunction.removeFromACCDevice();
#pragma acc exit data delete(this[0:1])
  }
#endif // _OPENACC
};

/// The pairs of FCCUBIC_SUMS: \f$f = w\,c(\mathbf{R}\mathbf{d})\f$, with the cubic harmonic \f$c\f$ of FCCUBIC_FUNC and a rotation \f$\mathbf{R}\f$
struct FccubicPairs {
  static constexpr unsigned maxComponents=2;
  static constexpr bool notNegative=false;
  static constexpr unsigned maxFeatures=0;
  static constexpr unsigned nfeatures=0;
  SwitchingFunctionAccelerable switchingFunction;
  Fccubic<double> harmonic{};
  Tensor rotation;
  bool rotate=false;
  unsigned ncomponents=1;
  bool withDenominator=false;
  double parity=1.0;
  bool addDenominator() {
    withDenominator=true;
    ncomponents=2;
    return true;
  }
  static void registerKeywords( Keywords& keys ) {
    keys.add("compulsory","PHI","0.0","The Euler rotational angle phi");
    keys.add("compulsory","THETA","0.0","The Euler rotational angle theta");
    keys.add("compulsory","PSI","0.0","The Euler rotational angle psi");
    keys.add("compulsory","ALPHA","3.0","The alpha parameter of the angular function");
    keys.setValueDescription("vector","the sum of the cubic harmonic over the neighbours of each atom, weighted by the switching function");
  }
  void read( Action* action ) {
    double alpha, phi, theta, psi;
    action->parse("ALPHA",alpha);
    action->parse("PHI",phi);
    action->parse("THETA",theta);
    action->parse("PSI",psi);
    harmonic.setup( alpha );
    rotate = phi!=0 || theta!=0 || psi!=0;
    rotation = eulerRotation( phi, theta, psi );
    action->log.printf("  cubic harmonic with alpha=%f\n",alpha);
    if( rotate ) {
      action->log.printf("  the vectors between the atoms are rotated by the Euler angles phi=%f theta=%f psi=%f\n",phi,theta,psi);
    }
  }
  std::vector<std::string> componentNames() const {
    return {};
  }
#pragma acc routine seq
  PLUMED_HOST_DEVICE bool addValues( const std::size_t, const std::size_t, const Vector& d, const double d2, double* sum ) const {
    double dfunc;
    const double w = switchingFunction.calculateSqr( d2, dfunc );
    if( std::fabs(w)<epsilon ) {
      return false;
    }
    Vector dc;
    sum[0] += w*harmonic.evaluate( rotate ? matmul( rotation, d ) : d, dc );
    if( withDenominator ) {
      sum[1] += w;
    }
    return true;
  }
#pragma acc routine seq
  PLUMED_HOST_DEVICE bool contract( const std::size_t, const std::size_t, const Vector& d, const double d2, const double* A, const double* B, const double,
                                    Vector& g, double*, double* ) const {
    double dfunc;
    const double w = switchingFunction.calculateSqr( d2, dfunc );
    if( std::fabs(w)<epsilon ) {
      return false;
    }
    const double a = B ? A[0]+B[0] : A[0];
    const double aden = withDenominator ? (B ? A[1]+B[1] : A[1]) : 0.0;
    Vector dc;
    const double c = harmonic.evaluate( rotate ? matmul( rotation, d ) : d, dc );
    if( rotate ) {
      dc = matmul( dc, rotation );
    }
    g = (a*w)*dc + ((a*c+aden)*dfunc)*d;
    return true;
  }
#ifdef _OPENACC
  void toACCDevice() const {
#pragma acc enter data copyin(this[0:1])
    switchingFunction.toACCDevice();
  }
  void removeFromACCDevice() const {
    switchingFunction.removeFromACCDevice();
#pragma acc exit data delete(this[0:1])
  }
#endif // _OPENACC
};

/// The pairs of LOCAL_Q1_SUMS,...,LOCAL_Q6_SUMS: \f$f = w\,\mathbf{n}_i\cdot\mathbf{n}_j\f$, with a vector for each atom
struct VectorPairs {
  static constexpr unsigned maxComponents=2;
  static constexpr bool notNegative=false;
  /// l=6
  static constexpr unsigned maxFeatures=26;
  SwitchingFunctionAccelerable switchingFunction;
  /// the size of the vectors, \f$2(2l+1)\f$, with \f$l\f$ from the name of the action
  unsigned nfeatures=0;
  /// the vectors of the rows and of the columns, nfeatures values for each atom (with GROUP they are the same)
  const double* rowFeatures=nullptr;
  const double* columnFeatures=nullptr;
  unsigned ncomponents=1;
  bool withDenominator=false;
  double parity=1.0;
  bool addDenominator() {
    withDenominator=true;
    ncomponents=2;
    return true;
  }
  static void registerKeywords( Keywords& keys ) {
    keys.addInputKeyword("compulsory","ARG","vector","the elements of the vectors of the atoms of GROUP, or of GROUPA: the sums computed by Q1,...,Q6 (more than one set of them, if the atoms are divided between more actions)");
    keys.addInputKeyword("optional","ARGB","vector","the elements of the vectors of the atoms of GROUPB");
    keys.setValueDescription("vector","the sum over the neighbours of each atom of the scalar products of the normalised vectors, weighted by the switching function");
  }
  void read( Action* action ) {
    // LOCAL_Q<l>_SUMS, the name of the shortcut and a suffix
    const int l = action->getName()[7]-'0';
    nfeatures = 2*(2*l+1);
    action->log.printf("  scalar products of the normalised vectors of the atoms, of %u elements\n",nfeatures);
  }
  std::vector<std::string> componentNames() const {
    return {};
  }
#pragma acc routine seq
  PLUMED_HOST_DEVICE double product( const double* a, const double* b ) const {
    double s=0.0;
    for(unsigned k=0; k<nfeatures; ++k) {
      s += a[k]*b[k];
    }
    return s;
  }
#pragma acc routine seq
  PLUMED_HOST_DEVICE bool addValues( const std::size_t r, const std::size_t c, const Vector&, const double d2, double* sum ) const {
    double dfunc;
    const double w = switchingFunction.calculateSqr( d2, dfunc );
    if( std::fabs(w)<epsilon ) {
      return false;
    }
    sum[0] += w*product( rowFeatures+r*nfeatures, columnFeatures+c*nfeatures );
    if( withDenominator ) {
      sum[1] += w;
    }
    return true;
  }
#pragma acc routine seq
  PLUMED_HOST_DEVICE bool contract( const std::size_t r, const std::size_t c, const Vector& d, const double d2, const double* A, const double* B, const double,
                                    Vector& g, double* rowForces, double* columnForces ) const {
    double dfunc;
    const double w = switchingFunction.calculateSqr( d2, dfunc );
    if( std::fabs(w)<epsilon ) {
      return false;
    }
    const double a = B ? A[0]+B[0] : A[0];
    const double aden = withDenominator ? (B ? A[1]+B[1] : A[1]) : 0.0;
    const double* nr = rowFeatures+r*nfeatures;
    const double* nc = columnFeatures+c*nfeatures;
    g = ((a*product( nr, nc )+aden)*dfunc)*d;
    const double aw = a*w;
    if( rowForces ) {
      for(unsigned k=0; k<nfeatures; ++k) {
        rowForces[k] += aw*nc[k];
      }
    }
    if( columnForces ) {
      for(unsigned k=0; k<nfeatures; ++k) {
        columnForces[k] += aw*nr[k];
      }
    }
    return true;
  }
};

/// Where the atoms are, as plain data for the kernels (host or device pointers)
struct NeighborSumsGeometry {
  /// the positions of the atoms of the action, 3 per atom
  const double* positions=nullptr;
  /// the rows are atoms rowstart.., the columns colstart..colstart+ncols-1
  std::size_t rowstart=0, colstart=0, ncols=0;
  /// GROUP: the rows are the columns (rowstart=colstart=0)
  bool symmetric=false;
  double dmax2=0.0;
  /// the cells (their lists hold column indices), or all the pairs with pbc
  bool usecells=false;
  LinkCellsView cells;
  const Pbc* pbc=nullptr;
};

/// The cells are searched up to a cutoff larger than D_MAX, by this relative tolerance (see NeighborSumsCutoff)
constexpr double neighborSumsTolerance=1e-9;

/// Passes to visit the pairs found with the cells. The rounding of a distance depends on the atom the search starts from: a
/// pair at the cutoff could be within it only for one of its two atoms, and a force would not have its reaction. The
/// distance of these pairs is computed again from the positions of the atoms, with operations that give exactly opposite
/// vectors for the two atoms.
template<typename Visitor>
struct NeighborSumsCutoff {
  const NeighborSumsGeometry& g;
  const Vector& x;
  const unsigned self;
  Visitor& visit;
  /// below this squared distance the pairs are within the cutoff from both the atoms
  const double near=(1.0-4.0*neighborSumsTolerance)*g.dmax2;
  PLUMED_HOST_DEVICE NeighborSumsCutoff( const NeighborSumsGeometry& geometry, const Vector& position, const unsigned s, Visitor& v ):
    g(geometry), x(position), self(s), visit(v) {}
  /// the column c, at a distance that can be at the cutoff. Not inlined on the CPU, where it slowed down the loop over the others
#if defined(__GNUC__) && !defined(PLUMED_DEVICE_COMPILER)
  __attribute__((noinline,cold))
#endif
  PLUMED_HOST_DEVICE void atCutoff( const unsigned c, const Vector& d ) {
    const double* p=g.positions+3*(g.colstart+c);
    Vector exact( p[0]-x[0], p[1]-x[1], p[2]-x[2] );
    if( !g.cells.nopbc ) {
      const Vector image=matmul( g.cells.invBoxT, d-exact );
      exact+=std::floor( image[0]+0.5 )*g.cells.lattice[0] + std::floor( image[1]+0.5 )*g.cells.lattice[1] + std::floor( image[2]+0.5 )*g.cells.lattice[2];
    }
    const double exact2=exact.modulo2();
    if( exact2<=g.dmax2 && c!=self ) {
      visit( c, exact, exact2 );
    }
  }
  /// for forEachCandidate: j is the place of the column in the cells
  PLUMED_HOST_DEVICE inline void operator()( const std::size_t j, const Vector& d ) {
    const double d2=d.modulo2();
    if( d2<near ) {
      const unsigned c=g.cells.lists[j];
      if( c!=self ) {
        visit( c, d, d2 );
      }
    } else if( d2<=g.cells.cutoff2 ) {
      atCutoff( g.cells.lists[j], d );
    }
  }
};

/// Calls visit(c,d,d2) for the columns c within the cutoff from x, except the column self.
/// Without the cells the search can be split in nslices parts, done by different threads: the
/// slice-th part is a block of consecutive columns. With the cells nslices must be 1
template<typename Visitor>
PLUMED_HOST_DEVICE
inline void neighborSumsVisit( const NeighborSumsGeometry& g, const Vector& x, const unsigned self, Visitor& visit,
                               const unsigned slice=0, const unsigned nslices=1 ) {
  if( g.usecells ) {
    NeighborSumsCutoff<Visitor> cutoff( g, x, self, visit );
    forEachCandidate( g.cells, x, cutoff );
    return;
  }
  const std::size_t cfirst=(slice*g.ncols)/nslices;
  const std::size_t cend=((slice+1)*g.ncols)/nslices;
#ifndef PLUMED_DEVICE_CODE
  // on the CPU, the minimum images of a block of columns at once (Pbc::apply, without branches)
  constexpr std::size_t block=64;
  Vector d[block];
  for(std::size_t c0=cfirst; c0<cend; c0+=block) {
    const std::size_t nb=std::min( block, cend-c0 );
    for(std::size_t k=0; k<nb; ++k) {
      const std::size_t j=g.colstart+c0+k;
      d[k] = Vector( g.positions[3*j]-x[0], g.positions[3*j+1]-x[1], g.positions[3*j+2]-x[2] );
    }
    g.pbc->apply( VectorView( &d[0][0], nb ) );
    for(std::size_t k=0; k<nb; ++k) {
      const double d2 = d[k].modulo2();
      if( d2<=g.dmax2 && c0+k!=self ) {
        visit( static_cast<unsigned>(c0+k), d[k], d2 );
      }
    }
  }
#else
  for(std::size_t c=cfirst; c<cend; ++c) {
    const std::size_t j=g.colstart+c;
    const Vector d = g.pbc->distance( x, Vector( g.positions[3*j], g.positions[3*j+1], g.positions[3*j+2] ) );
    const double d2 = d.modulo2();
    if( d2<=g.dmax2 && c!=self ) {
      visit( static_cast<unsigned>(c), d, d2 );
    }
  }
#endif
}

/// Adds the values of the pairs to sum
template<class PF>
struct NeighborSumsAdd {
  const PF& pairs;
  std::size_t row;
  double* sum;
  PLUMED_HOST_DEVICE inline void operator()( const unsigned c, const Vector& d, const double d2 ) {
    // the atom itself, or an atom that is both a row and a column
    if( d2<epsilon ) {
      return;
    }
    pairs.addValues( row, c, d, d2, sum );
  }
};

/// The functions below take as Geometry a NeighborSumsGeometry, or a class derived from it that has its own neighborSumsVisit
/// (gpu_cuda_hip has one that reads the neighbours from a list)

/// The sums of row r (pairs.ncomponents values), over the neighbours of the slice-th of
/// nslices parts of the search (see neighborSumsVisit)
template<class PF, class Geometry>
PLUMED_HOST_DEVICE
inline void neighborSumsRow( const PF& pairs, const Geometry& g, const std::size_t r, double* sum,
                             const unsigned slice=0, const unsigned nslices=1 ) {
  for(unsigned k=0; k<pairs.ncomponents; ++k) {
    sum[k]=0.0;
  }
  const std::size_t i=g.rowstart+r;
  const Vector xi( g.positions[3*i], g.positions[3*i+1], g.positions[3*i+2] );
  NeighborSumsAdd<PF> add{pairs,r,sum};
  neighborSumsVisit( g, xi, g.symmetric ? static_cast<unsigned>(r) : std::numeric_limits<unsigned>::max(), add, slice, nslices );
}

/// With GROUP: the force on atom r from the rows of r and of its neighbours (see the top of the file)
template<class PF>
struct NeighborSumsGather {
  // The aggregate initializers below supply this reference.
  // cppcheck-suppress uninitMemberVarNoCtor
  const PF& pairs;
  /// the forces on the sums of all the rows, and those of row r
  const double* G{nullptr};
  const double* Gr{nullptr};
  std::size_t row{0};
  /// the forces on the vector of the atom of the row (VectorPairs)
  double* featureForces{nullptr};
  Vector force;
  /// the derivative with respect to the box, of this row only
  double virial[9] {};
  PLUMED_HOST_DEVICE inline void operator()( const unsigned c, const Vector& d, const double d2 ) {
    Vector g;
    if( d2<epsilon || !pairs.contract( row, c, d, d2, Gr, G+c*pairs.ncomponents, pairs.parity, g, featureForces, nullptr ) ) {
      return;
    }
    force[0] -= g[0];
    force[1] -= g[1];
    force[2] -= g[2];
    // each pair is visited from both its atoms
    virial[0] -= 0.5*d[0]*g[0];
    virial[1] -= 0.5*d[0]*g[1];
    virial[2] -= 0.5*d[0]*g[2];
    virial[3] -= 0.5*d[1]*g[0];
    virial[4] -= 0.5*d[1]*g[1];
    virial[5] -= 0.5*d[1]*g[2];
    virial[6] -= 0.5*d[2]*g[0];
    virial[7] -= 0.5*d[2]*g[1];
    virial[8] -= 0.5*d[2]*g[2];
  }
};

/// With GROUPA and GROUPB: the force on row r, and those on its columns passed to cols.add(c,g)
template<class PF, class Columns>
struct NeighborSumsScatter {
  // The aggregate initializers below supply this reference.
  // cppcheck-suppress uninitMemberVarNoCtor
  const PF& pairs;
  const double* Gr{nullptr};
  // cppcheck-suppress uninitMemberVarNoCtor
  Columns& cols;
  std::size_t row{0};
  double* featureForces{nullptr};
  Vector force;
  /// the derivative with respect to the box, of this row only
  double virial[9] {};
  PLUMED_HOST_DEVICE inline void operator()( const unsigned c, const Vector& d, const double d2 ) {
    Vector g;
    if( d2<epsilon || !pairs.contract( row, c, d, d2, Gr, nullptr, 0.0, g, featureForces, nullptr ) ) {
      return;
    }
    cols.add( c, g[0], g[1], g[2] );
    force[0] -= g[0];
    force[1] -= g[1];
    force[2] -= g[2];
    virial[0] -= d[0]*g[0];
    virial[1] -= d[0]*g[1];
    virial[2] -= d[0]*g[2];
    virial[3] -= d[1]*g[0];
    virial[4] -= d[1]*g[1];
    virial[5] -= d[1]*g[2];
    virial[6] -= d[2]*g[0];
    virial[7] -= d[2]*g[1];
    virial[8] -= d[2]*g[2];
  }
};

/// The backward pass of row r: returns the force on the atom of row r, adds the forces on the
/// columns to cols (only without GROUP) and the derivative with respect to the box to virial.
/// G are the forces on the sums of all the rows (ncomponents per row). Only the neighbours of
/// the slice-th of nslices parts of the search are visited (see neighborSumsVisit).
/// The forces on the vector of the atom of the row are added to featureForces (only for VectorPairs)
template<class PF, class Geometry, class Columns>
PLUMED_HOST_DEVICE
inline Vector neighborForcesRow( const PF& pairs, const Geometry& g, const double* G,
                                 const std::size_t r, Columns& cols, double* virial,
                                 const unsigned slice=0, const unsigned nslices=1, double* featureForces=nullptr ) {
  const unsigned ncomp=pairs.ncomponents;
  const double* Gr=G+r*ncomp;
  const std::size_t i=g.rowstart+r;
  const Vector xi( g.positions[3*i], g.positions[3*i+1], g.positions[3*i+2] );
  if( g.symmetric ) {
    NeighborSumsGather<PF> gather{pairs,G,Gr,r,featureForces,Vector(0.0,0.0,0.0),{0,0,0,0,0,0,0,0,0}};
    neighborSumsVisit( g, xi, static_cast<unsigned>(r), gather, slice, nslices );
    for(unsigned k=0; k<9; ++k) {
      virial[k] += gather.virial[k];
    }
    return gather.force;
  }
  bool any=false;
  for(unsigned k=0; k<ncomp; ++k) {
    any = any || Gr[k]!=0.0;
  }
  if( !any ) {
    return Vector(0.0,0.0,0.0);
  }
  NeighborSumsScatter<PF,Columns> scatter{pairs,Gr,cols,r,featureForces,Vector(0.0,0.0,0.0),{0,0,0,0,0,0,0,0,0}};
  neighborSumsVisit( g, xi, std::numeric_limits<unsigned>::max(), scatter, slice, nslices );
  for(unsigned k=0; k<9; ++k) {
    virial[k] += scatter.virial[k];
  }
  return scatter.force;
}

/// With GROUPA and GROUPB: the force on a column from the rows
template<class PF>
struct NeighborSumsGatherColumn {
  // The aggregate initializers below supply this reference.
  // cppcheck-suppress uninitMemberVarNoCtor
  const PF& pairs;
  /// the forces on the sums of the rows
  const double* G{nullptr};
  std::size_t column{0};
  /// the forces on the vector of the atom of the column (VectorPairs)
  double* featureForces{nullptr};
  Vector force;
  /// the pair of row r, with the vector d from the row to the column
  PLUMED_HOST_DEVICE inline void add( const unsigned r, const Vector& d, const double d2 ) {
    Vector g;
    if( d2<epsilon || !pairs.contract( r, column, d, d2, G+r*pairs.ncomponents, nullptr, 0.0, g, nullptr, featureForces ) ) {
      return;
    }
    force[0] += g[0];
    force[1] += g[1];
    force[2] += g[2];
  }
  /// for the cells, that give the vector from the column to the row
  PLUMED_HOST_DEVICE inline void operator()( const unsigned r, const Vector& d, const double d2 ) {
    add( r, Vector( -d[0], -d[1], -d[2] ), d2 );
  }
};

/// The force on column c, gathered from the rows around it (only without GROUP). It is the sum of what
/// neighborForcesRow passes to cols.add for this column. In g the two groups are swapped: the rows are the
/// atoms of the columns, and the atoms that are searched are the rows. G are the forces on the sums of the latter.
/// The forces on the vector of the atom of the column are added to featureForces (only for VectorPairs)
template<class PF, class Geometry>
PLUMED_HOST_DEVICE
inline Vector neighborForcesColumn( const PF& pairs, const Geometry& g, const double* G, const std::size_t c,
                                    double* featureForces=nullptr ) {
  const std::size_t j=g.rowstart+c;
  const Vector xj( g.positions[3*j], g.positions[3*j+1], g.positions[3*j+2] );
  NeighborSumsGatherColumn<PF> gather{pairs,G,c,featureForces,Vector(0.0,0.0,0.0)};
  if( g.usecells ) {
    neighborSumsVisit( g, xj, std::numeric_limits<unsigned>::max(), gather );
    return gather.force;
  }
  for(std::size_t r=0; r<g.ncols; ++r) {
    // from the row to the column, as in neighborSumsVisit: the same image when two are at the same distance
    const std::size_t i=g.colstart+r;
    const Vector d = g.pbc->distance( Vector( g.positions[3*i], g.positions[3*i+1], g.positions[3*i+2] ), xj );
    const double d2 = d.modulo2();
    if( d2<=g.dmax2 ) {
      gather.add( static_cast<unsigned>(r), d, d2 );
    }
  }
  return gather.force;
}

} // namespace symfunc
} // namespace PLMD

#endif
