/* +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
   Copyright (c) 2015-2026 The plumed team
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
#include "Interpolator.h"

namespace PLMD {
namespace gridtools {

double Interpolator::splineInterpolation( const std::vector<double>& x, std::vector<double>& der ) const {
  return splineInterpolation( View<const double>(x.data(),x.size()), der );
}

double Interpolator::splineInterpolation( const View<const double> x, std::vector<double>& der ) const {
  plumed_dbg_assert( gridobject.getGridType()=="flat" );
  const unsigned dimension = gridobject.getDimension();
  plumed_dbg_assert( x.size()==dimension && der.size()==dimension );
  // the same spline as the grids of METAD (GridLattice::splineInterpolation), with the values and derivatives of the Value
  return gridobject.getLattice().splineInterpolation( x.data(), der.data(), [this,dimension]( std::size_t index, double* d ) {
    for(unsigned j=0; j<dimension; ++j) {
      d[j] = values->getGridDerivative( index, j );
    }
    return values->get( index );
  } );
}

}
}
