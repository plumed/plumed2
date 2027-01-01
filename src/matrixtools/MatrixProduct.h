/* +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
   Copyright (c) 2025,2026 The plumed team
   (see the PEOPLE file at the root of the distribution for a list of names)

   See http://www.plumed.org for more information.

   This file is part of plumed, version 2.

   plumed is free software: you can redistribute it and/or modify
   it under the terms of the GNU Lesser General Public License as published by
   the Free Software Foundation, either version 3 of the License, or
   (at your option) any later version.

   plumed is distributed in the hope that it will be useful,
   but WITHOUT ANY WARRANTY; without even the implied warranty of
   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
   Lesser General Public License for more details.

   You should have received a copy of the GNU Lesser General Public License
   along with plumed.  If not, see <http://www.gnu.org/licenses/>.
+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++ */

/* +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
   Copyright (c) 2011-2023 The plumed team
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
#ifndef __PLUMED_matrixtools_MatrixProduct_h
#define __PLUMED_matrixtools_MatrixProduct_h
#include "MatrixTimesMatrix.h"
#include "tools/HostDevice.h"

namespace PLMD {
namespace matrixtools {

struct MatrixProduct {
  static void registerKeywords( Keywords& keys );
  template <typename PTM>
  void setup( MatrixTimesMatrix<MatrixProduct,PTM>* action,
              const Value* myval ) {}
  PLUMED_HOST_DEVICE
  static void calculate( bool noderiv,
                         const MatrixProduct& actdata,
                         const InputVectors& vectors,
                         MatrixElementOutput& output );
#ifdef _OPENACC
  void toACCDevice() const {
#pragma acc enter data copyin(this[0:1])
  }
  void removeFromACCDevice() const {
#pragma acc exit data delete(this[0:1])
  }
#endif //_OPENACC
};


inline
void MatrixProduct::registerKeywords( Keywords& keys ) {
  keys.setDisplayName("MATRIX_PRODUCT");
  keys.setValueDescription("matrix","the product of the two input matrices");
  keys.addFlag("ELEMENTS_ON_DIAGONAL_ARE_ZERO",false,"set all diagonal elements to zero");
}

inline
PLUMED_HOST_DEVICE
void MatrixProduct::calculate(  const bool noderiv,
                                const MatrixProduct& actdata,
                                const InputVectors& vectors,
                                MatrixElementOutput& output ) {
  // on the GPU the memory of the value is not zero when only the forces are needed
  output.values[0] = 0.0;
  for(unsigned i=0; i<vectors.nelem; ++i) {
    output.values[0] += vectors.arg1[i]*vectors.arg2[i];
    output.derivs[0][i] = vectors.arg2[i];
    output.derivs[0][vectors.vec2start+i] = vectors.arg1[i];
  }
}
} //namespace matrixtools
} //PLMD
#endif //__PLUMED_matrixtools_MatrixProduct_h
