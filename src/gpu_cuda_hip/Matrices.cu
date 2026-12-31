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
#include "CudaTaskManager.cuh"

#include "adjmat/ContactMatrix.h"
#include "adjmat/HbondMatrix.h"
#include "core/ActionRegister.h"
#include "matrixtools/MatrixProduct.h"

namespace PLMD {
namespace adjmat {

typedef AdjacencyMatrixBase<ContactMatrix<SwitchingFunctionAccelerable>, CUDAPTM> ContactMatrixCuda;
PLUMED_REGISTER_ACTION (ContactMatrixCuda, "CONTACT_MATRIX_PROPERCUDA")
typedef AdjacencyMatrixBase<HbondMatrix<SwitchingFunctionAccelerable>, CUDAPTM> HbondMatrixCuda;
PLUMED_REGISTER_ACTION (HbondMatrixCuda, "HBOND_MATRIX_CUDA")

}

namespace matrixtools {

typedef MatrixTimesMatrix<MatrixProduct, CUDAPTM> MatrixProductCuda;
PLUMED_REGISTER_ACTION (MatrixProductCuda, "MATRIX_PRODUCT_CUDA")

}
}
