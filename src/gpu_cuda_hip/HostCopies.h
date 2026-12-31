/* +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
   Copyright (c) 2024 Daniele Rapetti, The plumed team

   See http://www.plumed.org for more information.

   This file is part of plumed, version 2.

   cudaOnPlumed is free software: you can redistribute it and/or modify
   it under the terms of the GNU Lesser General Public License as published by
   the Free Software Foundation, either version 3 of the License, or
   (at your option) any later version.

   cudaOnPlumed is distributed in the hope that it will be useful,
   but WITHOUT ANY WARRANTY; without even the implied warranty of
   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
   GNU Lesser General Public License for more details.

   You should have received a copy of the GNU Lesser General Public License
   along with plumed.  If not, see <http://www.gnu.org/licenses/>.
+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++ */
#ifndef __PLUMED_gpu_cuda_hip_HostCopies_h
#define __PLUMED_gpu_cuda_hip_HostCopies_h

#include "tools/Vector.h"

#include <cstddef>
#include <vector>

namespace PLMD {
namespace gpu_cuda_hip {

/*
The copies between the arrays of PLUMED and the buffers of the transfers, with the OpenMP threads.

They are not in the .cu files, that must not have OpenMP regions: hipcc is clang, whose regions need the LLVM runtime,
while the kernel compiled by GCC is linked to libgomp.
*/

/// buffer[3*k+i] = positions[active[k]][i], for nActive atoms
template <typename T>
void gatherPositions(const std::vector<Vector>& positions,const unsigned* active,unsigned nActive,T* buffer);

/// derivatives[active[k]][i] = buffer[3*k+i], for nActive atoms. The other atoms are set to zero
template <typename T>
void scatterDerivatives(const T* buffer,const unsigned* active,unsigned nActive,std::vector<Vector>& derivatives);

/// A memcpy: with several MB a single thread takes longer than the transfer to the GPU
void copyBytes(void* to,const void* from,std::size_t nbytes);

}
}

#endif
