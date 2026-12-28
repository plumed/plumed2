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
#include "HostCopies.h"

#include "tools/OpenMP.h"

#include <cstring>

namespace PLMD {
namespace gpu_cuda_hip {

template <typename T>
void gatherPositions(const std::vector<Vector>& positions,const unsigned* active,const unsigned nActive,T* buffer) {
  OpenMP::parallelFor(nActive,OpenMP::getGoodNumThreads(buffer,3*nActive),[&](const std::size_t k) {
    const Vector& position=positions[active[k]];
    buffer[3*k]=position[0];
    buffer[3*k+1]=position[1];
    buffer[3*k+2]=position[2];
  });
}

template <typename T>
void scatterDerivatives(const T* buffer,const unsigned* active,const unsigned nActive,std::vector<Vector>& derivatives) {
  const unsigned nt=OpenMP::getGoodNumThreads(derivatives);
  if(nActive<derivatives.size()) {
    OpenMP::parallelFor(derivatives.size(),nt,[&](const std::size_t i) {
      derivatives[i].zero();
    });
  }
  OpenMP::parallelFor(nActive,nt,[&](const std::size_t k) {
    derivatives[active[k]]=Vector(buffer[3*k],buffer[3*k+1],buffer[3*k+2]);
  });
}

void copyBytes(void* to,const void* from,const std::size_t nbytes) {
  auto* const target=static_cast<unsigned char*>(to);
  const auto* const source=static_cast<const unsigned char*>(from);
  constexpr std::size_t minPerThread=8192;
  const std::size_t nt=OpenMP::getGoodNumThreads(nbytes,minPerThread);
  OpenMP::parallelFor(nt,nt,[&](const std::size_t k) {
    const std::size_t begin=nbytes*k/nt, end=nbytes*(k+1)/nt;
    std::memcpy(target+begin,source+begin,end-begin);
  });
}

template void gatherPositions(const std::vector<Vector>&,const unsigned*,unsigned,double*);
template void gatherPositions(const std::vector<Vector>&,const unsigned*,unsigned,float*);
template void scatterDerivatives(const double*,const unsigned*,unsigned,std::vector<Vector>&);
template void scatterDerivatives(const float*,const unsigned*,unsigned,std::vector<Vector>&);

}
}
