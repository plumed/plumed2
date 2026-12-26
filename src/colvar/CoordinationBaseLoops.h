/* +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
   Copyright (c) 2013-2026 The plumed team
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
#ifndef __PLUMED_colvar_CoordinationBaseLoops_h
#define __PLUMED_colvar_CoordinationBaseLoops_h

// PLUMED_HEADER_ONLY

/*
The loops over the pairs of CoordinationBase, compiled in the source file of each action for its interaction
(see CoordinationPairs.h): include this file there, not in other headers.
*/

#include "CoordinationBase.h"
#include "CoordinationBackend.h"
#include "tools/NeighborList.h"
#include "tools/Communicator.h"
#include "tools/OpenMP.h"
#include <algorithm>
#include <array>
#include <exception>
#include <utility>
#include <vector>

namespace PLMD {
namespace colvar {

/// Number of distances that are computed (and passed through the pbc) together
inline constexpr unsigned coordinationBatch=1024;

template<class Pair>
void CoordinationBase::calculatePairs(const Pair& pair) {
  if(useGpu) {
    calculateOnGpu(pair);
  } else {
    calculateOnCpu(pair);
  }
}

template<class Pair>
void CoordinationBase::calculateOnGpu(const Pair& pair) {
  if(launching) {
    // an error is kept by launch()
    if(backend) {
      backend->calculate(gpuInput(),pair,*gpuResult);
    }
    return;
  }
  std::exception_ptr failure;
  const bool launched=takeLaunch();
  if(launched) {
    failure=std::exchange(launchFailure,nullptr);
  }
  if(backend && !failure) {
    try {
      if(!launched) {
        backend->calculate(gpuInput(),pair,*gpuResult);
      }
      backend->finish(*gpuResult);
    } catch(...) {
      failure=std::current_exception();
    }
  }
  setGpuResult(failure);
}

template<class Pair>
void CoordinationBase::calculateOnCpu(const Pair& pair) {
  if(nl) {
    if(pbc) {
      calculateList<true>(pair);
    } else {
      calculateList<false>(pair);
    }
  } else {
    if(pbc) {
      calculateBlocks<true>(pair);
    } else {
      calculateBlocks<false>(pair);
    }
  }
}

/// Without a neighbor list.
/// The rows are split in blocks. Each block adds the derivatives of its rows to the value
/// (each row is in a single block), and stores the derivatives of the columns in blockColumns,
/// that are then summed over the blocks in order.
/// With a single group, the pairs are i<j and the rows are also columns.
template<bool usePbc,class Pair>
void CoordinationBase::calculateBlocks(const Pair& sharedPair) {
  if(nrows==0 || ncols==0) {
    setValue(0.0);
    setBoxDerivatives(Tensor());
    return;
  }
  const unsigned stride=serial ? 1 : comm.Get_size();
  const unsigned rank=serial ? 0 : comm.Get_rank();
  const bool toBuffer=stride>1;

  const unsigned nblocks=(nrows+rowsPerBlock-1)/rowsPerBlock;
  // a contiguous range of blocks for each process
  const unsigned perRank=(nblocks+stride-1)/stride;
  const unsigned b0=std::min(nblocks,rank*perRank);
  const unsigned b1=std::min(nblocks,b0+perRank);
  // the result does not depend on the number of threads: threads only with a block each
  // and at least 4096 pairs each (see OpenMP.h)
  const std::size_t npairs=std::size_t(b1-b0)*rowsPerBlock*ncols/(singleGroup?2:1);
  const unsigned nt=b1-b0<OpenMP::getNumThreads() ? 1 : OpenMP::getGoodNumThreads(npairs,4096);

  blockColumns.resize(std::size_t(nblocks)*ncols);
  blockValue.assign(nblocks,0.0);
  blockVirial.assign(nblocks,Tensor());
  if(toBuffer) {
    mpiDeriv.assign(getNumberOfAtoms(),Vector(0.0,0.0,0.0));
  }

  const double cut2=pairCutoff2();
  const Vector* const positions=getPositions().data();

  OpenMP::parallel(nt,[&]() {
    // copies for each thread: the compiler can keep them in registers, and does not read them again for each pair
    const Pair pair=sharedPair;
    const Vector* const rowPos=positions+rowBase;
    const Vector* const colPos=positions+colBase;
    const unsigned nc=ncols;
    const bool rowIsFirst=rowFirst;
    std::array<Vector,coordinationBatch> distances;
    std::array<unsigned,coordinationBatch> batchRow,batchCol;
    std::vector<Vector> rowDeriv(rowsPerBlock);
    // the threads take the blocks in any order: each block is computed in the same way
    #pragma omp for schedule(dynamic)
    for(unsigned b=b0; b<b1; ++b) {
      const unsigned r0=b*rowsPerBlock;
      const unsigned r1=std::min(nrows,r0+rowsPerBlock);
      // with a single group, the columns of this block are those after its first row
      const unsigned c0=singleGroup ? r0+1 : 0;
      Vector* const cols=blockColumns.data()+std::size_t(b)*ncols;
      for(unsigned c=c0; c<ncols; ++c) {
        cols[c].zero();
      }
      for(unsigned r=0; r<r1-r0; ++r) {
        rowDeriv[r].zero();
      }
      double value=0.0;
      Tensor virial;
      unsigned count=0;
      auto computeBatch=[&]() {
        if constexpr (usePbc) {
          getPbc().apply(VectorView(distances[0].data(),count));
        }
        // local accumulators (in registers): the value and the virial, symmetric since dd is parallel to the distance
        double batchValue=0.0;
        double vxx=0.0,vxy=0.0,vxz=0.0,vyy=0.0,vyz=0.0,vzz=0.0;
        for(unsigned k=0; k<count; ++k) {
          const Vector& distance=distances[k];
          const double d2=distance.modulo2();
          if(d2>cut2) {
            continue;
          }
          const unsigned ir=rowBase+r0+batchRow[k];
          const unsigned ic=colBase+batchCol[k];
          const unsigned i0=rowFirst ? ir : ic;
          const unsigned i1=rowFirst ? ic : ir;
          if(samePairsPossible && getAbsoluteIndex(i0)==getAbsoluteIndex(i1)) {
            continue;
          }
          double dfunc=0.;
          batchValue += pair.compute(d2,i0,i1,dfunc);
          if(dfunc==0.0) {
            continue;
          }
          const Vector dd(dfunc*distance);
          vxx+=dd[0]*distance[0];
          vxy+=dd[0]*distance[1];
          vxz+=dd[0]*distance[2];
          vyy+=dd[1]*distance[1];
          vyz+=dd[1]*distance[2];
          vzz+=dd[2]*distance[2];
          // the derivative is -dd on the first atom of the pair and +dd on the second
          if(rowFirst) {
            rowDeriv[batchRow[k]]-=dd;
            cols[batchCol[k]]+=dd;
          } else {
            rowDeriv[batchRow[k]]+=dd;
            cols[batchCol[k]]-=dd;
          }
        }
        value+=batchValue;
        virial-=Tensor(vxx,vxy,vxz,vxy,vyy,vyz,vxz,vyz,vzz);
        count=0;
      };
      for(unsigned r=r0; r<r1; ++r) {
        const Vector prow=rowPos[r];
        for(unsigned c=(singleGroup ? r+1 : 0); c<nc;) {
          // as many columns as there is space for in the batch
          const unsigned n=std::min(nc-c,coordinationBatch-count);
          for(unsigned j=0; j<n; ++j) {
            // the distance goes from the first atom of the pair to the second
            distances[count+j]=rowIsFirst ? delta(prow,colPos[c+j]) : delta(colPos[c+j],prow);
            batchRow[count+j]=r-r0;
            batchCol[count+j]=c+j;
          }
          c+=n;
          count+=n;
          if(count==coordinationBatch) {
            computeBatch();
          }
        }
      }
      if(count>0) {
        computeBatch();
      }
      for(unsigned r=0; r<r1-r0; ++r) {
        addAtomDerivatives(toBuffer,rowBase+r0+r,rowDeriv[r]);
      }
      blockValue[b]=value;
      blockVirial[b]=virial;
    }
    // the columns, summed over the blocks in order
    #pragma omp for
    for(unsigned c=0; c<ncols; ++c) {
      Vector d;
      // with a single group, column c is in the blocks whose first row is before c
      for(unsigned b=b0; b<b1 && (!singleGroup || b*rowsPerBlock<c); ++b) {
        d+=blockColumns[std::size_t(b)*ncols+c];
      }
      addAtomDerivatives(toBuffer,colBase+c,d);
    }
  });

  double ncoord=0.0;
  Tensor virial;
  for(unsigned b=b0; b<b1; ++b) {
    ncoord+=blockValue[b];
    virial+=blockVirial[b];
  }
  if(toBuffer) {
    comm.Sum(ncoord);
    comm.Sum(virial);
    sumAndSetDerivatives();
  }
  setValue           (ncoord);
  setBoxDerivatives  (virial);
}

/// With a neighbor list (or PAIR): each thread adds the derivatives of its pairs to its own buffer,
/// and the buffers are summed in the order of the threads.
template<bool usePbc,class Pair>
void CoordinationBase::calculateList(const Pair& sharedPair) {
  if(nl->getStride()>0 && (invalidateList || nl->needsUpdate(getPositions(),getPbc()))) {
    nl->update(getPositions());
  }

  const unsigned stride=serial ? 1 : comm.Get_size();
  const unsigned rank=serial ? 0 : comm.Get_rank();
  const bool toBuffer=stride>1;

  const unsigned nn=nl->size();
  const unsigned elementsPerRank = (nn+stride-1)/stride;
  const unsigned start=std::min(nn,rank*elementsPerRank);
  const unsigned end=std::min(nn,start+elementsPerRank);
  const unsigned natoms=getNumberOfAtoms();
  // the pairs are computed in batches: at least a batch per thread (see OpenMP.h)
  const unsigned nt=OpenMP::getGoodNumThreads(end-start,coordinationBatch);

  threadDeriv.resize(nt);
  threadValue.assign(nt,0.0);
  threadVirial.assign(nt,Tensor());
  // the threads that took part (the team can be smaller than nt, e.g. without OpenMP)
  threadUsed.assign(nt,0);
  if(toBuffer) {
    mpiDeriv.assign(natoms,Vector(0.0,0.0,0.0));
  }

  const double cut2=pairCutoff2();
  const Vector* const pos=getPositions().data();

  OpenMP::parallel(nt,[&]() {
    // a copy for each thread: the compiler can keep the parameters in registers
    const Pair pair=sharedPair;
    const unsigned t=OpenMP::getThreadNum();
    threadUsed[t]=1;
    auto & deriv=threadDeriv[t];
    deriv.assign(natoms,Vector(0.0,0.0,0.0));
    double value=0.0;
    Tensor virial;
    std::array<Vector,coordinationBatch> distances;
    std::array<unsigned,coordinationBatch> firstAtoms, secondAtoms;
    #pragma omp for schedule(static)
    for(unsigned begin=start; begin<end; begin+=coordinationBatch) {
      const unsigned limit=std::min(coordinationBatch,end-begin);
      unsigned count=0;
      for(unsigned j=0; j<limit; ++j) {
        const auto [i0,i1]=nl->getUpdatedPair(begin+j);
        firstAtoms[count]=i0;
        secondAtoms[count]=i1;
        distances[count]=delta(pos[i0],pos[i1]);
        ++count;
      }
      if constexpr (usePbc) {
        getPbc().apply(VectorView(distances[0].data(),count));
      }
      // local accumulators, as in calculateBlocks
      double batchValue=0.0;
      double vxx=0.0,vxy=0.0,vxz=0.0,vyy=0.0,vyz=0.0,vzz=0.0;
      for(unsigned j=0; j<count; ++j) {
        const Vector& distance=distances[j];
        const double d2=distance.modulo2();
        if(d2>cut2) {
          continue;
        }
        const unsigned i0=firstAtoms[j],i1=secondAtoms[j];
        if(getAbsoluteIndex(i0)==getAbsoluteIndex(i1)) {
          continue;
        }
        double dfunc=0.;
        batchValue += pair.compute(d2,i0,i1,dfunc);
        if(dfunc==0.0) {
          continue;
        }
        const Vector dd(dfunc*distance);
        deriv[i0]-=dd;
        deriv[i1]+=dd;
        vxx+=dd[0]*distance[0];
        vxy+=dd[0]*distance[1];
        vxz+=dd[0]*distance[2];
        vyy+=dd[1]*distance[1];
        vyz+=dd[1]*distance[2];
        vzz+=dd[2]*distance[2];
      }
      value+=batchValue;
      virial-=Tensor(vxx,vxy,vxz,vxy,vyy,vyz,vxz,vyz,vzz);
    }
    threadValue[t]=value;
    threadVirial[t]=virial;
    // (implicit barrier at the end of the loop above: all the buffers are complete)
    #pragma omp for
    for(unsigned i=0; i<natoms; ++i) {
      Vector d;
      for(unsigned k=0; k<nt; ++k) {
        if(threadUsed[k]) {
          d+=threadDeriv[k][i];
        }
      }
      addAtomDerivatives(toBuffer,i,d);
    }
  });

  double ncoord=0.0;
  Tensor virial;
  for(unsigned k=0; k<nt; ++k) {
    ncoord+=threadValue[k];
    virial+=threadVirial[k];
  }
  if(toBuffer) {
    comm.Sum(ncoord);
    comm.Sum(virial);
    sumAndSetDerivatives();
  }
  setValue           (ncoord);
  setBoxDerivatives  (virial);
}
}
}

#endif
