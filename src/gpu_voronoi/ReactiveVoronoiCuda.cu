/* +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
   Copyright (c) 2026 Reactive Voronoi contributors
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
++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++ */
// FP64 soft assignment of the reactive Voronoi actions on the GPU (CUDA or HIP),
// with complete assignments or with the candidate list of NLIST.
//
// Every sum is done in a fixed order, without floating-point atomics, so that the
// results are the same at every run: the sums over the centers of an assigned atom
// are done by a block for each assigned atom, the sums over the assigned atoms of
// a center (occupancy, derivatives of the centers) by a block for each center, and
// the virial by block partials and CUDAHELPERS::reducePartials.
#include "colvar/ReactiveVoronoiBackend.h"
#include "core/GpuDevice.h"
#include "tools/Pbc.h"
#include "tools/Tools.h"
#include "gpu_cuda_hip/cudaHelpers.cuh"
#include <algorithm>
#include <climits>
#include <cfloat>
#include <cmath>
#include <memory>
#include <stdexcept>
#include <vector>

namespace PLMD {
namespace gpu_voronoi {
namespace {

using CUDAHELPERS::cudaCheck;
using CUDAHELPERS::deviceBuffer;
using CUDAHELPERS::pinnedBuffer;
using CUDAHELPERS::warpMask;

constexpr int denseThreads=128;
constexpr int neighborThreads=32;

// Optional scratch for dense Softmax. Each occupancy pass rewrites every
// entry before any sensitivities are applied on the same stream.
struct DensePair {
  double weight;
  double length;
  double displacement[3];
};

/// What the kernels see: the device buffers and the parameters of the last forward pass
struct Data {
  int numCenters=0;
  int numAssigned=0;
  const double* positions=nullptr;
  double* occupancy=nullptr;
  DensePair* pairs=nullptr;
  double* maximum=nullptr;
  double* normalization=nullptr;
  const double* sensitivity=nullptr;
  // the mean sensitivity of each assigned atom
  double* mean=nullptr;
  double* derivatives=nullptr;
  // the virial of each assigned atom, component k in virialPartials[k*numAssigned+a]
  double* virialPartials=nullptr;
  unsigned long long* invalid=nullptr;
  // NLIST: the candidate centers of each assigned atom (offsets[a] to offsets[a+1])
  const int* offsets=nullptr;
  const int* candidateCenters=nullptr;
  // and the same list by center: the assigned atoms of each center, in increasing order
  const int* centerOffsets=nullptr;
  const int* candidateAssigned=nullptr;
  double cutoff=0;
  double box[3] {};
  double inverseBox[3] {};
  double kappa=0;
  bool pbc=false;
};

// Reduce the 32 lanes in descending offset order. Lane zero holds the result.
__device__ double warpReduce(double value, bool maximum) {
  for(int offset=16; offset; offset/=2) {
    const double other=__shfl_down_sync(warpMask(),value,offset,32);
    value=maximum ? fmax(value,other) : value+other;
  }
  return value;
}

template<int threads>
__device__ double reduce(double value, bool maximum, double* scratch) {
  const int thread=threadIdx.x;
  if constexpr(threads==neighborThreads) {
    // a single warp of 32 threads (half a wavefront on AMD GPUs)
    value=warpReduce(value,maximum);
    return __shfl_sync(warpMask(),value,0,32);
  }
  scratch[thread]=value;
  __syncthreads();
  // Combine warps first to keep the same FP64 reduction tree as earlier GPU versions.
  // Only the last 32 partials need shuffles.
  for(int offset=threads/2; offset>=32; offset/=2) {
    if(thread<offset) {
      scratch[thread]=maximum ?
                      fmax(scratch[thread],scratch[thread+offset]) :
                      scratch[thread]+scratch[thread+offset];
    }
    __syncthreads();
  }
  if(thread<32) {
    const double result=warpReduce(scratch[thread],maximum);
    if(thread==0) {
      scratch[0]=result;
    }
  }
  __syncthreads();
  const double result=scratch[0];
  __syncthreads();
  return result;
}

__device__ double distance(const Data& data, int center, int assigned,
                           double* displacement) {
  double squared=0;
  for(int axis=0; axis<3; ++axis) {
    displacement[axis]=data.positions[3*(data.numCenters+assigned)+axis]-
                       data.positions[3*center+axis];
    if(data.pbc) {
      // Match Pbc::distance, including its choice of image at a half-box tie.
      const double scaled=__dmul_rn(displacement[axis],data.inverseBox[axis]);
      displacement[axis]=Tools::pbc(scaled)*data.box[axis];
    }
    squared+=displacement[axis]*displacement[axis];
  }
  return sqrt(squared);
}

// The maximum score is rounded to FP64 before the reduction. Round each
// recomputed score the same way so its shift is exactly zero at the maximum,
// even when a large finite KAPPA would amplify an FMA rounding residual.
__device__ double assignmentScore(double kappa, double length) {
  return __dmul_rn(-kappa,length);
}

enum PairFailure : unsigned { nonfiniteDistance, zeroDistance, nonfiniteScore, failureKinds };
constexpr unsigned long long noFailure=ULLONG_MAX;
constexpr unsigned long long emptyList=noFailure-1;

// Lower keys win, so every launch reports the same offending pair. The two
// signed-int selection sizes leave room for the reason code and sentinels.
__device__ void recordFailure(const Data& data, int center, int assigned, PairFailure reason) {
  const auto pair=static_cast<unsigned long long>(center)*data.numAssigned+assigned;
  atomicMin(data.invalid,pair*failureKinds+reason);
}

// the range of the candidates of an assigned atom (useNeighbors) or of a center (byCenter)
template<bool useNeighbors>
__device__ void candidates(const Data& data, bool byCenter, int index, int& begin, int& end) {
  if(useNeighbors) {
    const int* offsets=byCenter ? data.centerOffsets : data.offsets;
    begin=offsets[index];
    end=offsets[index+1];
  } else {
    begin=0;
    end=byCenter ? data.numAssigned : data.numCenters;
  }
}

/// The weight of a center in the assignment of an assigned atom
/// (0 for a center beyond the cutoff of NLIST)
template<bool useNeighbors>
__device__ double weight(const Data& data, int center, int assigned, double* displacement, double& length) {
  length=distance(data,center,assigned,displacement);
  if(useNeighbors && length>data.cutoff) {
    return 0;
  }
  return exp(assignmentScore(data.kappa,length)-data.maximum[assigned])/data.normalization[assigned];
}

/// One block for each assigned atom: the maximum score and the normalization
template<int threads, bool useNeighbors>
__global__ void assignmentKernel(Data data) {
  __shared__ double scratch[threads];
  const int assigned=blockIdx.x;
  const int thread=threadIdx.x;
  int begin, end;
  candidates<useNeighbors>(data,false,assigned,begin,end);
  double maximum=-INFINITY;
  for(int entry=begin+thread; entry<end; entry+=threads) {
    const int center=useNeighbors ? data.candidateCenters[entry] : entry;
    double displacement[3];
    const double length=distance(data,center,assigned,displacement);
    if(!isfinite(length) || length<=2.220446049250313e-16) {
      recordFailure(data,center,assigned,isfinite(length) ? zeroDistance : nonfiniteDistance);
    }
    if(!useNeighbors || length<=data.cutoff) {
      const double score=assignmentScore(data.kappa,length);
      if(!isfinite(score)) {
        recordFailure(data,center,assigned,nonfiniteScore);
      }
      maximum=fmax(maximum,score);
    }
  }
  maximum=reduce<threads>(maximum,true,scratch);
  if(useNeighbors && maximum==-INFINITY) {
    if(thread==0) {
      atomicMin(data.invalid,emptyList);
      // no weights for this atom (finishForward reports the error)
      data.maximum[assigned]=0;
      data.normalization[assigned]=INFINITY;
    }
    return;
  }
  double normalization=0;
  for(int entry=begin+thread; entry<end; entry+=threads) {
    const int center=useNeighbors ? data.candidateCenters[entry] : entry;
    double displacement[3];
    const double length=distance(data,center,assigned,displacement);
    if(!useNeighbors || length<=data.cutoff) {
      normalization+=exp(assignmentScore(data.kappa,length)-maximum);
    }
  }
  normalization=reduce<threads>(normalization,false,scratch);
  if(thread==0) {
    data.maximum[assigned]=maximum;
    data.normalization[assigned]=normalization;
  }
}

/// One block for each center: its occupancy, the sum of its weights
template<int threads, bool useNeighbors>
__global__ void occupancyKernel(Data data) {
  __shared__ double scratch[threads];
  const int center=blockIdx.x;
  int begin, end;
  candidates<useNeighbors>(data,true,center,begin,end);
  double occupancy=0;
  for(int entry=begin+threadIdx.x; entry<end; entry+=threads) {
    const int assigned=useNeighbors ? data.candidateAssigned[entry] : entry;
    double displacement[3];
    double length;
    const double w=weight<useNeighbors>(data,center,assigned,displacement,length);
    occupancy+=w;
    if(!useNeighbors && data.pairs) {
      data.pairs[assigned*data.numCenters+center]= {w,length,{displacement[0],displacement[1],displacement[2]}};
    }
  }
  occupancy=reduce<threads>(occupancy,false,scratch);
  if(threadIdx.x==0) {
    data.occupancy[center]=occupancy;
  }
}

template<bool useNeighbors>
__device__ double backwardWeight(const Data& data, int center, int assigned, double* displacement, double& length) {
  if(!useNeighbors && data.pairs) {
    const auto& pair=data.pairs[assigned*data.numCenters+center];
    length=pair.length;
    for(int axis=0; axis<3; ++axis) {
      displacement[axis]=pair.displacement[axis];
    }
    return pair.weight;
  }
  return weight<useNeighbors>(data,center,assigned,displacement,length);
}

/// The derivative of the assignment with respect to the position of the
/// assigned atom, for the pair; the center gets the opposite one
template<bool useNeighbors>
__device__ void pairGradient(const Data& data, int center, int assigned, double* gradient, double* displacement) {
  double length;
  const double w=backwardWeight<useNeighbors>(data,center,assigned,displacement,length);
  // w is 0 beyond the cutoff, and length is never 0 (checked by assignmentKernel)
  const double radial=-data.kappa*w*(data.sensitivity[center]-data.mean[assigned])/length;
  for(int axis=0; axis<3; ++axis) {
    gradient[axis]=radial*displacement[axis];
  }
}

/// One block for each assigned atom: the mean sensitivity, the derivatives of
/// the assigned atom and its contribution to the virial
template<int threads, bool useNeighbors>
__global__ void backwardAssignedKernel(Data data) {
  __shared__ double scratch[threads];
  const int assigned=blockIdx.x;
  const int thread=threadIdx.x;
  int begin, end;
  candidates<useNeighbors>(data,false,assigned,begin,end);
  double mean=0;
  for(int entry=begin+thread; entry<end; entry+=threads) {
    const int center=useNeighbors ? data.candidateCenters[entry] : entry;
    double displacement[3];
    double length;
    mean+=backwardWeight<useNeighbors>(data,center,assigned,displacement,length)*data.sensitivity[center];
  }
  mean=reduce<threads>(mean,false,scratch);
  if(thread==0) {
    data.mean[assigned]=mean;
  }
  double assignedDerivative[3]= {0,0,0};
  double virial[9]= {};
  for(int entry=begin+thread; entry<end; entry+=threads) {
    const int center=useNeighbors ? data.candidateCenters[entry] : entry;
    double displacement[3];
    double gradient[3];
    double length;
    const double w=backwardWeight<useNeighbors>(data,center,assigned,displacement,length);
    const double radial=-data.kappa*w*(data.sensitivity[center]-mean)/length;
    for(int axis=0; axis<3; ++axis) {
      gradient[axis]=radial*displacement[axis];
      assignedDerivative[axis]+=gradient[axis];
    }
    for(int axis=0; axis<3; ++axis) {
      for(int component=0; component<3; ++component) {
        virial[3*axis+component]-=gradient[axis]*displacement[component];
      }
    }
  }
  for(int axis=0; axis<3; ++axis) {
    const double value=reduce<threads>(assignedDerivative[axis],false,scratch);
    if(thread==0) {
      data.derivatives[3*(data.numCenters+assigned)+axis]=value;
    }
  }
  for(int component=0; component<9; ++component) {
    const double value=reduce<threads>(virial[component],false,scratch);
    if(thread==0) {
      data.virialPartials[component*data.numAssigned+assigned]=value;
    }
  }
}

/// One block for each center: its derivatives (after backwardAssignedKernel, for the means)
template<int threads, bool useNeighbors>
__global__ void backwardCenterKernel(Data data) {
  __shared__ double scratch[threads];
  const int center=blockIdx.x;
  int begin, end;
  candidates<useNeighbors>(data,true,center,begin,end);
  double derivative[3]= {0,0,0};
  for(int entry=begin+threadIdx.x; entry<end; entry+=threads) {
    const int assigned=useNeighbors ? data.candidateAssigned[entry] : entry;
    double displacement[3];
    double gradient[3];
    pairGradient<useNeighbors>(data,center,assigned,gradient,displacement);
    for(int axis=0; axis<3; ++axis) {
      derivative[axis]-=gradient[axis];
    }
  }
  for(int axis=0; axis<3; ++axis) {
    const double value=reduce<threads>(derivative[axis],false,scratch);
    if(threadIdx.x==0) {
      data.derivatives[3*center+axis]=value;
    }
  }
}

using DistanceRow = colvar::ReactiveVoronoiDistanceBackend::Row;

// A stripe spans whole warp cycles. For a pair in different stripes the
// earlier row computes both endpoints' contributions. The later row needs
// only the length (for its sensitivity) and its three gradient components.
constexpr int stripeWidth=384;
static_assert(stripeWidth%neighborThreads==0);
struct RowStripe {
  int begin, end;
  double4* pairs;
  double4* partials;
};

// Optional linear workspace. Avoid trading FP64 arithmetic for global memory
// traffic on devices with fast double precision, or for short selections.
class RowWorkspace {
#ifndef __HIP__
  std::unique_ptr<double4,decltype(&cudaFree)> storage_ {nullptr,cudaFree};
  bool failed_=false;
  size_t capacity_=0;
#endif
public:
  double4* acquire(size_t count) {
#ifndef __HIP__
    constexpr size_t maxBytes=256*1024*1024;
    constexpr size_t elementsPerRow=stripeWidth+neighborThreads;
    constexpr size_t chunk=1024;
    const size_t rows=(count+chunk-1)/chunk*chunk;
    if(failed_ || count<2048 || rows>maxBytes/(elementsPerRow*sizeof(double4))) {
      return nullptr;
    }
    if(rows>capacity_) {
      storage_.reset();
      capacity_=0;
      double4* buffer=nullptr;
      const auto status=cudaMalloc(&buffer,rows*elementsPerRow*sizeof(double4));
      if(status==cudaErrorMemoryAllocation) {
        // This optimization is optional. Clear the allocation failure and
        // keep using direct rows for the remaining lifetime of this backend.
        cudaGetLastError();
        failed_=true;
        return nullptr;
      }
      cudaCheck(status,"allocate distance stripe");
      storage_.reset(buffer);
      capacity_=rows;
    }
    return storage_.get();
#else
    return nullptr;
#endif
  }
  /// Frees the memory, that is not allocated again.
  /// Returns false if there was nothing to free.
  bool release() {
#ifndef __HIP__
    failed_=true;
    capacity_=0;
    if(storage_) {
      storage_.reset();
      return true;
    }
#endif
    return false;
  }
};

// Adjacent threads read adjacent later rows. Each thread carries one lane
// across stripes, in the same partner order as a direct row. Multiply the
// length here to retain the original fused multiply-add for the sensitivity.
__global__ void accumulateStripe(const unsigned* selection, const double* defects,
                                 int count, RowStripe stripe) {
  const int row=stripe.end+blockIdx.x*blockDim.x+threadIdx.x;
  if(row>=count) {
    return;
  }
  const int lane=blockIdx.y;
  const int index=lane*count+row;
  double4 sum=stripe.begin ? stripe.partials[index] : double4{};
  for(int i=lane; i<stripeWidth; i+=neighborThreads) {
    const double4 pair=stripe.pairs[i*count+row];
    sum.x-=pair.x*defects[selection[stripe.begin+i]];
    sum.y+=pair.y;
    sum.z+=pair.z;
    sum.w+=pair.w;
  }
  stripe.partials[index]=sum;
}

// Each warp owns one center. Only the first endpoint tallies the value and
// virial. Keep the input orientation even at a half-box tie. Direct rows and
// pairs within a stripe visit both endpoints without floating-point atomics.
template<bool reuse>
__global__ void distanceRowsKernel(Data data, const unsigned* selection, int firstSize,
                                   int count, const double* defects, DistanceRow* rows, RowStripe stripe) {
  const int start=reuse ? stripe.begin : 0;
  const int row=start+blockIdx.x;
  const unsigned center=selection[row];
  const bool within=(firstSize==count);
  const int begin=within || row>=firstSize ? 0 : firstSize;
  const int end=within || row<firstSize ? count : firstSize;
  DistanceRow sum{};
  if(reuse && start) {
    const double4 partial=stripe.partials[threadIdx.x*count+row];
    sum.sensitivity=partial.x;
    sum.gradient[0]=partial.y;
    sum.gradient[1]=partial.z;
    sum.gradient[2]=partial.w;
  }
  for(int other=begin+start+threadIdx.x; other<end; other+=blockDim.x) {
    if(other==row) {
      continue;
    }
    const bool first=row<other;
    const unsigned partner=selection[other];
    const unsigned i=first ? center : partner;
    const unsigned k=first ? partner : center;
    const bool save=reuse && other>=stripe.end;
    const int index=blockIdx.x*count+other;
    double displacement[3], squared=0;
    for(int axis=0; axis<3; ++axis) {
      double dx=data.positions[3*k+axis]-data.positions[3*i+axis];
      if(data.pbc) {
        dx=Tools::pbc(__dmul_rn(dx,data.inverseBox[axis]))*data.box[axis];
      }
      displacement[axis]=dx;
      squared+=dx*dx;
    }
    const double length=sqrt(squared);
    if(!isfinite(length) || length<=DBL_EPSILON) {
      atomicMin(data.invalid,0ULL);
      if(save) {
        stripe.pairs[index]=double4{};
      }
      continue;
    }
    sum.sensitivity-=length*defects[partner];
    const double factor=-defects[i]*defects[k]/length;
    double opposite[3];
    for(int a=0; a<3; ++a) {
      const double gradient=factor*displacement[a];
      opposite[a]=gradient;
      sum.gradient[a]+=first ? -gradient : gradient;
      if(first) {
        for(int b=0; b<3; ++b) {
          sum.virial[3*a+b]-=gradient*displacement[b];
        }
      }
    }
    if(save) {
      stripe.pairs[index]=make_double4(length,opposite[0],opposite[1],opposite[2]);
    }
    if(first) {
      sum.value-=length*defects[i]*defects[k];
    }
  }
  // The single-warp specialization needs no shared scratch memory.
  sum.value=reduce<neighborThreads>(sum.value,false,nullptr);
  sum.sensitivity=reduce<neighborThreads>(sum.sensitivity,false,nullptr);
  for(double& x : sum.gradient) {
    x=reduce<neighborThreads>(x,false,nullptr);
  }
  for(double& x : sum.virial) {
    x=reduce<neighborThreads>(x,false,nullptr);
  }
  if(threadIdx.x==0) {
    rows[row]=sum;
  }
}

class ReactiveVoronoiCuda final : public colvar::ReactiveVoronoiBackend,
  public colvar::ReactiveVoronoiDistanceBackend {
  /// Declared first, so that it is destroyed last: the destructor enters it, so
  /// that the buffers are freed on their GPU, and the GPU of the caller is given
  /// back only after that
  CUDAHELPERS::deviceGuard destructorGuard_;
  int device_=-1;
  int numCenters_=0;
  int numAssigned_=0;
  cudaStream_t stream_=nullptr;
  deviceBuffer<double> positions_;
  deviceBuffer<double> occupancy_;
  deviceBuffer<double> maximum_;
  deviceBuffer<double> normalization_;
  deviceBuffer<double> sensitivity_;
  deviceBuffer<double> mean_;
  // Preserve the complete index order, including changes in sparse active sets.
  std::vector<unsigned> uploadedSelection_;
  deviceBuffer<unsigned> distanceSelection_;
  deviceBuffer<DistanceRow> distanceRows_;
  RowWorkspace rowWorkspace_;
  bool reusePairs_=false;
#ifndef __HIP__
  std::unique_ptr<DensePair,decltype(&cudaFree)> densePairs_ {nullptr,cudaFree};
  bool checkedDensePairs_=false;
#endif
  deviceBuffer<double> derivatives_;
  pinnedBuffer<double> hostGradientAndVirial_;
  deviceBuffer<double> virialPartials_;
  deviceBuffer<unsigned long long> invalid_;
  // pinned host copies of occupancy and invalid, written by the queued forward pass
  // (a copy to pageable memory would wait for the kernel)
  pinnedBuffer<double> hostOccupancy_;
  pinnedBuffer<unsigned long long> hostInvalid_;
  // the candidate list of NLIST: the centers of each assigned atom
  deviceBuffer<int> offsets_;
  deviceBuffer<int> candidateCenters_;
  // and the same list by center, built on the host
  std::vector<int> hostCenterOffsets_;
  std::vector<int> hostCandidateAssigned_;
  deviceBuffer<int> centerOffsets_;
  deviceBuffer<int> candidateAssigned_;
  bool haveNeighbors_=false;
  unsigned long uploadedNeighborVersion_=0;
  // the parameters of the last forward pass, used also by backward
  Data data_;
  bool useNeighbors_=false;

  void allocate() {
    CUDAHELPERS::deviceGuard guard(device_);
#ifndef __HIP__
    // Both caches trade double-precision arithmetic for global memory traffic.
    int ratio=0;
    const auto status=cudaDeviceGetAttribute(&ratio,cudaDevAttrSingleToDoublePrecisionPerfRatio,device_);
    if(status==cudaErrorInvalidValue || status==cudaErrorNotSupported) {
      cudaGetLastError();
    } else {
      cudaCheck(status,"query FP32 to FP64 throughput ratio");
      reusePairs_=ratio>=32;
    }
#endif
    cudaCheck(cudaStreamCreateWithFlags(&stream_,cudaStreamNonBlocking),"cudaStreamCreateWithFlags");
    const size_t numAtoms=static_cast<size_t>(numCenters_)+numAssigned_;
    positions_.resize(3*numAtoms);
    occupancy_.resize(numCenters_);
    maximum_.resize(numAssigned_);
    normalization_.resize(numAssigned_);
    sensitivity_.resize(numCenters_);
    mean_.resize(numAssigned_);
    derivatives_.resize(3*numAtoms+9);
    virialPartials_.resize(9*static_cast<size_t>(numAssigned_));
    invalid_.resize(1);
    hostGradientAndVirial_.resize(3*numAtoms+9);
    hostOccupancy_.resize(numCenters_);
    hostInvalid_.resize(1);
  }

  // Calls resize, that allocates buffers that are necessary. If there is not
  // enough memory the optional caches are freed, and it is called again.
  template<class F>
  void withOptionalCaches(F&& resize) {
    try {
      resize();
      return;
    } catch(const CUDAHELPERS::outOfMemory&) {
      // the queued kernels can use the caches
      cudaCheck(cudaStreamSynchronize(stream_),"cudaStreamSynchronize");
      bool released=rowWorkspace_.release();
#ifndef __HIP__
      // the backward pass then computes the pairs again
      released=released || densePairs_;
      densePairs_.reset();
      checkedDensePairs_=true;
      data_.pairs=nullptr;
#endif
      if(!released) {
        throw;
      }
    }
    resize();
  }

  // queues the forward pass, finishForward waits for it
  void queueForward(const double* positions, const Pbc& box, bool pbc, double kappa) {
#ifndef __HIP__
    if(reusePairs_ && !useNeighbors_ && !checkedDensePairs_) {
      // Bound storage per context. Larger systems and low-memory devices
      // retain the direct evaluation without retrying on each step.
      constexpr size_t maxBytes=4*1024*1024;
      const size_t count=static_cast<size_t>(numCenters_)*numAssigned_;
      if(count<=maxBytes/sizeof(DensePair)) {
        DensePair* buffer=nullptr;
        const auto status=cudaMalloc(&buffer,count*sizeof(DensePair));
        if(status==cudaErrorMemoryAllocation) {
          cudaGetLastError();
        } else {
          cudaCheck(status,"allocate dense assignment scratch");
          densePairs_.reset(buffer);
        }
      }
      checkedDensePairs_=true;
    }
    data_.pairs=useNeighbors_ ? nullptr : densePairs_.get();
#endif
    data_.numCenters=numCenters_;
    data_.numAssigned=numAssigned_;
    data_.positions=positions_.data();
    data_.occupancy=occupancy_.data();
    data_.maximum=maximum_.data();
    data_.normalization=normalization_.data();
    data_.sensitivity=sensitivity_.data();
    data_.mean=mean_.data();
    data_.derivatives=derivatives_.data();
    data_.virialPartials=virialPartials_.data();
    data_.invalid=invalid_.data();
    data_.offsets=offsets_.data();
    data_.candidateCenters=candidateCenters_.data();
    data_.centerOffsets=centerOffsets_.data();
    data_.candidateAssigned=candidateAssigned_.data();
    data_.pbc=pbc;
    data_.kappa=kappa;
    for(int axis=0; axis<3; ++axis) {
      data_.box[axis]=box.getBox()(axis,axis);
      data_.inverseBox[axis]=box.getInvBox()(axis,axis);
    }
    const size_t numAtoms=static_cast<size_t>(numCenters_)+numAssigned_;
    cudaCheck(cudaMemcpyAsync(positions_.data(),positions,3*numAtoms*sizeof(double),
                              cudaMemcpyHostToDevice,stream_),"cudaMemcpyAsync");
    cudaCheck(cudaMemsetAsync(invalid_.data(),0xff,sizeof(unsigned long long),stream_),"cudaMemsetAsync");
    if(useNeighbors_) {
      assignmentKernel<neighborThreads,true><<<numAssigned_,neighborThreads,0,stream_>>>(data_);
      occupancyKernel<neighborThreads,true><<<numCenters_,neighborThreads,0,stream_>>>(data_);
    } else {
      assignmentKernel<denseThreads,false><<<numAssigned_,denseThreads,0,stream_>>>(data_);
      occupancyKernel<denseThreads,false><<<numCenters_,denseThreads,0,stream_>>>(data_);
    }
    cudaCheck(cudaGetLastError(),"forward kernels");
    cudaCheck(cudaMemcpyAsync(hostOccupancy_.data(),occupancy_.data(),numCenters_*sizeof(double),
                              cudaMemcpyDeviceToHost,stream_),"cudaMemcpyAsync");
    cudaCheck(cudaMemcpyAsync(hostInvalid_.data(),invalid_.data(),sizeof(unsigned long long),
                              cudaMemcpyDeviceToHost,stream_),"cudaMemcpyAsync");
  }

public:
  ReactiveVoronoiCuda(int centers, int assigned, int mdDevice):
    numCenters_(centers),
    numAssigned_(assigned) {
    if(centers<=0 || assigned<=0) {
      throw std::runtime_error("the GPU backend needs at least one CENTER and one ASSIGNED atom");
    }
    device_=CUDAHELPERS::chooseGPU(mdDevice).id;
    if(device_<0) {
      throw std::runtime_error("No CUDA device is available");
    }
    try {
      allocate();
    } catch(...) {
      // the members allocated so far are freed on their GPU (see destructorGuard_)
      destructorGuard_.enterNoThrow(device_);
      if(stream_) {
        cudaStreamDestroy(stream_);
      }
      throw;
    }
  }

  ~ReactiveVoronoiCuda() override {
    // Keep the correct device current until the member buffers are freed.
    destructorGuard_.enterNoThrow(device_);
    // wait for any pending work before releasing the resources
    cudaStreamSynchronize(stream_);
    cudaStreamDestroy(stream_);
  }

  ReactiveVoronoiCuda(const ReactiveVoronoiCuda&)=delete;
  ReactiveVoronoiCuda& operator=(const ReactiveVoronoiCuda&)=delete;

  int device() const override {
    return device_;
  }

  void forward(const double* positions, const Pbc& box, bool pbc, double kappa) override {
    CUDAHELPERS::deviceGuard guard(device_);
    useNeighbors_=false;
    queueForward(positions,box,pbc,kappa);
  }

  void forwardNeighbors(const double* positions, const Pbc& box, bool pbc, double kappa,
                        double cutoff, const std::vector<int>& offsets, const std::vector<int>& centers,
                        unsigned long version) override {
    CUDAHELPERS::deviceGuard guard(device_);
    if(!haveNeighbors_ || uploadedNeighborVersion_!=version) {
      plumed_assert(offsets.size()==static_cast<size_t>(numAssigned_)+1);
      haveNeighbors_=false;
      withOptionalCaches([&]() {
        offsets_.resize(offsets.size());
        centerOffsets_.resize(static_cast<size_t>(numCenters_)+1);
        // at least one element, so that the kernels never get a null list
        candidateCenters_.resize(std::max<size_t>(centers.size(),1));
        candidateAssigned_.resize(std::max<size_t>(centers.size(),1));
      });
      cudaCheck(cudaMemcpyAsync(offsets_.data(),offsets.data(),offsets.size()*sizeof(int),
                                cudaMemcpyHostToDevice,stream_),"cudaMemcpyAsync");
      if(!centers.empty()) {
        cudaCheck(cudaMemcpyAsync(candidateCenters_.data(),centers.data(),centers.size()*sizeof(int),
                                  cudaMemcpyHostToDevice,stream_),"cudaMemcpyAsync");
      }
      // the same list by center, with the assigned atoms in increasing order
      hostCenterOffsets_.assign(static_cast<size_t>(numCenters_)+1,0);
      for(const int center : centers) {
        plumed_assert(center>=0 && center<numCenters_);
        ++hostCenterOffsets_[center+1];
      }
      for(int center=0; center<numCenters_; ++center) {
        hostCenterOffsets_[center+1]+=hostCenterOffsets_[center];
      }
      hostCandidateAssigned_.resize(centers.size());
      std::vector<int> next(hostCenterOffsets_.begin(),hostCenterOffsets_.end()-1);
      for(int assigned=0; assigned<numAssigned_; ++assigned) {
        for(int entry=offsets[assigned]; entry<offsets[assigned+1]; ++entry) {
          hostCandidateAssigned_[next[centers[entry]]++]=assigned;
        }
      }
      cudaCheck(cudaMemcpyAsync(centerOffsets_.data(),hostCenterOffsets_.data(),hostCenterOffsets_.size()*sizeof(int),
                                cudaMemcpyHostToDevice,stream_),"cudaMemcpyAsync");
      if(!centers.empty()) {
        cudaCheck(cudaMemcpyAsync(candidateAssigned_.data(),hostCandidateAssigned_.data(),centers.size()*sizeof(int),
                                  cudaMemcpyHostToDevice,stream_),"cudaMemcpyAsync");
      }
      haveNeighbors_=true;
      uploadedNeighborVersion_=version;
    }
    useNeighbors_=true;
    data_.cutoff=cutoff;
    queueForward(positions,box,pbc,kappa);
  }

  void finishForward(double* occupancy) override {
    CUDAHELPERS::deviceGuard guard(device_);
    cudaCheck(cudaStreamSynchronize(stream_),"cudaStreamSynchronize");
    std::copy(hostOccupancy_.begin(),hostOccupancy_.end(),occupancy);
    const unsigned long long invalid=hostInvalid_[0];
    if(invalid==noFailure) {
      return;
    }
    if(invalid==emptyList) {
      throw std::runtime_error("an ASSIGNED atom has no CENTER inside the candidate list");
    }
    const auto pair=invalid/failureKinds;
    const char* reasons[]= {"non-finite CENTER-ASSIGNED distance", "zero or near-zero CENTER-ASSIGNED distance",
                            "non-finite KAPPA times CENTER-ASSIGNED distance"
                           };
    throw colvar::ReactiveVoronoiBackend::InvalidPair(pair/numAssigned_,pair%numAssigned_,
        reasons[invalid%failureKinds]);
  }

  void distanceRows(const std::vector<unsigned>& selection, unsigned firstSize,
                    const std::vector<double>& defects, std::vector<DistanceRow>& rows) override {
    CUDAHELPERS::deviceGuard guard(device_);
    rows.resize(selection.size());
    const bool selectionChanged=uploadedSelection_!=selection;
    if(selectionChanged) {
      // Growing the device buffer can discard the previous selection.
      uploadedSelection_.clear();
    }
    withOptionalCaches([&]() {
      distanceRows_.resize(selection.size());
      distanceSelection_.resize(selection.size());
    });
    if(selectionChanged) {
      cudaCheck(cudaMemcpyAsync(distanceSelection_.data(),selection.data(),selection.size()*sizeof(unsigned),
                                cudaMemcpyHostToDevice,stream_),"copy distance groups");
    }
    // The backward pass uploads its own sensitivity before it reads this buffer.
    cudaCheck(cudaMemcpyAsync(sensitivity_.data(),defects.data(),defects.size()*sizeof(double),
                              cudaMemcpyHostToDevice,stream_),"copy defects");
    const int count=selection.size();
    double4* buffer=reusePairs_ && firstSize==selection.size() ? rowWorkspace_.acquire(selection.size()) : nullptr;
    if(buffer) {
      for(int start=0; start<count; start+=stripeWidth) {
        const int end=std::min(count,start+stripeWidth);
        RowStripe stripe{start,end,buffer,buffer+stripeWidth*count};
        distanceRowsKernel<true><<<end-start,neighborThreads,0,stream_>>>(
          data_,distanceSelection_.data(),firstSize,count,sensitivity_.data(),distanceRows_.data(),stripe);
        cudaCheck(cudaGetLastError(),"striped distance rows kernel");
        if(end<count) {
          const dim3 grid((count-end+denseThreads-1)/denseThreads,neighborThreads);
          accumulateStripe<<<grid,denseThreads,0,stream_>>>(distanceSelection_.data(),sensitivity_.data(),count,stripe);
          cudaCheck(cudaGetLastError(),"accumulate distance stripe");
        }
      }
    } else {
      distanceRowsKernel<false><<<count,neighborThreads,0,stream_>>>(
        data_,distanceSelection_.data(),firstSize,count,sensitivity_.data(),distanceRows_.data(),RowStripe{});
      cudaCheck(cudaGetLastError(),"distance rows kernel");
    }
    cudaCheck(cudaMemcpyAsync(rows.data(),distanceRows_.data(),rows.size()*sizeof(DistanceRow),
                              cudaMemcpyDeviceToHost,stream_),"copy distance rows");
    cudaCheck(cudaMemcpyAsync(hostInvalid_.data(),invalid_.data(),sizeof(unsigned long long),
                              cudaMemcpyDeviceToHost,stream_),"copy distance status");
    cudaCheck(cudaStreamSynchronize(stream_),"cudaStreamSynchronize");
    if(selectionChanged) {
      uploadedSelection_=selection;
    }
    if(hostInvalid_[0]!=noFailure) {
      throw std::runtime_error("a GROUP1-GROUP2 center distance is zero or non-finite");
    }
  }

  void backward(const double* sensitivity, double* derivatives, double* virial) override {
    CUDAHELPERS::deviceGuard guard(device_);
    const size_t numAtoms=static_cast<size_t>(numCenters_)+numAssigned_;
    cudaCheck(cudaMemcpyAsync(sensitivity_.data(),sensitivity,numCenters_*sizeof(double),
                              cudaMemcpyHostToDevice,stream_),"cudaMemcpyAsync");
    // every derivative and component of the virial is written by the kernels
    if(useNeighbors_) {
      backwardAssignedKernel<neighborThreads,true><<<numAssigned_,neighborThreads,0,stream_>>>(data_);
      backwardCenterKernel<neighborThreads,true><<<numCenters_,neighborThreads,0,stream_>>>(data_);
    } else {
      backwardAssignedKernel<denseThreads,false><<<numAssigned_,denseThreads,0,stream_>>>(data_);
      backwardCenterKernel<denseThreads,false><<<numCenters_,denseThreads,0,stream_>>>(data_);
    }
    // Both outputs finish on the same stream. Stage one contiguous transfer so
    // that pageable output arrays do not force separate host waits.
    const size_t nderiv=3*numAtoms;
    CUDAHELPERS::reducePartials<double><<<9,CUDAHELPERS::reducePartialsThreads,0,stream_>>>(
      virialPartials_.data(),numAssigned_,derivatives_.data()+nderiv);
    cudaCheck(cudaGetLastError(),"backward kernels");
    cudaCheck(cudaMemcpyAsync(hostGradientAndVirial_.data(),derivatives_.data(),(nderiv+9)*sizeof(double),
                              cudaMemcpyDeviceToHost,stream_),"copy derivatives and virial");
    cudaCheck(cudaStreamSynchronize(stream_),"cudaStreamSynchronize");
    std::copy_n(hostGradientAndVirial_.data(),nderiv,derivatives);
    std::copy_n(hostGradientAndVirial_.data()+nderiv,9,virial);
  }
};

colvar::ReactiveVoronoiBackendRegistration<ReactiveVoronoiCuda> registration("CUDA");

} // namespace
} // namespace gpu_voronoi
} // namespace PLMD
