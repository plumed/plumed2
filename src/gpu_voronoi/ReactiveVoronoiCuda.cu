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
#include "colvar/ReactiveVoronoiCertificateEvents.h"
#include "core/GpuDevice.h"
#include "tools/OpenMP.h"
#include "tools/Pbc.h"
#include "tools/Tools.h"
#include "gpu_cuda_hip/cudaHelpers.cuh"
#include <algorithm>
#include <climits>
#include <exception>
#include <cfloat>
#include <cmath>
#include <stdexcept>
#include <utility>
#include <vector>
#include <array>
#include <map>
#include <memory>
#include <unordered_map>
#include <numeric>
#include <sstream>
#include <cstring>
#include <type_traits>
#include <chrono>

namespace PLMD {
namespace gpu_voronoi {
namespace {

using CUDAHELPERS::cudaCheck;
using CUDAHELPERS::deviceBuffer;
using CUDAHELPERS::pinnedBuffer;
using CUDAHELPERS::warpMask;

// Inclusive host wall time: nested stages must not be added to their parent.
// These counters do not add CUDA synchronization or change kernel scheduling.
class HostWallTimer {
  double& total_;
  std::chrono::steady_clock::time_point start_=std::chrono::steady_clock::now();
public:
  explicit HostWallTimer(double& total): total_(total) {}
  ~HostWallTimer() {
    total_+=std::chrono::duration<double>(std::chrono::steady_clock::now()-start_).count();
  }
};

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

// Grid y indexes independent sensitivity rows. Only the immutable
// assignment is shared. The lane order of each reduction is unchanged.
__device__ void selectBackwardRow(Data& data) {
  data.sensitivity+=blockIdx.y*data.numCenters;
  data.mean+=blockIdx.y*data.numAssigned;
  data.derivatives+=blockIdx.y*3*(data.numCenters+data.numAssigned);
  data.virialPartials+=blockIdx.y*9*data.numAssigned;
}

/// One block for each assigned atom: the mean sensitivity, the derivatives of
/// the assigned atom and its contribution to the virial
template<int threads, bool useNeighbors, bool batch=false>
__global__ void backwardAssignedKernel(Data data) {
  if(batch) {
    selectBackwardRow(data);
  }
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
template<int threads, bool useNeighbors, bool batch=false>
__global__ void backwardCenterKernel(Data data) {
  if(batch) {
    selectBackwardRow(data);
  }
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
  int ratio_=-1;
  size_t capacity_=0;
#endif
public:
  double4* acquire(int device, size_t count) {
#ifndef __HIP__
    constexpr size_t maxBytes=256*1024*1024;
    constexpr size_t elementsPerRow=stripeWidth+neighborThreads;
    constexpr size_t chunk=1024;
    const size_t rows=(count+chunk-1)/chunk*chunk;
    if(count<2048 || rows>maxBytes/(elementsPerRow*sizeof(double4))) {
      return nullptr;
    }
    if(ratio_<0) {
      const auto status=cudaDeviceGetAttribute(&ratio_,cudaDevAttrSingleToDoublePrecisionPerfRatio,device);
      if(status==cudaErrorInvalidValue || status==cudaErrorNotSupported) {
        // A runtime without this device attribute can still evaluate direct rows.
        cudaGetLastError();
        ratio_=0;
      } else {
        cudaCheck(status,"query FP32 to FP64 throughput ratio");
      }
    }
    if(ratio_<32) {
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
        ratio_=0;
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
template<bool chord, bool reuse=false, bool readout=false>
__global__ void distanceRowsKernel(Data data, const unsigned* selection, int firstSize,
                                   int count, const double* defects, DistanceRow* rows, double epsilon,
                                   RowStripe stripe) {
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
  // Readout needs only the upper triangle. Skip whole warp cycles so
  // every contribution still reaches the same lane, in the same order.
  const int skip=readout && within ? row/neighborThreads*neighborThreads : 0;
  for(int other=begin+start+skip+threadIdx.x; other<end; other+=blockDim.x) {
    if(other==row || (readout && other<row)) {
      continue;
    }
    const bool first=row<other;
    const unsigned partner=selection[other];
    const unsigned i=first ? center : partner;
    const unsigned k=first ? partner : center;
    const bool save=reuse && other>=stripe.end;
    const int index=blockIdx.x*count+other;
    if constexpr(chord) {
      // In an orthorhombic box the chord on an axis is L sin(pi s)/pi.
      // Its derivative is cos(pi s). At fixed fractional coordinates only
      // the three diagonal strains change the cell-vector lengths.
      constexpr double pi=3.14159265358979323846;
      double arc[3], cosine[3], squared=0;
      for(int axis=0; axis<3; ++axis) {
        const double dx=data.positions[3*k+axis]-data.positions[3*i+axis];
        const double s=__dmul_rn(dx,data.inverseBox[axis]);
        double sine;
        sincos(pi*(s-nearbyint(s)),&sine,&cosine[axis]);
        arc[axis]=data.box[axis]*sine/pi;
        squared+=arc[axis]*arc[axis];
      }
      const double norm=sqrt(squared+epsilon*epsilon);
      const double length=squared/(norm+epsilon);
      const double product=defects[i]*defects[k];
      if(first) {
        sum.value-=product*length;
      }
      if constexpr(readout) {
        continue;
      }
      double opposite[3];
      sum.sensitivity-=length*defects[partner];
      for(int axis=0; axis<3; ++axis) {
        const double scaled=product*arc[axis]/norm;
        const double gradient=scaled*cosine[axis];
        opposite[axis]=-gradient;
        sum.gradient[axis]+=first ? gradient : -gradient;
        if(first) {
          sum.virial[4*axis]+=scaled*arc[axis];
        }
      }
      if(save) {
        stripe.pairs[index]=make_double4(length,opposite[0],opposite[1],opposite[2]);
      }
      continue;
    }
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
    // Keep the differentiated path in its original order. Moving the
    // value product ahead of the sensitivity can change FP64 contraction.
    if constexpr(!readout) {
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
    }
    if(first) {
      sum.value-=length*defects[i]*defects[k];
    }
  }
  // The single-warp specialization needs no shared scratch memory.
  sum.value=reduce<neighborThreads>(sum.value,false,nullptr);
  if constexpr(readout) {
    if(threadIdx.x==0) {
      data.derivatives[row]=sum.value;
    }
    return;
  }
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

class ReactiveVoronoiCuda : public colvar::ReactiveVoronoiAccumulatingBackend,
  public colvar::ReactiveVoronoiReadoutBackend, public colvar::ReactiveVoronoiBatchBackend {
protected:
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
  std::unique_ptr<double,decltype(&cudaFree)> batch_ {nullptr,cudaFree};
#ifndef __HIP__
  int batchCapacity_=-1;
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
  double finishSeconds_=0.0;
  double distanceSeconds_=0.0;
  double backwardSeconds_=0.0;

  void allocate() {
    CUDAHELPERS::deviceGuard guard(device_);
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

  void finishBackward(size_t nderiv, double* virial) {
    // Both outputs finish on the same stream. Stage one contiguous transfer so
    // that pageable output arrays do not force separate host waits.
    CUDAHELPERS::reducePartials<double><<<9,CUDAHELPERS::reducePartialsThreads,0,stream_>>>(
      virialPartials_.data(),numAssigned_,derivatives_.data()+nderiv);
    cudaCheck(cudaGetLastError(),"backward kernels");
    cudaCheck(cudaMemcpyAsync(hostGradientAndVirial_.data(),derivatives_.data(),(nderiv+9)*sizeof(double),
                              cudaMemcpyDeviceToHost,stream_),"copy derivatives and virial");
    cudaCheck(cudaStreamSynchronize(stream_),"cudaStreamSynchronize");
    std::copy_n(hostGradientAndVirial_.data()+nderiv,9,virial);
  }

  // queues the forward pass, finishForward waits for it
  void queueForward(const double* positions, const Pbc& box, bool pbc, double kappa) {
#ifndef __HIP__
    if(!useNeighbors_ && !checkedDensePairs_) {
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
      offsets_.resize(offsets.size());
      // at least one element, so that the kernels never get a null list
      candidateCenters_.resize(std::max<size_t>(centers.size(),1));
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
      centerOffsets_.resize(hostCenterOffsets_.size());
      candidateAssigned_.resize(std::max<size_t>(centers.size(),1));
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
    HostWallTimer timer(finishSeconds_);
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
    evaluateRows<false>(selection,firstSize,defects,0.0,rows);
  }

  void chordRows(const std::vector<unsigned>& selection, unsigned firstSize,
                 const std::vector<double>& defects, double epsilon, std::vector<DistanceRow>& rows) override {
    evaluateRows<true>(selection,firstSize,defects,epsilon,rows);
  }

  bool uploadPairs(const std::vector<unsigned>& selection, const std::vector<double>& defects) {
    const bool selectionChanged=uploadedSelection_!=selection;
    if(selectionChanged) {
      // Growing the device buffer can discard the previous selection.
      uploadedSelection_.clear();
      distanceSelection_.resize(selection.size());
      cudaCheck(cudaMemcpyAsync(distanceSelection_.data(),selection.data(),selection.size()*sizeof(unsigned),
                                cudaMemcpyHostToDevice,stream_),"copy distance groups");
    }
    // The backward pass uploads its own sensitivity before it reads this buffer.
    cudaCheck(cudaMemcpyAsync(sensitivity_.data(),defects.data(),defects.size()*sizeof(double),
                              cudaMemcpyHostToDevice,stream_),"copy defects");
    return selectionChanged;
  }

  void finishPairs(const std::vector<unsigned>& selection, bool selectionChanged) {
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

  double distanceValue(const std::vector<unsigned>& selection, unsigned firstSize,
                       const std::vector<double>& defects, double epsilon) override {
    HostWallTimer timer(distanceSeconds_);
    CUDAHELPERS::deviceGuard guard(device_);
    const bool changed=uploadPairs(selection,defects);
    // The gradient staging arrays are idle between synchronous contractions.
    // Each has space for at least one scalar per selected center. A later
    // backward pass writes every gradient it consumes, including shared CVs.
    if(epsilon>0.0) {
      distanceRowsKernel<true,false,true><<<firstSize,neighborThreads,0,stream_>>>(
        data_,distanceSelection_.data(),firstSize,selection.size(),sensitivity_.data(),nullptr,epsilon,RowStripe{});
    } else {
      distanceRowsKernel<false,false,true><<<firstSize,neighborThreads,0,stream_>>>(
        data_,distanceSelection_.data(),firstSize,selection.size(),sensitivity_.data(),nullptr,epsilon,RowStripe{});
    }
    cudaCheck(cudaGetLastError(),"distance readout kernel");
    double* values=hostGradientAndVirial_.data();
    cudaCheck(cudaMemcpyAsync(values,derivatives_.data(),firstSize*sizeof(double),
                              cudaMemcpyDeviceToHost,stream_),"copy distance values");
    finishPairs(selection,changed);
    return std::accumulate(values,values+firstSize,0.0);
  }

  template<bool chord>
  void evaluateRows(const std::vector<unsigned>& selection, unsigned firstSize,
                    const std::vector<double>& defects, double epsilon, std::vector<DistanceRow>& rows) {
    HostWallTimer timer(distanceSeconds_);
    CUDAHELPERS::deviceGuard guard(device_);
    distanceRows_.resize(selection.size());
    rows.resize(selection.size());
    const bool changed=uploadPairs(selection,defects);
    const int count=selection.size();
    double4* buffer=firstSize==selection.size() ? rowWorkspace_.acquire(device_,selection.size()) : nullptr;
    if(buffer) {
      for(int start=0; start<count; start+=stripeWidth) {
        const int end=std::min(count,start+stripeWidth);
        RowStripe stripe{start,end,buffer,buffer+stripeWidth*count};
        distanceRowsKernel<chord,true><<<end-start,neighborThreads,0,stream_>>>(
          data_,distanceSelection_.data(),firstSize,count,sensitivity_.data(),distanceRows_.data(),epsilon,stripe);
        cudaCheck(cudaGetLastError(),"striped distance rows kernel");
        if(end<count) {
          const dim3 grid((count-end+denseThreads-1)/denseThreads,neighborThreads);
          accumulateStripe<<<grid,denseThreads,0,stream_>>>(distanceSelection_.data(),sensitivity_.data(),count,stripe);
          cudaCheck(cudaGetLastError(),"accumulate distance stripe");
        }
      }
    } else {
      distanceRowsKernel<chord><<<count,neighborThreads,0,stream_>>>(
        data_,distanceSelection_.data(),firstSize,count,sensitivity_.data(),distanceRows_.data(),epsilon,RowStripe{});
      cudaCheck(cudaGetLastError(),"distance rows kernel");
    }
    cudaCheck(cudaMemcpyAsync(rows.data(),distanceRows_.data(),rows.size()*sizeof(DistanceRow),
                              cudaMemcpyDeviceToHost,stream_),"copy distance rows");
    finishPairs(selection,changed);
  }

  unsigned batchCapacity() override {
#ifdef __HIP__
    return 0;
#else
    if(!data_.pairs) {
      return 0;
    }
    if(batchCapacity_<0) {
      // Restrict batching to cached dense assignments. Bound the extra
      // workspace even if the input requests many derivatives.
      constexpr size_t maxBytes=4*1024*1024;
      const size_t row=4*static_cast<size_t>(numCenters_)+13*static_cast<size_t>(numAssigned_)+9;
      batchCapacity_=std::min<size_t>(8,maxBytes/(row*sizeof(double)));
      if(batchCapacity_>1) {
        CUDAHELPERS::deviceGuard guard(device_);
        double* buffer=nullptr;
        const auto status=cudaMalloc(&buffer,batchCapacity_*row*sizeof(double));
        if(status==cudaErrorMemoryAllocation) {
          cudaGetLastError();
          batchCapacity_=0;
        } else {
          cudaCheck(status,"allocate assignment derivative rows");
          batch_.reset(buffer);
        }
      }
    }
    return batchCapacity_;
#endif
  }

  void backwardBatch(unsigned rows, const double* sensitivities, double* output) override {
    plumed_assert(rows>=2 && rows<=batchCapacity());
    CUDAHELPERS::deviceGuard guard(device_);
    Data d=data_;
    const size_t centers=rows*numCenters_;
    const size_t assigned=rows*numAssigned_;
    const size_t nderiv=3*(centers+assigned);
    d.sensitivity=batch_.get();
    d.mean=batch_.get()+centers;
    d.virialPartials=d.mean+assigned;
    d.derivatives=d.virialPartials+9*assigned;
    cudaCheck(cudaMemcpyAsync(batch_.get(),sensitivities,centers*sizeof(double),
                              cudaMemcpyHostToDevice,stream_),"copy sensitivity rows");
    backwardAssignedKernel<denseThreads,false,true><<<dim3(numAssigned_,rows),denseThreads,0,stream_>>>(d);
    backwardCenterKernel<denseThreads,false,true><<<dim3(numCenters_,rows),denseThreads,0,stream_>>>(d);
    CUDAHELPERS::reducePartials<double><<<9*rows,CUDAHELPERS::reducePartialsThreads,0,stream_>>>(
      d.virialPartials,numAssigned_,d.derivatives+nderiv);
    cudaCheck(cudaGetLastError(),"batched backward kernels");
    cudaCheck(cudaMemcpyAsync(output,d.derivatives,(nderiv+9*rows)*sizeof(double),
                              cudaMemcpyDeviceToHost,stream_),"copy derivative rows");
    cudaCheck(cudaStreamSynchronize(stream_),"cudaStreamSynchronize");
  }

  void backward(const double* sensitivity, double* derivatives, double* virial) final {
    std::fill_n(derivatives,3*(static_cast<size_t>(numCenters_)+numAssigned_),0.0);
    contract(sensitivity,virial,[&](size_t atom,const double* gradient) {
      std::copy_n(gradient,3,derivatives+3*atom);
    });
  }

  void addAtomGradients(const double* sensitivity, std::vector<Vector>& gradients,
                        double* virial) final {
    if(gradients.size()!=static_cast<size_t>(numCenters_)+numAssigned_) {
      throw std::invalid_argument("invalid reactive Voronoi gradient size");
    }
    contract(sensitivity,virial,[&](size_t atom,const double* gradient) {
      for(unsigned k=0; k<3; ++k) {
        gradients[atom][k]+=gradient[k];
      }
    });
  }

private:
  // A null map means dense output. Sparse maps are valid until the next
  // forward pass and are shared across all contractions of this assignment.
  template<class Apply>
  void contract(const double* sensitivity, double* virial, Apply apply) {
    const unsigned* slots=nullptr;
    if(!computeGradients(sensitivity,virial,slots)) {
      std::fill_n(virial,9,0.0);
      return;
    }
    const size_t atoms=static_cast<size_t>(numCenters_)+numAssigned_;
    for(size_t atom=0; atom<atoms; ++atom) {
      if(!slots || slots[atom]) {
        const size_t row=slots ? slots[atom]-1 : atom;
        apply(atom,hostGradientAndVirial_.data()+3*row);
      }
    }
  }

  virtual bool computeGradients(const double* sensitivity, double* virial, const unsigned*&) {
    CUDAHELPERS::deviceGuard guard(device_);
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
    finishBackward(3*(static_cast<size_t>(numCenters_)+numAssigned_),virial);
    return true;
  }
};


// Exact Entmax15 kernels reuse the device, stream, buffers and distance convention
// of the original backend. Integer topology is built only at certificate epochs.
struct EntmaxData {
  Data base;
  const int* workColumns=nullptr;
  int workCount=0;
  bool events=false;
  bool scatter=false;
  const int* centerEntries=nullptr;
  const int* ownerEntry=nullptr;
  const double* margin=nullptr;
  const double* separation=nullptr;
  const double* movement=nullptr;
  const int* blockOffsets=nullptr;
  const int* blockColumns=nullptr;
  const int* columnBlock=nullptr;
  const double* blockMargin=nullptr;
  const double* blockSeparation=nullptr;
  int* blockAccepted=nullptr;
  double maxCenterMovement=0, guard=0;
  double* weights=nullptr;
  double* scores=nullptr;
  int* support=nullptr;
  int* supportCount=nullptr;
  double* pairDerivatives=nullptr;
  // One-based output slots for atoms with assignment derivatives. The
  // trailing element counts packed rows. Allocation order never affects a
  // sum: each atom writes its own gradient and virials keep the dense order.
  unsigned* active=nullptr;
  // entmaxOccupancy appends the active centers after the assigned atoms.
  // Number this suffix backwards to index a compact sensitivity vector.
  __device__ double sensitivity(int center) const {
    const unsigned total=active[base.numCenters+base.numAssigned];
    return base.sensitivity[total-active[center]];
  }
  __device__ void allocateSlot(int atom) const {
    active[atom]=1+atomicAdd(active+base.numCenters+base.numAssigned,1u);
  }
};

// Device monitor reduces per-atom displacement and coordinate scale. Only block
// summaries return to the host, where epoch topology is still rebuilt exactly.
// No atom can skip its displacement check; an expired global event stays expired.
__global__ void entmaxMonitor(Data d, const double* reference, bool haveReference,
                              double* movement, double* summary) {
  __shared__ double partial[4][128];
  const int lane=threadIdx.x, atom=blockIdx.x*blockDim.x+lane;
  double scale=0, squared=0, bad=0;
  if(atom<d.numCenters+d.numAssigned) {
    for(int k=0; k<3; ++k) {
      const double value=d.positions[3*atom+k];
      if(!isfinite(value)) {
        bad=1;
      }
      scale=fmax(scale,fabs(value));
      if(haveReference) {
        double dx=value-reference[3*atom+k];
        if(d.pbc) {
          dx=Tools::pbc(__dmul_rn(dx,d.inverseBox[k]))*d.box[k];
        }
        squared+=dx*dx;
      }
    }
    movement[atom]=sqrt(squared);
  }
  const double motion=sqrt(squared);
  partial[0][lane]=atom<d.numCenters ? motion : 0;
  partial[1][lane]=atom>=d.numCenters ? motion : 0;
  partial[2][lane]=scale;
  partial[3][lane]=bad;
  __syncthreads();
  for(int stride=64; stride; stride/=2) {
    if(lane<stride) {
      for(int k=0; k<4; ++k) {
        partial[k][lane]=fmax(partial[k][lane],partial[k][lane+stride]);
      }
    }
    __syncthreads();
  }
  if(!lane) {
    for(int k=0; k<4; ++k) {
      summary[4*blockIdx.x+k]=partial[k][0];
    }
  }
}

__global__ void entmaxBlocks(EntmaxData d, int blocks) {
  const int b=blockIdx.x*blockDim.x+threadIdx.x;
  if(b>=blocks) {
    return;
  }
  double movement=0;
  for(int p=d.blockOffsets[b]; p<d.blockOffsets[b+1]; ++p) {
    movement=fmax(movement,d.movement[d.base.numCenters+d.blockColumns[p]]);
  }
  const double bound=d.maxCenterMovement+movement;
  d.blockAccepted[b]=d.blockMargin[b]>2*bound+d.guard &&
                     d.blockSeparation[b]>bound+d.guard+DBL_EPSILON;
}

__global__ void entmaxInitializeOwners(EntmaxData d) {
  const int a=blockIdx.x*blockDim.x+threadIdx.x;
  if(a<d.base.numAssigned) {
    d.weights[d.ownerEntry[a]]=1;
    d.supportCount[a]=0;
  }
}

__global__ void entmaxColumns(EntmaxData d) {
  if(d.scatter && threadIdx.x) {
    return;
  }
  const int work=d.scatter ? blockIdx.x : blockIdx.x*blockDim.x+threadIdx.x;
  if(work>=d.workCount) {
    return;
  }
  const int a=d.events ? d.workColumns[work] : work;
  const Data& data=d.base;
  const int begin=data.offsets[a], end=data.offsets[a+1];
  d.supportCount[a]=0;
  const double motion=d.maxCenterMovement+d.movement[data.numCenters+a];
  const int block=d.events ? -1 : d.columnBlock[a];
  // Expiry of the conservative global event budget can still pass the
  // tighter current per-column certificate, as in the CPU fallback.
  if((block>=0 && d.blockAccepted[block]) ||
      (d.margin[a]>2*motion+d.guard && d.separation[a]>motion+d.guard+DBL_EPSILON)) {
    d.weights[d.ownerEntry[a]]=1;
    return;
  }
  double maximum=-INFINITY;
  for(int p=begin; p<end; ++p) {
    const int c=data.candidateCenters[p];
    d.weights[p]=0;
    double dx[3];
    const double r=distance(data,c,a,dx);
    if(!isfinite(r) || r<=DBL_EPSILON) {
      recordFailure(data,c,a,isfinite(r) ? zeroDistance : nonfiniteDistance);
      return;
    }
    d.scores[p]=assignmentScore(data.kappa,r);
    if(!isfinite(d.scores[p])) {
      recordFailure(data,c,a,nonfiniteScore);
      return;
    }
    maximum=fmax(maximum,d.scores[p]);
  }
  int count=0;
  for(int p=begin; p<end; ++p) {
    if(d.scores[p]-maximum>-2) {
      d.support[begin+count++]=p;
    }
  }
  if(count==1) {
    d.weights[d.support[begin]]=1;
    return;
  }
  double lower=-2, upper=0;
  for(int iteration=0; iteration<64; ++iteration) {
    const double threshold=.5*(lower+upper);
    double total=0;
    for(int q=0; q<count; ++q) {
      const double root=fmax(0.,.5*(d.scores[d.support[begin+q]]-maximum-threshold));
      total+=root*root;
    }
    if(total>1) {
      lower=threshold;
    } else {
      upper=threshold;
    }
  }
  const double threshold=.5*(lower+upper);
  int active=0;
  for(int q=0; q<count; ++q) {
    const int p=d.support[begin+q];
    const double root=fmax(0.,.5*(d.scores[p]-maximum-threshold));
    d.weights[p]=root*root;
    if(root>0) {
      d.support[begin+active++]=p;
    }
  }
  d.supportCount[a]=active;
  if(active>1) {
    d.allocateSlot(data.numCenters+a);
    for(int q=0; q<active; ++q) {
      atomicExch(d.active+data.candidateCenters[d.support[begin+q]],1u);
    }
  }
}

__global__ void entmaxOccupancy(EntmaxData d) {
  if(d.scatter && threadIdx.x) {
    return;
  }
  const int c=d.scatter ? blockIdx.x : blockIdx.x*blockDim.x+threadIdx.x;
  if(c>=d.base.numCenters) {
    return;
  }
  double sum=0;
  for(int q=d.base.centerOffsets[c]; q<d.base.centerOffsets[c+1]; ++q) {
    sum+=d.weights[d.centerEntries[q]];
  }
  d.base.occupancy[c]=sum;
  // All columns have finished marking centers. Assign each one exactly once.
  if(d.active[c]) {
    d.allocateSlot(c);
  }
}

// Candidate IDs fit in int, but three components per pair can exceed INT_MAX.
__host__ __device__ constexpr size_t pairDerivativeIndex(int pair, int axis) {
  return 3*static_cast<size_t>(pair)+axis;
}

// Check the first overflowing triple and the last legal pair without allocating it.
static_assert(pairDerivativeIndex(INT_MAX/3,2)==3ULL*(INT_MAX/3)+2);
static_assert(pairDerivativeIndex(INT_MAX-1,2)==3ULL*INT_MAX-1);

__global__ void entmaxBackwardAssigned(EntmaxData d) {
  if(d.scatter && threadIdx.x) {
    return;
  }
  const int a=d.scatter ? blockIdx.x : blockIdx.x*blockDim.x+threadIdx.x;
  if(a>=d.base.numAssigned) {
    return;
  }
  const Data& data=d.base;
  // A singleton has no slot or sensitivity. Preserve the dense virial
  // reduction order even when this atom was active in the preceding frame.
  if(!d.active[data.numCenters+a]) {
    for(int i=0; i<9; ++i) {
      data.virialPartials[i*data.numAssigned+a]=0;
    }
    return;
  }
  const int begin=data.offsets[a], count=d.supportCount[a];
  double rootSum=0, weighted=0;
  for(int q=0; q<count; ++q) {
    const int p=d.support[begin+q];
    const double root=sqrt(d.weights[p]);
    rootSum+=root;
    weighted+=root*d.sensitivity(data.candidateCenters[p]);
  }
  const double mean=count ? weighted/rootSum : 0;
  double force[3]= {},virial[9]= {};
  for(int q=0; q<count; ++q) {
    const int p=d.support[begin+q], c=data.candidateCenters[p];
    double dx[3];
    const double length=distance(data,c,a,dx);
    const double radial=-data.kappa*sqrt(d.weights[p])*(d.sensitivity(c)-mean)/length;
    for(int i=0; i<3; ++i) {
      const double gradient=radial*dx[i];
      d.pairDerivatives[pairDerivativeIndex(p,i)]=gradient;
      force[i]+=gradient;
      for(int j=0; j<3; ++j) {
        virial[3*i+j]-=gradient*dx[j];
      }
    }
  }
  const unsigned slot=d.active[data.numCenters+a];
  for(int i=0; i<3; ++i) {
    data.derivatives[3*static_cast<size_t>(slot-1)+i]=force[i];
  }
  for(int i=0; i<9; ++i) {
    data.virialPartials[i*data.numAssigned+a]=virial[i];
  }
}

__global__ void entmaxBackwardCenters(EntmaxData d) {
  if(d.scatter && threadIdx.x) {
    return;
  }
  const int c=d.scatter ? blockIdx.x : blockIdx.x*blockDim.x+threadIdx.x;
  if(c>=d.base.numCenters) {
    return;
  }
  const unsigned slot=d.active[c];
  if(!slot) {
    return;
  }
  double gradient[3]= {};
  for(int q=d.base.centerOffsets[c]; q<d.base.centerOffsets[c+1]; ++q) {
    const int p=d.centerEntries[q];
    for(int i=0; i<3; ++i) {
      gradient[i]-=d.pairDerivatives[pairDerivativeIndex(p,i)];
    }
  }
  for(int i=0; i<3; ++i) {
    d.base.derivatives[3*static_cast<size_t>(slot-1)+i]=gradient[i];
  }
}

class ReactiveVoronoiEntmaxCuda final : public ReactiveVoronoiCuda,
  public colvar::ReactiveVoronoiExactSupportBackend {
  using Cell=std::array<long long,3>;
  struct Hash {
    size_t operator()(const Cell& c) const {
      size_t h=0;
      for(const auto v:c) {
        h^=std::hash<long long> {}(v)+0x9e3779b9U+(h<<6)+(h>>2);
      }
      return h;
    }
  };
  std::vector<double> referencePositions_,movementHost_;
  std::array<double,3> referenceBox_{};
  bool referencePbc_=false;
  double referenceKappa_=0,referenceSkin_=0,referenceRadius_=0,referenceBlock_=0,referenceGuard_=0;
  deviceBuffer<double> weights_,scores_,pairDerivatives_,movement_;
  deviceBuffer<double> deviceReference_,monitorSummary_;
  pinnedBuffer<double> hostMonitorSummary_;
  bool useDeviceMonitor_=false;
  deviceBuffer<int> support_,supportCount_,blockAccepted_;
  deviceBuffer<char> topology_;
  pinnedBuffer<char> hostTopology_;
  std::array<size_t,12> topologyOffsets_{};
  deviceBuffer<unsigned> active_;
  pinnedBuffer<unsigned> hostActive_;
  std::vector<unsigned> activeCenters_;
  EntmaxData entmax_{};
  size_t pairs_=0;
  int blocks_=0;
  unsigned long epochs_=0, localColumns_=0, fullColumns_=0;
  unsigned long forwardCalls_=0;
  double forwardSeconds_=0.0, epochSeconds_=0.0, monitorSeconds_=0.0, eventSeconds_=0.0;
  bool useEvents_=false;
  bool clearPairDerivatives_=true;
  colvar::ReactiveVoronoiCertificateEvents events_;
  deviceBuffer<int> workColumns_;
  pinnedBuffer<int> hostWorkColumns_;

  double hostDistance(const double* x, int i, const double* y, int j) const {
    double r2=0;
    for(int k=0; k<3; ++k) {
      double dx=y[3*j+k]-x[3*i+k];
      if(data_.pbc) {
        dx=Tools::pbc(dx*data_.inverseBox[k])*data_.box[k];
      }
      r2+=dx*dx;
    }
    return std::sqrt(r2);
  }

  void rebuild(const double* x, double skin, double radius, double blockLength, double guard, double scale) {
    HostWallTimer timer(epochSeconds_);
    const int nc=numCenters_,na=numAssigned_;
    const bool local=radius>0;
    std::array<long long,3> counts{{1,1,1}};
    std::array<double,3> widths{{radius,radius,radius}};
    if(local && data_.pbc) {
      for(int k=0; k<3; ++k) {
        counts[k]=static_cast<long long>(std::max(1.,std::min(1000000.,std::floor(data_.box[k]/radius))));
        widths[k]=data_.box[k]/counts[k];
      }
    }
    const auto locate=[&](int atom) {
      Cell c{};
      for(int k=0; k<3; ++k) {
        double z=x[3*atom+k];
        if(data_.pbc) {
          z-=data_.box[k]*std::floor(z/data_.box[k]);
        }
        const double v=std::floor(z/widths[k]);
        if(!std::isfinite(v) || std::abs(v)>1e12) {
          throw std::runtime_error("Entmax spatial index exceeds supported coordinate range");
        }
        c[k]=static_cast<long long>(v);
        if(data_.pbc) {
          c[k]=std::max(0LL,std::min(counts[k]-1,c[k]));
        }
      }
      return c;
    };
    // A center outside the radius of the entire query cell cannot affect
    // any local certificate. On a periodic axis the nearest image of the
    // cell midpoint minimizes the distance to the interval. Keep ties and
    // borderline cases. Failed certificates still inspect every center.
    // Preserve diagnostics for overflowing distances or scores, including
    // centers the broad phase could otherwise skip. Four times the monitored
    // coordinate scale bounds every separation (2*sqrt(3) in 3D).
    const bool screen=scale<std::sqrt(DBL_MAX)/4 && data_.kappa<DBL_MAX/(4*scale);
    const auto outside=[&](int center,const Cell& home) {
      double lower2=0;
      for(int k=0; k<3; ++k) {
        double dx=x[3*center+k]-(home[k]+0.5)*widths[k];
        if(data_.pbc) {
          dx-=std::round(dx*data_.inverseBox[k])*data_.box[k];
        }
        const double gap=std::max(0.,std::abs(dx)-0.5*widths[k]);
        lower2+=gap*gap;
      }
      return std::isfinite(lower2) && lower2>(radius+guard)*(radius+guard);
    };
    std::unordered_map<Cell,std::vector<int>,Hash> cells;
    if(local) {
      cells.reserve(nc);
      for(int c=0; c<nc; ++c) {
        cells[locate(c)].push_back(c);
      }
    }
    // Assigned atoms in the same cell share the sorted broad-phase query.
    // Cache only this epoch's topology, never current distances or weights.
    std::unordered_map<Cell,std::vector<int>,Hash> neighborhoods;
    neighborhoods.reserve(std::min(nc,na));
    std::vector<int> offsets(na+1),centers,owners(na),byColumn(useEvents_ ? 0 : na,-1);
    std::vector<double> margins(na),separations(na);
    // Batches bound concurrent column storage even when the radius certificate
    // falls back to all centers. Only independent per-column geometry runs in parallel.
    struct Column {
      std::vector<int> candidates;
      std::exception_ptr error;
      int owner=0;
      double first=0, second=0;
      bool local=false;
    };
    const unsigned nt=OpenMP::getNumThreads();
    constexpr int maxBatchColumns=512;
    constexpr int targetEntries=4*1024*1024;
    const int batchSize=std::min(na,std::max(1,std::min(maxBatchColumns,targetEntries/std::max(1,nc))));
    std::vector<Column> rows(batchSize);
    for(int lo=0; lo<na;) {
      const int count=std::min(batchSize,na-lo);
      for(int column=0; column<count; ++column) {
        auto& row=rows[column];
        row.error=nullptr;
        auto& candidates=row.candidates;
        candidates.clear();
        const int a=lo+column;
        try {
          if(local) {
            const auto home=locate(nc+a);
            const auto cached=neighborhoods.find(home);
            if(cached!=neighborhoods.end()) {
              candidates=cached->second;
            } else {
              // Enumerate each adjacent cell once, even with one or two cells
              // along a periodic axis. Only the final sorted atom order matters.
              Cell last{{1,1,1}};
              if(data_.pbc) {
                for(int k=0; k<3; ++k) {
                  last[k]=std::min(1LL,counts[k]-2);
                }
              }
              const auto adjacent=[&](int axis,int offset) {
                const auto h=home[axis]+offset;
                return data_.pbc ? (h+counts[axis])%counts[axis] : h;
              };
              for(int i=-1; i<=last[0]; ++i) {
                for(int j=-1; j<=last[1]; ++j) {
                  for(int k=-1; k<=last[2]; ++k) {
                    Cell cell{{adjacent(0,i),adjacent(1,j),adjacent(2,k)}};
                    const auto found=cells.find(cell);
                    if(found!=cells.end()) {
                      for(int c:found->second) {
                        if(!screen || !outside(c,home)) {
                          candidates.push_back(c);
                        }
                      }
                    }
                  }
                }
              }
              std::sort(candidates.begin(),candidates.end());
              neighborhoods.emplace(home,candidates);
            }
          }
        } catch(...) {
          row.error=std::current_exception();
        }
      }
      OpenMP::parallelFor(count,nt,[&](std::size_t k) {
        auto& row=rows[k];
        if(row.error) {
          return;
        }
        const int a=lo+static_cast<int>(k);
        try {
          auto& candidates=row.candidates;
          std::vector<double> candidateDistances;
          double first=INFINITY,second=INFINITY;
          int owner=0;
          const auto inspect=[&]() {
            first=second=INFINITY;
            candidateDistances.clear();
            candidateDistances.reserve(candidates.size());
            for(const int c:candidates) {
              const double r=hostDistance(x,c,x,nc+a);
              candidateDistances.push_back(r);
              if(!std::isfinite(r) || r<=DBL_EPSILON || !std::isfinite(data_.kappa*r)) {
                throw colvar::ReactiveVoronoiBackend::InvalidPair(c,a,"invalid Entmax epoch separation or score");
              }
              if(r<first) {
                second=first;
                first=r;
                owner=c;
              } else {
                second=std::min(second,r);
              }
            }
          };
          inspect();
          // Omitted centers are at least radius away at the epoch. Relative motion
          // can reduce an omitted-vs-nearest distance gap by at most 4*skin.
          row.local=local && first+2/data_.kappa+4*skin+guard<radius;
          if(row.local) {
            second=std::min(second,radius);
          } else {
            candidates.resize(nc);
            std::iota(candidates.begin(),candidates.end(),0);
            inspect();
          }
          if(local) {
            // Each distance can change by 2*skin before the epoch expires.
            // A gap above 2/kappa + 4*skin excludes this site throughout
            // the epoch, even if finding the nearest site took a full scan.
            const double limit=first+2/data_.kappa+4*skin+guard;
            size_t kept=0;
            for(size_t p=0; p<candidates.size(); ++p) {
              if(candidateDistances[p]<=limit) {
                candidates[kept++]=candidates[p];
              }
            }
            candidates.resize(kept);
          }
          row.owner=owner;
          row.first=first;
          row.second=second;
        } catch(...) {
          row.error=std::current_exception();
        }
      });
      // Preserve published column order, tie breaking, and the first failing pair.
      for(int k=0; k<count; ++k) {
        const int a=lo+k;
        const auto& row=rows[k];
        if(row.error) {
          std::rethrow_exception(row.error);
        }
        if(row.local) {
          ++localColumns_;
        } else {
          ++fullColumns_;
        }
        if(centers.size()+row.candidates.size()>static_cast<size_t>(INT_MAX)) {
          throw std::runtime_error("Entmax candidate topology exceeds signed-int capacity");
        }
        const int start=centers.size();
        owners[a]=start+std::distance(row.candidates.begin(),std::lower_bound(row.candidates.begin(),row.candidates.end(),row.owner));
        centers.insert(centers.end(),row.candidates.begin(),row.candidates.end());
        offsets[a+1]=centers.size();
        margins[a]=skin>0 ? row.second-row.first-2/data_.kappa : -INFINITY;
        separations[a]=row.first;
      }
      lo+=count;
    }
    std::vector<int> centerOffsets(nc+1),entries(centers.size());
    for(const int c:centers) {
      ++centerOffsets[c+1];
    }
    std::partial_sum(centerOffsets.begin(),centerOffsets.end(),centerOffsets.begin());
    auto cursor=centerOffsets;
    for(size_t p=0; p<centers.size(); ++p) {
      entries[cursor[centers[p]]++]=p;
    }
    std::map<std::array<double,3>,std::vector<unsigned>> bins;
    if(blockLength>0) {
      for(int a=0; a<na; ++a) {
        std::array<double,3> cell;
        for(int k=0; k<3; ++k) {
          double z=x[3*(nc+a)+k];
          if(data_.pbc) {
            z-=data_.box[k]*std::floor(z/data_.box[k]);
          }
          cell[k]=std::floor(z/blockLength);
          if(!std::isfinite(cell[k])) {
            throw std::runtime_error("Entmax block length is too small");
          }
        }
        bins[cell].push_back(a);
      }
    }
    std::vector<int> bo{0},bc;
    std::vector<double> bm,bs;
    // Events use host groups only. Device block tests are mutually exclusive.
    std::vector<std::vector<unsigned>> groups;
    if(useEvents_) {
      groups.reserve(bins.size());
    }
    for(auto& item:bins) {
      if(useEvents_) {
        groups.push_back(std::move(item.second));
        continue;
      }
      double m=INFINITY,s=INFINITY;
      for(const int a:item.second) {
        byColumn[a]=bm.size();
        bc.push_back(a);
        m=std::min(m,margins[a]);
        s=std::min(s,separations[a]);
      }
      bo.push_back(bc.size());
      bm.push_back(m);
      bs.push_back(s);
    }
    if(useEvents_) {
      events_.reset(margins,separations,groups,guard);
    }
    // One pinned transfer for all epoch topology, rather than a series of
    // small pageable transfers. The offsets preserve alignment for int/double.
    struct Field {
      const void* data;
      size_t bytes;
    };
    const auto field=[](const auto& values) {
      return Field{values.data(),values.size()*sizeof(values[0])};
    };
    const std::array<Field,12> fields{{
        field(offsets),field(centers),field(centerOffsets),field(entries),
        field(owners),field(margins),field(separations),field(byColumn),
        field(bo),field(bc),field(bm),field(bs)
      }};
    constexpr size_t alignment=alignof(double);
    static_assert(alignment%alignof(int)==0);
    size_t bytes=0;
    for(size_t i=0; i<fields.size(); ++i) {
      topologyOffsets_[i]=bytes;
      bytes+=std::max<size_t>(1,(fields[i].bytes+alignment-1)/alignment)*alignment;
    }
    // A cancelled launch may still read the pinned epoch staging buffer.
    cudaCheck(cudaStreamSynchronize(stream_),"retire previous Entmax epoch");
    topology_.resize(bytes);
    hostTopology_.resize(bytes);
    for(size_t i=0; i<fields.size(); ++i) {
      const size_t end=i+1<fields.size() ? topologyOffsets_[i+1] : bytes;
      char* dest=hostTopology_.data()+topologyOffsets_[i];
      if(fields[i].bytes) {
        std::memcpy(dest,fields[i].data,fields[i].bytes);
      }
      std::memset(dest+fields[i].bytes,0,end-topologyOffsets_[i]-fields[i].bytes);
    }
    cudaCheck(cudaMemcpyAsync(topology_.data(),hostTopology_.data(),bytes,
                              cudaMemcpyHostToDevice,stream_),"upload packed Entmax topology");
    blocks_=bins.size();
    blockAccepted_.resize(std::max<size_t>(1,bm.size()));
    pairs_=centers.size();
    weights_.resize(pairs_);
    scores_.resize(pairs_);
    support_.resize(pairs_);
    pairDerivatives_.resize(3*pairs_);
    referencePositions_.assign(x,x+3*(nc+na));
    for(int k=0; k<3; ++k) {
      referenceBox_[k]=data_.box[k];
    }
    referencePbc_=data_.pbc;
    referenceKappa_=data_.kappa;
    referenceSkin_=skin;
    referenceRadius_=radius;
    referenceBlock_=blockLength;
    ++epochs_;
  }

public:
  ReactiveVoronoiEntmaxCuda(int centers,int assigned,int device):
    ReactiveVoronoiCuda(centers,assigned,device) {
    CUDAHELPERS::deviceGuard guard(device_);
    movement_.resize(centers+assigned);
    deviceReference_.resize(3*(centers+assigned));
    monitorSummary_.resize(4*((centers+assigned+127)/128));
    hostMonitorSummary_.resize(4*((centers+assigned+127)/128));
    supportCount_.resize(assigned);
    active_.resize(static_cast<size_t>(centers)+assigned+1);
    hostActive_.resize(active_.size());
    workColumns_.resize(assigned);
    hostWorkColumns_.resize(assigned);
  }
  ~ReactiveVoronoiEntmaxCuda() override {
    // Derived device buffers are destroyed before the base destructor runs.
    destructorGuard_.enterNoThrow(device_);
    cudaStreamSynchronize(stream_);
  }
  std::string statistics() const override {
    std::ostringstream out;
    out<<"epochs="<<epochs_<<" local_columns="<<localColumns_
       <<" full_columns="<<fullColumns_<<" last_candidate_pairs="<<pairs_
       <<" last_blocks="<<blocks_<<" displacement_events="<<events_.expired()
       <<"; host epoch topology; displacement monitor="<<(useDeviceMonitor_ ? "CUDA" : "CPU")
       <<"; forward_calls="<<forwardCalls_<<" forward_seconds="<<forwardSeconds_
       <<" epoch_seconds="<<epochSeconds_<<" monitor_seconds="<<monitorSeconds_
       <<" finish_seconds="<<finishSeconds_<<" event_seconds="<<eventSeconds_<<" distance_seconds="<<distanceSeconds_
       <<" backward_seconds="<<backwardSeconds_;
    return out.str();
  }
  void finishForward(double* occupancy) override {
    ReactiveVoronoiCuda::finishForward(occupancy);
    // Preserve center order for every distance reduction sharing this frame.
    activeCenters_.clear();
    for(int c=0; c<numCenters_; ++c) {
      if(hostActive_[c]) {
        activeCenters_.push_back(c);
      }
    }
  }
  void activeCenters(std::vector<unsigned>& active) const override {
    active=activeCenters_;
  }
  void forwardEntmax(const double* x,const Pbc& box,bool pbc,double kappa,
                     double skin,double radius,double blockLength,bool events,bool deviceMonitor) override {
    HostWallTimer timer(forwardSeconds_);
    ++forwardCalls_;
    CUDAHELPERS::deviceGuard deviceGuard(device_);
    const int atoms=numCenters_+numAssigned_;
    data_.numCenters=numCenters_;
    data_.numAssigned=numAssigned_;
    data_.pbc=pbc;
    data_.kappa=kappa;
    double scale=std::max(1.,1/kappa);
    bool reset=skin==0 || referencePositions_.empty() || referencePbc_!=pbc ||
               referenceKappa_!=kappa || referenceSkin_!=skin || referenceRadius_!=radius ||
               referenceBlock_!=blockLength || useEvents_!=events || useDeviceMonitor_!=deviceMonitor;
    useDeviceMonitor_=deviceMonitor;
    useEvents_=events;
    for(int k=0; k<3; ++k) {
      data_.box[k]=box.getBox()(k,k);
      data_.inverseBox[k]=box.getInvBox()(k,k);
      reset=reset || (pbc && referenceBox_[k]!=data_.box[k]);
      if(pbc) {
        scale=std::max(scale,data_.box[k]);
      }
    }
    double maxCenter=0.,maxAssigned=0.;
    const auto monitorStart=std::chrono::steady_clock::now();
    if(deviceMonitor) {
      data_.positions=positions_.data();
      cudaCheck(cudaMemcpyAsync(positions_.data(),x,3*atoms*sizeof(double),cudaMemcpyHostToDevice,stream_),"Entmax monitored positions");
      const int monitorBlocks=(atoms+127)/128;
      entmaxMonitor<<<monitorBlocks,128,0,stream_>>>(data_,deviceReference_.data(),!reset,movement_.data(),monitorSummary_.data());
      cudaCheck(cudaGetLastError(),"Entmax monitor kernel");
      cudaCheck(cudaMemcpyAsync(hostMonitorSummary_.data(),monitorSummary_.data(),4*monitorBlocks*sizeof(double),cudaMemcpyDeviceToHost,stream_),"Entmax monitor summary");
      cudaCheck(cudaStreamSynchronize(stream_),"wait Entmax monitor");
      for(int b=0; b<monitorBlocks; ++b) {
        maxCenter=std::max(maxCenter,hostMonitorSummary_[4*b]);
        maxAssigned=std::max(maxAssigned,hostMonitorSummary_[4*b+1]);
        scale=std::max(scale,hostMonitorSummary_[4*b+2]);
        if(hostMonitorSummary_[4*b+3]) {
          throw std::runtime_error("Entmax encountered non-finite coordinates");
        }
      }
    } else {
      for(int i=0; i<3*atoms; ++i) {
        if(!std::isfinite(x[i])) {
          throw std::runtime_error("Entmax encountered non-finite coordinates");
        }
        scale=std::max(scale,std::abs(x[i]));
      }
      movementHost_.assign(atoms,0.);
      if(!reset) {
        for(int i=0; i<atoms; ++i) {
          const double motion=hostDistance(referencePositions_.data(),i,x,i);
          movementHost_[i]=motion;
          double& bound=i<numCenters_ ? maxCenter : maxAssigned;
          bound=std::max(bound,motion);
        }
      }
    }
    monitorSeconds_+=std::chrono::duration<double>(std::chrono::steady_clock::now()-monitorStart).count();
    const double numericalGuard=128*DBL_EPSILON*scale;
    // Each distance changes by at most maxCenter+maxAssigned. The
    // 4*skin gap covers twice this sum. Beyond the per-atom skin, reuse
    // the epoch only if the combined bound still fits with a guard.
    if(std::max(maxCenter,maxAssigned)>skin &&
        !(maxCenter+maxAssigned+referenceGuard_<2*skin)) {
      reset=true;
    }
    reset=reset || numericalGuard>referenceGuard_;
    if(reset) {
      referenceGuard_=256*DBL_EPSILON*std::max(scale,skin);
      rebuild(x,skin,radius,blockLength,referenceGuard_,scale);
      if(deviceMonitor) {
        cudaCheck(cudaMemcpyAsync(deviceReference_.data(),positions_.data(),3*atoms*sizeof(double),cudaMemcpyDeviceToDevice,stream_),"Entmax reference positions");
        cudaCheck(cudaMemsetAsync(movement_.data(),0,atoms*sizeof(double),stream_),"reset Entmax device movement");
      } else {
        std::fill(movementHost_.begin(),movementHost_.end(),0.);
      }
      maxCenter=0.;
      maxAssigned=0.;
    }
    // A few densely packed blocks leave almost all SMs idle on small systems.
    // Distribute independent columns/rows across single-warp blocks there;
    // larger systems use packed threads for throughput.
    entmax_.scatter=numAssigned_<4096;
    entmax_.events=events;
    entmax_.workCount=numAssigned_;
    if(events) {
      HostWallTimer eventTimer(eventSeconds_);
      const bool changed=events_.advance(std::max(maxCenter,maxAssigned));
      entmax_.workCount=events_.active().size();
      if((changed || reset) && entmax_.workCount) {
        cudaCheck(cudaStreamSynchronize(stream_),"retire previous Entmax event upload");
        std::copy(events_.active().begin(),events_.active().end(),hostWorkColumns_.begin());
        cudaCheck(cudaMemcpyAsync(workColumns_.data(),hostWorkColumns_.data(),
                                  entmax_.workCount*sizeof(int),cudaMemcpyHostToDevice,stream_),"upload expired Entmax columns");
      }
      entmax_.workColumns=workColumns_.data();
    }
    data_.positions=positions_.data();
    data_.occupancy=occupancy_.data();
    data_.sensitivity=sensitivity_.data();
    data_.derivatives=derivatives_.data();
    data_.virialPartials=virialPartials_.data();
    data_.invalid=invalid_.data();
    // Epoch fields are byte copies of typed arrays at aligned offsets.
    const auto fieldData=[&](unsigned field) -> const void* {
      return topology_.data()+topologyOffsets_[field];
    };
    const auto ints=[&](unsigned field) {
      return static_cast<const int*>(fieldData(field));
    };
    const auto doubles=[&](unsigned field) {
      return static_cast<const double*>(fieldData(field));
    };
    data_.offsets=ints(0);
    data_.candidateCenters=ints(1);
    data_.centerOffsets=ints(2);
    entmax_.base=data_;
    entmax_.centerEntries=ints(3);
    entmax_.ownerEntry=ints(4);
    entmax_.margin=doubles(5);
    entmax_.separation=doubles(6);
    entmax_.movement=movement_.data();
    entmax_.blockOffsets=ints(8);
    entmax_.blockColumns=ints(9);
    entmax_.columnBlock=ints(7);
    entmax_.blockMargin=doubles(10);
    entmax_.blockSeparation=doubles(11);
    entmax_.blockAccepted=blockAccepted_.data();
    entmax_.maxCenterMovement=maxCenter;
    entmax_.guard=referenceGuard_;
    entmax_.weights=weights_.data();
    entmax_.scores=scores_.data();
    entmax_.support=support_.data();
    entmax_.supportCount=supportCount_.data();
    entmax_.pairDerivatives=pairDerivatives_.data();
    clearPairDerivatives_=true;
    entmax_.active=active_.data();
    if(!deviceMonitor) {
      cudaCheck(cudaMemcpyAsync(positions_.data(),x,3*atoms*sizeof(double),cudaMemcpyHostToDevice,stream_),"Entmax positions");
      cudaCheck(cudaMemcpyAsync(movement_.data(),movementHost_.data(),atoms*sizeof(double),cudaMemcpyHostToDevice,stream_),"Entmax movement");
    }
    cudaCheck(cudaMemsetAsync(active_.data(),0,active_.size()*sizeof(unsigned),stream_),"clear Entmax derivative support");
    cudaCheck(cudaMemsetAsync(weights_.data(),0,pairs_*sizeof(double),stream_),"clear Entmax weights");
    cudaCheck(cudaMemsetAsync(invalid_.data(),0xff,sizeof(unsigned long long),stream_),"clear Entmax error");
    if(events) {
      entmaxInitializeOwners<<<(numAssigned_+127)/128,128,0,stream_>>>(entmax_);
    } else if(blocks_) {
      entmaxBlocks<<<(blocks_+127)/128,128,0,stream_>>>(entmax_,blocks_);
    }
    if(entmax_.workCount) {
      entmaxColumns<<<entmax_.scatter ? entmax_.workCount : (entmax_.workCount+127)/128,entmax_.scatter ? 32 : 128,0,stream_>>>(entmax_);
    }
    entmaxOccupancy<<<entmax_.scatter ? numCenters_ : (numCenters_+127)/128,entmax_.scatter ? 32 : 128,0,stream_>>>(entmax_);
    cudaCheck(cudaGetLastError(),"Entmax forward kernels");
    cudaCheck(cudaMemcpyAsync(hostOccupancy_.data(),occupancy_.data(),numCenters_*sizeof(double),cudaMemcpyDeviceToHost,stream_),"Entmax occupancy");
    cudaCheck(cudaMemcpyAsync(hostActive_.data(),active_.data(),active_.size()*sizeof(unsigned),cudaMemcpyDeviceToHost,stream_),"Entmax derivative support");
    cudaCheck(cudaMemcpyAsync(hostInvalid_.data(),invalid_.data(),sizeof(unsigned long long),cudaMemcpyDeviceToHost,stream_),"Entmax error");
  }

private:
  bool computeGradients(const double* sensitivity, double* virial, const unsigned*& slots) override {
    HostWallTimer timer(backwardSeconds_);
    // A singleton column has zero Jacobian. If every multi-support site
    // has zero sensitivity, the entire assignment contraction vanishes.
    bool needsBackward=false;
    const unsigned total=hostActive_[numCenters_+numAssigned_];
    // The upload precedes any gradient download on this stream. Reuse
    // its pinned buffer, whose previous result was consumed synchronously.
    double* packed=hostGradientAndVirial_.data();
    for(const unsigned c: activeCenters_) {
      packed[total-hostActive_[c]]=sensitivity[c];
      needsBackward|=sensitivity[c]!=0.0;
    }
    if(!needsBackward) {
      return false;
    }
    CUDAHELPERS::deviceGuard guard(device_);
    cudaCheck(cudaMemcpyAsync(sensitivity_.data(),packed,activeCenters_.size()*sizeof(double),
                              cudaMemcpyHostToDevice,stream_),"Entmax sensitivities");
    // All consumers of this forward pass use the same support. Each
    // contraction overwrites every supported entry, even for zero sensitivity.
    if(clearPairDerivatives_) {
      cudaCheck(cudaMemsetAsync(pairDerivatives_.data(),0,3*pairs_*sizeof(double),stream_),"clear Entmax pair derivatives");
      clearPairDerivatives_=false;
    }
    entmaxBackwardAssigned<<<entmax_.scatter ? numAssigned_ : (numAssigned_+127)/128,entmax_.scatter ? 32 : 128,0,stream_>>>(entmax_);
    entmaxBackwardCenters<<<entmax_.scatter ? numCenters_ : (numCenters_+127)/128,entmax_.scatter ? 32 : 128,0,stream_>>>(entmax_);
    slots=hostActive_.data();
    finishBackward(3*static_cast<size_t>(slots[numCenters_+numAssigned_]),virial);
    return true;
  }
};

colvar::ReactiveVoronoiBackendRegistration<ReactiveVoronoiEntmaxCuda> entmaxRegistration("CUDA_ENTMAX15");

colvar::ReactiveVoronoiBackendRegistration<ReactiveVoronoiCuda> registration("CUDA");

} // namespace
} // namespace gpu_voronoi
} // namespace PLMD
