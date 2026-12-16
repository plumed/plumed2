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
+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++ */
#include "colvar/ReactiveVoronoiGroup.h"
#include "gpu_cuda_hip/cudaHelpers.cuh"
#include <stdexcept>
#include <cmath>

namespace PLMD {
namespace gpu_voronoi {
namespace {
using namespace colvar::group_monitor;
using CUDAHELPERS::cudaCheck;
using CUDAHELPERS::deviceBuffer;

struct Box {
  double length[3];
};

// Store the first three coefficients of two generating polynomials.
// z weighs distinct sets. q sums squared group-pattern masses. Independent
// blocks have disjoint groups so both polynomials multiply on a merge.
struct Poly {
  double one,two,three;
  __device__ void append(double w) {
    three+=two*w;
    two+=one*w;
    one+=w;
  }
  __device__ void merge(Poly b) {
    three+=b.three+one*b.two+two*b.one;
    two+=b.two+one*b.one;
    one+=b.one;
  }
};
struct Moments {
  Poly z,q;
  __device__ void merge(Moments b) {
    z.merge(b.z);
    q.merge(b.q);
  }
};
constexpr int lanes=256;

// One query per block. Group-sorted offsets keep all terms of a group on
// one lane. No subset enumeration, floating atomics or pair-gradient matrix.
__global__ void groupRows(Settings s,Box box,const int* off,const double* direction,
                          const double* xyz,Row* out,double* mass) {
  __shared__ double r[1024],logs[lanes];
  __shared__ Moments poly[lanes];
  __shared__ int invalid;
  const int t=threadIdx.x,h=blockIdx.x;
  const double* x=xyz+3*(s.centers+h);
  if(!t) {
    invalid=0;
  }
  __syncthreads();
  double closest=INFINITY;
  for(int i=t; i<s.centers; i+=lanes) {
    double norm=0;
    for(int k=0; k<3; k++) {
      const double u=imageComponent(xyz[3*i+k]-x[k],box.length[k]);
      norm+=u*u;
    }
    r[i]=sqrt(norm);
    if(!(r[i]>0 && isfinite(r[i]*s.kappa))) {
      atomicExch(&invalid,1);
    }
    closest=fmin(closest,r[i]);
  }
  logs[t]=closest;
  __syncthreads();
  if(invalid) {
    if(t<s.groups) {
      mass[static_cast<size_t>(h)*s.groups+t]=0;
    }
    if(!t)
      out[h]= {0,-1,0,0,0,0,0,0};
    return;
  }
  for(int stride=lanes/2; stride; stride/=2) {
    if(t<stride) {
      logs[t]=fmin(logs[t],logs[t+stride]);
    }
    __syncthreads();
  }
  closest=logs[0];
  __syncthreads();
  Poly z{};
  if(t<s.groups) {
    for(int i=off[t]; i<off[t+1]; i++) {
      z.append(exp(-s.kappa*(r[i]-closest)));
    }
    if(!(z.one>1e-280)) {
      atomicExch(&invalid,1);
    }
    logs[t]=log(z.one);
  }
  poly[t]= {z,{z.one*z.one,z.two*z.two,z.three*z.three}};
  __syncthreads();
  for(int stride=lanes/2; stride; stride/=2) {
    if(t<stride) {
      poly[t].merge(poly[t+stride]);
    }
    __syncthreads();
  }
  Row result{};
  if(!t) {
    const auto a=poly[0];
    const double p=s.order==1 ? a.z.one : (s.order==2 ? a.z.two : a.z.three);
    const double q=s.order==1 ? a.q.one : (s.order==2 ? a.q.two : a.q.three);
    if(invalid || !(p>1e-135)) {
      invalid=1;
      out[h]= {0,-1,0,0,0,0,0,0};
    } else {
      summarize(logs,s.groups,result);
      result.between=s.order==1 ? result.sharing : fmax(0.,1-q/(p*p));
    }
  }
  __syncthreads();
  if(invalid) {
    if(t<s.groups) {
      mass[static_cast<size_t>(h)*s.groups+t]=0;
    }
    return;
  }
  if(t<s.groups) {
    mass[static_cast<size_t>(h)*s.groups+t]=logs[t];
  }
  if(s.contacts()) {
    double total=1;
    // All lanes see the same donor list. Only the active partner sites
    // need angular geometry. Thread zero contracts one mass per group.
    __syncthreads();
    for(int i=0; i<s.centers; i++) {
      if(r[i]>=s.donor.off) {
        continue;
      }
      double value=0;
      if(t<s.groups && (i<off[t] || i>=off[t+1])) {
        for(int j=off[t]; j<off[t+1]; j++) {
          if(r[j]>=s.partner.off) {
            continue;
          }
          double dot=0;
          for(int k=0; k<3; k++) {
            const double u=imageComponent(xyz[3*i+k]-x[k],box.length[k])/r[i];
            const double v=imageComponent(xyz[3*j+k]-x[k],box.length[k])/r[j];
            dot+=u*v;
          }
          value+=s.partner.value(r[j])*angularWeight(dot,s.angular);
        }
      }
      logs[t]=value;
      __syncthreads();
      if(!t) {
        Contact b{};
        for(int g=0; g<s.groups; g++) {
          b.add(logs[g],direction[g]);
        }
        const double w=s.donor.value(r[i]);
        total+=w;
        b.contribute(w,result);
      }
      __syncthreads();
    }
    if(!t) {
      normalize(result,total);
    }
  }
  if(!t) {
    out[h]=result;
  }
}

__global__ void occupancy(int n,int m,const double* mass,double* counts) {
  const int t=threadIdx.x;
  if(t<m) {
    double sum=0;
    for(int h=0; h<n; h++) {
      sum+=mass[static_cast<size_t>(h)*m+t];
    }
    counts[t]=sum;
  }
}

// Read the existing query-by-group masses on device, one warp per query.
// Only one additional scalar per query leaves the device.
__global__ void environments(int n,int m,const double* mass,const double* counts,
                             const double* reference,Row* rows) {
  const int lane=threadIdx.x%warpSize;
  const int h=blockIdx.x*(blockDim.x/warpSize)+threadIdx.x/warpSize;
  if(h>=n) {
    return;
  }
  double sum=0;
  for(int g=lane; g<m; g+=warpSize) {
    sum+=environmentTerm(mass[static_cast<size_t>(h)*m+g],counts[g],reference[g]);
  }
  for(int d=warpSize/2; d>0; d/=2) {
    sum+=__shfl_down_sync(0xffffffff,sum,d);
  }
  if(lane==0) {
    rows[h].environment=sum;
  }
}

class GroupDevice final: public Backend {
  CUDAHELPERS::deviceGuard release;
  int device;
  Settings s;
  deviceBuffer<int> offsets;
  deviceBuffer<double> labels,positions,mass,counts,reference;
  deviceBuffer<Row> rows;
  cudaStream_t stream=nullptr;
public:
  GroupDevice(Settings cfg,const std::vector<int>& off,const std::vector<double>& v,const std::vector<double>& ref,int id):
    device(CUDAHELPERS::chooseGPU(id).id),s(cfg) {
    if(device<0) {
      throw std::runtime_error("no CUDA device available");
    }
    try {
      CUDAHELPERS::deviceGuard guard(device);
      offsets.resize(off.size());
      labels.resize(v.size());
      positions.resize(3*(s.centers+s.queries));
      mass.resize(static_cast<size_t>(s.queries)*s.groups);
      rows.resize(s.queries);
      if(s.local) {
        reference.resize(s.groups);
      }
      counts.resize(s.groups);
      cudaCheck(cudaStreamCreateWithFlags(&stream,cudaStreamNonBlocking),"create group stream");
      cudaCheck(cudaMemcpyAsync(offsets.data(),off.data(),off.size()*sizeof(int),cudaMemcpyHostToDevice,stream),"copy group offsets");
      cudaCheck(cudaMemcpyAsync(labels.data(),v.data(),v.size()*sizeof(double),cudaMemcpyHostToDevice,stream),"copy group labels");
      if(s.local) {
        cudaCheck(cudaMemcpyAsync(reference.data(),ref.data(),ref.size()*sizeof(double),cudaMemcpyHostToDevice,stream),"copy group references");
      }
      cudaCheck(cudaStreamSynchronize(stream),"initialize groups");
    } catch(...) {
      release.enter(device);
      if(stream) {
        cudaStreamDestroy(stream);
      }
      throw;
    }
  }
  ~GroupDevice() override {
    release.enter(device);
    cudaStreamSynchronize(stream);
    cudaStreamDestroy(stream);
  }
  bool run(const double* xyz,const double* lengths,Row* y,double* c) override {
    CUDAHELPERS::deviceGuard guard(device);
    const Box box{{lengths[0],lengths[1],lengths[2]}};
    cudaCheck(cudaMemcpyAsync(positions.data(),xyz,positions.size()*sizeof(double),cudaMemcpyHostToDevice,stream),"upload group coordinates");
    groupRows<<<s.queries,lanes,0,stream>>>(s,box,offsets.data(),labels.data(),positions.data(),rows.data(),mass.data());
    cudaCheck(cudaGetLastError(),"group rows");
    occupancy<<<1,lanes,0,stream>>>(s.queries,s.groups,mass.data(),counts.data());
    cudaCheck(cudaGetLastError(),"group occupancy");
    if(s.local) {
      constexpr int warps=lanes/32;
      environments<<<(s.queries+warps-1)/warps,lanes,0,stream>>>(s.queries,s.groups,mass.data(),counts.data(),reference.data(),rows.data());
      cudaCheck(cudaGetLastError(),"local group environments");
    }
    cudaCheck(cudaMemcpyAsync(y,rows.data(),rows.size()*sizeof(Row),cudaMemcpyDeviceToHost,stream),"read group rows");
    cudaCheck(cudaMemcpyAsync(c,counts.data(),counts.size()*sizeof(double),cudaMemcpyDeviceToHost,stream),"read group counts");
    cudaCheck(cudaStreamSynchronize(stream),"finish group monitor");
    for(int h=0; h<s.queries; h++)
      if(y[h].between<0) {
        return false;
      }
    return true;
  }
};

std::unique_ptr<Backend> make(const Settings& s,const std::vector<int>& off,const std::vector<double>& v,const std::vector<double>& ref,int device) {
  return std::make_unique<GroupDevice>(s,off,v,ref,device);
}
struct Registration {
  Registry::ID id;
  Registration():id(groupRegistry().add("CUDA",make,this)) {}
  ~Registration() {
    groupRegistry().remove(id);
  }
} registration;

}
}
}
