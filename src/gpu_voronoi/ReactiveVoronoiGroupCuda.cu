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

// Copy the geometry into kernel parameters. A host reference would not
// be accessible to the device. Only the positions live in device memory.
struct GroupGeometry {
  Settings settings;
  const double* xyz=nullptr;
  double length[3] {};
  __device__ double displacement(int center,int query,int axis) const {
    const int atom=settings.centers+query;
    return imageComponent(xyz[3*center+axis]-xyz[3*atom+axis],length[axis]);
  }
};

constexpr int lanes=256;
constexpr int width=32; // Logical warp, including on 64-lane wavefronts.

// One query per block. Group-sorted offsets keep all terms of a group on
// one lane. No subset enumeration, floating atomics or pair-gradient matrix.
template<int K,int threads>
// cppcheck-suppress passedByValue
__global__ void groupRows(const GroupGeometry geometry,const int* off,const double* direction,
                          Row* out,double* mass) {
  const auto& s=geometry.settings;
  __shared__ double r[1024],buffer[threads];
  __shared__ GroupMoments<K> poly[threads];
  __shared__ Polynomial<2> rest[threads/width];
  __shared__ int invalid;
  const int t=threadIdx.x,h=blockIdx.x;
  if(!t) {
    invalid=0;
  }
  __syncthreads();
  double closest=INFINITY;
  for(int i=t; i<s.centers; i+=threads) {
    double norm=0;
    for(int k=0; k<3; k++) {
      const double u=geometry.displacement(i,h,k);
      norm+=u*u;
    }
    r[i]=sqrt(norm);
    if(!(r[i]>0 && isfinite(r[i]*s.kappa))) {
      atomicExch(&invalid,1);
    }
    closest=fmin(closest,r[i]);
  }
  buffer[t]=closest;
  __syncthreads();
  if(invalid) {
    if(t<s.groups) {
      mass[static_cast<size_t>(h)*s.groups+t]=0;
    }
    if(!t)
      out[h]= {0,-1,0,0,0,0,0,0,{}};
    return;
  }
  for(int stride=threads/2; stride; stride/=2) {
    if(t<stride) {
      buffer[t]=fmin(buffer[t],buffer[t+stride]);
    }
    __syncthreads();
  }
  closest=buffer[0];
  __syncthreads();
  Polynomial<K> z{};
  if(t<s.groups) {
    for(int i=off[t]; i<off[t+1]; i++) {
      z.append(exp(-s.kappa*(r[i]-closest)));
    }
    if(!(z.coefficient[0]>1e-280)) {
      atomicExch(&invalid,1);
    }
  }
  poly[t].set(z);
  __syncthreads();
  for(int stride=threads/2; stride; stride/=2) {
    if(t<stride) {
      poly[t].merge(poly[t+stride]);
    }
    __syncthreads();
  }
  // Merge disjoint subtrees that exclude this lane. Two leading
  // groups may each dominate the distinct pairs, so never obtain
  // the remaining pairs by subtracting from the total.
  const double w=z.coefficient[0];
  const double sum=poly[0].z.coefficient[0];
  Polynomial<2> inclusive{{w,0.}},excluded{};
  for(int d=1; d<width; d*=2) {
    Polynomial<2> sibling;
    for(int i=0; i<2; ++i) {
      sibling.coefficient[i]=__shfl_xor_sync(CUDAHELPERS::warpMask(),inclusive.coefficient[i],d,width);
    }
    excluded.merge(sibling);
    inclusive.merge(sibling);
  }
  if(t%width==0) {
    rest[t/width]=inclusive;
  }
  __syncthreads();
  for(int j=0; j<threads/width; ++j) {
    if(j!=t/width) {
      excluded.merge(rest[j]);
    }
  }
  const double kept=excluded.coefficient[0];
  const double cross=excluded.coefficient[1];
  if(s.groups>2 && (!(kept>1e-135) || !(cross>1e-295))) {
    atomicExch(&invalid,1);
  }
  __syncthreads();
  Row result{};
  if(!t) {
    const double between=poly[0].between(s.order);
    if(s.order>2 && s.wants(2)) {
      result.lower[0]=poly[0].between(2);
    }
    if(K==4 && s.order>3 && s.wants(3)) {
      result.lower[1]=poly[0].between(3);
    }
    if(invalid || between<0 || result.lower[0]<0 || result.lower[1]<0) {
      invalid=1;
      out[h]= {0,-1,0,0,0,0,0,0,{}};
    } else {
      result.sharing=2*(cross+w*kept)/(sum*sum);
      result.between=s.order==1 ? result.sharing : between;
    }
  }
  __syncthreads();
  if(invalid) {
    if(t<s.groups) {
      mass[static_cast<size_t>(h)*s.groups+t]=0;
    }
    return;
  }
  const double probability=w/sum;
  if(t<s.groups) {
    mass[static_cast<size_t>(h)*s.groups+t]=probability;
  }
  if(s.groups>2) {
    buffer[t]=probability*(2*cross/(kept*kept));
    __syncthreads();
    for(int stride=threads/2; stride; stride/=2) {
      if(t<stride) {
        buffer[t]+=buffer[t+stride];
      }
      __syncthreads();
    }
    if(!t) {
      result.external=buffer[0];
    }
  }
  if(s.contacts()) {
    double total=1;
    // All threads see the same donor list. Only the active partner sites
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
            const double u=geometry.displacement(i,h,k)/r[i];
            const double v=geometry.displacement(j,h,k)/r[j];
            dot+=u*v;
          }
          value+=s.partner.value(r[j])*angularWeight(dot,s.angular);
        }
      }
      buffer[t]=value;
      __syncthreads();
      if(!t) {
        Contact b{};
        for(int g=0; g<s.groups; g++) {
          b.add(buffer[g],direction[g]);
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

// A block covers adjacent groups. Each logical warp accumulates a
// disjoint stripe of queries, then the first warp combines the stripes.
__global__ void occupancy(int n,int m,const double* mass,double* counts) {
  __shared__ double partial[lanes];
  const int t=threadIdx.x;
  const int g=blockIdx.x*width+t%width;
  double sum=0;
  if(g<m) {
    for(int h=t/width; h<n; h+=lanes/width) {
      sum+=mass[static_cast<size_t>(h)*m+g];
    }
  }
  partial[t]=sum;
  __syncthreads();
  if(t<width && g<m) {
    for(int i=width; i<lanes; i+=width) {
      sum+=partial[t+i];
    }
    counts[g]=sum;
  }
}

// Read the existing query-by-group masses on device, one warp per query.
// Only one additional scalar per query leaves the device.
__global__ void environments(int n,int m,const double* mass,const double* counts,
                             const double* reference,Row* rows) {
  const int lane=threadIdx.x%width;
  const int h=blockIdx.x*(blockDim.x/width)+threadIdx.x/width;
  if(h>=n) {
    return;
  }
  double sum=0;
  for(int g=lane; g<m; g+=width) {
    sum+=environmentTerm(mass[static_cast<size_t>(h)*m+g],counts[g],reference[g]);
  }
  for(int d=width/2; d>0; d/=2) {
    sum+=__shfl_down_sync(CUDAHELPERS::warpMask(),sum,d,width);
  }
  if(lane==0) {
    rows[h].environment=sum;
  }
}

// One query per block. An up-sweep forms the partition and collision
// polynomials. A down-sweep replaces each node by its outside product.
// No subtractive deflation, subset enumeration or force atomics.
// cppcheck-suppress passedByValue
__global__ void reverseGroups(const GroupGeometry geometry,const int* off,
                              Polynomial<4>* prefix,double* scores,double* values) {
  const auto& s=geometry.settings;
  __shared__ GroupMoments<4> tree[2*lanes];
  __shared__ double w[1024],minimum[lanes];
  __shared__ int bad;
  const int t=threadIdx.x,h=blockIdx.x;
  if(!t) {
    bad=0;
  }
  __syncthreads();
  double closest=INFINITY;
  for(int i=t; i<s.centers; i+=lanes) {
    double norm=0;
    for(int j=0; j<3; j++) {
      const double d=geometry.displacement(i,h,j);
      norm+=d*d;
    }
    w[i]=sqrt(norm);
    if(!(w[i]>0 && isfinite(s.kappa*w[i]))) {
      atomicExch(&bad,1);
    }
    closest=fmin(closest,w[i]);
  }
  minimum[t]=closest;
  __syncthreads();
  for(int step=lanes/2; step; step/=2) {
    if(t<step) {
      minimum[t]=fmin(minimum[t],minimum[t+step]);
    }
    __syncthreads();
  }
  for(int i=t; i<s.centers; i+=lanes) {
    w[i]=exp(s.kappa*(minimum[0]-w[i]));
  }
  __syncthreads();
  const size_t row=static_cast<size_t>(h)*s.centers;
  auto* before=prefix ? prefix+row : nullptr;
  Polynomial<4> e{};
  if(t<s.groups) {
    e=groupPrefix(w,off[t],off[t+1],before);
  }
  tree[lanes+t].set(e);
  __syncthreads();
  for(int step=lanes/2; step; step/=2) {
    if(t<step) {
      const int j=t+step;
      auto v=tree[2*j];
      v.merge(tree[2*j+1]);
      tree[j]=v;
    }
    __syncthreads();
  }
  const int k=s.order;
  const double z=tree[1].z.coefficient[k-1];
  const double b=tree[1].between(k);
  const bool unique=s.groups==1 || k==s.centers;
  if(bad || unique || !(b>=s.threshold && z>1.e-70)) {
    if(!t) {
      values[h]=unique && !bad ? 0. : -1.;
    }
    for(int i=t; i<s.centers; i+=lanes) {
      scores[row+i]=0;
    }
    return;
  }
  const double collision=tree[1].q.coefficient[k-1]/(z*z);
  __syncthreads();
  if(!t) {
    values[h]=pow(b,s.power);
    tree[1]= {};
  }
  __syncthreads();
  for(int step=1; step<lanes; step*=2) {
    if(t<step) {
      const int j=t+step;
      auto left=tree[j],right=left;
      left.merge(tree[2*j+1]);
      right.merge(tree[2*j]);
      tree[2*j]=left;
      tree[2*j+1]=right;
    }
    __syncthreads();
  }
  if(t<s.groups) {
    groupReverse(k,z,collision,s.power*pow(b,s.power-1),e,tree[lanes+t],
                 w,off[t],off[t+1],before,scores+row);
  }
}

// Only score adjoints are stored per pair. Gather the two sides in fixed
// order and reduce the center virials on device before copying to the host.
// cppcheck-suppress passedByValue
__global__ void contractGroups(const GroupGeometry geometry,const double* scores,double* virial,double* out) {
  const auto& s=geometry.settings;
  const int a=blockIdx.x*blockDim.x+threadIdx.x;
  if(a>=s.centers+s.queries) {
    return;
  }
  const bool center=a<s.centers;
  double grad[3]= {},cell[9]= {};
  for(int p=0; p<(center ? s.queries : s.centers); p++) {
    const int i=center ? a : p,h=center ? p : a-s.centers;
    const double ds=scores[static_cast<size_t>(h)*s.centers+i];
    if(ds==0) {
      continue;
    }
    double d[3],norm=0;
    for(int j=0; j<3; j++) {
      d[j]=geometry.displacement(i,h,j);
      norm+=d[j]*d[j];
    }
    const double scale=-s.kappa*ds/sqrt(norm);
    for(int j=0; j<3; j++) {
      const double v=scale*d[j];
      grad[j]+=center ? v : -v;
      if(center) {
        for(int l=0; l<3; ++l) {
          cell[3*l+j]-=d[l]*v;
        }
      }
    }
  }
  for(int j=0; j<3; j++) {
    out[3*a+j]=grad[j];
  }
  if(center) {
    for(int j=0; j<9; j++) {
      virial[9*a+j]=cell[j];
    }
  }
}

__global__ void sumGroups(int centers,int queries,const double* virial,const double* values,double* out) {
  const int j=threadIdx.x;
  double x=0;
  if(j<9) {
    for(int i=0; i<centers; i++) {
      x+=virial[9*i+j];
    }
  } else {
    for(int h=0; h<queries; h++) {
      if(!(values[h]>=0)) {
        x=-1;
        break;
      }
      x+=values[h];
    }
  }
  out[3*(centers+queries)+j]=x;
}

class GroupDevice final: public Backend {
  CUDAHELPERS::deviceGuard release;
  int device;
  Settings s;
  deviceBuffer<int> offsets;
  deviceBuffer<double> labels,positions,mass,counts,reference;
  deviceBuffer<Row> rows;
  deviceBuffer<Polynomial<4>> prefix;
  deviceBuffer<double> virial,output;
  cudaStream_t stream=nullptr;
  template<int threads>
  void launchRows(const GroupGeometry& geometry) {
    if(s.order==4) {
      groupRows<4,threads><<<s.queries,threads,0,stream>>>(geometry,offsets.data(),labels.data(),rows.data(),mass.data());
    } else {
      groupRows<3,threads><<<s.queries,threads,0,stream>>>(geometry,offsets.data(),labels.data(),rows.data(),mass.data());
    }
  }
public:
  GroupDevice(const Settings& cfg,const std::vector<int>& off,const std::vector<double>& v,const std::vector<double>& ref,int id):
    device(CUDAHELPERS::chooseGPU(id).id),s(cfg) {
    if(s.order<1 || s.order>4 || s.centers>1024 || s.groups>lanes) {
      throw std::runtime_error("CUDA group or order capacity exceeded");
    }
    if(device<0) {
      throw std::runtime_error("no CUDA device available");
    }
    try {
      CUDAHELPERS::deviceGuard guard(device);
      offsets.resize(off.size());
      labels.resize(v.size());
      positions.resize(3*(s.centers+s.queries));
      if(s.power) {
        const auto pairs=static_cast<size_t>(s.queries)*s.centers;
        mass.resize(pairs);
        counts.resize(s.queries);
        if(s.centers!=s.groups) {
          prefix.resize(pairs);
        }
        virial.resize(9*s.centers);
        output.resize(3*static_cast<size_t>(s.queries+s.centers)+10);
      } else {
        mass.resize(static_cast<size_t>(s.queries)*s.groups);
        rows.resize(s.queries);
        if(s.local) {
          reference.resize(s.groups);
        }
        counts.resize(s.groups);
      }
      cudaCheck(cudaStreamCreateWithFlags(&stream,cudaStreamNonBlocking),"create group stream");
      cudaCheck(cudaMemcpyAsync(offsets.data(),off.data(),off.size()*sizeof(int),cudaMemcpyHostToDevice,stream),"copy group offsets");
      cudaCheck(cudaMemcpyAsync(labels.data(),v.data(),v.size()*sizeof(double),cudaMemcpyHostToDevice,stream),"copy group labels");
      if(s.local) {
        cudaCheck(cudaMemcpyAsync(reference.data(),ref.data(),ref.size()*sizeof(double),cudaMemcpyHostToDevice,stream),"copy group references");
      }
      cudaCheck(cudaStreamSynchronize(stream),"initialize groups");
    } catch(...) {
      release.enterNoThrow(device);
      if(stream) {
        cudaStreamDestroy(stream);
      }
      throw;
    }
  }
  ~GroupDevice() override {
    release.enterNoThrow(device);
    cudaStreamSynchronize(stream);
    cudaStreamDestroy(stream);
  }
  bool run(const double* xyz,const double* lengths,Row* y,double* c) override {
    CUDAHELPERS::deviceGuard guard(device);
    const GroupGeometry geometry{s,positions.data(),{lengths[0],lengths[1],lengths[2]}};
    cudaCheck(cudaMemcpyAsync(positions.data(),xyz,positions.size()*sizeof(double),cudaMemcpyHostToDevice,stream),"upload group coordinates");
    if(s.power) {
      const int n=s.centers+s.queries;
      reverseGroups<<<s.queries,lanes,0,stream>>>(geometry,offsets.data(),prefix.data(),mass.data(),counts.data());
      cudaCheck(cudaGetLastError(),"group score derivatives");
      contractGroups<<<(n+lanes-1)/lanes,lanes,0,stream>>>(geometry,mass.data(),virial.data(),output.data());
      cudaCheck(cudaGetLastError(),"group Cartesian derivatives");
      sumGroups<<<1,10,0,stream>>>(s.centers,s.queries,virial.data(),counts.data(),output.data());
      cudaCheck(cudaGetLastError(),"group box derivatives");
      cudaCheck(cudaMemcpyAsync(c,output.data(),output.size()*sizeof(double),cudaMemcpyDeviceToHost,stream),"read group gradient");
      cudaCheck(cudaStreamSynchronize(stream),"finish group derivatives");
      return c[output.size()-1]>=0;
    }
    // Each lane owns a group. Avoid a half-empty block when possible.
    if(s.groups<=lanes/2) {
      launchRows<lanes/2>(geometry);
    } else {
      launchRows<lanes>(geometry);
    }
    cudaCheck(cudaGetLastError(),"group rows");
    occupancy<<<(s.groups+width-1)/width,lanes,0,stream>>>(s.queries,s.groups,mass.data(),counts.data());
    cudaCheck(cudaGetLastError(),"group occupancy");
    if(s.local) {
      constexpr int warps=lanes/width;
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
  explicit Registration(const char* key):id(scalarRegistry().add(key,make,this)) {}
  ~Registration() {
    scalarRegistry().remove(id);
  }
};
Registration registration("CUDA"),orderFour("CUDA_K4");

}
}
}
