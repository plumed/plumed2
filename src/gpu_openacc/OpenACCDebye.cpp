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
#include "isdb/DebyeKernel.h"
#include "isdb/SAXSDebyeBackend.h"
#include "tools/OpenACC.h"
#include "tools/Exception.h"
#include "ACCDevice.h"

#include <openacc.h>

#include <algorithm>
#include <cstddef>
#include <cstring>
#include <memory>
#include <vector>

namespace PLMD {
namespace isdb {

namespace {

/// The uploads and the kernels are queued in start(), the downloads and the wait are in finish()
/// (another queue than the one of the other actions of the module, so that their work can overlap).
/// A download into pageable host memory returns only when it is done, i.e. after the kernels:
/// queued in start(), it would make start() (and Action::launch()) wait for the GPU.
constexpr int saxsQueue=2;

/// Uploads data to a device buffer only if it differs from the previous upload
/// (the form factors change only when the solvation is updated, the q values never).
class CachedUpload {
  OpenACC::memoryManager<double> device;
  std::vector<double> host;
  bool valid=false;
public:
  double* update(const std::vector<double>& data) {
    const bool same = valid && host.size()==data.size()
                      && (data.empty() || std::memcmp(host.data(), data.data(), data.size()*sizeof(double))==0);
    if(!same) {
      host=data;
      device.resize(host.size());
      device.copyToDeviceAsync(host.data(), saxsQueue);
      valid=true;
    }
    return device.devicePtr();
  }
};

/// Number of q values of a thread (its accumulators stay in registers)
#ifndef PLUMED_SAXS_ACC_QCHUNK
#define PLUMED_SAXS_ACC_QCHUNK 8
#endif
constexpr std::size_t qchunk=PLUMED_SAXS_ACC_QCHUNK;
/// When there are fewer threads than this, the loop over j is split in tiles
/// (whose partial results are then summed in a fixed order)
#ifndef PLUMED_SAXS_ACC_TARGET_THREADS
#define PLUMED_SAXS_ACC_TARGET_THREADS 131072
#endif
constexpr std::size_t targetThreads=PLUMED_SAXS_ACC_TARGET_THREADS;
constexpr std::size_t maxTiles=64;

/// Rows of the Debye sum, see OpenACCDebye. Thread t deals with row i=f+m*s,
/// q values k0..k0+qchunk-1 and particles j of a tile; consecutive threads have
/// consecutive rows and the same chunk and tile, so they read the same j at the same time.
/// The loop over the q values of the thread is in DebyeSums.
template<DebyeVariant variant>
void debyeRows(const double* dpos, const double* dff, const double* dq_list, const double* deps,
               double* outpartial, double* outgrad,
               const std::size_t n, const std::size_t numq, const std::size_t nmine,
               const std::size_t nchunk, const std::size_t nrows, const std::size_t tilesize,
               const std::size_t f, const std::size_t s, const std::size_t ntot,
               const double q0, const double dq) {
#pragma acc parallel loop gang vector async(saxsQueue) \
  deviceptr(dpos,dff,dq_list,deps,outpartial,outgrad) \
  firstprivate(n,numq,nmine,nchunk,nrows,tilesize,f,s,ntot,q0,dq) default(none)
  for(std::size_t t=0; t<ntot; ++t) {
    const std::size_t m=t%nmine;
    const std::size_t ct=t/nmine;
    const std::size_t c=ct%nchunk;
    const std::size_t tile=ct/nchunk;
    const std::size_t i=f+m*s;
    const std::size_t k0=c*qchunk;
    const std::size_t jbegin=tile*tilesize;
    const std::size_t jend = jbegin+tilesize<n ? jbegin+tilesize : n;
    const double xi=dpos[3*i];
    const double yi=dpos[3*i+1];
    const double zi=dpos[3*i+2];
    DebyeSums<double,qchunk,variant> sums(dff+i*numq,dq_list,deps,numq,k0,q0,dq);
#pragma acc loop seq
    for(std::size_t j=jbegin; j<jend; ++j) {
      if(j==i) {
        continue;
      }
      sums.add(dpos[3*j]-xi,dpos[3*j+1]-yi,dpos[3*j+2]-zi,dff+j*numq+k0);
    }
    const std::size_t base=tile*nrows+m*numq+k0;
    for(std::size_t l=0; l<qchunk; ++l) {
      if(l<sums.size()) {
        outpartial[base+l]=sums.intensity[l];
        outgrad[3*(base+l)]=sums.gx[l];
        outgrad[3*(base+l)+1]=sums.gy[l];
        outgrad[3*(base+l)+2]=sums.gz[l];
      }
    }
  }
}

/// Debye sum with OpenACC: one thread per (particle i of this rank, chunk of
/// qchunk q values, tile of particles j). Each pair is computed twice (once for
/// row i and once for row j), but there are no atomics, the result does not depend
/// on the scheduling, and the derivative of row i is complete in its thread
/// (or in the sum of its tiles).
/// For every pair the distance is computed once per chunk and, as in SAXS::sincos_q,
/// sin(q_k r) and cos(q_k r) are obtained by angle addition from the first q of the chunk,
/// when the q values allow it: there is a version of the kernel for each DebyeVariant.
///
/// Every call works on the GPU of the instance and leaves the GPU of the caller
/// unchanged, see ACCDevice.h.
class OpenACCDebye :
  public SAXSDebyeBackend {
  /// the action (SAXS or SANS) that uses this backend
  const Action& action_;
  /// the GPU of this instance
  ACC::Device device_;
  /// the device memory, that must be freed on its GPU
  struct Buffers {
    CachedUpload ff;
    CachedUpload q;
    CachedUpload eps;
    OpenACC::memoryManager<double> pos;
    /// per row (m*numq+k): partial intensity and derivative
    OpenACC::memoryManager<double> partial;
    OpenACC::memoryManager<double> grad;
    /// the same per tile, when the loop over j is split
    OpenACC::memoryManager<double> tpartial;
    OpenACC::memoryManager<double> tgrad;
    OpenACC::memoryManager<double> sum;
    OpenACC::memoryManager<double> w;
    OpenACC::memoryManager<double> forces;
  };
  std::unique_ptr<Buffers> buf_;
  std::vector<double> hsum_;
  std::vector<double> hgrad_;
  std::vector<double> hforces_;
  /// sizes and rows of the last start, used by finish and contract
  std::size_t n_=0;
  std::size_t numq_=0;
  std::size_t nmine_=0;
  std::size_t first_=0;
  std::size_t stride_=1;
  bool computed_=false;
  /// start computed the derivatives
  bool deriv_=false;
public:
  explicit OpenACCDebye(Action& action);
  ~OpenACCDebye() override;
  OpenACCDebye(const OpenACCDebye&)=delete;
  OpenACCDebye& operator=(const OpenACCDebye&)=delete;
  void start(const std::vector<Vector>& pos,
             const std::vector<double>& ff,
             const std::vector<double>& q,
             unsigned first, unsigned stride,
             bool deriv) override;
  void finish(std::vector<double>& sum, std::vector<Vector>* deriv) override;
  void contract(const std::vector<double>& w,
                std::vector<Vector>& forces) override;
};

OpenACCDebye::OpenACCDebye(Action& action):
  action_(action),
  buf_(std::make_unique<Buffers>()) {
}

OpenACCDebye::~OpenACCDebye() {
  // the buffers are freed here, on their GPU (members are destroyed after the scope ends)
  ACC::DeviceScope scope(device_.id());
  buf_.reset();
}

void OpenACCDebye::start(const std::vector<Vector>& pos,
                         const std::vector<double>& ff,
                         const std::vector<double>& q,
                         const unsigned first, const unsigned stride,
                         const bool deriv) {
  const std::size_t n=pos.size();
  const std::size_t numq=q.size();
  plumed_assert(ff.size()==n*numq);
  plumed_assert(stride>0);
  n_=n;
  numq_=numq;
  first_=first;
  stride_=stride;
  nmine_ = first<n ? (n-1-first)/stride+1 : 0;
  computed_=true;
  deriv_=deriv;
  const std::size_t nmine=nmine_;
  const std::size_t nrows=nmine*numq;
  if(nrows==0) {
    return;
  }
  ACC::DeviceScope scope(device_.resolve(action_));
  auto & b=*buf_;

  // r is at most the diagonal of the bounding box
  const DebyeGrid grid(q);
  Vector lo=pos[0];
  Vector hi=pos[0];
  for(const auto & p : pos) {
    for(unsigned d=0; d<3; ++d) {
      lo[d]=std::min(lo[d],p[d]);
      hi[d]=std::max(hi[d],p[d]);
    }
  }
  const DebyeVariant variant=grid.variant((hi-lo).modulo());

  // work split: chunks of q values and, for small systems, tiles of j
  const std::size_t nchunk=(numq+qchunk-1)/qchunk;
  const std::size_t nthreads=nmine*nchunk;
  std::size_t ntile=(targetThreads+nthreads-1)/nthreads;
  ntile=std::max<std::size_t>(1,std::min(ntile,std::min(maxTiles,n)));
  const std::size_t tilesize=(n+ntile-1)/ntile;

  b.pos.resize(3*n);
  b.pos.copyToDeviceAsync(&pos[0][0], saxsQueue);
  const double* dpos=b.pos.devicePtr();
  const double* dff=b.ff.update(ff);
  const double* dq_list=b.q.update(q);
  const double* deps=b.eps.update(grid.eps);
  b.partial.resize(nrows);
  b.grad.resize(3*nrows);
  b.sum.resize(numq);
  double* dpartial=b.partial.devicePtr();
  double* dgrad=b.grad.devicePtr();
  double* dsum=b.sum.devicePtr();
  // with a single tile the threads write the rows directly
  double* outpartial=dpartial;
  double* outgrad=dgrad;
  if(ntile>1) {
    b.tpartial.resize(ntile*nrows);
    b.tgrad.resize(3*ntile*nrows);
    outpartial=b.tpartial.devicePtr();
    outgrad=b.tgrad.devicePtr();
  }
  const std::size_t f=first;
  const std::size_t s=stride;
  const std::size_t ntot=ntile*nthreads;

  const auto rows = variant==DebyeVariant::uniform ? debyeRows<DebyeVariant::uniform>
                    : variant==DebyeVariant::taylor ? debyeRows<DebyeVariant::taylor>
                    : debyeRows<DebyeVariant::exact>;
  rows(dpos,dff,dq_list,deps,outpartial,outgrad,n,numq,nmine,nchunk,nrows,tilesize,f,s,ntot,grid.q0,grid.dq);

  // sum of the tiles, in a fixed order
  if(ntile>1) {
    const double* dtpartial=b.tpartial.devicePtr();
    const double* dtgrad=b.tgrad.devicePtr();
#pragma acc parallel loop gang vector async(saxsQueue) deviceptr(dtpartial,dtgrad,dpartial,dgrad) \
  firstprivate(nrows,ntile) default(none)
    for(std::size_t r=0; r<nrows; ++r) {
      double p=0.;
      double x=0.;
      double y=0.;
      double z=0.;
#pragma acc loop seq
      for(std::size_t tile=0; tile<ntile; ++tile) {
        const std::size_t tr=tile*nrows+r;
        p+=dtpartial[tr];
        x+=dtgrad[3*tr];
        y+=dtgrad[3*tr+1];
        z+=dtgrad[3*tr+2];
      }
      dpartial[r]=p;
      dgrad[3*r]=x;
      dgrad[3*r+1]=y;
      dgrad[3*r+2]=z;
    }
  }

  // sum of the rows for each q value
#pragma acc parallel loop gang async(saxsQueue) deviceptr(dpartial,dsum) firstprivate(numq,nmine) default(none)
  for(std::size_t k=0; k<numq; ++k) {
    double t=0.;
#pragma acc loop vector reduction(+:t)
    for(std::size_t m=0; m<nmine; ++m) {
      t+=dpartial[m*numq+k];
    }
    dsum[k]=t;
  }
}

void OpenACCDebye::finish(std::vector<double>& sum, std::vector<Vector>* deriv) {
  plumed_massert(computed_, "finish called before start");
  const std::size_t n=n_;
  const std::size_t numq=numq_;
  const std::size_t nmine=nmine_;
  plumed_assert(sum.size()==numq);
  plumed_assert(!deriv || deriv->size()==n*numq);
  if(nmine==0) {
    return;
  }
  const bool withDeriv = deriv && deriv_;
  {
    ACC::DeviceScope scope(device_.id());
    auto & b=*buf_;
    // downloads here and not in start(), see saxsQueue
    hsum_.resize(numq);
    b.sum.copyFromDeviceAsync(hsum_.data(), saxsQueue);
    if(withDeriv) {
      hgrad_.resize(3*nmine*numq);
      b.grad.copyFromDeviceAsync(hgrad_.data(), saxsQueue);
    }
    acc_wait(saxsQueue);
  }
  for(std::size_t k=0; k<numq; ++k) {
    sum[k]+=hsum_[k];
  }
  if(withDeriv) {
    auto & d=*deriv;
    for(std::size_t m=0; m<nmine; ++m) {
      const std::size_t i=first_+m*stride_;
      for(std::size_t k=0; k<numq; ++k) {
        const std::size_t r=m*numq+k;
        d[k*n+i]+=Vector(hgrad_[3*r],hgrad_[3*r+1],hgrad_[3*r+2]);
      }
    }
  }
}

void OpenACCDebye::contract(const std::vector<double>& w,
                            std::vector<Vector>& forces) {
  plumed_massert(computed_, "contract called before start");
  plumed_assert(w.size()==numq_);
  plumed_assert(forces.size()==n_);
  const std::size_t numq=numq_;
  const std::size_t nmine=nmine_;
  if(nmine==0) {
    return;
  }
  // start has chosen the GPU
  ACC::DeviceScope scope(device_.id());
  auto & b=*buf_;
  b.w.resize(numq);
  b.w.copyToDeviceAsync(w.data(), saxsQueue);
  b.forces.resize(3*nmine);
  const double* dw=b.w.devicePtr();
  const double* dgrad=b.grad.devicePtr();
  double* dforces=b.forces.devicePtr();

#pragma acc parallel loop gang vector async(saxsQueue) deviceptr(dw,dgrad,dforces) firstprivate(numq,nmine) default(none)
  for(std::size_t m=0; m<nmine; ++m) {
    double fx=0.;
    double fy=0.;
    double fz=0.;
#pragma acc loop seq
    for(std::size_t k=0; k<numq; ++k) {
      const std::size_t r=m*numq+k;
      fx+=dw[k]*dgrad[3*r];
      fy+=dw[k]*dgrad[3*r+1];
      fz+=dw[k]*dgrad[3*r+2];
    }
    dforces[3*m]=fx;
    dforces[3*m+1]=fy;
    dforces[3*m+2]=fz;
  }

  hforces_.resize(3*nmine);
  b.forces.copyFromDeviceAsync(hforces_.data(), saxsQueue);
  acc_wait(saxsQueue);
  for(std::size_t m=0; m<nmine; ++m) {
    forces[first_+m*stride_]+=Vector(hforces_[3*m],hforces_[3*m+1],hforces_[3*m+2]);
  }
}

GpuBackendRegistration<SAXSDebyeBackend,OpenACCDebye> registration("OPENACC");

}

}
}
