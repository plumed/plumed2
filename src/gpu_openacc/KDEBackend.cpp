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
#include "gridtools/KDEBackend.h"
#include "tools/OpenACC.h"
#include "ACCDevice.h"
#include "ACCParallelTaskManager.h"

#include <openacc.h>

#include <memory>
#include <variant>

namespace PLMD {
namespace gridtools {

namespace {

/// KDE with USEGPU GPU_BACKEND=OPENACC: one thread per kernel, or more if there are few of them, that runs the functions of
/// KDEBackend.h. The kernels are added to the grid with atomics, so the results are reproducible only up to rounding.
class KDEACC :
  public KDEBackend {
  const Action& action;
  ACC::Device device;
  /// the device memory, that must be freed on its GPU
  struct Buffers {
    OpenACC::memoryManager<double> params;
    OpenACC::memoryManager<unsigned> ranges;
    AccCachedBuffer<unsigned> nbin;
    AccCachedBuffer<double> coordinates;
    OpenACC::memoryManager<double> grid;
    OpenACC::memoryManager<double> gridforces;
    OpenACC::memoryManager<double> forces;
  };
  std::unique_ptr<Buffers> buf_;
  /// the kernels, with the device pointers
  KDEKernels kernels_;
  template <class P>
  void computeGrid( const KDEKernels& in, const P& type, double* grid );
  template <class P>
  void computeForces( const P& type, const double* gridforces, double* forces );
public:
  explicit KDEACC( Action& a ):
    action(a),
    buf_(std::make_unique<Buffers>()) {
  }
  ~KDEACC() override {
    // the device memory is freed here, on its GPU
    ACC::DeviceScope scope(device.id());
    buf_.reset();
  }
  KDEACC( const KDEACC& )=delete;
  KDEACC& operator=( const KDEACC& )=delete;
  void calculate( const KDEKernels& kernels, const KDEKernelType& type, double* grid ) override {
    std::visit( [&](const auto* p) {
      computeGrid( kernels, *p, grid );
    }, type );
  }
  void apply( const KDEKernels&, const KDEKernelType& type, const double* gridforces, double* forces ) override {
    std::visit( [&](const auto* p) {
      computeForces( *p, gridforces, forces );
    }, type );
  }
};

GpuBackendRegistration<KDEBackend,KDEACC> registration("OPENACC");

template <class P>
void KDEACC::computeGrid( const KDEKernels& in, const P& type, double* grid ) {
  ACC::DeviceScope scope( device.resolve(action) );
  auto& b=*buf_;
  b.params.resize( in.getNumberOfParams() );
  b.params.copyToDeviceAsync( in.params, accQueue );
  b.ranges.resize( in.getNumberOfRanges() );
  b.ranges.copyToDeviceAsync( in.ranges, accQueue );
  kernels_=in;
  kernels_.params=b.params.devicePtr();
  kernels_.ranges=b.ranges.devicePtr();
  kernels_.nbin=b.nbin.update( in.nbin, in.ndim );
  kernels_.coordinates=b.coordinates.update( in.coordinates, in.getNumberOfCoordinates() );
  const std::size_t n=in.getGridSize();
  b.grid.resize( n );
  accZeroAsync( b.grid.devicePtr(), n );
  const KDEKernels kernels=kernels_;
  const std::size_t nthreads=in.nkernels*in.lanes;
  const AccAtomicAdd<double> add{b.grid.devicePtr()};
  type.toACCDevice();
  const P* p=&type;
#pragma acc parallel loop gang vector async(accQueue) present(p[0:1]) firstprivate(kernels, nthreads, add) default(none)
  for(std::size_t t=0; t<nthreads; ++t) {
    addKDEKernelToGrid( kernels, *p, t/kernels.lanes, static_cast<unsigned>(t%kernels.lanes), add );
  }
  b.grid.copyFromDeviceAsync( grid, accQueue );
  acc_wait( accQueue );
  type.removeFromACCDevice();
}

template <class P>
void KDEACC::computeForces( const P& type, const double* gridforces, double* forces ) {
  ACC::DeviceScope scope( device.id() );
  auto& b=*buf_;
  b.gridforces.resize( kernels_.npoints );
  b.gridforces.copyToDeviceAsync( gridforces, accQueue );
  const std::size_t n=kernels_.getNumberOfParams();
  b.forces.resize( n );
  accZeroAsync( b.forces.devicePtr(), n );
  const KDEKernels kernels=kernels_;
  const std::size_t nthreads=kernels_.nkernels*kernels_.lanes;
  const double* f=b.gridforces.devicePtr();
  const AccAtomicAdd<double> add{b.forces.devicePtr()};
  type.toACCDevice();
  const P* p=&type;
#pragma acc parallel loop gang vector async(accQueue) present(p[0:1]) deviceptr(f) firstprivate(kernels, nthreads, add) default(none)
  for(std::size_t t=0; t<nthreads; ++t) {
    addGridForcesToKDEKernel( kernels, *p, t/kernels.lanes, static_cast<unsigned>(t%kernels.lanes), f, add );
  }
  b.forces.copyFromDeviceAsync( forces, accQueue );
  acc_wait( accQueue );
  type.removeFromACCDevice();
}

}

}
}
