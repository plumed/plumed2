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
/*
KDE with USEGPU GPU_BACKEND=CUDA (gridtools/KDEBackend.h), on NVIDIA and AMD GPUs.

A thread for each kernel, or more if there are few of them, that runs the functions of gridtools/KDEBackend.h, in double precision.
The kernels are added to the grid with atomics: their order, and so the rounding, can change from run to run.
*/
#include "gridtools/KDEBackend.h"
#include "core/Action.h"
#include "tools/Exception.h"

#include "DeviceObject.cuh"
#include "cudaHelpers.cuh"

#include <cstddef>
#include <memory>
#include <variant>

namespace PLMD {
namespace gridtools {

namespace {

/// The threads have different numbers of points, and wait for the slowest of their block before the next one starts
constexpr unsigned threadsPerBlock = 128;

struct AddToArray {
  double *array;
  __host__ __device__ void operator() ([[maybe_unused]] const std::size_t i, [[maybe_unused]] const double v) const {
#ifdef PLUMED_DEVICE_CODE
    CUDAHELPERS::addAtomically (array + i, v);
#endif
  }
};

template <class P>
// the arguments of a kernel are copied to the GPU
// cppcheck-suppress passedByValue
__global__ void kernelsToGrid (const KDEKernels in, const P *type, double *grid) {
  const std::size_t t = CUDAHELPERS::globalThread();
  if (t < in.nkernels * in.lanes) {
    addKDEKernelToGrid (in, *type, t / in.lanes, static_cast<unsigned> (t % in.lanes), AddToArray {grid});
  }
}

template <class P>
// cppcheck-suppress passedByValue
__global__ void gridForcesToKernels (const KDEKernels in, const P *type, const double *gridForces, double *forces) {
  const std::size_t t = CUDAHELPERS::globalThread();
  if (t < in.nkernels * in.lanes) {
    addGridForcesToKDEKernel (in, *type, t / in.lanes, static_cast<unsigned> (t % in.lanes), gridForces, AddToArray {forces});
  }
}

/// The memory of an action on its GPU, that is the current one in all the functions
class Workspace {
  /// the first member, so that it is destroyed after the buffers have been freed on their GPU
  CUDAHELPERS::deviceGuard destructorGuard;
  const int gpu;
  CUDAHELPERS::deviceStream stream;
  gpu_cuda_hip::DeviceObject type;
  CUDAHELPERS::mirroredBuffer<double> params;
  CUDAHELPERS::mirroredBuffer<unsigned> ranges;
  CUDAHELPERS::mirroredBuffer<unsigned> nbin;
  CUDAHELPERS::mirroredBuffer<double> coordinates;
  CUDAHELPERS::mirroredBuffer<double> grid;
  CUDAHELPERS::mirroredBuffer<double> gridForces;
  CUDAHELPERS::mirroredBuffer<double> forces;
  /// the kernels, with the addresses of the GPU
  KDEKernels kernels;
  unsigned blocks() const {
    return CUDAHELPERS::blocksFor (kernels.nkernels * kernels.lanes, threadsPerBlock);
  }
  void wait() {
    CUDAHELPERS::cudaCheck (cudaStreamSynchronize (stream), "cudaStreamSynchronize");
  }
public:
  explicit Workspace (int device) : gpu (device) {}
  ~Workspace() {
    destructorGuard.enterNoThrow (gpu);
    // the queued work must end before its buffers are freed
    cudaStreamSynchronize (stream);
  }
  Workspace (const Workspace &) = delete;
  Workspace &operator= (const Workspace &) = delete;
  template <class P>
  void calculate (const KDEKernels &in, const P &p, double *result) {
    kernels = in;
    kernels.params = params.copy (in.params, in.getNumberOfParams(), stream);
    kernels.ranges = ranges.copy (in.ranges, in.getNumberOfRanges(), stream);
    kernels.nbin = nbin.update (in.nbin, in.ndim, stream);
    kernels.coordinates = coordinates.update (in.coordinates, in.getNumberOfCoordinates(), stream);
    const std::size_t n = in.getGridSize();
    double *out = grid.resize (n);
    grid.zero (0, n, stream);
    kernelsToGrid<P><<<blocks(), threadsPerBlock, 0, stream>>> (kernels, type.copy (p, stream), out);
    CUDAHELPERS::cudaCheck (cudaGetLastError(), "kernelsToGrid");
    grid.download (0, n, stream);
    wait();
    grid.copyTo (result, 0, n);
  }
  template <class P>
  void apply (const P &p, const double *f, double *result) {
    const std::size_t n = kernels.getNumberOfParams();
    const double *in = gridForces.copy (f, kernels.npoints, stream);
    double *out = forces.resize (n);
    forces.zero (0, n, stream);
    gridForcesToKernels<P><<<blocks(), threadsPerBlock, 0, stream>>> (kernels, type.copy (p, stream), in, out);
    CUDAHELPERS::cudaCheck (cudaGetLastError(), "gridForcesToKernels");
    forces.download (0, n, stream);
    wait();
    forces.copyTo (result, 0, n);
  }
};

class CudaKDE :
  public KDEBackend {
  const int gpu;
/// Created by the first call to calculate
  std::unique_ptr<Workspace> workspace;
/// Calls f with the GPU of the action as the current one. After an error nothing is kept (the destructor waits for the queued work)
  template<class F>
  void run(F&& f) {
    CUDAHELPERS::deviceGuard guard;
    try {
      // if it fails the queued work must be waited for too
      guard.enter(gpu);
      f();
    } catch(...) {
      workspace.reset();
      throw;
    }
  }
public:
  explicit CudaKDE(const Action& action):
    gpu(CUDAHELPERS::chooseGPU(action)) {
    if(gpu<0) {
      plumed_merror("no GPU available");
    }
  }
  void calculate(const KDEKernels& kernels,const KDEKernelType& type,double* grid) override {
    run([&]() {
      if(!workspace) {
        workspace=std::make_unique<Workspace>(gpu);
      }
      std::visit([&](const auto* p) {
        workspace->calculate(kernels,*p,grid);
      },type);
    });
  }
  void apply(const KDEKernels&,const KDEKernelType& type,const double* gridforces,double* forces) override {
    run([&]() {
      plumed_massert(workspace,"the density must be calculated before its forces");
      std::visit([&](const auto* p) {
        workspace->apply(*p,gridforces,forces);
      },type);
    });
  }
};

GpuBackendRegistration<KDEBackend,CudaKDE> registration("CUDA");

}

}
}
