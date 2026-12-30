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
The sums over the neighbors of COORDINATIONNUMBER and Q1,...,Q6 with USEGPU GPU_BACKEND=CUDA (symfunc/NeighborSumsBackend.h).

The kernels are the functions of the CPU (symfunc/NeighborSums.h), as with OpenACC (gpu_openacc/NeighborSums.cpp): only the positions
and the cells go to the GPU, and only the sums and the forces come back. There is one thread for each row; with few rows (no
cells) the columns are split in blocks, one for each thread, and the results of the blocks of a row are then summed in order.
With GROUP the threads take the rows in the order of the cells: those that run together then find their neighbors at the same
points of the search, and wait less for each other (10 to 18% less time for a step with 20000 and 100000 atoms at random, on an A100).

There are no atomics, so the results do not depend on the scheduling. With GROUP the force on an atom is gathered from its own
neighbors. With GROUPA and GROUPB the forces on the second group are gathered too, by a kernel with a thread for each of its
atoms, which searches the atoms of the first group: each pair is computed twice in the backward pass.
*/
#include "symfunc/NeighborSumsBackend.h"
#include "core/Action.h"
#include "tools/Exception.h"
#include "tools/Pbc.h"

#include "cudaHelpers.cuh"

#include <algorithm>
#include <cstddef>
#include <cstring>
#include <limits>
#include <memory>
#include <type_traits>
#include <vector>

namespace PLMD {
namespace symfunc {

namespace {

constexpr unsigned threadsPerBlock = 128;
/// The components of the virial
constexpr unsigned nvirial = 9;

/// The rows of this process and the parts of the search around each of them (see NeighborSumsInput)
struct Tasks {
  std::size_t first = 0;
  std::size_t count = 0;
  unsigned slices = 1;
  unsigned firstSlice = 0;
  unsigned nslices = 1;
  /// the rows in the order of the cells, if there is one part (with a null pointer: in their own order)
  const unsigned *order = nullptr;
  /// a thread for each row and part: the parts of a row are next to each other
  __host__ __device__ std::size_t size() const {
    return count * nslices;
  }
  __host__ __device__ std::size_t row (const std::size_t task) const {
    return order ? order[task] : first + task / nslices;
  }
  /// The place of the results of a task: that of its row, also when the rows are in the order of the cells
  __host__ __device__ std::size_t output (const std::size_t task) const {
    return order ? order[task] : task;
  }
  __host__ __device__ unsigned slice (const std::size_t task) const {
    return firstSlice + static_cast<unsigned> (task % nslices);
  }
};

__device__ __forceinline__ std::size_t globalThread() {
  return static_cast<std::size_t> (blockIdx.x) * blockDim.x + threadIdx.x;
}

/// The number of blocks for a thread for each of n elements
unsigned blocksFor (const std::size_t n) {
  const std::size_t blocks = (n + threadsPerBlock - 1) / threadsPerBlock;
  // the largest grid with CUDA, and the largest number of threads with HIP
  plumed_massert (blocks <= static_cast<std::size_t> (std::numeric_limits<int>::max()) &&
                  blocks * threadsPerBlock <= std::numeric_limits<unsigned>::max(),
                  "too many atoms for one GPU");
  return static_cast<unsigned> (blocks);
}

/// sums[task*ncomponents+k]
template <class PF>
// the arguments of a kernel are copied to the GPU
// cppcheck-suppress passedByValue
__global__ void sumRows (const PF pairs, const NeighborSumsGeometry geometry, const Tasks tasks, double *sums) {
  const std::size_t t = globalThread();
  if (t >= tasks.size()) {
    return;
  }
  // a copy of the thread: the sums are updated for each pair
  double sum[PF::maxComponents] = {};
  neighborSumsRow (pairs, geometry, tasks.row (t), sum, tasks.slice (t), tasks.slices);
  for (unsigned k = 0; k < pairs.ncomponents; ++k) {
    sums[tasks.output (t) * pairs.ncomponents + k] = sum[k];
  }
}

/// The forces on the columns are computed by forcesOnColumns
struct NoColumns {
  __host__ __device__ void add (unsigned, double, double, double) const {}
};

/// forces[3*task+k], and the virial of each block (see blockReduceToPartials)
template <class PF>
// cppcheck-suppress passedByValue
__global__ void forcesOnRows (const PF pairs, const NeighborSumsGeometry geometry, const Tasks tasks, const double *forcesOnSums,
                              double *forces, double *virials) {
  const std::size_t t = globalThread();
  double virial[nvirial] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
  if (t < tasks.size()) {
    NoColumns columns;
    const Vector f = neighborForcesRow (pairs, geometry, forcesOnSums, tasks.row (t), columns, virial, tasks.slice (t), tasks.slices);
    for (unsigned k = 0; k < 3; ++k) {
      forces[3 * tasks.output (t) + k] = f[k];
    }
  }
  CUDAHELPERS::blockReduceToPartials<nvirial> (virial, CUDAHELPERS::dynamicSharedMemory<double>(), virials, blockIdx.x, gridDim.x);
}

/// The forces on the columns first..first+n-1. The geometry is that of the search of the rows around them (see neighborForcesColumn)
template <class PF>
// cppcheck-suppress passedByValue
__global__ void forcesOnColumns (const PF pairs, const NeighborSumsGeometry geometry, const std::size_t first, const std::size_t n,
                                 const double *forcesOnSums, double *forces) {
  const std::size_t t = globalThread();
  if (t >= n) {
    return;
  }
  const Vector f = neighborForcesColumn (pairs, geometry, forcesOnSums, first + t);
  for (unsigned k = 0; k < 3; ++k) {
    forces[3 * t + k] = f[k];
  }
}

/// The sum over the parts of each row, in order: in[(row*nslices+slice)*ncomponents+k] in out[row*ncomponents+k]
__global__ void sumSlices (const std::size_t rows, const unsigned nslices, const unsigned ncomponents, const double *in, double *out) {
  const std::size_t e = globalThread();
  if (e >= rows * ncomponents) {
    return;
  }
  const std::size_t row = e / ncomponents;
  const std::size_t k = e % ncomponents;
  double sum = 0.0;
  for (unsigned slice = 0; slice < nslices; ++slice) {
    sum += in[(row * nslices + slice) * ncomponents + k];
  }
  out[e] = sum;
}

/// An array of the CPU copied to the GPU. The copies are queued: between two of them the stream must be waited for
template <typename T>
class Upload {
  static_assert (std::is_trivially_copyable<T>::value, "the bytes of the elements are copied");
  CUDAHELPERS::pinnedBuffer<T> host;
  CUDAHELPERS::deviceBuffer<T> device;
public:
  const T *copy (const T *data, const std::size_t n, cudaStream_t stream) {
    if (n == 0) {
      return nullptr;
    }
    host.resize (n);
    device.resize (n);
    std::memcpy (host.data(), data, n * sizeof (T));
    CUDAHELPERS::cudaCheck (cudaMemcpyAsync (device.data(), host.data(), n * sizeof (T), cudaMemcpyHostToDevice, stream), "cudaMemcpyAsync");
    return device.data();
  }
};

/// Results on the GPU, and their copy on the CPU
class Download {
  CUDAHELPERS::pinnedBuffer<double> host;
  CUDAHELPERS::deviceBuffer<double> device;
public:
  double *resize (const std::size_t n) {
    device.resize (n);
    host.resize (n);
    return device.data();
  }
  /// The copy is queued: it is in data() after the stream has been waited for
  void copy (cudaStream_t stream) {
    CUDAHELPERS::cudaCheck (cudaMemcpyAsync (host.data(), device.data(), device.size() * sizeof (double), cudaMemcpyDeviceToHost, stream), "cudaMemcpyAsync");
  }
  const double *data() const {
    return host.data();
  }
};

/// The cells of a group
struct UploadCells {
  Upload<unsigned> starts;
  Upload<unsigned> tots;
  Upload<unsigned> lists;
  Upload<Vector> positions;
  LinkCellsView copy (const LinkCellsView &cells, cudaStream_t stream) {
    LinkCellsView view = cells;
    view.starts = starts.copy (cells.starts, cells.ncellstot, stream);
    view.tots = tots.copy (cells.tots, cells.ncellstot, stream);
    view.lists = lists.copy (cells.lists, cells.natoms, stream);
    view.positions = positions.copy (cells.positions, cells.natoms, stream);
    return view;
  }
};

/// The calculation, with its memory on the GPU
class Sums {
  /// the first member, so that it is destroyed after the buffers have been freed on their GPU
  CUDAHELPERS::deviceGuard destructorGuard;
  const int gpu;
  CUDAHELPERS::deviceStream stream;
  Upload<double> positions;
  Upload<Pbc> pbc;
  UploadCells columnCells;
  UploadCells rowCells;
  Upload<double> forcesOnSums;
  /// the results of the parts of the search, if there is more than one
  CUDAHELPERS::deviceBuffer<double> slices;
  Download sums;
  Download rowForces;
  Download columnForces;
  CUDAHELPERS::deviceBuffer<double> virials;
  Download virial;
  /// that of the last call to calculate
  NeighborSumsGeometry geometry;

  Tasks makeTasks (const NeighborSumsInput &in) const {
    Tasks tasks;
    tasks.first = in.first;
    tasks.count = in.count;
    tasks.slices = in.slices;
    tasks.firstSlice = in.firstSlice;
    tasks.nslices = in.endSlice - in.firstSlice;
    // the lists of the cells have all the rows, if this process computes them all
    if (geometry.usecells && geometry.symmetric && in.count == geometry.ncols) {
      tasks.order = geometry.cells.lists;
    }
    return tasks;
  }
  void wait() {
    CUDAHELPERS::cudaCheck (cudaStreamSynchronize (stream), "cudaStreamSynchronize");
  }
  void addSlices (const Tasks &tasks, const unsigned ncomponents, double *out) {
    sumSlices<<<blocksFor (tasks.count * ncomponents), threadsPerBlock, 0, stream>>> (tasks.count, tasks.nslices, ncomponents, slices.data(), out);
    CUDAHELPERS::cudaCheck (cudaGetLastError(), "sumSlices");
  }
public:
  /// The GPU must be the current one, here and in the functions below
  explicit Sums (const int device) : gpu (device) {}
  Sums (const Sums &) = delete;
  Sums &operator= (const Sums &) = delete;
  ~Sums() {
    destructorGuard.enterNoThrow (gpu);
    // the queued work must end before its buffers are freed
    cudaStreamSynchronize (stream);
  }
  template <class PF>
  void calculate (const NeighborSumsInput &in, const PF &pairs, double *result);
  template <class PF>
  void apply (const NeighborSumsInput &in, const PF &pairs, const NeighborSumsGeometry *columns, const std::vector<double> &fsums, std::vector<double> &forces);
};

template <class PF>
void Sums::calculate (const NeighborSumsInput &in, const PF &pairs, double *result) {
  static_assert (std::is_trivially_copyable<PF>::value, "the arguments of a kernel are copied to the GPU");
  geometry = in.geometry;
  geometry.positions = positions.copy (in.geometry.positions, 3 * in.natoms, stream);
  geometry.pbc = pbc.copy (in.geometry.pbc, 1, stream);
  if (geometry.usecells) {
    geometry.cells = columnCells.copy (in.geometry.cells, stream);
  }
  const Tasks tasks = makeTasks (in);
  const std::size_t n = tasks.count * pairs.ncomponents;
  double *out = sums.resize (n);
  double *taskSums = out;
  if (tasks.nslices > 1) {
    slices.resize (tasks.size() * pairs.ncomponents);
    taskSums = slices.data();
  }
  sumRows<PF><<<blocksFor (tasks.size()), threadsPerBlock, 0, stream>>> (pairs, geometry, tasks, taskSums);
  CUDAHELPERS::cudaCheck (cudaGetLastError(), "sumRows");
  if (tasks.nslices > 1) {
    addSlices (tasks, pairs.ncomponents, out);
  }
  sums.copy (stream);
  wait();
  std::copy (sums.data(), sums.data() + n, result);
}

template <class PF>
void Sums::apply (const NeighborSumsInput &in, const PF &pairs, const NeighborSumsGeometry *columns, const std::vector<double> &fsums, std::vector<double> &forces) {
  // the positions and the cells of the columns are on the GPU since calculate
  const double *devForcesOnSums = forcesOnSums.copy (fsums.data(), in.nrows * pairs.ncomponents, stream);
  const Tasks tasks = makeTasks (in);
  double *out = rowForces.resize (3 * tasks.count);
  double *taskForces = out;
  if (tasks.nslices > 1) {
    slices.resize (3 * tasks.size());
    taskForces = slices.data();
  }
  const unsigned blocks = blocksFor (tasks.size());
  virials.resize (std::size_t (nvirial) * blocks);
  forcesOnRows<PF><<<blocks, threadsPerBlock, CUDAHELPERS::blockReduceMemory<nvirial, double> (threadsPerBlock), stream>>> (
    pairs, geometry, tasks, devForcesOnSums, taskForces, virials.data());
  CUDAHELPERS::cudaCheck (cudaGetLastError(), "forcesOnRows");
  if (tasks.nslices > 1) {
    addSlices (tasks, 3, out);
  }
  rowForces.copy (stream);
  double *devVirial = virial.resize (nvirial);
  CUDAHELPERS::reducePartials<double><<<nvirial, CUDAHELPERS::reducePartialsThreads, 0, stream>>> (virials.data(), blocks, devVirial);
  CUDAHELPERS::cudaCheck (cudaGetLastError(), "reducePartials");
  virial.copy (stream);

  // the columns of the parts of the search done by this process: all of them, unless the processes share them
  std::size_t firstColumn = 0;
  std::size_t ncolumns = 0;
  if (columns) {
    const std::size_t ncols = in.geometry.ncols;
    firstColumn = (in.firstSlice * ncols) / in.slices;
    ncolumns = (in.endSlice * ncols) / in.slices - firstColumn;
  }
  if (ncolumns > 0) {
    NeighborSumsGeometry g = *columns;
    g.positions = geometry.positions;
    g.pbc = geometry.pbc;
    if (g.usecells) {
      g.cells = rowCells.copy (columns->cells, stream);
    }
    // the rows of the search are numbered from the first one of this process
    forcesOnColumns<PF><<<blocksFor (ncolumns), threadsPerBlock, 0, stream>>> (
      pairs, g, firstColumn, ncolumns, devForcesOnSums + in.first * pairs.ncomponents, columnForces.resize (3 * ncolumns));
    CUDAHELPERS::cudaCheck (cudaGetLastError(), "forcesOnColumns");
    columnForces.copy (stream);
  }
  wait();
  // each row and each column is a different atom of the action
  std::copy (rowForces.data(), rowForces.data() + 3 * tasks.count, forces.begin() + 3 * (in.geometry.rowstart + in.first));
  if (ncolumns > 0) {
    std::copy (columnForces.data(), columnForces.data() + 3 * ncolumns, forces.begin() + 3 * (in.geometry.colstart + firstColumn));
  }
  std::copy (virial.data(), virial.data() + nvirial, forces.begin() + 3 * in.natoms);
}

class CudaNeighborSums :
  public NeighborSumsBackend {
  const int gpu;
/// Created by the first call to calculate
  std::unique_ptr<Sums> sums;
/// Calls f with the calculation. After an error nothing is kept: the next call to calculate creates everything again
/// (the destructor waits for the queued work)
  template<class F>
  void run(F&& f) {
    CUDAHELPERS::deviceGuard guard(gpu);
    try {
      if(!sums) {
        sums=std::make_unique<Sums>(gpu);
      }
      f(*sums);
    } catch(...) {
      sums.reset();
      throw;
    }
  }
public:
  explicit CudaNeighborSums(const Action& action):
    gpu(CUDAHELPERS::chooseGPU(action)) {
    if(gpu<0) {
      plumed_merror("no GPU available");
    }
  }
  bool gathersColumns() const override {
    return true;
  }
  void calculate(const NeighborSumsInput& in,const ContactPairs& pairs,double* result) override {
    run([&](Sums& s) {
      s.calculate(in,pairs,result);
    });
  }
  void calculate(const NeighborSumsInput& in,const SphericalHarmonicPairs& pairs,double* result) override {
    run([&](Sums& s) {
      s.calculate(in,pairs,result);
    });
  }
  void apply(const NeighborSumsInput& in,const ContactPairs& pairs,const NeighborSumsGeometry* columns,
             const std::vector<double>& forcesOnSums,std::vector<double>& forces) override {
    run([&](Sums& s) {
      s.apply(in,pairs,columns,forcesOnSums,forces);
    });
  }
  void apply(const NeighborSumsInput& in,const SphericalHarmonicPairs& pairs,const NeighborSumsGeometry* columns,
             const std::vector<double>& forcesOnSums,std::vector<double>& forces) override {
    run([&](Sums& s) {
      s.apply(in,pairs,columns,forcesOnSums,forces);
    });
  }
};

GpuBackendRegistration<NeighborSumsBackend,CudaNeighborSums> registration("CUDA");

}

}
}
