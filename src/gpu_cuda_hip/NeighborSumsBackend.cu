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
The sums over the neighbors of COORDINATIONNUMBER, Q1,...,Q6, FCCUBIC and LOCAL_Q1,...,LOCAL_Q6 with USEGPU GPU_BACKEND=CUDA
(symfunc/NeighborSumsBackend.h).

The kernels are the functions of the CPU (symfunc/NeighborSums.h), as with OpenACC (gpu_openacc/NeighborSums.cpp): only the positions
and the cells go to the GPU, and only the sums and the forces come back (for LOCAL_Qn also the vectors of the atoms, and the forces on them). There is one thread for each row; with few rows (no
cells) the columns are split in blocks, one for each thread, and the results of the blocks of a row are then summed in order.
With GROUP the threads take the rows in the order of the cells: those that run together then find their neighbors at the same
points of the search, and wait less for each other (10 to 18% less time for a step with 20000 and 100000 atoms at random, on an A100).

The neighbors found with the cells are first collected in a list on the GPU (PackedNeighbors), that is used for the sums and again for the
forces. The threads that run together find their neighbors at different points of the search: without the list each pair is computed
while most of the other threads wait. On an A100 a step takes 24 to 63% less time for Q6, that has the slowest pairs, and from 12% less to
2% more for COORDINATIONNUMBER. The list has one word for each neighbor, to be small: with 28 bytes (the vector too) COORDINATIONNUMBER
of 100000 atoms took twice as long.

There are no atomics in the sums, so the results do not depend on the scheduling. With GROUP the force on an atom is gathered from its own
neighbors. With GROUPA and GROUPB the forces on the second group are gathered too, by a kernel with a thread for each of its
atoms, which searches the atoms of the first group: each pair is computed twice in the backward pass.
*/
#include "symfunc/NeighborSumsBackend.h"
#include "core/Action.h"
#include "tools/Exception.h"
#include "tools/Pbc.h"

#include "cudaHelpers.cuh"

#include <cstddef>
#include <cstdint>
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

/// The neighbors of the atom of each thread. Each is a word: its place in the cells and the periodic image, from which the vector is computed again
struct PackedNeighbors {
  /// the k-th neighbor of the thread t is words[k*stride+t]
  std::uint32_t *words = nullptr;
  /// how many they are. If they are more than max only the first ones are in the list, that cannot be used: the atom is searched again
  unsigned *counts = nullptr;
  /// the position of the atom, wrapped in the box as those of the cells
  Vector *origins = nullptr;
  std::size_t stride = 0;
  unsigned max = 0;
  /// The images are -2,...,2 along each lattice vector: the search needs -1, 0 and 1, one more is for an atom on the border of the
  /// box, that because of the rounding can be wrapped to the other side here and not there
  static constexpr unsigned imagesPerVector = 5;
  static constexpr unsigned images = imagesPerVector * imagesPerVector * imagesPerVector;
  /// The largest number of atoms in the cells
  static constexpr std::size_t maxAtoms = std::numeric_limits<std::uint32_t>::max() / images;

  __host__ __device__ bool complete (const std::size_t t) const {
    return counts && counts[t] <= max;
  }
};

/// Writes the list of a thread
struct CollectNeighbors {
  const PackedNeighbors &list;
  const LinkCellsView &cells;
  const std::size_t t = 0;
  const unsigned self = 0;
  const Vector origin;
  unsigned n = 0;
  /// A candidate (see forEachCandidate): those within the cutoff of the cells
  __host__ __device__ void operator() (const std::size_t j, const Vector &d) {
    if (d.modulo2() > cells.cutoff2 || cells.lists[j] == self) {
      return;
    }
    if (n < list.max) {
      const Vector image = matmul (cells.invBoxT, d - (cells.positions[j] - origin));
      unsigned code = 0;
      for (unsigned k = 0; k < 3; ++k) {
        code = code * PackedNeighbors::imagesPerVector + static_cast<unsigned> (static_cast<int> (std::floor (image[k] + 0.5)) + 2);
      }
      list.words[n * list.stride + t] = static_cast<std::uint32_t> (j) * PackedNeighbors::images + code;
    }
    ++n;
  }
};

/// The neighbors of the rows order[0..n-1], or first..first+n-1 if order is a null pointer. largest is the largest number of
/// neighbors of an atom, only if it is more than list.max
// cppcheck-suppress passedByValue
__global__ void collectNeighbors (const NeighborSumsGeometry geometry, const PackedNeighbors list, const std::size_t first, const std::size_t n,
                                  const unsigned *order, unsigned *largest) {
  const std::size_t t = CUDAHELPERS::globalThread();
  if (t >= n) {
    return;
  }
  const std::size_t r = order ? order[t] : first + t;
  const std::size_t i = geometry.rowstart + r;
  const Vector x (geometry.positions[3 * i], geometry.positions[3 * i + 1], geometry.positions[3 * i + 2]);
  // wrapped as in forEachCandidate
  Vector origin = x;
  if (!geometry.cells.nopbc) {
    Vector scaled = matmul (geometry.cells.invBoxT, x);
    for (unsigned k = 0; k < 3; ++k) {
      scaled[k] = Tools::pbc (scaled[k]);
    }
    origin = matmul (geometry.cells.boxT, scaled);
  }
  CollectNeighbors collect {list, geometry.cells, t, geometry.symmetric ? static_cast<unsigned> (r) : std::numeric_limits<unsigned>::max(), origin};
  forEachCandidate (geometry.cells, x, collect);
  list.origins[t] = origin;
  list.counts[t] = collect.n;
  if (collect.n > list.max) {
    atomicMax (largest, collect.n);
  }
}

/// The geometry for the thread t, with the list of its neighbors (if there is one)
struct ListedGeometry : public NeighborSumsGeometry {
  const PackedNeighbors list;
  const std::size_t t;
  __host__ __device__ ListedGeometry (const NeighborSumsGeometry &g, const PackedNeighbors &l, const std::size_t thread) :
    NeighborSumsGeometry (g), list (l), t (thread) {}
};

/// Called by the functions of NeighborSums.h: the neighbors from the list, in the order of the search
template <class Visitor>
__host__ __device__ inline void neighborSumsVisit (const ListedGeometry &g, const Vector &x, const unsigned self, Visitor &visit,
    const unsigned slice = 0, const unsigned nslices = 1) {
  const PackedNeighbors &list = g.list;
  if (!list.complete (g.t)) {
    neighborSumsVisit (static_cast<const NeighborSumsGeometry &> (g), x, self, visit, slice, nslices);
    return;
  }
  constexpr unsigned base = PackedNeighbors::imagesPerVector;
  const unsigned count = list.counts[g.t];
  const Vector origin = list.origins[g.t];
  NeighborSumsCutoff<Visitor> cutoff (g, x, self, visit);
  for (unsigned k = 0; k < count; ++k) {
    const std::uint32_t word = list.words[k * list.stride + g.t];
    const std::size_t j = word / PackedNeighbors::images;
    const int code = static_cast<int> (word % PackedNeighbors::images);
    // the same operations, in the same order, as in forEachCandidate
    const Vector shift = (double (code / base % base) - 2.0) * g.cells.lattice[1] + (double (code % base) - 2.0) * g.cells.lattice[2]
                         + (double (code / (base * base)) - 2.0) * g.cells.lattice[0];
    const Vector d = g.cells.positions[j] + (shift - origin);
    cutoff (j, d);
  }
}

/// The size of the arrays of a thread for the vector of an atom (VectorPairs)
template <class PF>
constexpr unsigned featuresOfThread = PF::maxFeatures > 0 ? PF::maxFeatures : 1;

/// The number of blocks for a thread for each of n elements
unsigned blocksFor (const std::size_t n) {
  return CUDAHELPERS::blocksFor (n, threadsPerBlock);
}

/// sums[task*ncomponents+k]
template <class PF>
// the arguments of a kernel are copied to the GPU
// cppcheck-suppress passedByValue
__global__ void sumRows (const PF pairs, const NeighborSumsGeometry geometry, const PackedNeighbors list, const Tasks tasks, double *sums) {
  const std::size_t t = CUDAHELPERS::globalThread();
  if (t >= tasks.size()) {
    return;
  }
  // a copy of the thread: the sums are updated for each pair
  double sum[PF::maxComponents] = {};
  neighborSumsRow (pairs, ListedGeometry (geometry, list, t), tasks.row (t), sum, tasks.slice (t), tasks.slices);
  for (unsigned k = 0; k < pairs.ncomponents; ++k) {
    sums[tasks.output (t) * pairs.ncomponents + k] = sum[k];
  }
}

/// The forces on the columns are computed by forcesOnColumns
struct NoColumns {
  __host__ __device__ void add (unsigned, double, double, double) const {}
};

/// forces[3*task+k], and the virial of each block (see blockReduceToPartials). With VectorPairs also
/// featureForces[task*nfeatures+k], the forces on the vector of the row
template <class PF>
// cppcheck-suppress passedByValue
__global__ void forcesOnRows (const PF pairs, const NeighborSumsGeometry geometry, const PackedNeighbors list, const Tasks tasks,
                              const double *forcesOnSums, double *forces, double *featureForces, double *virials) {
  const std::size_t t = CUDAHELPERS::globalThread();
  double virial[nvirial] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
  if (t < tasks.size()) {
    NoColumns columns;
    double ff[featuresOfThread<PF>] = {};
    const Vector f = neighborForcesRow (pairs, ListedGeometry (geometry, list, t), forcesOnSums, tasks.row (t), columns, virial,
                                        tasks.slice (t), tasks.slices, ff);
    for (unsigned k = 0; k < 3; ++k) {
      forces[3 * tasks.output (t) + k] = f[k];
    }
    if constexpr (PF::maxFeatures > 0) {
      for (unsigned k = 0; k < pairs.nfeatures; ++k) {
        featureForces[tasks.output (t) * pairs.nfeatures + k] = ff[k];
      }
    }
  }
  CUDAHELPERS::blockReduceToPartials<nvirial> (virial, CUDAHELPERS::dynamicSharedMemory<double>(), virials, blockIdx.x, gridDim.x);
}

/// The forces on the columns first..first+n-1. The geometry is that of the search of the rows around them (see neighborForcesColumn)
template <class PF>
// cppcheck-suppress passedByValue
__global__ void forcesOnColumns (const PF pairs, const NeighborSumsGeometry geometry, const PackedNeighbors list, const std::size_t first,
                                 const std::size_t n, const double *forcesOnSums, double *forces, double *featureForces) {
  const std::size_t t = CUDAHELPERS::globalThread();
  if (t >= n) {
    return;
  }
  double ff[featuresOfThread<PF>] = {};
  const Vector f = neighborForcesColumn (pairs, ListedGeometry (geometry, list, t), forcesOnSums, first + t, ff);
  for (unsigned k = 0; k < 3; ++k) {
    forces[3 * t + k] = f[k];
  }
  if constexpr (PF::maxFeatures > 0) {
    for (unsigned k = 0; k < pairs.nfeatures; ++k) {
      featureForces[t * pairs.nfeatures + k] = ff[k];
    }
  }
}

/// The sum over the parts of each row, in order: in[(row*nslices+slice)*ncomponents+k] in out[row*ncomponents+k]
__global__ void sumSlices (const std::size_t rows, const unsigned nslices, const unsigned ncomponents, const double *in, double *out) {
  const std::size_t e = CUDAHELPERS::globalThread();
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

/// The cells of a group
struct UploadCells {
  CUDAHELPERS::mirroredBuffer<unsigned> starts;
  CUDAHELPERS::mirroredBuffer<unsigned> tots;
  CUDAHELPERS::mirroredBuffer<unsigned> lists;
  CUDAHELPERS::mirroredBuffer<Vector> positions;
  LinkCellsView copy (const LinkCellsView &cells, cudaStream_t stream) {
    LinkCellsView view = cells;
    view.starts = starts.copy (cells.starts, cells.ncellstot, stream);
    view.tots = tots.copy (cells.tots, cells.ncellstot, stream);
    view.lists = lists.copy (cells.lists, cells.natoms, stream);
    view.positions = positions.copy (cells.positions, cells.natoms, stream);
    return view;
  }
};

/// The memory of the lists of a group
class NeighborListMemory {
  struct Buffers {
    CUDAHELPERS::deviceBuffer<std::uint32_t> words;
    CUDAHELPERS::deviceBuffer<unsigned> counts;
    CUDAHELPERS::deviceBuffer<Vector> origins;
    /// see collectNeighbors. Only after the first list
    CUDAHELPERS::mirroredBuffer<unsigned> largest;
    bool used = false;
  };
  /// a null pointer after release
  std::unique_ptr<Buffers> buffers = std::make_unique<Buffers>();
  /// the room for the neighbors of an atom: it grows when they are more
  std::size_t max = 64;
  /// but not beyond 1 GB for all the atoms: a few atoms with many neighbors would need it for each atom
  static constexpr std::size_t maxWords = std::size_t (1) << 28;
public:
  /// Frees the memory: from now on the lists are empty. The stream must have been waited for
  /// @return false if it was already done
  bool release() {
    const bool released = buffers != nullptr;
    buffers.reset();
    return released;
  }
  /// Queues the search (see collectNeighbors). The lists are empty (never complete) if the neighbors are not found with the cells,
  /// or after release: the cells are then searched again for the forces, as for the atoms with more than max neighbors.
  /// The stream must have been waited for since the previous call
  PackedNeighbors collect (const NeighborSumsGeometry &g, const std::size_t first, const std::size_t n, const unsigned *order, cudaStream_t stream) {
    PackedNeighbors list;
    if (!buffers || !g.usecells || n == 0 || n > maxWords || g.cells.natoms > PackedNeighbors::maxAtoms) {
      return list;
    }
    Buffers &b = *buffers;
    if (b.used && b.largest.data()[0] > max) {
      // some more, as the atoms move
      max = b.largest.data()[0] + b.largest.data()[0] / 8;
    }
    const std::size_t room = std::min (max, maxWords / n);
    b.words.resize (room * n);
    b.counts.resize (n);
    b.origins.resize (n);
    list.words = b.words.data();
    list.counts = b.counts.data();
    list.origins = b.origins.data();
    list.stride = n;
    list.max = static_cast<unsigned> (room);
    unsigned *devLargest = b.largest.resize (1);
    b.largest.zero (0, 1, stream);
    collectNeighbors<<<blocksFor (n), threadsPerBlock, 0, stream>>> (g, list, first, n, order, devLargest);
    CUDAHELPERS::cudaCheck (cudaGetLastError(), "collectNeighbors");
    b.largest.download (0, 1, stream);
    b.used = true;
    return list;
  }
};

/// The calculation, with its memory on the GPU
class Sums {
  /// the first member, so that it is destroyed after the buffers have been freed on their GPU
  CUDAHELPERS::deviceGuard destructorGuard;
  const int gpu;
  CUDAHELPERS::deviceStream stream;
  CUDAHELPERS::mirroredBuffer<double> positions;
  CUDAHELPERS::mirroredBuffer<Pbc> pbc;
  UploadCells columnCells;
  UploadCells rowCells;
  CUDAHELPERS::mirroredBuffer<double> forcesOnSums;
  /// the results of the parts of the search, if there is more than one
  CUDAHELPERS::deviceBuffer<double> slices;
  CUDAHELPERS::mirroredBuffer<double> sums;
  CUDAHELPERS::mirroredBuffer<double> rowForces;
  CUDAHELPERS::mirroredBuffer<double> columnForces;
  CUDAHELPERS::deviceBuffer<double> virials;
  CUDAHELPERS::mirroredBuffer<double> virial;
  /// the vectors of the atoms, and the forces on them (VectorPairs)
  CUDAHELPERS::mirroredBuffer<double> rowFeatures;
  CUDAHELPERS::mirroredBuffer<double> columnFeatures;
  CUDAHELPERS::mirroredBuffer<double> rowFeatureForces;
  CUDAHELPERS::mirroredBuffer<double> columnFeatureForces;
  NeighborListMemory rowListMemory;
  NeighborListMemory columnListMemory;
  /// those of the last call to calculate
  NeighborSumsGeometry geometry;
  PackedNeighbors rowList;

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
  /// The pairs with the vectors on the GPU: they are sent there by calculate
  template <class PF>
  PF pairsOnGpu (const PF &pairs) {
    PF result = pairs;
    if constexpr (PF::maxFeatures > 0) {
      result.rowFeatures = rowFeatures.devicePtr();
      result.columnFeatures = geometry.symmetric ? result.rowFeatures : columnFeatures.devicePtr();
    }
    return result;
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
  /// Calls f, that is calculate or apply. If there is not enough memory, for the lists or for anything else, the lists are freed and f
  /// is called again: they only make the calculation faster
  template <class F>
  void withOptionalLists (F &&f) {
    try {
      f();
      return;
    } catch (const CUDAHELPERS::outOfMemory &) {
      // the queued kernels use the lists
      wait();
      rowList = PackedNeighbors();
      const bool rows = rowListMemory.release();
      const bool columns = columnListMemory.release();
      if (!rows && !columns) {
        throw;
      }
    }
    f();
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
  if constexpr (PF::maxFeatures > 0) {
    rowFeatures.copy (pairs.rowFeatures, in.nrows * pairs.nfeatures, stream);
    if (!geometry.symmetric) {
      columnFeatures.copy (pairs.columnFeatures, geometry.ncols * pairs.nfeatures, stream);
    }
  }
  const Tasks tasks = makeTasks (in);
  const std::size_t n = tasks.count * pairs.ncomponents;
  double *out = sums.resize (n);
  double *taskSums = out;
  if (tasks.nslices > 1) {
    slices.resize (tasks.size() * pairs.ncomponents);
    taskSums = slices.data();
  }
  rowList = rowListMemory.collect (geometry, tasks.first, tasks.count, tasks.order, stream);
  sumRows<PF><<<blocksFor (tasks.size()), threadsPerBlock, 0, stream>>> (pairsOnGpu (pairs), geometry, rowList, tasks, taskSums);
  CUDAHELPERS::cudaCheck (cudaGetLastError(), "sumRows");
  if (tasks.nslices > 1) {
    addSlices (tasks, pairs.ncomponents, out);
  }
  sums.download (0, sums.size(), stream);
  wait();
  sums.copyTo (result, 0, n);
}

template <class PF>
void Sums::apply (const NeighborSumsInput &in, const PF &pairs, const NeighborSumsGeometry *columns, const std::vector<double> &fsums, std::vector<double> &forces) {
  // the positions, the cells of the columns, the vectors and the lists of the rows are on the GPU since calculate
  PF devPairs = pairsOnGpu (pairs);
  const double *devForcesOnSums = forcesOnSums.copy (fsums.data(), in.nrows * pairs.ncomponents, stream);
  const Tasks tasks = makeTasks (in);
  double *out = rowForces.resize (3 * tasks.count);
  double *taskForces = out;
  if (tasks.nslices > 1) {
    slices.resize (3 * tasks.size());
    taskForces = slices.data();
  }
  // with the vectors there is only one part
  const std::size_t rowFeatureCount = tasks.count * pairs.nfeatures;
  double *devRowFeatureForces = rowFeatureCount > 0 ? rowFeatureForces.resize (rowFeatureCount) : nullptr;
  const unsigned blocks = blocksFor (tasks.size());
  virials.resize (std::size_t (nvirial) * blocks);
  forcesOnRows<PF><<<blocks, threadsPerBlock, CUDAHELPERS::blockReduceMemory<nvirial, double> (threadsPerBlock), stream>>> (
    devPairs, geometry, rowList, tasks, devForcesOnSums, taskForces, devRowFeatureForces, virials.data());
  CUDAHELPERS::cudaCheck (cudaGetLastError(), "forcesOnRows");
  if (tasks.nslices > 1) {
    addSlices (tasks, 3, out);
  }
  rowForces.download (0, rowForces.size(), stream);
  if (rowFeatureCount > 0) {
    rowFeatureForces.download (0, rowFeatureCount, stream);
  }
  double *devVirial = virial.resize (nvirial);
  CUDAHELPERS::reducePartials<double><<<nvirial, CUDAHELPERS::reducePartialsThreads, 0, stream>>> (virials.data(), blocks, devVirial);
  CUDAHELPERS::cudaCheck (cudaGetLastError(), "reducePartials");
  virial.download (0, virial.size(), stream);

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
    const PackedNeighbors list = columnListMemory.collect (g, firstColumn, ncolumns, nullptr, stream);
    const std::size_t columnFeatureCount = ncolumns * pairs.nfeatures;
    double *devColumnFeatureForces = columnFeatureCount > 0 ? columnFeatureForces.resize (columnFeatureCount) : nullptr;
    // the rows of the search are numbered from the first one of this process
    if constexpr (PF::maxFeatures > 0) {
      devPairs.rowFeatures += in.first * pairs.nfeatures;
    }
    forcesOnColumns<PF><<<blocksFor (ncolumns), threadsPerBlock, 0, stream>>> (
      devPairs, g, list, firstColumn, ncolumns, devForcesOnSums + in.first * pairs.ncomponents, columnForces.resize (3 * ncolumns),
      devColumnFeatureForces);
    CUDAHELPERS::cudaCheck (cudaGetLastError(), "forcesOnColumns");
    columnForces.download (0, columnForces.size(), stream);
    if (columnFeatureCount > 0) {
      columnFeatureForces.download (0, columnFeatureCount, stream);
    }
  }
  wait();
  // each row and each column is a different atom of the action
  rowForces.copyTo (forces.data() + 3 * (in.geometry.rowstart + in.first), 0, 3 * tasks.count);
  if (ncolumns > 0) {
    columnForces.copyTo (forces.data() + 3 * (in.geometry.colstart + firstColumn), 0, 3 * ncolumns);
  }
  virial.copyTo (forces.data() + 3 * in.natoms, 0, nvirial);
  if (rowFeatureCount > 0) {
    double *onRows = forces.data() + 3 * in.natoms + nvirial;
    rowFeatureForces.copyTo (onRows + in.first * pairs.nfeatures, 0, rowFeatureCount);
    if (ncolumns > 0) {
      columnFeatureForces.copyTo (onRows + (in.nrows + firstColumn) * pairs.nfeatures, 0, ncolumns * pairs.nfeatures);
    }
  }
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
      sums->withOptionalLists([&]() {
        f(*sums);
      });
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
  void calculate(const NeighborSumsInput& in,const MomentPairs& pairs,double* result) override {
    run([&](Sums& s) {
      s.calculate(in,pairs,result);
    });
  }
  void calculate(const NeighborSumsInput& in,const SphericalHarmonicPairs& pairs,double* result) override {
    run([&](Sums& s) {
      s.calculate(in,pairs,result);
    });
  }
  void calculate(const NeighborSumsInput& in,const FccubicPairs& pairs,double* result) override {
    run([&](Sums& s) {
      s.calculate(in,pairs,result);
    });
  }
  void calculate(const NeighborSumsInput& in,const VectorPairs& pairs,double* result) override {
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
  void apply(const NeighborSumsInput& in,const MomentPairs& pairs,const NeighborSumsGeometry* columns,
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
  void apply(const NeighborSumsInput& in,const FccubicPairs& pairs,const NeighborSumsGeometry* columns,
             const std::vector<double>& forcesOnSums,std::vector<double>& forces) override {
    run([&](Sums& s) {
      s.apply(in,pairs,columns,forcesOnSums,forces);
    });
  }
  void apply(const NeighborSumsInput& in,const VectorPairs& pairs,const NeighborSumsGeometry* columns,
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
