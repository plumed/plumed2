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
The Debye sum of SAXS and SANS with USEGPU GPU_BACKEND=CUDA (isdb/SAXSDebyeBackend.h), in double or single precision.

The algorithm is that of the OpenACC backend (gpu_openacc/OpenACCDebye.cpp), with the same loop over the q values
(isdb/DebyeKernel.h): one thread for each particle i of this process, chunk of q values and tile of particles j. Each pair is
computed twice (for i and for j), so that a thread writes only its own results: there are no atomics, and the results do not
depend on the scheduling. In single precision only the pairs are: the sums over the tiles, over the particles and over the q
values are done in double precision.

The kernels have no communication between the threads (but for the last sum), so nothing depends on the size of the warps.
*/
#include "isdb/DebyeKernel.h"
#include "isdb/SAXSDebyeBackend.h"
#include "core/Action.h"
#include "tools/Exception.h"
#include "tools/Log.h"

#include "cudaHelpers.cuh"

#include <algorithm>
#include <cstddef>
#include <limits>
#include <memory>
#include <string>
#include <type_traits>
#include <vector>

namespace PLMD {
namespace isdb {

namespace {

/// Number of q values of a thread: its accumulators must stay in registers
template <typename T>
constexpr std::size_t qPerThread = std::is_same<T, float>::value ? 16 : 8;
/// When there are fewer threads than this the loop over j is split in tiles, whose results are then summed in a fixed order
constexpr std::size_t targetThreads = 131072;
constexpr std::size_t maxTiles = 64;
/// The largest number of particles j in a tile, if it is not zero. In single precision a sum of many similar terms loses digits
/// (up to about 7e-9 of the sum for each term): the threads sum a limited number of them, and the tiles are summed in double precision
template <typename T>
constexpr std::size_t maxTileSize = std::is_same<T, float>::value ? 1024 : 0;
constexpr unsigned threadsPerBlock = 128;

/// The work of a process: the rows i = first, first+stride, ... < n for numq q values
struct Work {
  std::size_t n = 0;
  std::size_t numq = 0;
  std::size_t first = 0;
  std::size_t stride = 1;
  /// number of rows, of chunks of q values, and of tiles with tileSize particles j
  std::size_t nmine = 0;
  std::size_t nchunk = 0;
  std::size_t ntile = 0;
  std::size_t tileSize = 0;
  /// when more than ntile tiles are needed the kernels are launched again: the first tile of this launch
  std::size_t firstTile = 0;
  /// elements of the results of a tile: the row m and the q value k are in m*numq+k
  __host__ __device__ std::size_t results() const {
    return nmine * numq;
  }
  __host__ __device__ std::size_t threads() const {
    return nmine * nchunk * ntile;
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
                  "too many particles and q values for one GPU");
  return static_cast<unsigned> (blocks);
}

/// Consecutive threads have consecutive rows and the same chunk and tile, so they read the same j at the same time
template <DebyeVariant variant, typename T>
// the arguments of a kernel are copied to the GPU
// cppcheck-suppress passedByValue
__global__ void sumPairs (const Work work,
                          const T *positions,
                          const T *formFactors,
                          const T *q,
                          const T *eps,
                          const T q0,
                          const T dq,
                          T *intensities,
                          T *gradients) {
  const std::size_t t = globalThread();
  if (t >= work.threads()) {
    return;
  }
  constexpr std::size_t nq = qPerThread<T>;
  const std::size_t m = t % work.nmine;
  const std::size_t ct = t / work.nmine;
  const std::size_t k0 = (ct % work.nchunk) * nq;
  const std::size_t tile = ct / work.nchunk;
  const std::size_t i = work.first + m * work.stride;
  const std::size_t jbegin = (work.firstTile + tile) * work.tileSize;
  const std::size_t jend = jbegin + work.tileSize < work.n ? jbegin + work.tileSize : work.n;
  const T x = positions[3 * i];
  const T y = positions[3 * i + 1];
  const T z = positions[3 * i + 2];
  DebyeSums<T, nq, variant> sums (formFactors + i * work.numq, q, eps, work.numq, k0, q0, dq);
  for (std::size_t j = jbegin; j < jend; ++j) {
    if (j == i) {
      continue;
    }
    sums.add (positions[3 * j] - x, positions[3 * j + 1] - y, positions[3 * j + 2] - z, formFactors + j * work.numq + k0);
  }
  const std::size_t base = tile * work.results() + m * work.numq + k0;
  for (std::size_t l = 0; l < nq; ++l) {
    if (l < sums.size()) {
      intensities[base + l] = sums.intensity[l];
      gradients[3 * (base + l)] = sums.gx[l];
      gradients[3 * (base + l) + 1] = sums.gy[l];
      gradients[3 * (base + l) + 2] = sums.gz[l];
    }
  }
}

/// Sum of the tiles: in[tile*n+r] in out[r], added to its content or not
template <typename T>
__global__ void sumTiles (const std::size_t n, const std::size_t ntile, const bool add, const T *in, double *out) {
  const std::size_t r = globalThread();
  if (r >= n) {
    return;
  }
  double sum = add ? out[r] : 0.0;
  for (std::size_t tile = 0; tile < ntile; ++tile) {
    sum += in[tile * n + r];
  }
  out[r] = sum;
}

/// Sum of the rows, with a block for each q value
constexpr unsigned sumRowsThreads = 256;
__global__ void sumRows (const std::size_t nmine, const std::size_t numq, const double *in, double *out) {
  using BlockReduce = cub::BlockReduce<double, sumRowsThreads>;
  __shared__ typename BlockReduce::TempStorage storage;
  double sum = 0.0;
  for (std::size_t m = threadIdx.x; m < nmine; m += sumRowsThreads) {
    sum += in[m * numq + blockIdx.x];
  }
  const double total = BlockReduce (storage).Sum (sum);
  if (threadIdx.x == 0) {
    out[blockIdx.x] = total;
  }
}

/// forces[m] = sum_k weights[k] gradients[m*numq+k]
__global__ void contractGradients (const std::size_t nmine,
                                   const std::size_t numq,
                                   const double *weights,
                                   const double *gradients,
                                   double *forces) {
  const std::size_t m = globalThread();
  if (m >= nmine) {
    return;
  }
  double x = 0.0;
  double y = 0.0;
  double z = 0.0;
  for (std::size_t k = 0; k < numq; ++k) {
    const double *g = gradients + 3 * (m * numq + k);
    x += weights[k] * g[0];
    y += weights[k] * g[1];
    z += weights[k] * g[2];
  }
  forces[3 * m] = x;
  forces[3 * m + 1] = y;
  forces[3 * m + 2] = z;
}

/// An array of the CPU copied to the GPU, in the precision of the kernels
template <typename T>
class Upload {
  std::vector<double> last;
  CUDAHELPERS::pinnedBuffer<T> host;
  CUDAHELPERS::deviceBuffer<T> device;
public:
  /// data cannot be empty. The copy is queued: the next call must be after the stream has been waited for
  const T *copy (const std::vector<double> &data, cudaStream_t stream) {
    host.resize (data.size());
    device.resize (data.size());
    std::transform (data.begin(), data.end(), host.begin(), [] (const double x) {
      return static_cast<T> (x);
    });
    CUDAHELPERS::cudaCheck (cudaMemcpyAsync (device.data(), host.data(), data.size() * sizeof (T),
                            cudaMemcpyHostToDevice, stream), "cudaMemcpyAsync");
    return device.data();
  }
  /// The same, only if data has changed since the last call
  const T *copyIfChanged (const std::vector<double> &data, cudaStream_t stream) {
    if (last != data) {
      // if something fails the content is not valid
      last.clear();
      copy (data, stream);
      last = data;
    }
    return device.data();
  }
  /// The content of the last copy
  const T *data() const {
    return device.data();
  }
};

/// The calculation in one of the precisions, with its memory on the GPU
template <typename T>
class DebyeSum {
  /// the first member, so that it is destroyed after the buffers have been freed on their GPU
  CUDAHELPERS::deviceGuard destructorGuard;
  const int gpu;
  CUDAHELPERS::deviceStream stream;
  Upload<T> formFactors;
  Upload<T> q;
  Upload<T> eps;
  CUDAHELPERS::pinnedBuffer<T> hostPositions;
  CUDAHELPERS::deviceBuffer<T> positions;
  /// the results of the rows, and those of the tiles of a launch
  CUDAHELPERS::deviceBuffer<double> intensities;
  CUDAHELPERS::deviceBuffer<double> gradients;
  CUDAHELPERS::deviceBuffer<T> tileIntensities;
  CUDAHELPERS::deviceBuffer<T> tileGradients;
  CUDAHELPERS::pinnedBuffer<double> hostGradients;
  CUDAHELPERS::deviceBuffer<double> sum;
  CUDAHELPERS::pinnedBuffer<double> hostSum;
  CUDAHELPERS::deviceBuffer<double> weights;
  CUDAHELPERS::pinnedBuffer<double> hostWeights;
  CUDAHELPERS::deviceBuffer<double> forces;
  CUDAHELPERS::pinnedBuffer<double> hostForces;
  /// that of the last call to start()
  Work work;
  bool hasGradients = false;

  void wait() {
    CUDAHELPERS::cudaCheck (cudaStreamSynchronize (stream), "cudaStreamSynchronize");
  }
  template <typename U>
  void upload (CUDAHELPERS::deviceBuffer<U> &device, const CUDAHELPERS::pinnedBuffer<U> &host) {
    CUDAHELPERS::cudaCheck (cudaMemcpyAsync (device.data(), host.data(), host.size() * sizeof (U),
                            cudaMemcpyHostToDevice, stream), "cudaMemcpyAsync");
  }
  template <typename U>
  void download (CUDAHELPERS::pinnedBuffer<U> &host, const CUDAHELPERS::deviceBuffer<U> &device) {
    host.resize (device.size());
    CUDAHELPERS::cudaCheck (cudaMemcpyAsync (host.data(), device.data(), host.size() * sizeof (U),
                            cudaMemcpyDeviceToHost, stream), "cudaMemcpyAsync");
  }
public:
  /// The GPU must be the current one, here and in the functions below
  explicit DebyeSum (const int device) : gpu (device) {}
  DebyeSum (const DebyeSum &) = delete;
  DebyeSum &operator= (const DebyeSum &) = delete;
  ~DebyeSum() {
    destructorGuard.enterNoThrow (gpu);
    // the queued work must end before its buffers are freed
    cudaStreamSynchronize (stream);
  }
  /// newFormFactors is false if ff has not changed since the last call
  void start (const std::vector<Vector> &pos, const std::vector<double> &ff, bool newFormFactors, const std::vector<double> &qValues,
              unsigned first, unsigned stride, bool deriv);
  void finish (std::vector<double> &result, std::vector<Vector> *deriv);
  void contract (const std::vector<double> &w, std::vector<Vector> &result);
};

template <typename T>
void DebyeSum<T>::start (const std::vector<Vector> &pos, const std::vector<double> &ff, const bool newFormFactors,
                         const std::vector<double> &qValues, const unsigned first, const unsigned stride, const bool deriv) {
  constexpr std::size_t nq = qPerThread<T>;
  work.n = pos.size();
  work.numq = qValues.size();
  work.first = first;
  work.stride = stride;
  work.nmine = first < work.n ? (work.n - 1 - first) / stride + 1 : 0;
  hasGradients = deriv;
  if (work.results() == 0) {
    return;
  }
  // the chunks of q values and, for small systems, the tiles of particles j
  work.nchunk = (work.numq + nq - 1) / nq;
  const std::size_t rowThreads = work.nmine * work.nchunk;
  work.ntile = std::max<std::size_t> (1, std::min ((targetThreads + rowThreads - 1) / rowThreads, std::min (maxTiles, work.n)));
  work.tileSize = (work.n + work.ntile - 1) / work.ntile;
  if (maxTileSize<T> > 0) {
    work.tileSize = std::min (work.tileSize, maxTileSize<T>);
  }

  Vector lo = pos[0];
  Vector hi = pos[0];
  for (const auto &p : pos) {
    for (unsigned d = 0; d < 3; ++d) {
      lo[d] = std::min (lo[d], p[d]);
      hi[d] = std::max (hi[d], p[d]);
    }
  }
  const DebyeGrid grid (qValues);
  // no distance is larger than the diagonal of the box around the particles
  const DebyeVariant variant = grid.variant ((hi - lo).modulo());

  // in single precision the coordinates must be small: only their differences matter
  const Vector origin = std::is_same<T, float>::value ? 0.5 * (lo + hi) : Vector (0.0, 0.0, 0.0);
  hostPositions.resize (3 * work.n);
  positions.resize (3 * work.n);
  for (std::size_t i = 0; i < work.n; ++i) {
    for (unsigned d = 0; d < 3; ++d) {
      hostPositions[3 * i + d] = static_cast<T> (pos[i][d] - origin[d]);
    }
  }
  upload (positions, hostPositions);
  const T *devFormFactors = newFormFactors ? formFactors.copy (ff, stream) : formFactors.data();
  const T *devQ = q.copyIfChanged (qValues, stream);
  const T *devEps = eps.copyIfChanged (grid.eps, stream);

  intensities.resize (work.results());
  gradients.resize (3 * work.results());
  sum.resize (work.numq);
  // the tiles are summed in double precision, unless there is only one that has it already
  T *rowIntensities = nullptr;
  T *rowGradients = nullptr;
  bool tiles = true;
  if constexpr (std::is_same<T, double>::value) {
    tiles = work.ntile > 1;
    rowIntensities = intensities.data();
    rowGradients = gradients.data();
  }
  if (tiles) {
    tileIntensities.resize (work.ntile * work.results());
    tileGradients.resize (3 * work.ntile * work.results());
    rowIntensities = tileIntensities.data();
    rowGradients = tileGradients.data();
  }

  const auto kernel = variant == DebyeVariant::uniform ? &sumPairs<DebyeVariant::uniform, T>
                      : variant == DebyeVariant::taylor ? &sumPairs<DebyeVariant::taylor, T>
                      : &sumPairs<DebyeVariant::exact, T>;
  // there is more than one launch only if the size of the tiles is limited
  for (work.firstTile = 0; work.firstTile * work.tileSize < work.n; work.firstTile += work.ntile) {
    kernel<<<blocksFor (work.threads()), threadsPerBlock, 0, stream>>> (
      work, positions.data(), devFormFactors, devQ, devEps, static_cast<T> (grid.q0), static_cast<T> (grid.dq), rowIntensities, rowGradients);
    CUDAHELPERS::cudaCheck (cudaGetLastError(), "sumPairs");
    if (tiles) {
      const bool add = work.firstTile > 0;
      sumTiles<T><<<blocksFor (work.results()), threadsPerBlock, 0, stream>>> (
        work.results(), work.ntile, add, tileIntensities.data(), intensities.data());
      CUDAHELPERS::cudaCheck (cudaGetLastError(), "sumTiles");
      sumTiles<T><<<blocksFor (3 * work.results()), threadsPerBlock, 0, stream>>> (
        3 * work.results(), work.ntile, add, tileGradients.data(), gradients.data());
      CUDAHELPERS::cudaCheck (cudaGetLastError(), "sumTiles");
    }
  }
  sumRows<<<static_cast<unsigned> (work.numq), sumRowsThreads, 0, stream>>> (work.nmine, work.numq, intensities.data(), sum.data());
  CUDAHELPERS::cudaCheck (cudaGetLastError(), "sumRows");
  // the host memory is pinned: these copies are queued too
  download (hostSum, sum);
  if (hasGradients) {
    download (hostGradients, gradients);
  }
}

template <typename T>
void DebyeSum<T>::finish (std::vector<double> &result, std::vector<Vector> *deriv) {
  plumed_assert (result.size() == work.numq);
  if (work.results() == 0) {
    return;
  }
  wait();
  for (std::size_t k = 0; k < work.numq; ++k) {
    result[k] += hostSum[k];
  }
  if (deriv && hasGradients) {
    plumed_assert (deriv->size() == work.n * work.numq);
    for (std::size_t m = 0; m < work.nmine; ++m) {
      const std::size_t i = work.first + m * work.stride;
      for (std::size_t k = 0; k < work.numq; ++k) {
        const double *g = hostGradients.data() + 3 * (m * work.numq + k);
        (*deriv)[k * work.n + i] += Vector (g[0], g[1], g[2]);
      }
    }
  }
}

template <typename T>
void DebyeSum<T>::contract (const std::vector<double> &w, std::vector<Vector> &result) {
  plumed_assert (w.size() == work.numq);
  plumed_assert (result.size() == work.n);
  if (work.results() == 0) {
    return;
  }
  hostWeights.resize (w.size());
  weights.resize (w.size());
  std::copy (w.begin(), w.end(), hostWeights.begin());
  upload (weights, hostWeights);
  forces.resize (3 * work.nmine);
  contractGradients<<<blocksFor (work.nmine), threadsPerBlock, 0, stream>>> (
    work.nmine, work.numq, weights.data(), gradients.data(), forces.data());
  CUDAHELPERS::cudaCheck (cudaGetLastError(), "contractGradients");
  download (hostForces, forces);
  wait();
  for (std::size_t m = 0; m < work.nmine; ++m) {
    result[work.first + m * work.stride] += Vector (hostForces[3 * m], hostForces[3 * m + 1], hostForces[3 * m + 2]);
  }
}

class CudaDebyeBackend :
  public SAXSDebyeBackend {
  Log& log;
  const std::string label;
  const int gpu;
/// PRECISION=FLOAT
  bool singlePrecision=false;
/// The form factors of the last call to start(). They change only when the solvation is updated
  std::vector<double> formFactors;
/// Their sum in single precision would not be accurate (written in the log the first time)
  bool cancellation=false;
  bool logged=false;
/// The one in use is created by start()
  std::unique_ptr<DebyeSum<double>> doubleSum;
  std::unique_ptr<DebyeSum<float>> floatSum;
/// Calls f with the calculation in use. After an error nothing is kept: the next call to start() creates everything again
/// (the destructors wait for the queued work)
  template<class F>
  void run(F&& f) {
    CUDAHELPERS::deviceGuard guard;
    try {
      // if it fails the queued work must be waited for too
      guard.enter(gpu);
      if(floatSum) {
        f(*floatSum);
      } else {
        plumed_massert(doubleSum,"the calculation was not started");
        f(*doubleSum);
      }
    } catch(...) {
      floatSum.reset();
      doubleSum.reset();
      formFactors.clear();
      throw;
    }
  }
public:
  explicit CudaDebyeBackend(const Action& action):
    log(action.log),
    label(action.getLabel()),
    gpu(CUDAHELPERS::chooseGPU(action)) {
    if(gpu<0) {
      plumed_merror("no GPU available");
    }
  }
  bool setSinglePrecision() override {
    singlePrecision=true;
    return true;
  }
  void start(const std::vector<Vector>& pos,const std::vector<double>& ff,const std::vector<double>& q,
             const unsigned first,const unsigned stride,const bool deriv) override {
    plumed_assert(ff.size()==pos.size()*q.size());
    plumed_assert(stride>0);
    const bool changed=ff!=formFactors;
    if(changed) {
      formFactors.clear();
      cancellation=singlePrecision && !debyeSinglePrecisionIsEnough(ff,q.size());
      if(cancellation && !logged) {
        log.printf("  %s: the positive and negative form factors nearly cancel: calculated in double precision\n",label.c_str());
        logged=true;
      }
    }
    {
      CUDAHELPERS::deviceGuard guard(gpu);
      if(singlePrecision && !cancellation) {
        doubleSum.reset();
        if(!floatSum) {
          floatSum=std::make_unique<DebyeSum<float>>(gpu);
        }
      } else {
        floatSum.reset();
        if(!doubleSum) {
          doubleSum=std::make_unique<DebyeSum<double>>(gpu);
        }
      }
    }
    run([&](auto& sum) {
      sum.start(pos,ff,changed,q,first,stride,deriv);
    });
    if(changed) {
      formFactors=ff;
    }
  }
  void finish(std::vector<double>& result,std::vector<Vector>* deriv) override {
    run([&](auto& sum) {
      sum.finish(result,deriv);
    });
  }
  void contract(const std::vector<double>& w,std::vector<Vector>& forces) override {
    run([&](auto& sum) {
      sum.contract(w,forces);
    });
  }
};

GpuBackendRegistration<SAXSDebyeBackend,CudaDebyeBackend> registration("CUDA");

}

}
}
