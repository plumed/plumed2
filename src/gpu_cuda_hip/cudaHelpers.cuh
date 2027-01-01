/* +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
   Copyright (c) 2024 Daniele Rapetti, The plumed team

   See http://www.plumed.org for more information.

   This file is part of plumed, version 2.

   cudaOnPlumed is free software: you can redistribute it and/or modify
   it under the terms of the GNU Lesser General Public License as published by
   the Free Software Foundation, either version 3 of the License, or
   (at your option) any later version.

   cudaOnPlumed is distributed in the hope that it will be useful,
   but WITHOUT ANY WARRANTY; without even the implied warranty of
   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
   GNU Lesser General Public License for more details.

   You should have received a copy of the GNU Lesser General Public License
   along with plumed.  If not, see <http://www.gnu.org/licenses/>.
+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++ */
#ifndef __PLUMED_cuda_helpers_cuh
#define __PLUMED_cuda_helpers_cuh

// HEADER-ONLY: other modules use this header and cuda_to_hip.cuh with
// "include: [gpu_cuda_hip]" in their module.yml, which does not link gpu_cuda_hip
// (see conda/module-options.md). Everything here must stay inline, a template
// (kernels included) or a macro, and may include only core and tools headers.

#include "HostCopies.h"
#include "cuda_to_hip.cuh"
#include "core/GpuDevice.h"
#include "tools/Tensor.h"
#include "tools/Vector.h"
#include "tools/View.h"
#include "tools/Exception.h"
#ifndef __HIP__
#include <cub/block/block_reduce.cuh>
#endif
#include <thrust/device_vector.h>
#include <algorithm>
#include <cstring>
#include <limits>
#include <string>
#include <type_traits>
#include <vector>
namespace CUDAHELPERS {

/// @brief throws a plumed exception if a CUDA runtime call failed.
/// The runtime also remembers the error for cudaGetLastError(): it is forgotten, not to be found again after launching the next kernels
inline void cudaCheck (cudaError_t const err, const char *what) {
  if (err != cudaSuccess) {
    cudaGetLastError();
    plumed_merror (std::string (what) + ": " + cudaGetErrorString (err));
  }
}

/// @brief what the runtime of this module sees, for PLMD::GpuDevice::choose
/// (with HIP the runtime is a shared library, the same one the MD code uses: its
/// current GPU is the GPU the MD code is using)
/// @return false if there is no GPU
inline bool gpuRuntime (PLMD::GpuDevice::Runtime &runtime) {
  if (cudaGetDeviceCount (&runtime.ndevices) != cudaSuccess || runtime.ndevices <= 0) {
    return false;
  }
#ifdef __HIP__
  cudaCheck (cudaGetDevice (&runtime.callerDevice), "cudaGetDevice");
#else
  // before the runtime of the module is used in this thread
  runtime.callerDevice = PLMD::GpuDevice::callerCudaDevice();
#endif
  cudaCheck (cudaGetDevice (&runtime.runtimeDevice), "cudaGetDevice");
  return true;
}

/// @brief chooses the GPU of an action and writes it in its log. The choice is
/// made by PLUMED (PLMD::GpuDevice in core/GpuDevice.h), as for the gpu_openacc
/// module: the GPU assigned to PLUMED by the MD code (cmd "setGpuDeviceId"),
/// otherwise the GPU the MD code is using, otherwise, with several GPUs, the rank
/// of the process in its node modulo the number of GPUs, otherwise the current
/// one of the CUDA runtime (by default the first one).
/// With HIP the rank is never used (see gpuRuntime)
/// @return the GPU, -1 if there is none
inline int chooseGPU (const PLMD::Action &action) {
  PLMD::GpuDevice::Runtime runtime;
  if (!gpuRuntime (runtime)) {
    return -1;
  }
  return PLMD::GpuDevice::choose (action, runtime);
}

/// @brief the same choice, for code that is not an action (nothing is written in the log)
/// @param mdDevice the GPU assigned to PLUMED by the MD code (PlumedMain::getGpuDeviceId()),
/// negative if none
/// @return the GPU (id -1 if there is none) and how it was chosen
inline PLMD::GpuDevice chooseGPU (int const mdDevice) {
  PLMD::GpuDevice::Runtime runtime;
  if (!gpuRuntime (runtime)) {
    return {};
  }
  return PLMD::GpuDevice::choose (mdDevice, runtime);
}

/// @brief makes a GPU the current one, and then gives back to the caller (the MD
/// code) its own GPU when destroyed: the MD code may be using another GPU, and it
/// does not expect PLUMED to change it. With device<0 nothing is done.
///
/// Every use of the GPU of an action (kernels, transfers, allocations, and the
/// release of its GPU memory) must run while a deviceGuard for its GPU is alive.
class deviceGuard {
  int previous_ = -1;
public:
  deviceGuard() = default;
  explicit deviceGuard (int const device) {
    enter (device);
  }
  deviceGuard (const deviceGuard &) = delete;
  deviceGuard &operator= (const deviceGuard &) = delete;
  /// makes device the current GPU (until the guard is destroyed)
  void enter (int const device) {
    if (device < 0 || previous_ >= 0) {
      return;
    }
    int current = -1;
    cudaCheck (cudaGetDevice (&current), "cudaGetDevice");
    if (current != device) {
      cudaCheck (cudaSetDevice (device), "cudaSetDevice");
      previous_ = current;
    }
  }
  /// The same for the destructors, where an exception would terminate the program, and hide the error that is being
  /// handled: after an error of the GPU also these calls can fail. The caller goes on: the memory can be freed from any device
  void enterNoThrow (int const device) noexcept {
    int current = -1;
    if (device < 0 || previous_ >= 0 || cudaGetDevice (&current) != cudaSuccess) {
      return;
    }
    if (current != device && cudaSetDevice (device) == cudaSuccess) {
      previous_ = current;
    }
  }
  ~deviceGuard() {
    if (previous_ >= 0) {
      cudaSetDevice (previous_);
    }
  }
};

/// A stream of the current GPU. It is non-blocking (it does not synchronize with the legacy default stream, and so with
/// other codes, like GROMACS, that may be using the same GPU) and has the highest priority, so that
/// our (small) kernels are scheduled as soon as possible also when the GPU is busy with the work of the MD code
class deviceStream {
  cudaStream_t stream_ = nullptr;
public:
  deviceStream() {
    int leastPriority = 0;
    int priority = 0;
    cudaCheck (cudaDeviceGetStreamPriorityRange (&leastPriority, &priority), "cudaDeviceGetStreamPriorityRange");
    cudaCheck (cudaStreamCreateWithPriority (&stream_, cudaStreamNonBlocking, priority), "cudaStreamCreateWithPriority");
  }
  deviceStream (const deviceStream &) = delete;
  deviceStream &operator= (const deviceStream &) = delete;
  ~deviceStream() {
    cudaStreamDestroy (stream_);
  }
  operator cudaStream_t() const {
    return stream_;
  }
};

/// An event, without timings
class deviceEvent {
  cudaEvent_t event_ = nullptr;
public:
  deviceEvent() {
    cudaCheck (cudaEventCreateWithFlags (&event_, cudaEventDisableTiming), "cudaEventCreateWithFlags");
  }
  deviceEvent (const deviceEvent &) = delete;
  deviceEvent &operator= (const deviceEvent &) = delete;
  ~deviceEvent() {
    cudaEventDestroy (event_);
  }
  operator cudaEvent_t() const {
    return event_;
  }
};

/// @brief a minimal grow-only, uninitialized buffer in device memory
///
/// Unlike thrust::device_vector this never launches initialization kernels and
/// never works on the legacy default stream: the only (implicitly
/// device-synchronizing) calls are cudaMalloc/cudaFree, that happen only when
/// the buffer has to grow.
/// The content is NOT preserved when the buffer grows.
template <typename T>
class deviceBuffer {
  T *ptr_ = nullptr;
  size_t size_ = 0;
  size_t capacity_ = 0;
public:
  deviceBuffer() = default;
  deviceBuffer (const deviceBuffer &) = delete;
  deviceBuffer &operator= (const deviceBuffer &) = delete;
  ~deviceBuffer() {
    if (ptr_) {
      cudaFree (ptr_);
    }
  }
  /// @param slack the capacity is set to n*slack when the buffer has to grow
  void resize (size_t const n, double const slack = 1.0) {
    if (!tryResize (n, slack)) {
      cudaCheck (cudaErrorMemoryAllocation, "cudaMalloc");
    }
  }
  /// The same for a buffer that can be done without
  /// @return false if there is not enough memory: the buffer is then empty
  bool tryResize (size_t const n, double const slack = 1.0) {
    if (n > capacity_) {
      size_ = 0;
      capacity_ = 0;
      if (ptr_) {
        cudaCheck (cudaFree (ptr_), "cudaFree");
        ptr_ = nullptr;
      }
      const size_t newCapacity = std::max (n, static_cast<size_t> (n * slack));
      const auto status = cudaMalloc (&ptr_, newCapacity * sizeof (T));
      if (status == cudaErrorMemoryAllocation) {
        // or the check after the next kernel would find this error
        cudaGetLastError();
        ptr_ = nullptr;
        return false;
      }
      cudaCheck (status, "cudaMalloc");
      capacity_ = newCapacity;
    }
    size_ = n;
    return true;
  }
  T *data() {
    return ptr_;
  }
  const T *data() const {
    return ptr_;
  }
  size_t size() const {
    return size_;
  }
};

/// @brief a minimal grow-only, uninitialized buffer in pinned (page-locked) host memory
///
/// Pinned memory makes cudaMemcpyAsync really asynchronous and faster.
/// The content is NOT preserved when the buffer grows.
template <typename T>
class pinnedBuffer {
  T *ptr_ = nullptr;
  size_t size_ = 0;
  size_t capacity_ = 0;
public:
  pinnedBuffer() = default;
  pinnedBuffer (const pinnedBuffer &) = delete;
  pinnedBuffer &operator= (const pinnedBuffer &) = delete;
  ~pinnedBuffer() {
    if (ptr_) {
      cudaFreeHost (ptr_);
    }
  }
  /// @param slack the capacity is set to n*slack when the buffer has to grow
  void resize (size_t const n, double const slack = 1.0) {
    if (n > capacity_) {
      if (ptr_) {
        cudaCheck (cudaFreeHost (ptr_), "cudaFreeHost");
        ptr_ = nullptr;
        capacity_ = 0;
      }
      const size_t newCapacity = std::max (n, static_cast<size_t> (n * slack));
      cudaCheck (cudaMallocHost (&ptr_, newCapacity * sizeof (T)), "cudaMallocHost");
      capacity_ = newCapacity;
    }
    size_ = n;
  }
  T *data() {
    return ptr_;
  }
  const T *data() const {
    return ptr_;
  }
  size_t size() const {
    return size_;
  }
  T *begin() {
    return ptr_;
  }
  T *end() {
    return ptr_ + size_;
  }
  T &operator[] (size_t const i) {
    return ptr_[i];
  }
  const T &operator[] (size_t const i) const {
    return ptr_[i];
  }
};

/// @brief an array with a copy on the GPU, and pinned memory on the CPU for the transfers between the two
///
/// The transfers are queued on the stream, that must be waited for before the array on the CPU is written
/// again (by copy, update or upload) or read (by data).
template <typename T>
class mirroredBuffer {
  static_assert (std::is_trivially_copyable<T>::value, "the bytes of the elements are copied");
  pinnedBuffer<T> host_;
  deviceBuffer<T> device_;
  /// the array on the GPU is the same as that on the CPU (see update)
  bool same_ = false;
public:
  /// The content is lost if the buffer grows
  /// @return the address on the GPU
  T *resize (size_t const n) {
    host_.resize (n);
    device_.resize (n);
    same_ = false;
    return device_.data();
  }
  size_t size() const {
    return device_.size();
  }
  T *devicePtr() {
    return device_.data();
  }
  /// The array on the CPU: the elements that have been downloaded, after the stream has been waited for
  const T *data() const {
    return host_.data();
  }
  /// Copies the n of these elements that start from first
  void copyTo (T *to, size_t const first, size_t const n) const {
    PLMD::gpu_cuda_hip::copyBytes (to, host_.data() + first, n * sizeof (T));
  }
  /// Copies n elements to those of the GPU that start from first
  void upload (const T *from, size_t const first, size_t const n, cudaStream_t stream) {
    if (n > 0) {
      PLMD::gpu_cuda_hip::copyBytes (host_.data() + first, from, n * sizeof (T));
      cudaCheck (cudaMemcpyAsync (device_.data() + first, host_.data() + first, n * sizeof (T), cudaMemcpyHostToDevice, stream), "cudaMemcpyAsync");
    }
  }
  /// Copies the n elements of the GPU that start from first
  void download (size_t const first, size_t const n, cudaStream_t stream) {
    if (n > 0) {
      cudaCheck (cudaMemcpyAsync (host_.data() + first, device_.data() + first, n * sizeof (T), cudaMemcpyDeviceToHost, stream), "cudaMemcpyAsync");
    }
  }
  /// Sets to zero the n elements of the GPU that start from first
  void zero (size_t const first, size_t const n, cudaStream_t stream) {
    if (n > 0) {
      cudaCheck (cudaMemsetAsync (device_.data() + first, 0, n * sizeof (T), stream), "cudaMemsetAsync");
    }
  }
  /// Copies a whole array to the GPU
  /// @return the address on the GPU, a null pointer if the array is empty
  T *copy (const T *from, size_t const n, cudaStream_t stream) {
    resize (n);
    upload (from, 0, n, stream);
    return n > 0 ? device_.data() : nullptr;
  }
  /// The same for the arrays that often do not change: the copy is done only if the array is not the same, byte by byte, as that of
  /// the previous call. The kernels must not change it
  T *update (const T *from, size_t const n, cudaStream_t stream) {
    if (!same_ || n != size() || (n > 0 && std::memcmp (host_.data(), from, n * sizeof (T)) != 0)) {
      copy (from, n, stream);
      same_ = true;
    }
    return n > 0 ? device_.data() : nullptr;
  }
};

/// The number of blocks for a thread for each of n elements
inline unsigned blocksFor (size_t const n, unsigned const threadsPerBlock) {
  const size_t blocks = (n + threadsPerBlock - 1) / threadsPerBlock;
  // the largest grid with CUDA, and the largest number of threads with HIP
  plumed_massert (blocks <= static_cast<size_t> (std::numeric_limits<int>::max()) &&
                  blocks * threadsPerBlock <= std::numeric_limits<unsigned>::max(),
                  "too many elements for one GPU");
  return static_cast<unsigned> (blocks);
}

/// The index of a thread in the whole grid
__device__ __forceinline__ size_t globalThread() {
  return static_cast<size_t> (blockIdx.x) * blockDim.x + threadIdx.x;
}

/// Adds to a number that other threads can be adding to. The order of the additions, and so the rounding, can change from run to run
__device__ __forceinline__ void addAtomically (float *p, float const v) {
  atomicAdd (p, v);
}
__device__ __forceinline__ void addAtomically (double *p, double const v) {
#if defined(__CUDA_ARCH__) && __CUDA_ARCH__ < 600
  // before Pascal there is no atomicAdd for double: CUDA 12 compiles also for these GPUs, by default
  // cppcheck-suppress invalidPointerCast
  auto *bits = reinterpret_cast<unsigned long long *> (p);
  unsigned long long old = *bits;
  unsigned long long expected;
  do {
    expected = old;
    old = atomicCAS (bits, expected, static_cast<unsigned long long> (__double_as_longlong (__longlong_as_double (expected) + v)));
  } while (old != expected);
#else
  atomicAdd (p, v);
#endif
}

/// The dynamic shared memory of the kernel, seen as an array of T
///
/// For kernels that use the dynamic shared memory for a single purpose;
/// kernels that split it in more arrays should use sharedArena
template <typename T>
__device__ __forceinline__ T *dynamicSharedMemory() {
  extern __shared__ __align__ (16) unsigned char memory[];
  return reinterpret_cast<T *> (memory);
}

///A simple struct to use the allocated shared memory in multiple ways
///
///Usage: declare this at the begininnig of your kernel (a single instance per kernel)
///and then "allocate" memory by calling the `get_shared_memory method`
class sharedArena {
  //TODO: this costs a register, it may be a better idea to use an external register and then override it for another usage
  unsigned allocated=0;
public:
  template <typename T>
  __device__ T *get_shared_memory(unsigned const size) {
    // the caller is responsible for the alignment of the subsequent arrays
    auto ptr = reinterpret_cast<T *> (dynamicSharedMemory<unsigned char>() + allocated);
    allocated+=size * sizeof(T);
    return ptr;
  }
};

/// @brief reduces N values per thread over the block and writes the N block
/// totals in partials[k*nBlocks + blockId]
///
/// Deterministic (no atomics). All the threads of the block must call this,
/// blockDim.x must be a multiple of 32 and smem must hold at least
/// N*(blockDim.x/32) elements. smem can alias other shared memory as long as
/// the caller has synchronized the block after its last use.
template <unsigned N, typename T>
__device__ __forceinline__ void blockReduceToPartials (const T (&vals)[N],
    T *smem,
    T *partials,
    const unsigned blockId,
    const unsigned nBlocks) {
  const unsigned lane = threadIdx.x % 32u;
  const unsigned warp = threadIdx.x / 32u;
  const unsigned nwarps = blockDim.x / 32u;
#pragma unroll
  for (unsigned k = 0; k < N; ++k) {
    T v = vals[k];
#pragma unroll
    for (unsigned offset = 16; offset > 0; offset /= 2) {
      v += __shfl_down_sync (warpMask(), v, offset, 32);
    }
    if (lane == 0) {
      smem[warp * N + k] = v;
    }
  }
  __syncthreads();
  if (threadIdx.x < N) {
    T acc = T (0);
    for (unsigned w = 0; w < nwarps; ++w) {
      acc += smem[w * N + threadIdx.x];
    }
    partials[threadIdx.x * nBlocks + blockId] = acc;
  }
}

/// @brief shared memory needed by blockReduceToPartials
template <unsigned N, typename T>
constexpr size_t blockReduceMemory (unsigned const threads) {
  return N * ((threads + 31) / 32) * sizeof (T);
}

/// @brief final step of blockReduceToPartials: to be launched with one block
/// per accumulated quantity, out[blockIdx.x] = sum_i partials[blockIdx.x*nPartials+i]
/// (the partials can have a lower precision than the sum)
constexpr unsigned reducePartialsThreads = 256;
template <typename T, unsigned THREADS = reducePartialsThreads, typename Partial = T>
__global__ void reducePartials (const Partial *partials,
                                const unsigned nPartials,
                                T *out) {
  using BlockReduceT = cub::BlockReduce<T, THREADS>;
  __shared__ typename BlockReduceT::TempStorage temp_storage;
  const Partial *in = partials + blockIdx.x * nPartials;
  T acc = T (0);
  for (unsigned i = threadIdx.x; i < nPartials; i += THREADS) {
    acc += in[i];
  }
  const T total = BlockReduceT (temp_storage).Sum (acc);
  if (threadIdx.x == 0) {
    out[blockIdx.x] = total;
  }
}

} // namespace CUDAHELPERS
#endif //__PLUMED_cuda_helpers_cuh
