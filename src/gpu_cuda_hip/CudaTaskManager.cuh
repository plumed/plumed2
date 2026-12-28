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
#ifndef __PLUMED_gpu_cuda_hip_CudaTaskManager_cuh
#define __PLUMED_gpu_cuda_hip_CudaTaskManager_cuh

/*
The task manager (core/ParallelTaskManager.h) of the actions that run on the GPU with this module, NVIDIA or AMD.

An action uses it with CUDAPTM as its parameter myPTM, in a .cu file that registers it with the name of the version of the CPU
followed by CUDA (see MultiColvars.cu and gpuActionSuffix in core/GpuBackend.h). What the actions compute, and what is done on
the CPU, is in core/GpuTaskManager.h, and is the same for the module gpu_openacc: here there are the copies and the kernels.

The data of the action (T::input_type) are copied to the GPU byte by byte, with the addresses of their arrays replaced: see
tools/DeviceArrays.h.
*/

#include "core/GpuTaskManager.h"
#include "tools/DeviceArrays.h"
#include "tools/Exception.h"
#include "tools/Pbc.h"

#include "cudaHelpers.cuh"

#include <cstddef>
#include <cstring>
#include <memory>
#include <type_traits>
#include <vector>

namespace PLMD {

namespace gpu_cuda_hip {

constexpr unsigned taskThreadsPerBlock = 128;

/// Adds to the forces that several tasks can touch
template <typename precision>
struct AtomicAdd {
  precision *forces;
  __host__ __device__ void operator() ([[maybe_unused]] const std::size_t i, [[maybe_unused]] const precision f) const {
#ifdef PLUMED_DEVICE_CODE
    CUDAHELPERS::addAtomically (forces + i, f);
#endif
  }
};

/// A thread for each task
template <class T, typename precision>
// the arguments of a kernel are copied to the GPU
// cppcheck-suppress passedByValue
__global__ void calculateTasks (const GpuTasks<T, precision> tasks) {
  const std::size_t t = CUDAHELPERS::globalThread();
  if (t < tasks.ntasks) {
    tasks.calculate (t);
  }
}

template <class T, typename precision>
// cppcheck-suppress passedByValue
__global__ void applyTaskForces (const GpuTasks<T, precision> tasks) {
  const std::size_t t = CUDAHELPERS::globalThread();
  if (t < tasks.ntasks) {
    tasks.applyForces (t, AtomicAdd<precision> {tasks.forces});
  }
}

/// The copy on the GPU of an object and of its arrays
class DeviceObject {
  using Bytes = CUDAHELPERS::mirroredBuffer<unsigned char>;
  Bytes object;
  /// the arrays, in the order of forEachArray
  std::vector<std::unique_ptr<Bytes>> arrays;
public:
  /// The bytes of the object, with the addresses on the GPU of its arrays, that are copied if they changed since the last call
  template <class D>
  std::vector<unsigned char> image (const D &data, cudaStream_t stream) {
    static_assert (!std::is_polymorphic<D>::value, "the GPU cannot use the virtual functions of an object of the CPU");
    std::vector<unsigned char> bytes (sizeof (D));
    std::memcpy (bytes.data(), &data, sizeof (D));
    std::size_t narrays = 0;
    PLMD::forEachArray (data, [&] (auto *const &array, const std::size_t n) {
      if (narrays == arrays.size()) {
        arrays.push_back (std::make_unique<Bytes>());
      }
      const unsigned char *copy = arrays[narrays]->update (reinterpret_cast<const unsigned char *> (array), n * sizeof (*array), stream);
      ++narrays;
      // the place of the member in the object
      const auto offset = reinterpret_cast<const unsigned char *> (&array) - reinterpret_cast<const unsigned char *> (&data);
      plumed_assert (offset >= 0 && offset + sizeof (copy) <= sizeof (D));
      std::memcpy (bytes.data() + offset, &copy, sizeof (copy));
    });
    return bytes;
  }
  template <class D>
  const D *copy (const D &data, cudaStream_t stream) {
    const auto bytes = image (data, stream);
    return reinterpret_cast<const D *> (object.update (bytes.data(), bytes.size(), stream));
  }
};

/// What an action keeps on its GPU between the steps
template <class T, typename precision>
struct TaskMemory {
  /// the first member, so that it is destroyed after the buffers have been freed on their GPU
  CUDAHELPERS::deviceGuard destructorGuard;
  const int gpu;
  CUDAHELPERS::deviceStream stream;
  /// the data of the action, and their generation (see ParallelTaskManager::getActionInputGeneration)
  DeviceObject actionData;
  const typename T::input_type *actionDataPtr = nullptr;
  unsigned long actionDataGeneration = 0;
  DeviceObject input;
  CUDAHELPERS::mirroredBuffer<precision> inputData;
  /// inputData are those of the last step
  bool inputIsCurrent = false;
  CUDAHELPERS::mirroredBuffer<unsigned> tasks;
  CUDAHELPERS::mirroredBuffer<precision> stash;
  CUDAHELPERS::deviceBuffer<precision> derivatives;
  CUDAHELPERS::deviceBuffer<precision> buffer;
  CUDAHELPERS::deviceBuffer<precision> values;
  CUDAHELPERS::deviceBuffer<std::size_t> indices;
  CUDAHELPERS::mirroredBuffer<precision> forces;
  CUDAHELPERS::deviceBuffer<precision> sharedForces;
  CUDAHELPERS::mirroredBuffer<double> sharedSums;

  /// The GPU must be the current one, here and in the functions below
  explicit TaskMemory (const int device) : gpu (device) {}
  TaskMemory (const TaskMemory &) = delete;
  TaskMemory &operator= (const TaskMemory &) = delete;
  ~TaskMemory() {
    destructorGuard.enterNoThrow (gpu);
    // the queued work must end before its buffers are freed
    cudaStreamSynchronize (stream);
  }
  void wait() {
    CUDAHELPERS::cudaCheck (cudaStreamSynchronize (stream), "cudaStreamSynchronize");
  }
  /// The memory for the derivatives. On the CPU each thread has a buffer that starts from zero at every call, so the entries that an
  /// action never writes (and that it may still list in getForceIndices) are zero. Here they are set to zero when the memory is
  /// allocated or its size changes: those that are written are written again at every call, and the others stay zero
  precision *getDerivatives (const std::size_t n) {
    const precision *old = derivatives.data();
    const std::size_t oldSize = derivatives.size();
    derivatives.resize (n);
    if (n > 0 && (derivatives.data() != old || n != oldSize)) {
      CUDAHELPERS::cudaCheck (cudaMemsetAsync (derivatives.data(), 0, n * sizeof (precision), stream), "cudaMemsetAsync");
    }
    return derivatives.data();
  }
};

} // namespace gpu_cuda_hip

template <class T>
class CudaTaskManager : public GpuTaskManager<T> {
public:
  typedef typename GpuTaskManager<T>::precision precision;
private:
  using GpuTaskManager<T>::action;
  using GpuTaskManager<T>::comm;
  using GpuTaskManager<T>::myinput;
  using GpuTaskManager<T>::value_stash;
  using Memory = gpu_cuda_hip::TaskMemory<T, precision>;
  using Tasks = GpuTasks<T, precision>;
/// The GPU of this action, -1 on the processes that do not need it
  int gpu = -1;
/// Allocated at the first step
  std::unique_ptr<Memory> memory;
/// Runs f(memory) with the GPU of this action as the current one. After an error the memory is allocated again
  template <class F>
  void run (F &&f) {
    CUDAHELPERS::deviceGuard guard (gpu);
    try {
      if (!memory) {
        memory = std::make_unique<Memory> (gpu);
      }
      f (*memory);
    } catch (...) {
      memory.reset();
      throw;
    }
  }
/// The tasks for the kernels, with the memory that both of them need
  Tasks toDevice (Memory &m, const unsigned *tasks, unsigned ntasks);
protected:
  void runTasks (const unsigned *tasks, unsigned ntasks) override;
  void runForces (View<precision> forces, const unsigned *tasks, unsigned ntasks, bool reset) override;
  void forgetInput() override {
    if (memory) {
      memory->inputIsCurrent = false;
    }
  }
public:
  explicit CudaTaskManager (ActionWithVector *av) : GpuTaskManager<T> (av) {
    runOnGpu (*action, this->splitTasks() || comm.Get_rank() == 0, [&] () {
      gpu = CUDAHELPERS::chooseGPU (*action);
      if (gpu < 0) {
        plumed_merror ("cannot use the GPU: no GPU available");
      }
    });
  }
};

/// The parameter myPTM of the actions
struct CUDAPTM {
  template <typename T>
  using PTM = CudaTaskManager<T>;
};

template <class T>
typename CudaTaskManager<T>::Tasks CudaTaskManager<T>::toDevice (Memory &m, const unsigned *tasks, const unsigned ntasks) {
  Tasks dev;
  const unsigned long generation = this->getActionInputGeneration();
  if (!m.actionDataPtr || m.actionDataGeneration != generation) {
    const auto &manager = *this;
    m.actionDataPtr = m.actionData.copy (manager.getActionInput(), m.stream);
    m.actionDataGeneration = generation;
  }
  dev.data = m.actionDataPtr;
  const auto input = m.input.image (myinput, m.stream);
  std::memcpy (&dev.input, input.data(), sizeof (dev.input));
  if (!m.inputIsCurrent) {
    m.inputData.copy (myinput.inputdata, myinput.dataSize, m.stream);
    m.inputIsCurrent = true;
  }
  dev.input.inputdata = m.inputData.devicePtr();
  dev.tasks = m.tasks.update (tasks, ntasks, m.stream);
  dev.ntasks = ntasks;
  dev.nderivatives = this->nderivatives_per_task;
  dev.derivatives = m.getDerivatives (dev.nderivatives * ntasks);
  dev.nbuffer = this->workspace_size;
  m.buffer.resize (dev.nbuffer * ntasks);
  dev.buffer = m.buffer.data();
  dev.stash = m.stash.resize (value_stash.size());
  return dev;
}

template <class T>
void CudaTaskManager<T>::runTasks (const unsigned *tasks, const unsigned ntasks) {
  run ([&] (Memory &m) {
    m.inputIsCurrent = false;
    const Tasks dev = toDevice (m, tasks, ntasks);
    std::size_t begin = 0;
    std::size_t end = 0;
    this->getStashRange (tasks, ntasks, myinput.nscalars, begin, end);
    m.stash.zero (begin, end - begin, m.stream);
    gpu_cuda_hip::calculateTasks<T, precision>
    <<<CUDAHELPERS::blocksFor (ntasks, gpu_cuda_hip::taskThreadsPerBlock), gpu_cuda_hip::taskThreadsPerBlock, 0, m.stream>>> (dev);
    CUDAHELPERS::cudaCheck (cudaGetLastError(), "calculateTasks");
    m.stash.download (begin, end - begin, m.stream);
    m.wait();
    std::copy (m.stash.data() + begin, m.stash.data() + end, value_stash.begin() + begin);
  });
}

template <class T>
void CudaTaskManager<T>::runForces (View<precision> forces, const unsigned *tasks, const unsigned ntasks, const bool reset) {
  run ([&] (Memory &m) {
    // the input data are those of the last runTasks, unless something changed in between
    Tasks dev = toDevice (m, tasks, ntasks);
    std::size_t begin = 0;
    std::size_t end = 0;
    this->getStashRange (tasks, ntasks, myinput.nforcescalars, begin, end);
    m.stash.upload (value_stash.data() + begin, begin, end - begin, m.stream);
    dev.setNumberOfForces (forces.size());
    // the forces start from zero, or from those already there when the caller is accumulating over several calls
    dev.forces = m.forces.resize (dev.nforces);
    if (reset) {
      m.forces.zero (0, dev.nforces, m.stream);
    } else {
      m.forces.upload (forces.data(), 0, dev.nforces, m.stream);
    }
    m.values.resize (std::size_t (myinput.nscalars) * ntasks);
    dev.values = m.values.data();
    m.indices.resize (dev.nindices * ntasks);
    dev.indices = m.indices.data();
    m.sharedForces.resize (dev.nshared * ntasks);
    dev.sharedForces = m.sharedForces.data();
    gpu_cuda_hip::applyTaskForces<T, precision>
    <<<CUDAHELPERS::blocksFor (ntasks, gpu_cuda_hip::taskThreadsPerBlock), gpu_cuda_hip::taskThreadsPerBlock, 0, m.stream>>> (dev);
    CUDAHELPERS::cudaCheck (cudaGetLastError(), "applyTaskForces");
    double *sums = m.sharedSums.resize (dev.nshared);
    if (dev.nshared > 0) {
      CUDAHELPERS::reducePartials<double, CUDAHELPERS::reducePartialsThreads, precision>
      <<<static_cast<unsigned> (dev.nshared), CUDAHELPERS::reducePartialsThreads, 0, m.stream>>> (dev.sharedForces, ntasks, sums);
      CUDAHELPERS::cudaCheck (cudaGetLastError(), "reducePartials");
    }
    m.sharedSums.download (0, dev.nshared, m.stream);
    m.forces.download (0, dev.nforces, m.stream);
    m.wait();
    std::copy (m.forces.data(), m.forces.data() + dev.nforces, forces.data());
    for (std::size_t k = 0; k < dev.nshared; ++k) {
      forces[dev.nforces - dev.nshared + k] += m.sharedSums.data()[k];
    }
  });
}

}

#endif
