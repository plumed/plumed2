/* +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
   Copyright (c) 2017-2026 The plumed team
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
#ifndef __PLUMED_gpu_openacc_ACCParallelTaskManager_h
#define __PLUMED_gpu_openacc_ACCParallelTaskManager_h
#include "core/ActionWithVector.h"
#include "core/ActionWithMatrix.h"
#include "core/GpuTaskManager.h"
#include "tools/View.h"
#include "tools/View2D.h"

#include "tools/ColvarOutput.h"
#include "tools/OpenACC.h"
#include "tools/Pbc.h"
#include "ACCDevice.h"

#include <algorithm>
#include <cstring>
#include <vector>

namespace PLMD {

namespace gridtools {
template <typename PTM>
class KDEForceCalculator;
}
struct ACCPTM;

/// The async queue used by the task manager. All the transfers and the kernels
/// of a call are queued on it and the host waits only once, at the end.
inline constexpr int accQueue=1;

/// A device buffer that remembers what was last copied into it.
/// update() queues the copy only if the data differs (byte by byte) from the
/// previous one, so data that does not change between calls (the argument
/// bookkeeping and the task list, which runTasks and runForces of the
/// same step share and which are usually the same at every step, and the box
/// in NVT) is transferred only once.
/// The copy is made from the host mirror, which is not modified until the
/// next call: the caller does not need to keep the data alive until the
/// queue is waited.
/// The mirror costs a host copy of the data when it changes, so this is
/// meant for small arrays or arrays that rarely change.
template <typename T>
class AccCachedBuffer {
  OpenACC::memoryManager<T> device;
  std::vector<unsigned char> host;
  bool valid=false;
public:
  T* update(const T* data, std::size_t n) {
    const std::size_t nbytes=n*sizeof(T);
    const bool same = valid && host.size()==nbytes
                      && (nbytes==0 || std::memcmp(host.data(), data, nbytes)==0);
    if(!same) {
      host.resize(nbytes);
      if(nbytes>0) {
        std::memcpy(host.data(), data, nbytes);
      }
      device.resize(n);
      device.copyToDeviceAsync(static_cast<const T*>(static_cast<const void*>(host.data())), accQueue);
      valid=true;
    }
    return device.devicePtr();
  }
};

/// Sets n elements of a device array to zero, on accQueue
template <typename T>
void accZeroAsync(T* p, const std::size_t n) {
  if(n==0) {
    return;
  }
#pragma acc parallel loop gang vector async(accQueue) firstprivate(n) deviceptr(p) default(none)
  for(std::size_t i=0; i<n; ++i) {
    p[i]=T(0);
  }
}

/// Device buffers used by the OpenACC task manager.
/// They are kept between calls (one set per action) and grown when needed, so
/// that the device memory is not allocated and freed at every step.
/// Allocation happens on first use, so ranks that do not run on the GPU do not allocate.
template <typename precision>
struct AccDeviceWorkspace {
  /// device copies of the data pointed by ParActionsInput (see toDeviceInput)
  OpenACC::memoryManager<precision> inputdata;
  /// the host array inputdata was last copied from, and its size
  const precision* inputdata_src=nullptr;
  std::size_t inputdata_size=0;
  AccCachedBuffer<Pbc> pbc;
  AccCachedBuffer<std::size_t> argbook;
  /// host staging area for the argument bookkeeping, packed in a single array
  std::vector<std::size_t> argbook_host;
  AccCachedBuffer<unsigned> taskList;
  OpenACC::memoryManager<precision> value_stash;
  OpenACC::memoryManager<precision> buffer;
  OpenACC::memoryManager<precision> derivatives;
  /// address and size of derivatives when it was last cleared
  const precision* derivatives_cleared=nullptr;
  std::size_t derivatives_cleared_size=0;
  OpenACC::memoryManager<precision> forces;
  OpenACC::memoryManager<std::size_t> indices;
  OpenACC::memoryManager<precision> valstmp;
  /// per-task partial sums of the forces on the last entries of the force array
  OpenACC::memoryManager<precision> sharedForces;
  /// Resizes the buffer of the derivatives and returns its device address.
  /// The CPU task manager gives each thread a zeroed buffer at every call, so
  /// the entries that an action never writes (and that it may still list in
  /// getForceIndices) are zero; device memory is not initialized, and garbage
  /// there (even multiplied by a zero force, if it is a NaN) corrupts the
  /// forces. The buffer is therefore cleared whenever it is reallocated or its
  /// size changes: the entries that are written are rewritten at every call,
  /// the others stay zero.
  precision* getDerivatives(const std::size_t n) {
    derivatives.resize(n);
    if(derivatives.devicePtr()!=derivatives_cleared || n!=derivatives_cleared_size) {
      accZeroAsync(derivatives.devicePtr(), n);
      derivatives_cleared=derivatives.devicePtr();
      derivatives_cleared_size=n;
    }
    return derivatives.devicePtr();
  }
};

template <class T>
class AccParallelTaskManager : public GpuTaskManager<T> {
  friend class gridtools::KDEForceCalculator<ACCPTM>;
  using GpuTaskManager<T>::action;
  using GpuTaskManager<T>::myinput;
  using GpuTaskManager<T>::value_stash;
  using GpuTaskManager<T>::nderivatives_per_task;
  using GpuTaskManager<T>::workspace_size;
public:
  typedef typename GpuTaskManager<T>::precision precision;
private:
/// The GPU of this action (see ACCDevice.h)
  ACC::Device device;
/// Device buffers kept between steps, freed on their GPU
  std::unique_ptr<AccDeviceWorkspace<precision>> devws;
/// A copy of the data of the action that stays on the device between the calls (see residentActionData)
  std::unique_ptr<typename T::input_type> resident_actiondata;
/// The generation of the data of the action (see ParallelTaskManager::getActionInputGeneration) of resident_actiondata
  unsigned long resident_generation=0;
/// Returns a copy of the data of the action that is present on the device (of the current device scope).
/// It is copied and uploaded only when the data may have changed since the last upload:
/// before, they were copied on the host (passed by value) and moved with enter/exit
/// data at every call, twice per step. For large action data (e.g. the 370k segments of the
/// secondary structure variables of 144 peptides: 45 MB) this was most of the time of the action
  const typename T::input_type* residentActionData() {
    const unsigned long generation=this->getActionInputGeneration();
    if( !resident_actiondata || generation!=resident_generation ) {
      if( resident_actiondata ) {
        resident_actiondata->removeFromACCDevice();
      }
      resident_actiondata=std::make_unique<typename T::input_type>( static_cast<const AccParallelTaskManager&>(*this).getActionInput() );
      resident_actiondata->toACCDevice();
      resident_generation=generation;
    }
    return resident_actiondata.get();
  }
/// The GPU of this action (chosen at the first call), -1 without GPUs
  int getDevice() {
    return device.resolve(*action);
  }
/// The tasks for the kernels, with the memory that both of them need
  GpuTasks<T,precision> toDevice( const unsigned* tasks, unsigned ntasks, bool refresh );
protected:
  void runTasks( const unsigned* tasks, unsigned ntasks ) override;
  void runForces( View<precision> forces, const unsigned* tasks, unsigned ntasks, bool reset ) override;
  void forgetInput() override {
    devws->inputdata_src=nullptr;
  }
public:
  AccParallelTaskManager(ActionWithVector* av):
    GpuTaskManager<T>(av),
    devws(std::make_unique<AccDeviceWorkspace<precision>>()) {}
  ~AccParallelTaskManager() {
    // members are destroyed after the scope ends: the buffers are freed here
    ACC::DeviceScope scope(device.id());
    if( resident_actiondata ) {
      resident_actiondata->removeFromACCDevice();
    }
    devws.reset();
  }
  AccParallelTaskManager(const AccParallelTaskManager&)=delete;
  AccParallelTaskManager& operator=(const AccParallelTaskManager&)=delete;
};

struct ACCPTM {
  template <typename T>
  using PTM=AccParallelTaskManager<T>;
};

/// Returns a copy of the input whose pointers are device addresses.
/// The data (input data, Pbc and argument bookkeeping) is copied in the
/// device buffers of the workspace, with one transfer per array (the
/// bookkeeping arrays are packed in a single buffer). The Pbc and the
/// bookkeeping are copied only if they changed since the previous call.
/// The input data (positions or arguments, which change at every step) is
/// copied when called from runTasks (refresh=true). In runForces
/// (refresh=false) it is copied only if it was not uploaded from the same
/// host array: the task manager fills input_buffer only in runAllTasks,
/// which always uploads it, so the device copy is then still current.
/// The returned object can be passed to the kernels as firstprivate, i.e. as
/// a kernel argument.
/// The copies are queued on accQueue: in.inputdata must not change until the
/// queue is waited.
/// Before this, the input was put on the device with "enter data" and removed
/// with "exit data" at every call: each pointer member costs a transfer and
/// an attach/detach (another small transfer), i.e. about 40 transfers of a
/// few microseconds each per call, which dominated the time of small actions.
template <typename precision>
ParActionsInput<precision> toDeviceInput(const ParActionsInput<precision>& in,
    AccDeviceWorkspace<precision>& ws, const bool refresh) {
  ParActionsInput<precision> dev=in;

  if(refresh || ws.inputdata_src!=in.inputdata || ws.inputdata_size!=in.dataSize) {
    ws.inputdata.resize(in.dataSize);
    ws.inputdata.copyToDeviceAsync(in.inputdata, accQueue);
    ws.inputdata_src=in.inputdata;
    ws.inputdata_size=in.dataSize;
  }
  dev.inputdata=ws.inputdata.devicePtr();

  // Pbc only holds fixed-size members, so a bitwise copy is valid on the device
  dev.pbc=ws.pbc.update(in.pbc, 1);

  if(in.nargs>0) {
    const std::size_t* src[]= {in.ranks, in.shapestarts, in.shapedata, in.ncols,
                               in.bookstarts, in.booksizes, in.bookeeping, in.argstarts
                              };
    const std::size_t sizes[]= {in.ranks_size, in.shapestarts_size, in.shapedata_size, in.ncols_size,
                                in.bookstarts_size, in.booksizes_size, in.bookeeping_size, in.argstarts_size
                               };
    const std::size_t** dst[]= {&dev.ranks, &dev.shapestarts, &dev.shapedata, &dev.ncols,
                                &dev.bookstarts, &dev.booksizes, &dev.bookeeping, &dev.argstarts
                               };
    constexpr unsigned narrays=sizeof(sizes)/sizeof(sizes[0]);
    std::size_t total=0;
    for(unsigned i=0; i<narrays; ++i) {
      total+=sizes[i];
    }
    ws.argbook_host.resize(total);
    std::size_t offset=0;
    for(unsigned i=0; i<narrays; ++i) {
      std::copy(src[i], src[i]+sizes[i], ws.argbook_host.begin()+offset);
      offset+=sizes[i];
    }
    const std::size_t* argbook=ws.argbook.update(ws.argbook_host.data(), total);
    offset=0;
    for(unsigned i=0; i<narrays; ++i) {
      *dst[i]=argbook+offset;
      offset+=sizes[i];
    }
  }
  return dev;
}

/// The sum of the forces of the tasks on the entries that several of them can touch
template <typename precision>
struct AccAtomicAdd {
  precision* forces;
#pragma acc routine seq
  void operator()( const std::size_t i, const precision f ) const {
#pragma acc atomic update
    forces[i]+=f;
  }
};

template <class T>
GpuTasks<T,typename AccParallelTaskManager<T>::precision> AccParallelTaskManager<T>::toDevice( const unsigned* tasks, const unsigned ntasks, const bool refresh ) {
  auto & ws=*devws;
  GpuTasks<T,precision> dev;
  const auto* ad=residentActionData();
#pragma acc host_data use_device(ad)
  {
    dev.data=ad;
  }
  dev.input=toDeviceInput( myinput, ws, refresh );
  dev.tasks=ws.taskList.update( tasks, ntasks );
  dev.ntasks=ntasks;
  dev.nderivatives=nderivatives_per_task;
  dev.derivatives=ws.getDerivatives( nderivatives_per_task*ntasks );
  // the device buffers are reused between steps: resize() reallocates only if they grow
  dev.nbuffer=workspace_size;
  ws.buffer.resize( workspace_size*ntasks );
  dev.buffer=ws.buffer.devicePtr();
  ws.value_stash.resize( value_stash.size() );
  dev.stash=ws.value_stash.devicePtr();
  return dev;
}

template <class T>
void AccParallelTaskManager<T>::runTasks( const unsigned* tasks, const unsigned ntasks ) {
  ACC::DeviceScope scope(getDevice());
  const auto dev=toDevice( tasks, ntasks, true );
  std::size_t begin, end;
  this->getStashRange( tasks, ntasks, myinput.nscalars, begin, end );
  accZeroAsync( dev.stash+begin, end-begin );
  // dev is passed by value as a kernel argument. One task per thread, as in the force kernel
#pragma acc parallel loop gang vector async(accQueue) firstprivate(dev, ntasks) default(none)
  for(unsigned t=0; t<ntasks; ++t) {
    dev.calculate(t);
  }
  if( end>begin ) {
    acc_memcpy_from_device_async( value_stash.data()+begin, dev.stash+begin, (end-begin)*sizeof(precision), accQueue );
  }
  // the only synchronization of the call
  acc_wait(accQueue);
}

template <class T>
void AccParallelTaskManager<T>::runForces( View<precision> forces, const unsigned* tasks, const unsigned ntasks, const bool reset ) {
  ACC::DeviceScope scope(getDevice());
  auto & ws=*devws;
  // the input data is the one of the last runTasks, so it is not copied unless something changed in between
  auto dev=toDevice( tasks, ntasks, false );
  std::size_t begin, end;
  this->getStashRange( tasks, ntasks, myinput.nforcescalars, begin, end );
  if( end>begin ) {
    acc_memcpy_to_device_async( dev.stash+begin, value_stash.data()+begin, (end-begin)*sizeof(precision), accQueue );
  }
  dev.setNumberOfForces( forces.size() );
  // the forces are accumulated on the device and copied back as a whole. They start from zero, or from those already
  // there when the caller is accumulating over several calls (the forces on the columns of a matrix gathered separately)
  ws.forces.resize( dev.nforces );
  dev.forces=ws.forces.devicePtr();
  if( reset ) {
    accZeroAsync( dev.forces, dev.nforces );
  } else {
    ws.forces.copyToDeviceAsync( forces.data(), accQueue );
  }
  ws.valstmp.resize( std::size_t(myinput.nscalars)*ntasks );
  dev.values=ws.valstmp.devicePtr();
  ws.indices.resize( dev.nindices*ntasks );
  dev.indices=ws.indices.devicePtr();
  ws.sharedForces.resize( dev.nshared*ntasks );
  dev.sharedForces=ws.sharedForces.devicePtr();
  // One task per thread (gang vector): without this, nvc++ makes the task loop gang-only and vectorizes the
  // short inner loops, i.e. one block of 128 threads per task, mostly idle
#pragma acc parallel loop gang vector async(accQueue) firstprivate(dev, ntasks) default(none)
  for(unsigned t=0; t<ntasks; ++t) {
    dev.applyForces( t, AccAtomicAdd<precision> {dev.forces} );
  }
  // sum the columns of the buffer of the shared entries: one gang per entry, the threads of the gang sum over the tasks.
  // It runs after the previous kernel, on the same queue, and only it writes these entries
  const std::size_t nshared=dev.nshared;
  if( nshared>0 ) {
    const precision* sharedForces=dev.sharedForces;
    precision* lastForces=dev.forces+dev.nforces-nshared;
#pragma acc parallel loop gang async(accQueue) firstprivate(ntasks, nshared) deviceptr(sharedForces, lastForces) default(none)
    for(std::size_t k=0; k<nshared; ++k) {
      double tmp = 0.0;
#pragma acc loop vector reduction(+:tmp)
      for(unsigned t=0; t<ntasks; ++t) {
        tmp += sharedForces[k*ntasks+t];
      }
      lastForces[k] += tmp;
    }
  }
  ws.forces.copyFromDeviceAsync( forces.data(), accQueue );
  // the only synchronization of the call
  acc_wait(accQueue);
}

} // namespace PLMD
#endif // __PLUMED_gpu_openacc_ACCParallelTaskManager_h
