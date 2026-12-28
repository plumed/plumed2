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
#ifndef __PLUMED_core_GpuTaskManager_h
#define __PLUMED_core_GpuTaskManager_h
// PLUMED_HEADER_ONLY

#include "ActionWithVector.h"
#include "GpuBackend.h"
#include "ParallelTaskManager.h"
#include "tools/Communicator.h"
#include "tools/HostDevice.h"
#include "tools/View.h"

#include <algorithm>
#include <cstddef>
#include <vector>

/// \file
/// What the task managers of the GPU modules (gpu_openacc and gpu_cuda_hip) have in common:
/// - GpuTasks: the calculation of a task, that their kernels run with one GPU thread per task;
/// - GpuTaskManager: what is done on the CPU, with the tasks shared or not between the MPI processes.
/// Each module adds the copies between the CPU and the GPU and the launch of the kernels.

namespace PLMD {

/// The tasks of a kernel: all the addresses are on the GPU, and the object is copied to it as an argument of the kernel.
///
/// The forces on entries that several tasks can touch (the "thread-unsafe" ones, with index >= threadunsafe_forces_start) are
/// summed as follows:
/// - the last nshared entries of the forces (all the thread-unsafe ones if they are at most maxShared) are summed by each
///   task in its own column of a buffer, whose columns must then be summed by another kernel. There are no atomics and no
///   search: this is the case of multicolvars, where the shared entries are the virial and possibly an origin atom, and it
///   also covers the virial of matrices and the atoms of a small last group (e.g. GROUPB of a contact matrix with a single atom);
/// - the other thread-unsafe entries are added with atomics. Within a task, the contributions of consecutive values that go
///   to the same entry (e.g. the central atom of a row of a matrix) are first summed in a small private accumulator, so that
///   only one atomic per entry and task is done instead of one per value.
/// With atomics the order of the sums is not fixed, so the forces are reproducible only up to rounding.
template <class T, typename precision>
struct GpuTasks {
  static constexpr std::size_t maxShared=32;
  /// the data of the action (T::input_type), and the input
  const typename T::input_type* data=nullptr;
  ParActionsInput<precision> input;
  /// the tasks
  const unsigned* tasks=nullptr;
  unsigned ntasks=0;
  /// the numbers that each task needs for its derivatives and as workspace, and their memory (for all the tasks)
  std::size_t nderivatives=0;
  std::size_t nbuffer=0;
  precision* derivatives=nullptr;
  precision* buffer=nullptr;
  /// the values, or the forces on them, of all the tasks of the action
  precision* stash=nullptr;
  // only for the forces:
  /// memory for the values, computed again (nscalars per task), and for the indices of the forces of a value (nindices per task)
  precision* values=nullptr;
  std::size_t* indices=nullptr;
  std::size_t nindices=0;
  /// the forces, and those on the last nshared entries (nshared x ntasks)
  precision* forces=nullptr;
  std::size_t nforces=0;
  precision* sharedForces=nullptr;
  std::size_t nshared=0;

  /// Sets the number of the forces, and how many are summed without atomics
  void setNumberOfForces( const std::size_t n ) {
    nforces=n;
    const std::size_t unsafe = n>input.threadunsafe_forces_start ? n-input.threadunsafe_forces_start : 0;
    nshared=std::min( unsafe, maxShared );
    nindices=ForceIndexHolder::indexesPerScalar( input );
  }
  /// Computes the t-th task: its values go to the stash
  PLUMED_HOST_DEVICE void calculate( const unsigned t ) const {
    const std::size_t task=tasks[t];
    performTask( t, stash+task*input.nscalars );
  }
  /// Computes the t-th task again, with the derivatives, and adds its forces: addToForce(i,f) must add f to forces[i] with an atomic
  template <class Adder>
  PLUMED_HOST_DEVICE void applyForces( const unsigned t, const Adder& addToForce ) const {
    const std::size_t task=tasks[t];
    performTask( t, values+std::size_t(t)*input.nscalars );

    // the column of this task in the buffer of the shared entries
    const std::size_t sharedStart=nforces-nshared;
    for(std::size_t k=0; k<nshared; ++k) {
      sharedForces[k*ntasks+t]=0.0;
    }
    // private accumulators of the other thread-unsafe entries: slot s holds the s-th thread-unsafe contribution of the
    // current value; it is summed to the one of the next value if they go to the same entry, and added to the forces
    // with an atomic otherwise
    constexpr unsigned nslots=32;
    constexpr std::size_t noSlot=~std::size_t(0);
    std::size_t slotIndex[nslots];
    precision slotForce[nslots];
    for(unsigned s=0; s<nslots; ++s) {
      slotIndex[s]=noSlot;
      slotForce[s]=0.0;
    }

    // for a matrix a task is a row, and the values are its elements
    const std::size_t nvalues=T::getNumberOfValuesPerTask( task, *data );
    for(std::size_t v=0; v<nvalues; ++v) {
      const auto force_indices=ForceIndexHolder::create( input, indices+t*nindices );
      T::getForceIndices( task, v, nforces, *data, input, force_indices );
      const std::size_t drift=v*input.ncomponents;
      const auto finput=ForcesInput<precision>::create( input.nforcescalars,
                        stash+task*input.nforcescalars+drift,
                        input.nderivatives_per_scalar,
                        derivatives+t*nderivatives+drift*input.nderivatives_per_scalar );
      // the forces that only this task can touch
      ParallelTaskManager<T>::gatherThreadSafeForces( input, force_indices, finput, View<precision>( forces, nforces ) );
      // the forces that other tasks can also touch
      unsigned s=0;
      for(unsigned i=0; i<input.ncomponents; ++i) {
        const precision ff=finput.force[i];
        for(std::size_t d=force_indices.threadsafe_derivatives_end[i]; d<force_indices.tot_indices[i]; ++d, ++s) {
          const std::size_t fi=force_indices.indices[i][d];
          const precision contribution=ff*finput.deriv[i][d];
          if( fi>=sharedStart ) {
            sharedForces[(fi-sharedStart)*ntasks+t]+=contribution;
          } else if( s>=nslots ) {
            addToForce( fi, contribution );
          } else if( slotIndex[s]==fi ) {
            slotForce[s]+=contribution;
          } else {
            if( slotIndex[s]!=noSlot ) {
              addToForce( slotIndex[s], slotForce[s] );
            }
            slotIndex[s]=fi;
            slotForce[s]=contribution;
          }
        }
      }
    }
    for(unsigned s=0; s<nslots; ++s) {
      if( slotIndex[s]!=noSlot ) {
        addToForce( slotIndex[s], slotForce[s] );
      }
    }
  }
private:
  PLUMED_HOST_DEVICE void performTask( const unsigned t, precision* v ) const {
    // the tasks take a reference that is not const, because they can write in the input data
    ParActionsInput<precision> myinput=input;
    auto output=ParActionsOutput<precision>::create( input.nscalars, v, nderivatives, derivatives+t*nderivatives,
                nbuffer, nbuffer>0 ? buffer+t*nbuffer : nullptr );
    T::performTask( tasks[t], *data, myinput, output );
  }
};

/// The base of the task managers of the GPU modules, with what is done on the CPU
template <class T>
class GpuTaskManager : public ParallelTaskManager<T> {
public:
  typedef typename ParallelTaskManager<T>::precision precision;
protected:
  using ParallelTaskManager<T>::action;
  using ParallelTaskManager<T>::comm;
  using ParallelTaskManager<T>::serial;
  using ParallelTaskManager<T>::myinput;
  using ParallelTaskManager<T>::argumentsMap;
  using ParallelTaskManager<T>::input_buffer;
  using ParallelTaskManager<T>::value_stash;
  using ParallelTaskManager<T>::nderivatives_per_task;
  using ParallelTaskManager<T>::workspace_size;
private:
/// MULTIGPU: with MPI the tasks are shared between the processes, each using its GPU
  bool multigpu=false;
/// The active tasks of this process, when they are shared between the processes
  std::vector<unsigned> my_tasks;
/// True once the memory of the derivatives and the workspaces has been logged
  bool memory_logged=false;
/// Logs, once, the memory of the GPU taken by the derivatives and the workspaces of the tasks, if it is above 1 GiB: they
/// can be large (e.g. the matrices with third atoms: (15+3*n3) numbers per element, with n3 the length of the longest list
/// of third atoms)
  void logMemory( unsigned ntasks );
protected:
/// True if the tasks are shared between the MPI processes, each using its GPU (MULTIGPU, without SERIAL). Otherwise the
/// first process computes all of them and sends the results to the others: by default, because each call has costs on the
/// CPU (copies of the input, of the results and of the forces) that do not decrease with the number of processes, while
/// the sums over the processes add more (see the page of the module gpu_openacc)
  bool splitTasks() const {
    return multigpu && !serial && comm.Get_size()>1;
  }
/// The active tasks computed by this process, a contiguous block of the list: [first,first+count). Contiguous blocks
/// keep the part of the value stash written by a process contiguous, so that only that part is transferred
  void getMyTasks( unsigned ntasks, unsigned& first, unsigned& count ) const;
/// The part of the stash between those of the first and of the last of the tasks, with n numbers per task: [begin,end)
  void getStashRange( const unsigned* tasks, unsigned ntasks, std::size_t n, std::size_t& begin, std::size_t& end ) const;
/// Computes the tasks tasks[0..ntasks), with ntasks>0, with the input that is in myinput. Task t writes the entries
/// [t*nscalars,(t+1)*nscalars) of value_stash: all those of getStashRange must be set (tasks may leave some entries untouched)
  virtual void runTasks( const unsigned* tasks, unsigned ntasks )=0;
/// Adds to the forces those of the tasks tasks[0..ntasks), with ntasks>0, starting from zero with reset. Task t reads the
/// entries [t*nforcescalars,(t+1)*nforcescalars) of value_stash, that has the forces on the values. The input is that of the
/// last call to runTasks, unless the input was changed after it (see forgetInput)
  virtual void runForces( View<precision> forces, const unsigned* tasks, unsigned ntasks, bool reset )=0;
/// The input changed, and this process has no tasks: runForces must not use the copy of the previous one that is on the GPU
/// (this process can have some forces to compute, when it works on the columns of a matrix)
  virtual void forgetInput()=0;
public:
  static void registerKeywords( Keywords& keys );
  explicit GpuTaskManager( ActionWithVector* av );
/// This runs all the tasks
  void runAllTasks();
/// Apply the forces on the parallel object
  void applyForces( std::vector<double>& forcesForApply, bool reset_forces=true );
};

template <class T>
void GpuTaskManager<T>::registerKeywords( Keywords& keys ) {
  ParallelTaskManager<T>::registerKeywords(keys);
  keys.addFlag("MULTIGPU",false,"with MPI, share the tasks between the processes, each using its own GPU, and sum the results "
               "(by default only the first process computes, on its GPU, and sends the results to the others)");
}

template <class T>
GpuTaskManager<T>::GpuTaskManager( ActionWithVector* av ):
  ParallelTaskManager<T>(av) {
  this->useacc=true;
  action->log.printf("  using GPU to calculate this action\n");
  action->parseFlag("MULTIGPU",multigpu);
  if( multigpu && !serial ) {
    action->log.printf("  with MPI the tasks are shared between the processes, each using its GPU\n");
  } else if( multigpu ) {
    action->log.printf("  MULTIGPU is ignored with SERIAL\n");
  }
}

template <class T>
void GpuTaskManager<T>::logMemory( const unsigned ntasks ) {
  constexpr double GiB=1024.0*1024.0*1024.0;
  const double bytes=static_cast<double>(nderivatives_per_task+workspace_size)*ntasks*sizeof(precision);
  if( memory_logged || bytes<GiB ) {
    return;
  }
  memory_logged=true;
  action->log.printf("  GPU memory for the derivatives and the workspaces of the %u tasks: %.1f GiB (%zu and %zu numbers per task)\n",
                     ntasks, bytes/GiB, nderivatives_per_task, workspace_size );
}

template <class T>
void GpuTaskManager<T>::getMyTasks( const unsigned ntasks, unsigned& first, unsigned& count ) const {
  if( !splitTasks() ) {
    first=0;
    count=(comm.Get_rank()==0) ? ntasks : 0;
    return;
  }
  const unsigned long long size=comm.Get_size(), rank=comm.Get_rank();
  first=static_cast<unsigned>((ntasks*rank)/size);
  count=static_cast<unsigned>((ntasks*(rank+1))/size)-first;
}

template <class T>
void GpuTaskManager<T>::getStashRange( const unsigned* tasks, const unsigned ntasks, const std::size_t n, std::size_t& begin, std::size_t& end ) const {
  const auto [tmin,tmax]=std::minmax_element( tasks, tasks+ntasks );
  begin=std::min( std::size_t(*tmin)*n, value_stash.size() );
  end=std::min( (std::size_t(*tmax)+1)*n, value_stash.size() );
}

template <class T>
void GpuTaskManager<T>::runAllTasks() {
  // Get the list of active tasks
  const std::vector<unsigned> & partialTaskList( action->getListOfActiveTasks() );
  const unsigned nactive_tasks=partialTaskList.size();
  value_stash.resize( this->getValueStashSize() );
  // With MULTIGPU each process computes a block of the tasks on its GPU and
  // the stashes are summed; otherwise the first process computes all the
  // tasks, and the stash is sent to the others
  const bool split=splitTasks();
  unsigned first, count;
  getMyTasks( nactive_tasks, first, count );
  runOnGpu( *action, split || comm.Get_rank()==0, [&]() {
    // The derivatives are only ever needed during the force calculation
    // Please stop adding a check on whether any of the methods need the derivatives
    // they do not need the derivatives during the forward loop.
    myinput.noderiv=true;
    // Get all the input data so we can broadcast it to the GPU
    action->getInputData( input_buffer, argumentsMap );
    myinput.dataSize=input_buffer.size();
    myinput.inputdata=input_buffer.data();
    // Transfer all the bookeeping information about the arguments
    // (argumentsMap was filled by getInputData)
    myinput.setupArguments( argumentsMap );
    // the entries of the tasks of the other processes, and of the inactive ones, are zero
    std::size_t begin=0, end=0;
    if( count>0 ) {
      logMemory( count );
      const unsigned* tasks=partialTaskList.data()+first;
      getStashRange( tasks, count, myinput.nscalars, begin, end );
      runTasks( tasks, count );
    } else {
      forgetInput();
    }
    std::fill( value_stash.begin(), value_stash.begin()+begin, precision(0) );
    std::fill( value_stash.begin()+end, value_stash.end(), precision(0) );
  } );
  if( split ) {
    comm.Sum( value_stash );
  } else if( comm.Get_size()>1 ) {
    // the first process holds the complete result: it must be broadcast, not summed
    // (summing would multiply the values by the number of processes)
    comm.Bcast( value_stash.data(), value_stash.size(), 0);
  }
  // And transfer the value to the output values
  action->transferStashToValues( partialTaskList, value_stash );
}

template <class T>
void GpuTaskManager<T>::applyForces( std::vector<double>& forcesForApply, bool reset_forces ) {
  // Get the list of active tasks
  const std::vector<unsigned> & partialTaskList( action->getListOfActiveTasks() );
  const unsigned nactive_tasks=partialTaskList.size();
  // As in runAllTasks: with MULTIGPU each process computes the forces of a block
  // of the tasks on its GPU and the forces are summed; otherwise the first
  // process computes all of them and sends them to the others
  const bool split=splitTasks();
  unsigned first, count;
  getMyTasks( nactive_tasks, first, count );
  // With reset_forces=false the forces already in forcesForApply are kept: the
  // caller is accumulating over several calls (the forces on the columns of a
  // matrix are gathered separately). They are the same on all the processes,
  // so only the first one keeps them, and the sum counts them once
  const bool from_zero = reset_forces || (split && comm.Get_rank()!=0);
  runOnGpu( *action, split || comm.Get_rank()==0, [&]() {
    if( count==0 ) {
      if( from_zero ) {
        std::fill( forcesForApply.begin(), forcesForApply.end(), 0.0 );
      }
      return;
    }
    // the forces are cleared (or not) on the GPU
    forceData<precision> forces(forcesForApply);
    myinput.noderiv=false;
    // Retrieve the forces from the values (only those of the tasks of this process are used)
    if( split ) {
      my_tasks.assign( partialTaskList.begin()+first, partialTaskList.begin()+first+count );
    }
    action->transferForcesToStash( split ? my_tasks : partialTaskList, value_stash );
    runForces( View<precision>( forces.ffa.data(), forces.ffa.size() ), partialTaskList.data()+first, count, from_zero );
    forces.update();
  } );
  // Every process needs the complete forces, also with SERIAL (where the CPU
  // version computes them on every process)
  if( split ) {
    comm.Sum( forcesForApply );
  } else if( comm.Get_size()>1 ) {
    comm.Bcast( forcesForApply, 0 );
  }
}

} // namespace PLMD

#endif
