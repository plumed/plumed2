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
#ifndef __PLUMED_core_ParallelTaskManager_h
#define __PLUMED_core_ParallelTaskManager_h

#include "ActionWithVector.h"
#include "tools/Communicator.h"
#include "tools/OpenMP.h"
#include "tools/View.h"
#include "tools/View2D.h"

#include "tools/ColvarOutput.h"
#include "tools/OpenACC.h"
#include "tools/HostDevice.h"

#include <exception>
#include <type_traits>

namespace PLMD {

template<typename precision>
struct ParActionsInput {
  /// Do we need to calculate the derivatives
  bool noderiv{false};
  /// Periodic boundary conditions
  const Pbc* pbc;
  /// The number of components the underlying action is computing
  std::size_t ncomponents{0};
  /// The number of scalars we are calculating for each task
  unsigned nscalars{0};
  /// The number of force scalars for each task
  unsigned nforcescalars{0};
  /// Number of derivatives for each scalar being calculated
  std::size_t nderivatives_per_scalar{0};
  /// The start of the thread unsafe forces
  unsigned threadunsafe_forces_start{0};
  /// This holds all the input data that is required to calculate all values for all tasks
  unsigned dataSize{0};
  precision *inputdata{nullptr};
  /// Bookeeping stuff for arguments
  std::size_t nargs{0};
  std::size_t ranks_size{0};
  const std::size_t* ranks{nullptr};
  std::size_t shapestarts_size{0};
  const std::size_t* shapestarts{nullptr};
  std::size_t shapedata_size{0};
  const std::size_t* shapedata{nullptr};
  std::size_t ncols_size{0};
  const std::size_t* ncols{nullptr};
  std::size_t bookstarts_size{0};
  const std::size_t* bookstarts{nullptr};
  std::size_t booksizes_size{0};
  const std::size_t* booksizes{nullptr};
  std::size_t bookeeping_size{0};
  const std::size_t* bookeeping{nullptr};
  std::size_t argstarts_size{0};
  const std::size_t* argstarts{nullptr};
  static ParActionsInput create( const Pbc& box ) {
    auto toret=ParActionsInput();
    toret.pbc=&box;
    return toret;
  }

  /// The arrays, except the input data (see tools/DeviceArrays.h)
  template <class V>
  void forEachArray( V&& visit ) const {
    visit( pbc, 1 );
    if( nargs>0 ) {
      visit( ranks, ranks_size );
      visit( shapestarts, shapestarts_size );
      visit( shapedata, shapedata_size );
      visit( ncols, ncols_size );
      visit( bookstarts, bookstarts_size );
      visit( booksizes, booksizes_size );
      visit( bookeeping, bookeeping_size );
      visit( argstarts, argstarts_size );
    }
  }
  //helper function to bring data to the device in a controlled way
  void toACCDevice()const {
#pragma acc enter data copyin(this[0:1], noderiv, pbc[0:1],ncomponents, \
    nscalars, nderivatives_per_scalar, threadunsafe_forces_start, \
     dataSize, inputdata[0:dataSize])
    if (nargs>0) {
#pragma acc enter data copyin( nargs, \
     ranks_size, ranks[0:ranks_size], \
     shapestarts_size, shapestarts[0:shapestarts_size], \
     shapedata_size, shapedata[0:shapedata_size], \
     ncols_size, ncols[0:ncols_size], \
     bookstarts_size, bookstarts[0:bookstarts_size], \
     booksizes_size, booksizes[0:booksizes_size], \
     bookeeping_size, bookeeping[0:bookeeping_size], \
     argstarts_size, argstarts[0:argstarts_size] \
    )
    }
    pbc->toACCDevice();
  }
  //helper function to remove data from the device in a controlled way
  void removeFromACCDevice() const  {
    pbc->removeFromACCDevice();
    // assuming dataSize is not changed
    if (nargs>0) {
#pragma acc exit data delete( \
    shapestarts[0:shapestarts_size], shapestarts_size, \
    shapedata[0:shapedata_size], shapedata_size, \
    ncols[0:ncols_size], ncols_size, \
    bookstarts[0:bookstarts_size], bookstarts_size, \
    booksizes[0:booksizes_size], booksizes_size, \
    bookeeping[0:bookeeping_size], bookeeping_size, \
    argstarts[0:argstarts_size], argstarts_size, \
    ranks[0:ranks_size], ranks_size, \
    nargs )
    }

#pragma acc exit data delete( \
    inputdata[0:dataSize], dataSize, \
    threadunsafe_forces_start, nderivatives_per_scalar, \
    nscalars, ncomponents, pbc[0:1],noderiv,this[0:1])
  }
  /// Setup the arguments
  void setupArguments( const ArgumentsBookkeeping& ab );
  unsigned sizeOfFakeVals() const {
    return nscalars;
  }
};

template<typename precision>
inline void ParActionsInput<precision>::setupArguments( const ArgumentsBookkeeping& ab ) {
  nargs = ab.nargs;
  ranks = ab.ranks.data();
  ranks_size = ab.ranks.size();
  shapestarts = ab.shapestarts.data();
  shapestarts_size = ab.shapestarts.size();
  shapedata = ab.shapedata.data();
  shapedata_size = ab.shapedata.size();
  ncols = ab.ncols.data();
  ncols_size = ab.ncols.size();
  bookstarts = ab.bookstarts.data();
  bookstarts_size = ab.bookstarts.size();
  booksizes = ab.booksizes.data();
  booksizes_size = ab.booksizes.size();
  bookeeping = ab.bookeeping.data();
  bookeeping_size = ab.bookeeping.size();
  argstarts = ab.argstarts.data();
  argstarts_size = ab.argstarts.size();
}

struct ArgumentBookeepingHolder {
  std::size_t rank;
  std::size_t ncols;
  std::size_t start;
  View<const std::size_t> shape;
  View<const std::size_t> bookeeping;

  template<typename precision>
  PLUMED_HOST_DEVICE static ArgumentBookeepingHolder create ( std::size_t argno, const ParActionsInput<precision>& inp ) {
    return ArgumentBookeepingHolder{
      inp.ranks[argno], // rank
      inp.ncols[argno], // ncols
      inp.argstarts[argno], // start
      View<const std::size_t>(inp.shapedata + inp.shapestarts[argno], inp.ranks[argno] ), // shape
      View<const std::size_t>(inp.bookeeping + inp.bookstarts[argno], inp.booksizes[argno] )  // bookeeping
    };
  }
};

template<typename precision>
struct ParActionsOutput {
  View<precision> values;
  View<precision> derivatives;
  View<precision> buffer;

  PLUMED_HOST_DEVICE
  static ParActionsOutput create( std::size_t ncomp,
                                  precision* v,
                                  std::size_t ndev,
                                  precision* d,
                                  std::size_t nb,
                                  precision* b ) {
    return ParActionsOutput{
      View{v,ncomp}, //values
      View{d,ndev},  // derivatives
      View{b,nb}     // buffer
    };
  }
};

struct ForceIndexHolder {
  View<std::size_t> threadsafe_derivatives_end;
  View<std::size_t> tot_indices;
  View2D<std::size_t> indices;

/// Constructs a ForceIndexHolder object.
/// \param nc Definition here (number of components?)
/// \param nd Definition here (number of derivatives?)
/// \param ind Pointer to an array storing index data. It should have a size of at least 2*nc + nc*nd.
  PLUMED_HOST_DEVICE
  static ForceIndexHolder create(const std::size_t nc,
                                 const std::size_t nd,
                                 std::size_t* ind ) {
    return ForceIndexHolder{
      View{ind,nc},        // threadsafe_derivatives_end
      View{ind+nc,nc},     // tot_indices
      View2D{ind+2*nc,nc,nd} // indices
    };
  }

  template<typename precision>
  PLUMED_HOST_DEVICE
  static ForceIndexHolder create(const ParActionsInput<precision>& inp,
                                 std::size_t* ind ) {
    return create(inp.ncomponents,
                  inp.nderivatives_per_scalar,ind);
  }

/// \brief Returns the number of indexes needed by a ForceIndexHolder
///        for each scalar.
///
/// \param nc Definition here (number of components?)
/// \param nd Definition here (number of derivatives?)
///
/// \return the number of indexes needed by a ForceIndexHolder
///         for each scalar.
  static size_t indexesPerScalar(const std::size_t nc, const std::size_t nd) {
    return nc       // threadsafe_derivatives_end
           + nc     // tot_indices
           + nc*nd; // indices
  }
  template<typename precision>
  static size_t indexesPerScalar(const ParActionsInput<precision>& inp) {
    return indexesPerScalar(inp.ncomponents,
                            inp.nderivatives_per_scalar);
  }
};

template <typename precision>
class ForcesInput {
public:
  View<precision> force;
  View2D<precision> deriv;
  PLUMED_HOST_DEVICE static ForcesInput create( std::size_t nv, precision* f, std::size_t nd, precision* d ) {
    return ForcesInput{
      View{f,nv},     //force
      View2D{d,nv,nd} //deriv
    };
  }
};

//There is no need to pass this as reference:
template <typename precision>
struct ForcesOutput {
  // forces gathered by one thread for the elements that are shared among tasks (gatherThreadUnsafeForces):
  // they are the last part of the forces of the action, and must be summed over the threads
  View<precision> per_thread;
  // all the forces of the action
  View<precision> total;
  //const T* is a ptr to const T
  //T* const is a conts ptr to a modifiable T
  static ForcesOutput create(std::vector<precision>& perThread, std::vector<precision>& total) {
    return ForcesOutput{
      View{perThread.data(),perThread.size()},
      View{total.data(),total.size()}
    };
  }
  static ForcesOutput create(precision* perThread, size_t ps, precision* total, size_t ts) {
    return ForcesOutput{
      View{perThread,ps},
      View{total,ts}
    };
  }
};

// namespace PTMUtils {
// template<class, class = void>
// constexpr bool has_gatherForces_custom = false;
//
// //this verifies that T has a method gatherForces_custom that can be called with this signature
// template<class T>
// constexpr bool has_gatherForces_custom <
// T,
// std::void_t<
// decltype(T::gatherForces_custom(
//            std::declval<unsigned >(),
//            std::declval<size_t >(),
//            std::declval<size_t >(),
//            std::declval<const typename T::input_type & >(),
//            std::declval<const ParActionsInput& >(),
//            std::declval<View<unsigned> >(),
//            std::declval<double *>(),
//            std::declval<double *>(),
//            std::declval<View<double> >()
//          ))
// >
// > = true;
//
// template<class, class = void>
// constexpr bool has_gatherForces_GPU = false;
//
// //this verifies that T has a method gatherForces_custom that can be called with this signature
// template<class T>
// constexpr bool has_gatherForces_GPU <
// T,
// std::void_t<
// decltype(T::gatherForcesGPU(
//            std::declval<unsigned >(),
//            std::declval<const typename T::input_type & >(),
//            std::declval<const ParActionsInput& >(),
//            std::declval<const ForceInput& >(),
//            std::declval<ForceOutput >()
//          ))
// >
// > = true;
//
// /// If the template class has virialSize, otherwise is 9
// template<class, class=void>
// constexpr size_t virialSize = 9;
//
// template<class T>
// constexpr size_t virialSize<T, std::void_t<decltype(T::virialSize),
// //this ensures that T::virialSize is a static member
//           std::enable_if_t<!std::is_member_pointer_v<decltype(&T::virialSize)>>
//           >>
//           = T::virialSize;
// } //namespace PTMUtils

/// True if the action declares `static constexpr bool forceIndicesSharedByComponents = true`:
/// all the components of a task have the same force indices, and getForceIndices
/// fills only as many rows as the ForceIndexHolder it gets has
template <typename CV, typename=void>
struct sharesForceIndices : std::false_type {};

template <typename CV>
struct sharesForceIndices<CV,std::void_t<decltype(CV::forceIndicesSharedByComponents)>> {
  static constexpr bool value = CV::forceIndicesSharedByComponents;
};

template <typename CV, typename=void>
struct cvprecision {
  typedef double type;
};

template <typename CV>
struct cvprecision<CV,std::void_t<typename CV::precision>> {
  typedef typename CV::precision type;
};

template <typename CV>
using cvprecision_t = typename cvprecision<CV>::type;

template <class T>
class ParallelTaskManager {
public:
  using input_type= typename T::input_type;
  using precision = cvprecision_t<T>;
  typedef ParActionsInput<precision> ParallelActionsInput;
  typedef ParActionsOutput<precision> ParallelActionsOutput;
  typedef ForcesInput<precision> ForceInput;
  typedef ForcesOutput<precision> ForceOutput;
protected:
/// The underlying action for which we are managing parallel tasks
  ActionWithVector* action;
/// The MPI communicator
  Communicator& comm;
/// True if not using MPI for parllisation
  bool serial;
/// Are we using acc for parallisation
  bool useacc;
/// Check if the value of the derivative is known to be zero if the value
/// is zero.  Used to optimise force calculation
  bool derivativesZeroWhenValueZero;
/// Number of derivatives calculated for each task
  std::size_t nderivatives_per_task;
/// The number of forces on each thread
/// The number of forces on each thread
  std::size_t nthreaded_forces;
/// This holds the values before we pass them to the value
  std::vector<precision> value_stash;
/// The active tasks done by this MPI process, when the tasks are shared by row
  std::vector<unsigned> owned_tasks;
/// The generation of the row distribution of the action when the value stash was last cleared completely
  unsigned stash_generation=0;
/// Make the list of the active tasks of the rows of this MPI process
  const std::vector<unsigned>& getOwnedTasks( const std::vector<unsigned>& partialTaskList );
/// A temporary set of vectors for holding forces over threads
  std::vector<std::vector<precision> > omp_forces;
/// The threads of the loops over the tasks, from the time of their serial runs (see OpenMP.h)
  OpenMP::TimedLoop calculateLoop, forcesLoop;
/// This structs is used to pass data between the parallel interface and the function caller
  ParallelActionsInput myinput;
  ArgumentsBookkeeping argumentsMap;
//this holds the data for myinput that will be passed though myinput
  std::vector<precision> input_buffer;
/// This holds temporary data that we use in performTask
  std::size_t workspace_size;
/// This holds data for that the underlying action needs to do the calculation
  input_type actiondata;
/// Incremented whenever actiondata may have changed, i.e. by setActionInput and by the non-const
/// getActionInput: the GPU task manager of the gpu_openacc module copies actiondata to the device
/// again only when this changes
  unsigned long actiondata_generation=0;
//// This is used internally to get the number of elements in the value stash
  std::size_t getValueStashSize() const ;
public:
  static void registerKeywords( Keywords& keys );
  ParallelTaskManager(ActionWithVector* av);
/// Setup the parallel task manager the three arguments are
/// nder = number of derivatives per scalar
/// nforce_ts = number of forces that are modified by multiple tasks
  void setupParallelTaskManager( std::size_t nder, std::size_t nforce_ts );
/// Copy the data from the underlying colvar into this parallel action
  void setActionInput( const input_type& adata );
/// Creating the size of the workspace
  void setWorkspaceSize( std::size_t size );
//// Set the number of force scalars per row
  void setNForceScalars( const unsigned& n );
/// Get the action input so we can use it
  input_type& getActionInput();
  const input_type& getActionInput() const ;
/// A number that changes whenever the action input may have changed (see actiondata_generation)
  unsigned long getActionInputGeneration() const {
    return actiondata_generation;
  }
/// Is the calculation running in serial
  bool runInSerial() const {
    return serial;
  }
/// This runs all the tasks
  void runAllTasks();
/// Apply the forces on the parallel object
  void applyForces( std::vector<double>& forcesForApply, bool reset_forces=true );
/// This is used to gather forces that are thread safe
  PLUMED_HOST_DEVICE
  static void gatherThreadSafeForces( const ParallelActionsInput& input,
                                      const ForceIndexHolder& force_indices,
                                      const ForceInput& fdata,
                                      View<precision> forces );
/// This is used to gather forces that are not thread safe
  static void gatherThreadUnsafeForces( const ParallelActionsInput& input,
                                        const ForceIndexHolder& force_indices,
                                        const ForceInput& fdata,
                                        View<precision> forces );
/// Gather both kinds of forces when all the components share the force indices (one row
/// in force_indices): the force on each index is summed over the components, then added once
  static void gatherSharedIndexForces( const ParallelActionsInput& input,
                                       const ForceIndexHolder& force_indices,
                                       const ForceInput& fdata,
                                       View<double> forces,
                                       View<precision> unsafe_forces );
};

struct defaultPTM {
  template <typename ACC>
  using PTM=ParallelTaskManager<ACC>;
};

template <class T>
void ParallelTaskManager<T>::registerKeywords( Keywords& keys ) {
  keys.addFlag("SERIAL",false,"do the calculation in serial.  Do not parallelize");
  keys.addFlag("USEGPU",false,"run this calculation on the GPU");
  keys.addLinkInDocForFlag("USEGPU","module_gpu_openacc.md");
  keys.addLinkInDocForFlag("SERIAL", "actions.md");
}

template <class T>
ParallelTaskManager<T>::ParallelTaskManager(ActionWithVector* av):
  action(av),
  comm(av->comm),
  useacc(false),
  derivativesZeroWhenValueZero(false),
  nderivatives_per_task(0),
  nthreaded_forces(0),
  myinput(ParallelActionsInput::create(av->getPbc())),
  workspace_size(0) {
  // the GPU versions are other actions, provided by the gpu_openacc module, to which the
  // shortcuts redirect the input with USEGPU: USEGPU never gets here for them
  action->parseFlag("USEGPU",useacc);
  if( useacc ) {
    action->error("USEGPU can not be used here: the GPU versions of the actions are provided by the gpu_openacc module, see its documentation");
  }
  action->parseFlag("SERIAL",serial);
  if( serial ) {
    action->log.printf("  not using MPI to parallelise this action\n");
  }
}

template <class T>
std::size_t ParallelTaskManager<T>::getValueStashSize() const {
  std::size_t valuesize=0;
  for(unsigned i=0; i<action->getNumberOfComponents(); ++i) {
    valuesize += action->getSizeOfValueInStash( action->getConstPntrToComponent(i) );
  }
  return valuesize;
}


template <class T>
void ParallelTaskManager<T>::setupParallelTaskManager( std::size_t nder,
    std::size_t nforce_ts ) {
  plumed_massert( action->getNumberOfComponents()>0, "there should be some components wen you setup the index list" );
  myinput.ncomponents = action->getNumberOfComponents();
  unsigned ntasks=0;
  action->getNumberOfTasks( ntasks );
  myinput.nscalars = 0;
  myinput.nforcescalars = 0;
  for(unsigned i=0; i<myinput.ncomponents; ++i) {
    if( (action->copyOutput(i))->hasDerivatives() ) {
      myinput.nscalars += 1 + action->getNumberOfDerivatives();
      myinput.nforcescalars += 1;
    } else if( (action->copyOutput(i))->getRank()==1 ) {
      myinput.nscalars += 1;
      myinput.nforcescalars += 1;
    } else if( (action->copyOutput(i))->getRank()==2 ) {
      if( ntasks==(action->copyOutput(i))->getShape()[0] ) {
        myinput.nscalars += (action->copyOutput(i))->getNumberOfColumns();
        myinput.nforcescalars += (action->copyOutput(i))->getNumberOfColumns();
      } else {
        myinput.nscalars += 1;
        myinput.nforcescalars += 1;
      }
    }
  }
  myinput.nderivatives_per_scalar = nder;
  nderivatives_per_task = nder*myinput.nforcescalars;
  value_stash.resize( getValueStashSize() );
  myinput.threadunsafe_forces_start = action->getNumberOfForceDerivatives() - nforce_ts;
  unsigned t=OpenMP::getNumThreads();
  if( useacc ) {
    t = 1;
  }
  omp_forces.resize(t);
  for(unsigned i=0; i<t; ++i) {
    omp_forces[i].resize(nforce_ts);
  }
  // Check if we know the derivative of the component is zero if the value is zero
  derivativesZeroWhenValueZero = true;
  for(unsigned i=0; i<action->getNumberOfComponents(); ++i) {
    if( !(action->getConstPntrToComponent(i))->isDerivativeZeroWhenValueIsZero() ) {
      derivativesZeroWhenValueZero = false;
      break;
    }
  }
}

template <class T>
void ParallelTaskManager<T>::setNForceScalars( const unsigned& n ) {
  myinput.nscalars = n;
  myinput.nforcescalars = n;
  nderivatives_per_task = myinput.nderivatives_per_scalar*myinput.nforcescalars;
}

template <class T>
void ParallelTaskManager<T>::setActionInput( const input_type& adata ) {
  actiondata=adata;
  ++actiondata_generation;
}

template <class T>
typename ParallelTaskManager<T>::input_type& ParallelTaskManager<T>::getActionInput() {
  // the caller may change the input through the reference
  ++actiondata_generation;
  return actiondata;
}

template <class T>
const typename ParallelTaskManager<T>::input_type& ParallelTaskManager<T>::getActionInput() const {
  return actiondata;
}

template <class T>
void ParallelTaskManager<T>::setWorkspaceSize( std::size_t size ) {
  workspace_size = size;
}

template <class T>
void ParallelTaskManager<T>::runAllTasks() {
  // Get the list of active tasks
  std::vector<unsigned> & partialTaskList( action->getListOfActiveTasks() );
  unsigned nactive_tasks=partialTaskList.size();
  // Get all the input data so we can broadcast it to the GPU
  myinput.noderiv = true;
  for(unsigned i=0; i<action->getNumberOfComponents(); ++i) {
    if( (action->getConstPntrToComponent(i))->hasDerivatives() ) {
      myinput.noderiv=false;
      break;
    }
  }
  action->getInputData( input_buffer, argumentsMap );
  myinput.dataSize = input_buffer.size();
  myinput.inputdata = input_buffer.data();
  // Transfer all the bookeeping information about the arguments
  myinput.setupArguments( argumentsMap );
  // Reset the values at the start of the task loop
  std::size_t totalvals=getValueStashSize();
  const auto & rowdist = action->getRowDistribution();
  if( rowdist.localOutput && value_stash.size()==totalvals && stash_generation==rowdist.generation ) {
    // the values are not summed over the MPI processes: only the rows of this process were written
    const std::size_t rowsize = action->getNumberOfTasksPerRow()*myinput.nscalars;
    const std::size_t nrows = rowsize>0 ? totalvals/rowsize : 0;
    for(std::size_t r=comm.Get_rank(); r<nrows; r+=comm.Get_size()) {
      std::fill_n( value_stash.begin()+r*rowsize, rowsize, precision(0.0) );
    }
  } else {
    if( value_stash.size()!=totalvals ) {
      value_stash.resize(totalvals);
    }
    std::fill (value_stash.begin(),value_stash.end(), precision(0.0));
    stash_generation=rowdist.generation;
  }
  if( useacc ) {
    // there should not be any available path to get here
    plumed_merror("to use the USEGPU flag you need the gpu_openacc module");
  } else {
    // Get the MPI details
    unsigned stride=comm.Get_size();
    unsigned rank=comm.Get_rank();
    if(serial) {
      stride=1;
      rank=0;
    }
    // the tasks of this process: those of its rows, if the tasks are shared by row (see
    // ActionWithVector::getRowDistribution), otherwise one every stride
    const std::vector<unsigned> & mytasks = rowdist.byRow ? getOwnedTasks( partialTaskList ) : partialTaskList;
    const unsigned first = rowdist.byRow ? 0 : rank;
    const unsigned step = rowdist.byRow ? 1 : stride;
    const unsigned nmytasks = mytasks.size();

    // Get number of threads for OpenMP: the cost of a task is measured (see OpenMP.h)
    const std::size_t nlocal=nactive_tasks/stride;
    const unsigned nt=calculateLoop.getNumThreads(nlocal);
    const auto start=OpenMP::TimedLoop::now();

    // an exception must not leave an OpenMP parallel region (it calls std::terminate):
    // the first one thrown by a task is stored and thrown again after the region
    std::exception_ptr exception;
    OpenMPLock exceptionLock;
    OpenMP::parallel(nt,[&]() {
      std::vector<precision> buffer( workspace_size );
      std::vector<precision> derivatives( nderivatives_per_task );
      #pragma omp for nowait
      for(unsigned i=first; i<nmytasks; i+=step) {
        try {
          std::size_t task_index = mytasks[i];
          std::size_t val_pos = task_index*myinput.nscalars;
          auto myout = ParallelActionsOutput::create ( myinput.nscalars,
                       value_stash.data()+val_pos,
                       nderivatives_per_task,
                       derivatives.data(),
                       workspace_size,
                       buffer.data() );
          // Calculate the stuff in the loop for this action
          T::performTask( task_index, actiondata, myinput, myout );
        } catch(...) {
          std::lock_guard<OpenMPLock> lock(exceptionLock);
          if( !exception ) {
            exception = std::current_exception();
          }
        }
      }
    });
    calculateLoop.record(start,nlocal,nt);
    if( exception ) {
      std::rethrow_exception( exception );
    }
    // MPI Gather everything
    if( !serial && !rowdist.localOutput ) {
      comm.Sum( value_stash );
    }
  }
// And transfer the value to the output values: if they were not summed, only the rows of this process are known
  action->transferStashToValues( action->getRowDistribution().localOutput ? owned_tasks : partialTaskList, value_stash );
}

template <class T>
const std::vector<unsigned>& ParallelTaskManager<T>::getOwnedTasks( const std::vector<unsigned>& partialTaskList ) {
  const std::size_t tasksPerRow = action->getNumberOfTasksPerRow();
  const unsigned stride=comm.Get_size(), rank=comm.Get_rank();
  owned_tasks.resize(0);
  for(const auto t : partialTaskList) {
    if( (t/tasksPerRow)%stride==rank ) {
      owned_tasks.push_back(t);
    }
  }
  return owned_tasks;
}

template<typename prec>
struct forceData {
  std::vector<prec> ffa;
  // the forces already in forcesForApply are kept: the caller may be
  // accumulating over several applyForces calls (reset_forces=false)
  forceData( std::vector<double>& forcesForApply ):
    ffa(forcesForApply.begin(),forcesForApply.end()),destination(forcesForApply) {}
  void update() {
    std::copy(ffa.begin(),ffa.end(),destination.begin());
  }
private:
  std::vector<double>& destination;
};

template<>
struct forceData<double> {
  PLMD::View<double> ffa;
  forceData( std::vector<double>& forcesForApply ):
    ffa(forcesForApply.data(),forcesForApply.size()) {}
  void update() {
  }
};
template <class T>
void ParallelTaskManager<T>::applyForces( std::vector<double>& forcesForApply, bool reset_forces ) {
  // Get the list of active tasks
  std::vector<unsigned> & partialTaskList= action->getListOfActiveTasks() ;
  unsigned nactive_tasks=partialTaskList.size();
  forceData<precision> forces(forcesForApply);
  // Only set to false if we are doing a loop over the columns of a matrix to avoid
  // having to gather forces across multiple nodes
  if( reset_forces ) {
    // Clear force buffer
    if constexpr( std::is_same_v<precision,double> ) {
      action->clearForcesForApply( forcesForApply );
    } else {
      std::fill (forces.ffa.begin(),forces.ffa.end(), precision(0.0));
    }
  }
  // Get all the input data so we can broadcast it to the GPU
  myinput.noderiv = false;
  // The tasks of this process, if the tasks are shared by row (see ActionWithVector::getRowDistribution)
  const auto & rowdist = action->getRowDistribution();
  const std::vector<unsigned> & mytasks = rowdist.byRow ? getOwnedTasks( partialTaskList ) : partialTaskList;
  // Retrieve the forces from the values
  action->transferForcesToStash( mytasks, value_stash );

  if( useacc ) {
    // there should not be any available path to get here
    plumed_merror("to use the USEGPU flag you need the gpu_openacc module");
  } else {
    // Get the MPI details
    unsigned stride=comm.Get_size();
    unsigned rank=comm.Get_rank();
    if(serial) {
      stride=1;
      rank=0;
    }
    const unsigned first = rowdist.byRow ? 0 : rank;
    const unsigned step = rowdist.byRow ? 1 : stride;
    const unsigned nmytasks = mytasks.size();

    // Get number of threads for OpenMP: the cost of a task is measured (see OpenMP.h)
    const std::size_t nlocal=nactive_tasks/stride;
    const unsigned nt=forcesLoop.getNumThreads(nlocal);
    const auto start=OpenMP::TimedLoop::now();
    // the per-thread buffers are sized at setup, and the number of threads cannot grow after init
    plumed_massert( nt<=omp_forces.size(), "more OpenMP threads than when " + action->getLabel() + " was set up" );
    // the buffers of the threads that run are cleared, and only those are summed below
    std::vector<unsigned char> threadUsed( nt, 0 );
    OpenMP::parallel(nt,[&]() {
      const unsigned t=OpenMP::getThreadNum();
      threadUsed[t]=1;
      omp_forces[t].assign( omp_forces[t].size(), 0.0 );
      std::vector<precision> buffer( workspace_size );
      std::vector<precision> fake_vals( myinput.sizeOfFakeVals() );
      std::vector<precision> derivatives( nderivatives_per_task );
      // when the components share the force indices only one row of indices is needed
      constexpr bool sharedIndices = sharesForceIndices<T>::value;
      const std::size_t nindexrows = sharedIndices ? 1 : myinput.ncomponents;
      std::vector<std::size_t> indices(ForceIndexHolder::indexesPerScalar(nindexrows,myinput.nderivatives_per_scalar));

      auto force_indices = ForceIndexHolder::create( nindexrows, myinput.nderivatives_per_scalar, indices.data() );
      // Task-owned force entries can lie inside the range where the thread buffers are added
      // (e.g. the first atoms of TORSIONS_MATRIX). Finish their direct writes before
      // any thread adds its private buffer to that range, even where it adds zero.
      #pragma omp for schedule(static)
      for(unsigned i=first; i<nmytasks; i+=step) {
        std::size_t task_index = mytasks[i];
        // the tasks may add to their values (e.g. the sums of MATRIX_VECTOR_PRODUCT): they start
        // from zero, as in runAllTasks, otherwise they hold the sum of all the tasks of this thread
        std::fill( fake_vals.begin(), fake_vals.end(), precision(0.0) );
        auto myout = ParallelActionsOutput::create( myinput.nscalars,
                     fake_vals.data(),
                     derivatives.size(),
                     derivatives.data(),
                     workspace_size,
                     buffer.data() );
        // Calculate the stuff in the loop for this action
        T::performTask( task_index, actiondata, myinput, myout );

        // If this is a matrix this returns a number that isn't one as we have to loop over the columns
        const std::size_t nvpt = T::getNumberOfValuesPerTask( task_index, actiondata );
        for(unsigned j=0; j<nvpt; ++j) {
          bool noforces = false;
          // Skip the force calculation if we have been told that we can do this when the value is zero
          if( derivativesZeroWhenValueZero ) {
            noforces = true;
            for(unsigned k=0; k<myinput.ncomponents; ++k) {
              if( fabs(fake_vals[j*myinput.ncomponents+k])>epsilon ) {
                noforces = false;
              }
            }
          }
          if( !noforces ) {
            // Get the force indices
            T::getForceIndices( task_index,
                                j,
                                forces.ffa.size(),
                                actiondata,
                                myinput,
                                force_indices );
            // Create a force input object
            auto finput=ForceInput::create( myinput.nforcescalars,
                                            value_stash.data()
                                            + myinput.nforcescalars*task_index
                                            + j*myinput.ncomponents,
                                            myinput.nderivatives_per_scalar,
                                            derivatives.data()
                                            + j*myinput.ncomponents*myinput.nderivatives_per_scalar );

            if constexpr( sharedIndices ) {
              gatherSharedIndexForces( myinput,
                                       force_indices,
                                       finput,
                                       View<double>(forces.ffa.data(),
                                                    forces.ffa.size()),
                                       View<precision>(omp_forces[t].data(),
                                           omp_forces[t].size()) );
            } else {
              // Gather forces that are thread safe
              gatherThreadSafeForces( myinput,
                                      force_indices,
                                      finput,
                                      View<double>(forces.ffa.data(),
                                                   forces.ffa.size()) );

              // Gather forces that are not thread safe
              gatherThreadUnsafeForces( myinput,
                                        force_indices,
                                        finput,
                                        View<precision>(omp_forces[t].data(),
                                            omp_forces[t].size()) );
            }
          }
        }
      }

      // the buffers are added in thread order, in parallel over the forces: the result does not
      // depend on the order in which the threads finish (the loop above ends with a barrier)
      const std::size_t nunsafe=omp_forces[t].size();
      const std::size_t offset=forcesForApply.size()-nunsafe;
      #pragma omp for schedule(static)
      for(std::size_t n=0; n<nunsafe; ++n) {
        double sum=0.0;
        for(unsigned k=0; k<nt; ++k) {
          if( threadUsed[k] ) {
            sum += omp_forces[k][n];
          }
        }
        forcesForApply[offset+n] += sum;
      }
    });
    forcesLoop.record(start,nlocal,nt);
    forces.update();
    // MPI Gather everything (this must be extended to the gpu thing, after makning it mpi-aware)
    if( !serial ) {
      action->sumForcesOverProcesses( forcesForApply );
    }
  }
}

template <class T>
PLUMED_HOST_DEVICE
void ParallelTaskManager<T>::gatherThreadSafeForces( const ParallelActionsInput& input,
    const ForceIndexHolder& force_indices,
    const ForceInput& fdata,
    View<precision> forces ) {
  for(unsigned i=0; i<input.ncomponents; ++i) {
    double ff = fdata.force[i];
    for(unsigned j=0; j<force_indices.threadsafe_derivatives_end[i]; ++j) {
      forces[ force_indices.indices[i][j] ] += ff*fdata.deriv[i][j];
    }
  }
}

template <class T>
void ParallelTaskManager<T>::gatherThreadUnsafeForces(const ParallelActionsInput& input,
    const ForceIndexHolder& force_indices,
    const ForceInput& fdata,
    View<precision> forces ) {
  for(unsigned i=0; i<input.ncomponents; ++i) {
    const double ff = fdata.force[i];
    for(unsigned d=force_indices.threadsafe_derivatives_end[i];
        d<force_indices.tot_indices[i]; ++d) {
      forces[ force_indices.indices[i][d] - input.threadunsafe_forces_start ]
      += ff*fdata.deriv[i][d];
    }
  }
}

template <class T>
void ParallelTaskManager<T>::gatherSharedIndexForces( const ParallelActionsInput& input,
    const ForceIndexHolder& force_indices,
    const ForceInput& fdata,
    View<double> forces,
    View<precision> unsafe_forces ) {
  const std::size_t nsafe = force_indices.threadsafe_derivatives_end[0];
  const std::size_t ntot = force_indices.tot_indices[0];
  for(std::size_t d=0; d<ntot; ++d) {
    // starting from the first product (not from zero) gives the same result as the
    // two functions above when there is only one component
    double ff = fdata.force[0]*fdata.deriv[0][d];
    for(unsigned i=1; i<input.ncomponents; ++i) {
      ff += fdata.force[i]*fdata.deriv[i][d];
    }
    if( d<nsafe ) {
      forces[ force_indices.indices[0][d] ] += ff;
    } else {
      unsafe_forces[ force_indices.indices[0][d] - input.threadunsafe_forces_start ] += ff;
    }
  }
}

} // namespace PLMD
#endif
