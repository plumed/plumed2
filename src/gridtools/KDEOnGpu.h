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
#ifndef __PLUMED_gridtools_KDEOnGpu_h
#define __PLUMED_gridtools_KDEOnGpu_h

// PLUMED_HEADER_ONLY

#include "KDEBackend.h"
#include "KDEGridTools.h"
#include "core/GpuTaskManager.h"
#include "tools/OpenMP.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <exception>
#include <limits>
#include <memory>
#include <mutex>
#include <vector>

namespace PLMD {
namespace gridtools {

/// The points of a kernel with its center at x: see GridLattice::getNeighborRanges
template <class P>
void getKDERanges( const P&, const std::vector<double>& x, const GridCoordinatesObject& gridobject, const std::vector<unsigned>& nneigh, unsigned* range ) {
  std::array<long long,KDEKernels::maxdim> center;
  gridobject.getLattice().getSignedIndices( x.data(), center.data() );
  gridobject.getLattice().getNeighborRanges( center.data(), nneigh.data(), range );
}

/// The point of a discrete kernel is the closest one: as KDEGridTools::getNeighbors, it is an error if it is not in the grid
inline void getKDERanges( const DiscreteKernel&, std::vector<double> x, const GridCoordinatesObject& gridobject, const std::vector<unsigned>&, unsigned* range ) {
  std::vector<unsigned> indices( x.size() );
  for(std::size_t i=0; i<x.size(); ++i) {
    x[i] += 0.5*gridobject.getGridSpacing()[i];
  }
  gridobject.getIndices( x, indices );
  gridobject.getIndex( indices );
  for(std::size_t i=0; i<x.size(); ++i) {
    range[2*i] = indices[i];
    range[2*i+1] = 1;
  }
}

/// KDE with USEGPU: this is the part that is done on the CPU. The kernels are the tasks of the backend (see KDEBackend.h), and with MULTIGPU
/// they are shared between the processes. The task manager is used only for its keywords and for the choice of the tasks of each process
template <class T>
class KDEGpuTaskManager : public GpuTaskManager<T> {
  using GpuTaskManager<T>::action;
  using GpuTaskManager<T>::comm;
/// null on the processes that have nothing to compute
  std::unique_ptr<KDEBackend> backend;
  KDEKernels kernels;
/// the arrays of kernels, and the index of the kernels in the arguments
  std::vector<double> params;
  std::vector<unsigned> ranges;
  std::vector<unsigned> nbin;
  std::vector<double> coordinates;
  std::vector<std::size_t> ids;
/// the grid for which nbin and coordinates were set
  std::unique_ptr<GridCoordinatesObject> lastgrid;
/// the values and the derivatives on the grid, the forces on it, and those on the parameters of the kernels
  std::vector<double> grid;
  std::vector<double> gridforces;
  std::vector<double> kernelforces;
  std::vector<std::size_t> rowstart;
  OpenMP::TimedLoop kernelsLoop;
  void setupGrid( const GridCoordinatesObject& gridobject );
  void setupKernels( const KDEKernelList& list, std::size_t first, std::size_t count, GridCoordinatesObject& gridobject );
/// All the processes need the whole result
  void share( std::vector<double>& result ) {
    if( this->splitTasks() ) {
      comm.Sum( result );
    } else if( comm.Get_size()>1 ) {
      comm.Bcast( result, 0 );
    }
  }
protected:
  void runTasks( const unsigned*, unsigned ) override {
    plumed_merror("the tasks of KDE on the GPU are the kernels");
  }
  void runForces( View<double>, const unsigned*, unsigned, bool ) override {
    plumed_merror("the tasks of KDE on the GPU are the kernels");
  }
  void forgetInput() override {}
public:
  static void registerKeywords( Keywords& keys ) {
    GpuTaskManager<T>::registerKeywords( keys );
    keys.add("optional","GPU_BACKEND","the GPU implementation used with USEGPU, needed only if more than one is available: OPENACC (module gpu_openacc) or CUDA (module gpu_cuda_hip, also for AMD GPUs)");
  }
  explicit KDEGpuTaskManager( ActionWithVector* av ):
    GpuTaskManager<T>(av) {
    if( action->getNumberOfArguments()>KDEKernels::maxdim ) {
      action->error("USEGPU can be used with at most " + std::to_string(KDEKernels::maxdim) + " arguments");
    }
    std::string name;
    action->parse("GPU_BACKEND",name);
    backend = createGpuBackend<KDEBackend>( *action, name, "", this->splitTasks() || comm.Get_rank()==0 );
  }
/// Computes the density and its derivatives
  void calculateGrid( GridCoordinatesObject& gridobject );
/// Computes the forces on the arguments from those on the grid
  void applyGridForces( std::vector<double>& outforces );
};

/// The parameter myPTM of KDE
struct KDEGPUPTM {
  template <typename T>
  using PTM = KDEGpuTaskManager<T>;
};
template <>
inline constexpr bool kernelsAreTasks<KDEGPUPTM> = true;
template <>
class KDEForceCalculator<KDEGPUPTM> {};

template <class T>
void KDEGpuTaskManager<T>::setupGrid( const GridCoordinatesObject& gridobject ) {
  const auto n = gridobject.getNbin(true);
  if( lastgrid && lastgrid->onSameLattice( gridobject ) && lastgrid->getNbin(true)==n && lastgrid->getMinValues()==gridobject.getMinValues() ) {
    return;
  }
  lastgrid = std::make_unique<GridCoordinatesObject>( gridobject );
  nbin.assign( n.begin(), n.end() );
  coordinates.clear();
  std::vector<unsigned> indices( n.size(), 0 );
  std::vector<double> x( n.size() );
  for(std::size_t d=0; d<n.size(); ++d) {
    for(unsigned i=0; i<n[d]; ++i) {
      indices[d] = i;
      gridobject.getLattice().getPoint( indices, x );
      coordinates.push_back( x[d] );
    }
    indices[d] = 0;
  }
  kernels.ndim = n.size();
  kernels.npoints = gridobject.getNumberOfPoints();
  kernels.nbin = nbin.data();
  kernels.coordinates = coordinates.data();
  plumed_massert( kernels.npoints<std::numeric_limits<unsigned>::max(), "the grid of " + action->getLabel() + " has too many points for the GPU" );
}

template <class T>
void KDEGpuTaskManager<T>::setupKernels( const KDEKernelList& list, const std::size_t first, const std::size_t count, GridCoordinatesObject& gridobject ) {
  using K=typename T::KernelParams;
  using P=typename T::KernelType;
  using G=typename T::GridTools;
  auto& func = this->getActionInput();
  const std::size_t ndim = kernels.ndim;
  const std::size_t nparams = K::getNumberOfParameters( ndim );
  const std::size_t nargs = action->getNumberOfArguments();
  params.resize( nparams*count );
  ranges.resize( 2*ndim*count );
  ids.resize( count );
  std::size_t maxpoints = 1;
  const unsigned nt = kernelsLoop.getNumThreads( count );
  const auto start = OpenMP::TimedLoop::now();
  const std::size_t nrows = list.getNumberOfRows();
  std::exception_ptr exception;
  OpenMPLock lock;
  OpenMP::parallel( nt, [&]() {
    std::vector<double> argval( nargs ), center( ndim );
    std::vector<unsigned> nneigh( func.nneigh );
    std::size_t mymax = 1;
    std::exception_ptr myexception;
    #pragma omp for schedule(static)
    for(std::size_t i=0; i<nrows; ++i) {
      for(std::size_t k=std::max(rowstart[i],first); k<std::min(rowstart[i+1],first+count); ++k) {
        try {
          const std::size_t j = k-rowstart[i], t = k-first;
          list.getArguments( i, j, argval );
          ids[t] = list.getId( i, j );
          View<double> p( params.data()+nparams*t, nparams );
          unsigned* range = ranges.data()+2*ndim*t;
          // an else and not a continue, with which the Intel compiler (icpx 2026.3) never ends
          if( !K::setKernelAndCheckHeight( p, ndim, argval ) ) {
            // this kernel is not used
            std::fill( range, range+2*ndim, 0 );
          } else {
            if( !func.fixed_width ) {
              G::getDiscreteSupport( func.g, func.kernelsum.params, View<const double>( p.data()+ndim, K::getNumberOfShapeParameters(ndim) ), nneigh, gridobject );
            }
            std::copy( p.data(), p.data()+ndim, center.begin() );
            getKDERanges( static_cast<const P&>( func.kernelsum.params ), center, gridobject, nneigh, range );
            std::size_t n = 1;
            for(std::size_t d=0; d<ndim; ++d) {
              n *= range[2*d+1];
            }
            mymax = std::max( mymax, n );
          }
        } catch(...) {
          myexception = std::current_exception();
        }
      }
    }
    std::lock_guard<OpenMPLock> guard( lock );
    maxpoints = std::max( maxpoints, mymax );
    if( myexception ) {
      exception = myexception;
    }
  });
  kernelsLoop.record( start, count, nt );
  if( exception ) {
    std::rethrow_exception( exception );
  }
  kernels.nparams = nparams;
  kernels.nkernels = count;
  kernels.params = params.data();
  kernels.ranges = ranges.data();
  // with few kernels their points are shared between more threads, to use the whole GPU
  constexpr std::size_t enoughThreads = 1<<17;
  kernels.lanes = std::max( std::size_t(1), std::min( enoughThreads/count, maxpoints ) );
}

template <class T>
void KDEGpuTaskManager<T>::calculateGrid( GridCoordinatesObject& gridobject ) {
  setupGrid( gridobject );
  const std::vector<Value*> args( action->getArguments() );
  const KDEKernelList list( args );
  const std::size_t nrows = list.getNumberOfRows();
  rowstart.assign( 1, 0 );
  for(std::size_t i=0; i<nrows; ++i) {
    rowstart.push_back( rowstart.back()+list.getRowLength(i) );
  }
  unsigned first, count;
  this->getMyTasks( rowstart.back(), first, count );
  grid.resize( kernels.getGridSize() );
  runOnGpu( *action, backend!=nullptr, [&]() {
    kernels.nkernels = 0;
    if( count>0 ) {
      setupKernels( list, first, count, gridobject );
      const typename T::KernelType& type = this->getActionInput().kernelsum.params;
      backend->calculate( kernels, &type, grid.data() );
    } else {
      std::fill( grid.begin(), grid.end(), 0.0 );
    }
  } );
  share( grid );
  action->transferStashToValues( {}, grid );
}

template <class T>
void KDEGpuTaskManager<T>::applyGridForces( std::vector<double>& outforces ) {
  OpenMP::parallelFor( outforces.size(), OpenMP::getGoodNumThreads( outforces ), [&](const std::size_t i) {
    outforces[i] = 0.0;
  });
  runOnGpu( *action, backend!=nullptr, [&]() {
    if( kernels.nkernels==0 ) {
      return;
    }
    const Value* density = action->getConstPntrToComponent(0);
    gridforces.resize( kernels.npoints );
    OpenMP::parallelFor( gridforces.size(), OpenMP::getGoodNumThreads( gridforces ), [&](const std::size_t i) {
      // as on the CPU: no forces where the density is zero
      gridforces[i] = std::abs( density->get(i) )>epsilon ? density->getForce(i) : 0.0;
    });
    kernelforces.resize( kernels.getNumberOfParams() );
    const typename T::KernelType& type = this->getActionInput().kernelsum.params;
    backend->apply( kernels, &type, gridforces.data(), kernelforces.data() );
    // to the arguments
    const std::size_t nparams = kernels.nparams;
    plumed_assert( nparams==action->getNumberOfArguments() );
    std::vector<std::size_t> argstart( nparams, 0 );
    for(std::size_t j=1; j<nparams; ++j) {
      argstart[j] = argstart[j-1]+action->getPntrToArgument(j-1)->getNumberOfStoredValues();
    }
    OpenMP::parallelFor( kernels.nkernels, OpenMP::getGoodNumThreads( kernelforces ), [&](const std::size_t k) {
      for(std::size_t j=0; j<nparams; ++j) {
        outforces[ argstart[j]+ids[k] ] = kernelforces[ nparams*k+j ];
      }
    });
  } );
  share( outforces );
}

}
}

#endif
