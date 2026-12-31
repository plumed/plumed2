/* +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
   Copyright (c) 2012-2026 The plumed team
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
#ifndef __PLUMED_gridtools_KDE_h
#define __PLUMED_gridtools_KDE_h

#include "core/ActionWithGrid.h"
#include "SumOfKernels.h"
#include "core/PlumedMain.h"
#include "core/ActionSet.h"
#include "core/PbcAction.h"
#include "tools/HistogramBead.h"
#include "core/ParallelTaskManager.h"
#include "tools/SwitchingFunction.h"
#include "tools/Matrix.h"
#include "tools/Checkpoint.h"
#include "tools/OpenMP.h"
#include "tools/HostDevice.h"
#include <exception>

namespace PLMD {
namespace gridtools {

template <class K, class P, class G>
class KDEHelper {
public:
  G g{};
  bool fixed_width{false};
  std::size_t maxkernels{0};
  std::size_t ndim{0};
  SumOfKernels<K, P> kernelsum{};
  std::vector<unsigned> nneigh;
/// the kernels that are not zero at each grid point, in compressed form: the kernels of point p are
/// kernels_for_gridpoint[gridpoint_start[p]] ... (nkernels_per_point[p] of them), in increasing order
  std::vector<std::size_t> nkernels_per_point_v;
  std::size_t *nkernels_per_point{nullptr};
  std::vector<std::size_t> gridpoint_start_v;
  std::size_t *gridpoint_start{nullptr};
  std::vector<std::size_t> kernels_for_gridpoint_v;
  std::size_t *kernels_for_gridpoint{nullptr};
/// work space of transferKernels: the grid points of the k-th kernel that is visited (kernel_points[kernel_start[k]] ...)
/// and its index among the stored values of the kernels (kernel_id[k])
  std::vector<std::size_t> kernel_points;
  std::vector<std::size_t> kernel_start;
  std::vector<std::size_t> kernel_id;
  std::vector<std::size_t> neighbors;
  static void registerKeywords( Keywords& keys );
  static void read( KDEHelper<K,P,G>& func,
                    ActionWithArguments* action,
                    const std::vector<Value*>& args,
                    GridCoordinatesObject& gridobject,
                    std::vector<std::size_t>& shape,
                    function::FunctionOptions& options );
  static void readKernelParameters( std::string& value, ActionWithArguments* action, const std::string& outlab, bool rerequestargs );
  static void addArgument( const std::string& value, ActionWithArguments* action );
/// the grid at the first step (placed around the kernels if no range was given)
  static void setupGridBounds( KDEHelper<K,P,G>& func, const Tensor& box, GridCoordinatesObject& gridobject, const std::vector<Value*>& args, Value* myval, Action& action );
/// extend the grid if the kernels do not fit in it
  static void extendGridBounds( KDEHelper<K,P,G>& func, GridCoordinatesObject& gridobject, const std::vector<Value*>& args, Value* myval, Action& action );
/// the domain of the arguments and the support of the kernels on the current grid
  static void setupKernelSupport( KDEHelper<K,P,G>& func, GridCoordinatesObject& gridobject, const std::vector<Value*>& args );
  static bool transferParamsToKernel( const std::vector<double>& argval, KDEHelper<K,P,G>& func, GridCoordinatesObject& gridobject, bool updateNeighborsOnEachKernel, std::size_t kval, View<double>& params );
  static void transferKernels( KDEHelper<K,P,G>& func, const std::vector<Value*>& args, GridCoordinatesObject& gridobject );
  void update() {
    ndim = nneigh.size();
    nkernels_per_point = nkernels_per_point_v.data();
    gridpoint_start = gridpoint_start_v.data();
    kernels_for_gridpoint = kernels_for_gridpoint_v.data();
    kernelsum.update();
  }
  void toACCDevice() const {
#pragma acc enter data copyin(this[0:1],fixed_width,maxkernels,ndim, \
                              nkernels_per_point[0:nkernels_per_point_v.size()], \
                              gridpoint_start[0:gridpoint_start_v.size()], \
                              kernels_for_gridpoint[0:kernels_for_gridpoint_v.size()])
    kernelsum.toACCDevice();
  }
  void removeFromACCDevice() const  {
    kernelsum.removeFromACCDevice();
#pragma acc exit data delete(kernels_for_gridpoint[0:kernels_for_gridpoint_v.size()], \
                             gridpoint_start[0:gridpoint_start_v.size()], \
                             nkernels_per_point[0:nkernels_per_point_v.size()], \
                             ndim,maxkernels,fixed_width,this[0:1])
  }
};

template <class K, class P, class G>
void KDEHelper<K,P,G>::registerKeywords( Keywords& keys ) {
  SumOfKernels<K,P>::registerKeywords( keys );
  G::registerKeywords( keys );
}

template <class K, class P, class G>
void KDEHelper<K,P,G>::read( KDEHelper<K,P,G>& func,
                             ActionWithArguments* action,
                             const std::vector<Value*>& args,
                             GridCoordinatesObject& gridobject,
                             std::vector<std::size_t>& shape,
                             function::FunctionOptions& options ) {
  func.nneigh.resize( args.size() );
  SumOfKernels<K,P>::read( func.kernelsum, action, args, options );
  G::readBandwidthAndHeight( func.kernelsum.params, action );
  for(unsigned i=1; i<action->getNumberOfArguments(); ++i) {
    if( (action->getPntrToArgument(0))->getNumberOfValues()==0 && (action->getPntrToArgument(i))->isConstant() ) {
      continue;
    }

    if( (action->getPntrToArgument(0))->getNumberOfValues()!=1 || (action->getPntrToArgument(0))->getNumberOfValues()!=1 ) {
      if( (action->getPntrToArgument(0))->getRank()!=(action->getPntrToArgument(i))->getRank() ) {
        action->error("mismatch between ranks of input actions");
      }
      for(unsigned j=0; j<(action->getPntrToArgument(0))->getRank(); ++j) {
        if( (action->getPntrToArgument(0))->getShape()[j]!=(action->getPntrToArgument(i))->getShape()[j] ) {
          action->error("mismatch between shapes of input actions");
        }
      }
    }
  }
  G::readGridParameters( func.g, action, gridobject, shape );
}

template <class K, class P, class G>
void KDEHelper<K,P,G>::setupGridBounds( KDEHelper<K,P,G>& func, const Tensor& box, GridCoordinatesObject& gridobject, const std::vector<Value*>& args, Value* myval, Action& action ) {
  // Setup the grid boundaries on first step
  G::setupGridBounds( func.g, func.kernelsum.params, box, gridobject, args, myval, action );
  setupKernelSupport( func, gridobject, args );
  extendGridBounds( func, gridobject, args, myval, action );
}

template <class K, class P, class G>
void KDEHelper<K,P,G>::extendGridBounds( KDEHelper<K,P,G>& func, GridCoordinatesObject& gridobject, const std::vector<Value*>& args, Value* myval, Action& action ) {
  if( G::extendGridBounds( func.g, func.kernelsum.params, func.fixed_width, gridobject, args, myval, action ) ) {
    setupKernelSupport( func, gridobject, args );
  }
}

template <class K, class P, class G>
void KDEHelper<K,P,G>::setupKernelSupport( KDEHelper<K,P,G>& func, GridCoordinatesObject& gridobject, const std::vector<Value*>& args ) {
  if( gridobject.getGridType()!="fibonacci" ) {
    // Set the periodicity of the parameters
    for(unsigned i=0; i<gridobject.getDimension(); ++i) {
      P::setArgumentDomain( i, func.kernelsum.params, gridobject.getGridSpacing()[i], gridobject.isPeriodic(i), gridobject.getMin()[i], gridobject.getMax()[i] );
    }
  }
  func.kernelsum.params.update();
  // Check if the bandwidth changes during the simulation
  func.fixed_width = false;
  std::size_t ndim = gridobject.getDimension();
  if( K::bandwidthIsConstant( ndim, args ) && K::bandwidthsAllSame( ndim, args ) ) {
    std::vector<double> myargs( args.size() );
    for(unsigned j=0; j<args.size(); ++j) {
      myargs[j] = args[j]->get(0);
    }
    // Convert the input into kernel parameters, so that the support is computed from the same
    // quantities used in transferParamsToKernel when it is recomputed for each kernel
    // (NonDiagonalKernelParams stores the inverse of the covariance matrix, not the covariance)
    std::vector<double> kparams( K::getNumberOfParameters(ndim), 0.0 );
    View<double> kpview( kparams.data(), kparams.size() );
    K::setKernelAndCheckHeight( kpview, ndim, myargs );
    G::getDiscreteSupport( func.g, func.kernelsum.params, View<const double>( kparams.data() + ndim, K::getNumberOfShapeParameters(ndim)), func.nneigh, gridobject );
    func.fixed_width = true;
  }
}

template <class K, class P, class G>
void KDEHelper<K,P,G>::readKernelParameters( std::string& value, ActionWithArguments* action, const std::string& outlab, bool rerequestargs ) {
  std::size_t dot = value.find_first_of('.');
  ActionWithValue* av = action->plumed.getActionSet().selectWithLabel<ActionWithValue*>( value.substr(0,dot) );
  if( !av ) {
    std::string matstr, vals = "VALUES=" + value;
    if( (action->getPntrToArgument(0))->getRank()==2 ) {
      std::string nr, nc;
      Tools::convert( (action->getPntrToArgument(0))->getShape()[0], nr );
      Tools::convert( (action->getPntrToArgument(0))->getShape()[1], nc );
      matstr = " NROWS=" + nr + " NCOLS=" + nc;
    }
    for(unsigned i=1; i<(action->getPntrToArgument(0))->getNumberOfValues(); ++i) {
      vals += "," + value;
    }
    action->plumed.readInputWords( Tools::getWords(action->getLabel() + outlab + ": CONSTANT NOLOG " + vals + matstr ), false );
    value = action->getLabel() + outlab;
  } else {
    Value* myval;
    if( dot!=std::string::npos ) {
      myval = av->copyOutput( value );
    } else {
      if( av->getNumberOfComponents()>1 ) {
        action->error("problem reading argument " + value );
      }
      myval = av->copyOutput(0);
    }
    if( myval->getRank()==0 ) {
      std::string nvals;
      if( (action->getPntrToArgument(0))->getRank()==2 ) {
        std::string nr, nc;
        Tools::convert( (action->getPntrToArgument(0))->getShape()[0], nr );
        Tools::convert( (action->getPntrToArgument(0))->getShape()[1], nc );
        nvals = nr + "," + nc;
      } else {
        Tools::convert( (action->getPntrToArgument(0))->getNumberOfValues(), nvals );
      }
      action->plumed.readInputWords( Tools::getWords(action->getLabel() + outlab + "_ones: ONES SIZE=" + nvals ), false );
      action->plumed.readInputWords( Tools::getWords(action->getLabel() + outlab + ": CUSTOM ARG=" + action->getLabel() + outlab + "_ones," + value + " FUNC=x*y PERIODIC=NO" ), false );
      value = action->getLabel() + outlab;
    }
  }
  if( !rerequestargs ) {
    return;
  }
  KDEHelper<K,P,G>::addArgument( value, action );
}

template <class K, class P, class G>
void KDEHelper<K,P,G>::addArgument( const std::string& value, ActionWithArguments* action ) {
  std::size_t dot = value.find_first_of(".");
  ActionWithValue* av = action->plumed.getActionSet().selectWithLabel<ActionWithValue*>( value.substr(0,dot) );
  plumed_assert( av );
  std::vector<Value*> args( action->getArguments() );
  args.push_back( av->copyOutput(0) );
  action->requestArguments( args );
}

template <class K, class P, class G>
bool KDEHelper<K,P,G>::transferParamsToKernel( const std::vector<double>& argval, KDEHelper<K,P,G>& func, GridCoordinatesObject& gridobject, bool updateNeighborsOnEachKernel, std::size_t kval, View<double>& params ) {
  // This sets the kernel parameters for this kernel and checks that we want to consider it
  std::size_t ndim = gridobject.getDimension();
  const bool used = K::setKernelAndCheckHeight( params, ndim, argval );
  if( used ) {
    // If the widths of each kernel are not all the same then get the discrete support
    if( updateNeighborsOnEachKernel ) {
      G::getDiscreteSupport( func.g, func.kernelsum.params, View<const double>(params.data()+ndim,K::getNumberOfShapeParameters(ndim)), func.nneigh, gridobject );
    }
    // Now get the grid points for this particular kernel
    std::size_t num_neigh;
    G::getNeighbors( func.kernelsum.params, View<double>(params.data(),ndim), gridobject, func.nneigh, num_neigh, func.neighbors );
    for(unsigned j=0; j<num_neigh; ++j) {
      func.kernel_points.push_back( func.neighbors[j] );
      func.nkernels_per_point_v[ func.neighbors[j] ]++;
    }
  }
  func.kernel_start.push_back( func.kernel_points.size() );
  func.kernel_id.push_back( kval );
  return used;
}

/// The matrix whose sparsity pattern gives the kernels when the arguments are matrices: the last argument
/// that is not constant, i.e. the heights unless they are constant (a constant matrix stores all its elements)
inline const Value* getKernelPattern( const std::vector<Value*>& args ) {
  for(std::size_t k=args.size(); k>0; --k) {
    if( !args[k-1]->isConstant() ) {
      return args[k-1];
    }
  }
  return args.back();
}

/// The value of a matrix argument for the kernel of row i and column jind, the element j of row i of the pattern
inline double getKernelArgument( const Value* arg, std::size_t i, std::size_t j, std::size_t jind ) {
  if( j<arg->getRowLength(i) && arg->getRowIndex( i, j )==jind ) {
    return arg->get( i*arg->getNumberOfColumns() + j, false );
  }
  return arg->get( i*arg->getShape()[1] + jind );
}

/// The kernels: the elements of the arguments. Those of a matrix are visited by row, the others are rows with one element
class KDEKernelList {
  const std::vector<Value*>& args;
  const Value* pattern;
  const bool matrix;
public:
  explicit KDEKernelList( const std::vector<Value*>& a ):
    args(a),
    pattern(getKernelPattern(a)),
    matrix(pattern->getRank()==2) {
  }
  std::size_t getNumberOfRows() const {
    return matrix ? pattern->getShape()[0] : pattern->getNumberOfStoredValues();
  }
  std::size_t getRowLength( std::size_t i ) const {
    if( !matrix ) {
      return 1;
    }
    const std::size_t ncols = pattern->getRowLength(i);
    for(const auto* arg : args) {
      plumed_massert( arg->isConstant() || ncols==arg->getRowLength(i), "all input matrices must have same sparsity pattern" );
    }
    return ncols;
  }
/// The number of the stored values of the arguments, and the index among them of the kernel j of row i
  std::size_t getNumberOfStoredValues() const {
    return pattern->getNumberOfStoredValues();
  }
  std::size_t getId( std::size_t i, std::size_t j ) const {
    return matrix ? i*pattern->getNumberOfColumns()+j : i;
  }
  void getArguments( std::size_t i, std::size_t j, std::vector<double>& argval ) const {
    if( matrix ) {
      const std::size_t jind = pattern->getRowIndex( i, j );
      for(std::size_t k=0; k<args.size(); ++k) {
        argval[k] = getKernelArgument( args[k], i, j, jind );
      }
    } else {
      for(std::size_t k=0; k<args.size(); ++k) {
        argval[k] = args[k]->get(i,false);
      }
    }
  }
};

template <class K, class P, class G>
void KDEHelper<K,P,G>::transferKernels( KDEHelper<K,P,G>& func, const std::vector<Value*>& args, GridCoordinatesObject& gridobject ) {
  // Resize the kernel sum if we need to
  // Number of kernels is determined based on sparsity pattern of matrix input as matrix of heights
  const KDEKernelList kernels( args );
  const std::size_t nkernels = kernels.getNumberOfStoredValues();
  // And resize the grid counters if we need to
  std::size_t ngp = gridobject.getNumberOfPoints();
  if( func.nkernels_per_point_v.size()!=ngp ) {
    func.nkernels_per_point_v.resize( ngp );
  }
  std::size_t ndim = gridobject.getDimension();
  std::size_t nparams_per_kernel = K::getNumberOfParameters(ndim);
  std::fill( func.nkernels_per_point_v.begin(), func.nkernels_per_point_v.end(), 0 );
  if( func.kernelsum.kernelParams_v.size()!=nkernels*nparams_per_kernel ) {
    func.kernelsum.kernelParams_v.resize( nkernels*nparams_per_kernel );
  }
  // the grid points of each kernel, in the order of the kernels
  func.kernel_points.clear();
  func.kernel_start.assign( 1, 0 );
  func.kernel_id.clear();

  std::vector<double> argval( args.size() );
  bool bandwidthsAllSame = false, updateNeighborsOnEachKernel = !func.fixed_width;
  if( updateNeighborsOnEachKernel ) {
    bandwidthsAllSame = K::bandwidthsAllSame( ndim, args );
  }
  for(std::size_t i=0; i<kernels.getNumberOfRows(); ++i) {
    const std::size_t ncols = kernels.getRowLength(i);
    for(std::size_t j=0; j<ncols; ++j) {
      kernels.getArguments( i, j, argval );
      const std::size_t kval = kernels.getId( i, j );
      View<double> myparams( func.kernelsum.kernelParams_v.data() + nparams_per_kernel*kval, nparams_per_kernel );
      const bool used = KDEHelper<K,P,G>::transferParamsToKernel( argval, func, gridobject, updateNeighborsOnEachKernel, kval, myparams );
      // the support of the first kernel is that of all the kernels; it is not calculated for a kernel with zero height
      if( used && bandwidthsAllSame ) {
        updateNeighborsOnEachKernel = false;
      }
    }
  }
  // the kernels of each grid point, in increasing order (as the kernels are visited in order):
  // only the pairs of a kernel and a point where it is not zero are stored
  func.gridpoint_start_v.resize( ngp+1 );
  func.gridpoint_start_v[0]=0;
  func.maxkernels = 0;
  for(std::size_t i=0; i<ngp; ++i) {
    func.gridpoint_start_v[i+1]=func.gridpoint_start_v[i]+func.nkernels_per_point_v[i];
    // the maximum number of kernels for any given grid point (used for resizing derivatives)
    if( func.nkernels_per_point_v[i]>func.maxkernels ) {
      func.maxkernels = func.nkernels_per_point_v[i];
    }
  }
  func.kernels_for_gridpoint_v.resize( func.kernel_points.size() );
  std::fill( func.nkernels_per_point_v.begin(), func.nkernels_per_point_v.end(), 0 );
  for(std::size_t k=0; k+1<func.kernel_start.size(); ++k) {
    for(std::size_t j=func.kernel_start[k]; j<func.kernel_start[k+1]; ++j) {
      const std::size_t p=func.kernel_points[j];
      func.kernels_for_gridpoint_v[ func.gridpoint_start_v[p] + func.nkernels_per_point_v[p] ] = func.kernel_id[k];
      func.nkernels_per_point_v[p]++;
    }
  }
  func.update();
}

template <typename myPTM>
class KDEForceCalculator;

/// True if the kernels are the tasks, and add themselves to the grid (see KDEOnGpu.h). Otherwise the tasks are the points of the grid
template <typename myPTM>
inline constexpr bool kernelsAreTasks=false;

template <class K, class P, class G, typename myPTM=defaultPTM>
class KDE : public ActionWithGrid {
public:
  using input_type = KDEHelper<K, P, G>;
  using mytype=KDE<K, P, G, myPTM>;
  using KernelParams=K;
  using KernelType=P;
  using GridTools=G;
  using PTM = typename myPTM::template PTM<mytype>;
  typedef typename PTM::ParallelActionsInput ParallelActionsInput;
  typedef typename PTM::ParallelActionsOutput ParallelActionsOutput;
private:
  bool firststep;
/// The box (for the grids that cover it)
  PbcAction* pbcaction;
/// The parallel task manager
  PTM taskmanager;
/// The single implementation of the two precisions of getArgumentInputData
  template <typename FP>
  void fillArgumentInputData( std::vector<FP>& inputdata ) const ;
  GridCoordinatesObject gridobject;
  KDEForceCalculator<myPTM> forcecalc;
  std::vector<double> grid_forces;
public:
  static void registerKeywords( Keywords& keys );
  explicit KDE(const ActionOptions&ao);
/// the grid depends on the kernels (it is extended) or on the box of the first step
  bool hasCheckpointState() const override {
    return G::hasCheckpointState( taskmanager.getActionInput().g );
  }
  void writeCheckpoint( CheckpointWriter& w ) override {
    G::writeCheckpoint( taskmanager.getActionInput().g, gridobject, w );
  }
  void readCheckpoint( CheckpointReader& r ) override {
    G::readCheckpoint( taskmanager.getActionInput().g, gridobject, getPntrToComponent(0), r );
  }
  std::vector<std::string> getGridCoordinateNames() const override ;
  const GridCoordinatesObject& getGridCoordinatesObject() const override ;
  unsigned getNumberOfDerivatives() override;
  int checkTaskIsActive( const unsigned& itask ) const override ;
  void turnOnDerivatives() override ;
  void prepare() override ;
  void calculate() override ;
  void getArgumentInputData( std::vector<double>& inputdata ) const override ;
  void getArgumentInputData( std::vector<float>& inputdata ) const override ;
  PLUMED_HOST_DEVICE
  static void performTask( std::size_t task_index,
                           const KDEHelper<K, P, G>& actiondata,
                           ParallelActionsInput& input,
                           ParallelActionsOutput& output );
  void applyNonZeroRankForces( std::vector<double>& outforces ) override ;
  PLUMED_HOST_DEVICE
  static int getNumberOfValuesPerTask( std::size_t task_index,
                                       const KDEHelper<K, P, G>& actiondata );
  PLUMED_HOST_DEVICE
  static void getForceIndices( std::size_t task_index,
                               std::size_t colno,
                               std::size_t ntotal_force,
                               const KDEHelper<K, P, G>& actiondata,
                               const ParallelActionsInput& input,
                               ForceIndexHolder force_indices );
};

template <class K, class P, class G, typename myPTM>
void KDE<K,P,G,myPTM>::registerKeywords( Keywords& keys ) {
  ActionWithGrid::registerKeywords( keys );
  keys.addInputKeyword("compulsory","ARG","scalar/vector/matrix","the label for the value that should be used to construct the histogram");
  KDEHelper<K,P,G>::registerKeywords( keys );
  // Keywords for spherical KDE
  keys.add("hidden","MASKED_INPUT_ALLOWED","turns on that you are allowed to use masked inputs ");
  keys.setValueDescription("grid","a function on a grid that was obtained by doing a Kernel Density Estimation using the input arguments");
  if( keys.getDisplayName()!="SPHERICAL_KDE" ) {
    keys.setDisplayName("KDE");
  }
  PTM::registerKeywords( keys );
}

template <class K, class P, class G, typename myPTM>
KDE<K,P,G,myPTM>::KDE(const ActionOptions&ao):
  Action(ao),
  ActionWithGrid(ao),
  firststep(true),
  pbcaction(plumed.getActionSet().template selectWithLabel<PbcAction*>("Box")),
  taskmanager(this) {

  std::vector<std::size_t> shape( getNumberOfArguments() );
  unsigned numberOfKernels=getPntrToArgument(0)->getNumberOfValues();
  for(unsigned i=1; i<shape.size(); ++i) {
    if( numberOfKernels!=getPntrToArgument(i)->getNumberOfValues() ) {
      error("mismatch between numbers of values in input arguments");
    }
  }

  function::FunctionOptions foptions;
  KDEHelper<K,P,G>::read( taskmanager.getActionInput(), this, getArguments(), gridobject, shape, foptions );
  addValueWithDerivatives( shape );
  setNotPeriodic();
  getPntrToComponent(0)->setDerivativeIsZeroWhenValueIsZero();
}

template <class K, class P, class G, typename myPTM>
unsigned KDE<K,P,G,myPTM>::getNumberOfDerivatives() {
  return gridobject.getDimension();
}

template <class K, class P, class G, typename myPTM>
std::vector<std::string> KDE<K,P,G,myPTM>::getGridCoordinateNames() const {
  std::vector<std::string> names( gridobject.getDimension() );
  for(unsigned i=0; i<names.size(); ++i) {
    names[i] = getPntrToArgument(i)->getName();
  }
  return names;
}

template <class K, class P, class G, typename myPTM>
const GridCoordinatesObject& KDE<K,P,G,myPTM>::getGridCoordinatesObject() const {
  return gridobject;
}

template <class K, class P, class G, typename myPTM>
int KDE<K,P,G,myPTM>::checkTaskIsActive( const unsigned& itask ) const {
  if constexpr( kernelsAreTasks<myPTM> ) {
    return 1;
  }
  if( taskmanager.getActionInput().nkernels_per_point_v[itask]>0 ) {
    return 1;
  }
  return -1;
}

template <class K, class P, class G, typename myPTM>
void KDE<K,P,G,myPTM>::turnOnDerivatives() {
  if( getName().find("DISCRETE")!=std::string::npos ) {
    error("KDE with discrete kernels is not differentiable");
  }
  ActionWithValue::turnOnDerivatives();
}

template <class K, class P, class G, typename myPTM>
void KDE<K,P,G,myPTM>::prepare() {
  ActionWithVector::prepare();
  std::size_t nkernels = getPntrToArgument(0)->getNumberOfValues();
  for(unsigned i=1; i<getNumberOfArguments(); ++i) {
    Value* myarg = getPntrToArgument(i);
    if( myarg->getNumberOfValues()!=nkernels ) {
      if( myarg->isConstant() && myarg->getNumberOfValues()==1 ) {
        myarg->reshapeConstantValue( getPntrToArgument(0)->getShape() );
      } else {
        plumed_merror("found mismatched numbers of arguments in input");
      }
    }
  }
}

template <class K, class P, class G, typename myPTM>
void KDE<K,P,G,myPTM>::calculate() {
  if( firststep ) {
    Tensor box;
    if( pbcaction ) {
      box = pbcaction->getPbc().getBox();
    }
    KDEHelper<K,P,G>::setupGridBounds( taskmanager.getActionInput(), box, gridobject, getArguments(), getPntrToComponent(0), *this );
    firststep=false;
  } else {
    KDEHelper<K,P,G>::extendGridBounds( taskmanager.getActionInput(), gridobject, getArguments(), getPntrToComponent(0), *this );
  }
  if constexpr( kernelsAreTasks<myPTM> ) {
    taskmanager.calculateGrid( gridobject );
  } else {
    KDEHelper<K,P,G>::transferKernels( taskmanager.getActionInput(), getArguments(), gridobject );
    taskmanager.setupParallelTaskManager( getNumberOfArguments()*taskmanager.getActionInput().maxkernels, getNumberOfForceDerivatives() );
    taskmanager.runAllTasks();
  }
}

template <class K, class P, class G, typename myPTM>
template <typename FP>
void KDE<K,P,G,myPTM>::fillArgumentInputData( std::vector<FP>& inputdata ) const {
  std::size_t ndim = gridobject.getDimension();
  std::size_t nstored = getConstPntrToComponent(0)->getNumberOfStoredValues();
  std::vector<double> pos( ndim );
  if( inputdata.size()!=nstored*ndim ) {
    inputdata.resize( ndim*nstored );
  }

  for(unsigned i=0; i<nstored; ++i) {
    gridobject.getGridPointCoordinates( i, pos );
    for(unsigned j=0; j<ndim; ++j) {
      inputdata[ i*ndim + j ] = pos[j];
    }
  }
}

template <class K, class P, class G, typename myPTM>
void KDE<K,P,G,myPTM>::getArgumentInputData( std::vector<double>& inputdata ) const {
  fillArgumentInputData( inputdata );
}

template <class K, class P, class G, typename myPTM>
void KDE<K,P,G,myPTM>::getArgumentInputData( std::vector<float>& inputdata ) const {
  fillArgumentInputData( inputdata );
}

template <class K, class P, class G, typename myPTM>
PLUMED_HOST_DEVICE
void KDE<K,P,G,myPTM>::performTask( std::size_t task_index,
                                    const KDEHelper<K, P, G>& actiondata,
                                    ParallelActionsInput& input,
                                    ParallelActionsOutput& output ) {
  std::size_t ndim = actiondata.ndim;
  SumOfKernels<K,P>::calc( View<const std::size_t>( actiondata.kernels_for_gridpoint + actiondata.gridpoint_start[task_index], actiondata.nkernels_per_point[task_index] ),
                           actiondata.kernelsum,
                           View<const double>(input.inputdata + task_index*ndim,ndim),
                           View<double>(output.values.data(), 1),
                           View<double>(output.values.data()+1, ndim),
                           View<double>(output.derivatives.data(),actiondata.maxkernels*input.nargs) );

}

template <class K, class P, class G, typename myPTM>
void KDE<K,P,G,myPTM>::applyNonZeroRankForces( std::vector<double>& outforces ) {
  if constexpr( kernelsAreTasks<myPTM> ) {
    taskmanager.applyGridForces( outforces );
  } else {
    const auto& grid_tasks = getListOfActiveTasks();
    const auto& manager = taskmanager;
    if( manager.getActionInput().kernel_id.size()<grid_tasks.size() || grid_tasks.empty() ) {
      taskmanager.applyForces( outforces );
      return;
    }
    const auto* grid = getConstPntrToComponent(0);
    grid_forces.resize( grid->getNumberOfStoredValues() );
    transferForcesToStash( grid_tasks, grid_forces );
    forcecalc.computeForcesOnKernels( *this, taskmanager, comm, grid_forces, outforces );
  }
}

template <class K, class P, class G, typename myPTM>
PLUMED_HOST_DEVICE
int KDE<K,P,G,myPTM>::getNumberOfValuesPerTask( std::size_t task_index,
    const KDEHelper<K, P, G>& actiondata ) {
  return 1;
}

template <class K, class P, class G, typename myPTM>
PLUMED_HOST_DEVICE
void KDE<K,P,G,myPTM>::getForceIndices( std::size_t task_index,
                                        std::size_t colno,
                                        std::size_t ntotal_force,
                                        const KDEHelper<K, P, G>& actiondata,
                                        const ParallelActionsInput& input,
                                        ForceIndexHolder force_indices ) {
  force_indices.threadsafe_derivatives_end[0] = 0;
  std::size_t nparams = K::getNumberOfParameters( actiondata.ndim );
  View<const std::size_t> kernellist( actiondata.kernels_for_gridpoint + actiondata.gridpoint_start[task_index], actiondata.nkernels_per_point[task_index] );
  for(unsigned i=0; i<kernellist.size(); ++i) {
    for(unsigned j=0; j<nparams; ++j) {
      force_indices.indices[0][i*nparams+j] = input.argstarts[j] + kernellist[i];
    }
  }
  force_indices.tot_indices[0] = kernellist.size()*nparams;
}

// Each task owns the force entries of one kernel.
#pragma acc routine seq
template <class K, class P>
PLUMED_HOST_DEVICE
void accumulateKDEKernelForces( std::size_t ikernel,
                                const SumOfKernels<K,P>& kernelsum,
                                View<const std::size_t> points,
                                const double* grid_coordinates,
                                const double* grid_forces,
                                const std::size_t* argstarts,
                                View<double> gridder,
                                View<double> paramder,
                                double* outforces ) {
  const std::size_t ndim = gridder.size();
  const std::size_t nparams = paramder.size();
  const K params( View<const double>( kernelsum.kernelParams+nparams*ikernel, nparams ), ndim );
  for(std::size_t j=0; j<points.size(); ++j) {
    const std::size_t point = points[j];
    const double force = grid_forces[point];
    if( force==0.0 ) {
      continue;
    }
    for(std::size_t k=0; k<ndim; ++k) {
      gridder[k] = 0.0;
    }
    P::calc( kernelsum.params, params, View<const double>( grid_coordinates+ndim*point, ndim ), gridder, paramder );
    for(std::size_t k=0; k<nparams; ++k) {
      outforces[argstarts[k]+ikernel] += force*paramder[k];
    }
  }
}

template <>
class KDEForceCalculator<defaultPTM> {
  OpenMP::TimedLoop localForcesLoop;
  std::vector<std::size_t> argstarts;
  std::vector<double> all_grid_points;
  std::vector<double> kernel_derivs;
public:
  template <class K, class P, class G>
  void computeForcesOnKernels( KDE<K,P,G>& action,
                               const ParallelTaskManager<KDE<K,P,G>>& taskmanager,
                               Communicator& comm,
                               std::vector<double>& grid_forces,
                               std::vector<double>& outforces ) {
    action.clearForcesForApply( outforces );
    action.getArgumentInputData( all_grid_points );
    // Match the CPU grid-point loop's zero-derivative test on the total density.
    const auto* grid = action.getConstPntrToComponent(0);
    for(const auto point : action.getListOfActiveTasks()) {
      if( !(std::abs(grid->get(point))>epsilon) ) {
        grid_forces[point] = 0.0;
      }
    }
    argstarts.resize( action.getNumberOfArguments() );
    std::size_t offset = 0;
    for(unsigned i=0; i<argstarts.size(); ++i) {
      argstarts[i] = offset;
      offset += action.getPntrToArgument(i)->getNumberOfStoredValues();
    }
    const auto& kdeinput = taskmanager.getActionInput();
    const std::size_t ndim = action.getGridCoordinatesObject().getDimension();
    const bool serial = taskmanager.runInSerial();
    const std::size_t nkernels = kdeinput.kernel_id.size();
    const std::size_t nparams = K::getNumberOfParameters(ndim);
    const std::size_t stride = serial ? 1 : comm.Get_size();
    const std::size_t rank = serial ? 0 : comm.Get_rank();
    const std::size_t nlocal = rank<nkernels ? 1+(nkernels-1-rank)/stride : 0;
    const unsigned nt=localForcesLoop.getNumThreads(nlocal);
    kernel_derivs.resize( nt*(ndim+nparams) );
    const auto start=OpenMP::TimedLoop::now();
    std::exception_ptr exception;
    OpenMPLock exceptionLock;
    OpenMP::parallel(nt,[&]() {
      double* scratch = kernel_derivs.data() + OpenMP::getThreadNum()*(ndim+nparams);
      View<double> gridder( scratch, ndim );
      View<double> paramder( scratch+ndim, nparams );
      #pragma omp for nowait
      for(std::size_t i=rank; i<nkernels; i+=stride) {
        try {
          const std::size_t first = kdeinput.kernel_start[i];
          const std::size_t count = kdeinput.kernel_start[i+1]-first;
          if( count>0 ) {
            accumulateKDEKernelForces( kdeinput.kernel_id[i], kdeinput.kernelsum,
                                       View<const std::size_t>( kdeinput.kernel_points.data()+first, count ),
                                       all_grid_points.data(), grid_forces.data(), argstarts.data(),
                                       gridder, paramder, outforces.data() );
          }
        } catch(...) {
          std::lock_guard<OpenMPLock> lock(exceptionLock);
          if( !exception ) {
            exception = std::current_exception();
          }
        }
      }
    });
    localForcesLoop.record(start,nlocal,nt);
    if( exception ) {
      std::rethrow_exception( exception );
    }
    if( !serial ) {
      action.sumForcesOverProcesses( outforces );
    }
  }
};

}
}
#endif
