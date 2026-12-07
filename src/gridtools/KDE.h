/* +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
   Copyright (c) 2012-2017 The plumed team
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

namespace PLMD {
namespace gridtools {

class ForceHolder {
public:
  View<double> gridder;
  View<double> paramder;
  ForceHolder( const std::size_t& ndim,
               const std::size_t& nparams,
               double* p ) :
    gridder(p,ndim),
    paramder(p+ndim,nparams) {
  }
  static void applyForce( const std::size_t& ikernel,
                          View<const double,1> f,
                          View<double> paramder,
                          const std::vector<std::size_t>& argstarts,
                          std::vector<double>& outforces ) {
    for(unsigned i=0; i<paramder.size(); ++i) {
      outforces[argstarts[i]+ikernel] += f[0]*paramder[i];
    }
  }
};

template <class K, class P, class G>
class KDEHelper {
public:
  G g;
  bool fixed_width;
  std::size_t maxkernels;
  std::size_t ndim{0};
  SumOfKernels<K, P> kernelsum;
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
  static void transferParamsToKernel( const std::vector<double>& argval, KDEHelper<K,P,G>& func, GridCoordinatesObject& gridobject, bool updateNeighborsOnEachKernel, std::size_t kval, View<double>& params );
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
  if( G::extendGridBounds( func.g, func.kernelsum.params, gridobject, args, myval, action ) ) {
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
void KDEHelper<K,P,G>::transferParamsToKernel( const std::vector<double>& argval, KDEHelper<K,P,G>& func, GridCoordinatesObject& gridobject, bool updateNeighborsOnEachKernel, std::size_t kval, View<double>& params ) {
  // This sets the kernel parameters for this kernel and checks that we want to consider it
  std::size_t ndim = gridobject.getDimension();
  if( K::setKernelAndCheckHeight( params, ndim, argval ) ) {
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
}

template <class K, class P, class G>
void KDEHelper<K,P,G>::transferKernels( KDEHelper<K,P,G>& func, const std::vector<Value*>& args, GridCoordinatesObject& gridobject ) {
  // Resize the kernel sum if we need to
  // Number of kernels is determined based on sparsity pattern of matrix input as matrix of heights
  std::size_t nkernels = args[args.size()-1]->getNumberOfStoredValues();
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
  if( args[args.size()-1]->getRank()==2 ) {
    const unsigned nc    = args[args.size()-1]->getShape()[1];
    const unsigned nrows = args[args.size()-1]->getShape()[0];
    const unsigned ncs   = args[args.size()-1]->getNumberOfColumns();
    for(unsigned i=0; i<nrows; ++i) {
      unsigned ncols = args[args.size()-1]->getRowLength(i);
      for(unsigned k=0; k<args.size(); ++k) {
        plumed_massert( args[k]->isConstant() || ncols==args[k]->getRowLength(i), "all input matrices must have same sparsity pattern" );
      }
      for(unsigned j=0; j<ncols; ++j) {
        unsigned jind = args[args.size()-1]->getRowIndex( i, j );
        for(unsigned k=0; k<args.size(); ++k) {
          if( jind==args[k]->getRowIndex( i, j ) ) {
            argval[k] = args[k]->get( i*ncs+ j, false );
          } else {
            argval[k] = args[k]->get( i*nc + jind );
          }
        }
        View<double> myparams( func.kernelsum.kernelParams_v.data() + nparams_per_kernel*(i*ncs+j), nparams_per_kernel );
        KDEHelper<K,P,G>::transferParamsToKernel( argval, func, gridobject, updateNeighborsOnEachKernel, i*ncs+j, myparams );
        if( bandwidthsAllSame ) {
          updateNeighborsOnEachKernel = false;
        }
      }
    }
  } else {
    for(unsigned i=0; i<nkernels; ++i) {
      // Transfer the kernel parameters to local vector of doubles
      for(unsigned j=0; j<args.size(); ++j) {
        argval[j] = args[j]->get(i,false);
      }
      View<double> myparams( func.kernelsum.kernelParams_v.data() + nparams_per_kernel*i, nparams_per_kernel );
      KDEHelper<K,P,G>::transferParamsToKernel( argval, func, gridobject, updateNeighborsOnEachKernel, i, myparams );
      if( bandwidthsAllSame ) {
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

template <typename myPTM=defaultPTM>
class KDEForceCalculator;

template <class K, class P, class G, typename myPTM=defaultPTM>
class KDE : public ActionWithGrid {
public:
  using input_type = KDEHelper<K, P, G>;
  using mytype=KDE<K, P, G, myPTM>;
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
  static void performTask( std::size_t task_index,
                           const KDEHelper<K, P, G>& actiondata,
                           ParallelActionsInput& input,
                           ParallelActionsOutput& output );
  void applyNonZeroRankForces( std::vector<double>& outforces ) override ;
  static void computeForceOnKernel( const std::size_t& ikernel,
                                    const std::size_t& ndim,
                                    const P& kerneltype,
                                    const K& params,
                                    View<const std::size_t> gpoints,
                                    const std::vector<double>& grid_p,
                                    ForceHolder& fh,
                                    const std::vector<double>& grid_f,
                                    const std::vector<std::size_t>& argstarts,
                                    std::vector<double>& outforces );
  static int getNumberOfValuesPerTask( std::size_t task_index,
                                       const KDEHelper<K, P, G>& actiondata );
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
  KDEHelper<K,P,G>::transferKernels( taskmanager.getActionInput(), getArguments(), gridobject );
  taskmanager.setupParallelTaskManager( getNumberOfArguments()*taskmanager.getActionInput().maxkernels, getNumberOfForceDerivatives() );
  taskmanager.runAllTasks();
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
  std::vector<unsigned> & grid_tasks( getListOfActiveTasks() );
  std::size_t nkernels = taskmanager.getActionInput().kernel_id.size();
  if( nkernels<grid_tasks.size() ) {
    // Parallize calculation of forces over grid points if the number of kernels is less than the number of grid points
    taskmanager.applyForces( outforces );
  } else {
    // Clear the output forces
    std::fill( outforces.begin(), outforces.end(), 0.0);
    // Parallelize calculation of forces over kernels to avoid a reduction if the kernels outnumber the grid points.
    // This is probably a conservative choice to use for the fastest strategy
    std::size_t s = 0;
    forcecalc.argstarts.resize( getNumberOfArguments() );
    for(unsigned i=0; i<getNumberOfArguments(); ++i) {
      forcecalc.argstarts[i] = s;
      s += getPntrToArgument(i)->getNumberOfStoredValues();
    }
    std::size_t nforces = getSizeOfValueInStash( getConstPntrToComponent(0) );
    if( forcecalc.grid_forces.size()!=nforces ) {
      forcecalc.grid_forces.resize( nforces );
    }
    std::size_t ndim = gridobject.getDimension();
    std::size_t nparams_per_kernel = K::getNumberOfParameters(ndim);
    std::size_t ntotal_derivs = nkernels*(ndim+nparams_per_kernel);
    if( forcecalc.kernel_derivs.size()!=ntotal_derivs ) {
      forcecalc.kernel_derivs.resize( ntotal_derivs );
    }
    // Get the forces
    transferForcesToStash( grid_tasks, forcecalc.grid_forces );
    // Get all the grid points
    getArgumentInputData( forcecalc.all_grid_points );
    // get the forces -- there need to be separate implementations of this function for the
    // GPU and CPU
    forcecalc.computeForcesOnKernels( ndim, comm, taskmanager.runInSerial(), taskmanager.getActionInput(), outforces );
  }
}

template <class K, class P, class G, typename myPTM>
void KDE<K,P,G,myPTM>::computeForceOnKernel( const std::size_t& ikernel,
    const std::size_t& ndim,
    const P& kerneltype,
    const K& params,
    View<const std::size_t> gpoints,
    const std::vector<double>& grid_p,
    ForceHolder& fh,
    const std::vector<double>& grid_f,
    const std::vector<std::size_t>& argstarts,
    std::vector<double>& outforces ) {
  std::size_t np = gpoints.size();
  for(unsigned i=0; i<np; ++i) {
    P::calc( kerneltype, params, View<const double>( grid_p.data() + ndim*gpoints[i], ndim ), fh.gridder, fh.paramder );
    ForceHolder::applyForce( ikernel, View<const double,1>( grid_f.data()+gpoints[i]), fh.paramder, argstarts, outforces );
  }
}

template <class K, class P, class G, typename myPTM>
int KDE<K,P,G,myPTM>::getNumberOfValuesPerTask( std::size_t task_index,
    const KDEHelper<K, P, G>& actiondata ) {
  return 1;
}

template <class K, class P, class G, typename myPTM>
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

template <typename myPTM>
class KDEForceCalculator {
private:
  /// The threads of the loop over the kernels
  OpenMP::TimedLoop localForcesLoop;
public:
  std::vector<double> grid_forces;
  std::vector<std::size_t> argstarts;
  std::vector<double> all_grid_points;
  std::vector<double> kernel_derivs;
  template <class K, class P, class G>
  void computeForcesOnKernels( const std::size_t& ndim, Communicator& comm, const bool serial, const KDEHelper<K, P, G>& kdeinpt, std::vector<double>& outforces ) {
    const std::vector<std::size_t>& kernel_id( kdeinpt.kernel_id );
    const std::vector<double>& kernelParams( kdeinpt.kernelsum.kernelParams_v );
    const std::vector<std::size_t>& kernel_start( kdeinpt.kernel_start );
    const std::vector<std::size_t>& kernel_points( kdeinpt.kernel_points );
    unsigned nkernels = kernel_id.size();
    std::size_t nparams_per_kernel = K::getNumberOfParameters(ndim);
    unsigned stride=comm.Get_size();
    unsigned rank=comm.Get_rank();
    if( serial ) {
      stride=1;
      rank=0;
    }
    const std::size_t nlocal=nkernels/stride;
    const unsigned nt=localForcesLoop.getNumThreads(nlocal);
    const auto start=OpenMP::TimedLoop::now();
    std::exception_ptr exception;
    // Start of openMP
    OpenMP::parallel(nt,[&]() {
      #pragma omp for nowait
      for(unsigned i=rank; i<nkernels; i+=stride) {
        try {
          unsigned ikernel = kernel_id[i];
          ForceHolder fh( ndim, nparams_per_kernel, kernel_derivs.data() + i*(ndim+nparams_per_kernel ) );
          KDE<K,P,G,myPTM>::computeForceOnKernel( ikernel, ndim,
                                                  kdeinpt.kernelsum.params,
                                                  K(View<const double>( kernelParams.data()+nparams_per_kernel*ikernel, nparams_per_kernel ),ndim),
                                                  View<const std::size_t>( kernel_points.data() + kernel_start[i], kernel_start[i+1]-kernel_start[i] ),
                                                  all_grid_points, fh, grid_forces, argstarts, outforces );
        } catch(...) {
          #pragma omp critical(ptm_exception)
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
    if( serial ) {
      comm.Sum( outforces );
    }
  }
};

}
}
#endif
