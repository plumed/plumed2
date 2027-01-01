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
#include "NeighborSums.h"
#include "NeighborSumsBackend.h"
#include "CoordinationNumbers.h"
#include "core/ActionRegister.h"
#include "core/ActionSet.h"
#include "core/ActionWithArguments.h"
#include "core/ActionWithVector.h"
#include "core/PlumedMain.h"
#include "tools/Communicator.h"
#include "tools/LinkCells.h"
#include "tools/OpenMP.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <exception>
#include <limits>
#include <memory>
#include <string>
#include <vector>

namespace PLMD {
namespace symfunc {

/// The sums of Q1,...,Q6, LOCAL_Q1,...,LOCAL_Q6 and FCCUBIC can also give the coordination numbers (their denominators) in the same
/// pass over the neighbours: *_DENOM_SUMS with SUMS gets them from here, and gives back the forces
/// on them, which are added in the backward pass of the sums
class NeighborSumsDenominators {
public:
  virtual ~NeighborSumsDenominators() = default;
  /// one more sum per row, the coordination number; false if these sums cannot give it
  virtual bool addDenominators() = 0;
  /// the coordination numbers of this step (one per row)
  virtual const std::vector<double>& getDenominators() const = 0;
  /// the forces on the coordination numbers of this step, before the backward pass of the sums
  virtual void setDenominatorForces( const std::vector<double>& f ) = 0;
};

/// The vectors of the atoms of a group of LOCAL_Qn_SUMS: the arguments, divided by their norms
class AtomVectors {
  unsigned nfeatures=0;
  std::size_t natoms=0;
  /// the arguments are in sets of nfeatures, for consecutive atoms
  struct ArgumentSet {
    std::vector<Value*> args;
    std::size_t first=0, count=0;
  };
  std::vector<ArgumentSet> sets;
  /// the arguments, one after the other
  std::vector<double> x;
  std::vector<double> norms;
  std::vector<double> normalised;
  static unsigned numberOfThreads( const std::size_t n ) {
    return std::max<unsigned>( 1, std::min<std::size_t>( OpenMP::getNumThreads(), n/256 ) );
  }
public:
  /// Returns the number of atoms, zero if the arguments are not right
  std::size_t setup( const std::vector<Value*>& args, const unsigned n ) {
    nfeatures=n;
    if( args.empty() || args.size()%nfeatures!=0 ) {
      return 0;
    }
    for(std::size_t a=0; a<args.size(); a+=nfeatures) {
      ArgumentSet set{{args.begin()+a,args.begin()+a+nfeatures},natoms,args[a]->getNumberOfValues()};
      for(const Value* v : set.args) {
        if( v->getRank()!=1 || v->hasDerivatives() || v->getNumberOfValues()!=set.count ) {
          return 0;
        }
      }
      natoms+=set.count;
      sets.push_back( set );
    }
    return natoms;
  }
  const double* calculate() {
    norms.resize( natoms );
    normalised.resize( natoms*nfeatures );
    x.resize( natoms*nfeatures );
    for(const auto & set : sets) {
      const std::size_t n=set.count;
      double* args = x.data()+set.first*nfeatures;
      #pragma omp parallel num_threads(numberOfThreads(n))
      {
        #pragma omp for schedule(static)
        for(unsigned k=0; k<nfeatures; ++k) {
          set.args[k]->assignValues( View<double>( args+k*n, n ) );
        }
        #pragma omp for schedule(static)
        for(std::size_t i=0; i<n; ++i) {
          double* v = normalised.data()+(set.first+i)*nfeatures;
          double s=0.0;
          for(unsigned k=0; k<nfeatures; ++k) {
            v[k] = args[k*n+i];
            s += v[k]*v[k];
          }
          s = std::sqrt(s);
          norms[set.first+i] = s;
          // the vector of an atom without neighbours remains zero
          for(unsigned k=0; k<nfeatures && s>0.0; ++k) {
            v[k] /= s;
          }
        }
      }
    }
    return normalised.data();
  }
  /// Adds the forces on the arguments, from those on the normalised vectors, and returns their number
  std::size_t apply( const double* forces, double* argumentForces ) const {
    for(const auto & set : sets) {
      const std::size_t n=set.count;
      double* args = argumentForces+set.first*nfeatures;
      #pragma omp parallel for num_threads(numberOfThreads(n)) schedule(static)
      for(std::size_t i=0; i<n; ++i) {
        const double norm = norms[set.first+i];
        if( norm>0.0 ) {
          const double* v = normalised.data()+(set.first+i)*nfeatures;
          const double* f = forces+(set.first+i)*nfeatures;
          double fv=0.0;
          for(unsigned k=0; k<nfeatures; ++k) {
            fv += f[k]*v[k];
          }
          for(unsigned k=0; k<nfeatures; ++k) {
            args[k*n+i] += ( f[k]-fv*v[k] )/norm;
          }
        }
      }
    }
    return natoms*nfeatures;
  }
};

/// The actions COORDINATIONNUMBER_SUMS, Qn_SUMS, LOCAL_Qn_SUMS and FCCUBIC_SUMS, on the CPU (OpenMP, MPI) or with a backend on the GPU
template <class PF>
class NeighborSums :
  public ActionWithVector,
  public NeighborSumsDenominators {
  PF pairs;
  double dmax2=0.0;
  /// the rows are positions rowstart..rowstart+nrows-1, the columns colstart..colstart+ncols-1
  std::size_t rowstart=0, nrows=0, colstart=0, ncols=0;
  bool symmetric=false;
  bool serial=false;
  /// with ACTIVE, the rows for which one of these vectors is not zero are computed, and the others are zero
  std::vector<Value*> masks;
  /// The rows and the columns of the calculation of this step: those above or, if some rows are not active, only the active
  /// rows, whose atoms (and vectors) are copied before those of the columns, as if they were another group
  struct Problem {
    const std::vector<Vector>* positions=nullptr;
    std::size_t nrows=0, colstart=0;
    bool symmetric=false;
    /// the rows are not all those of the action
    bool subset=false;
  };
  Problem problem;
  std::vector<unsigned> activeRows;
  std::vector<Vector> subsetPositions;
  std::vector<double> subsetFeatures, subsetForces;
  /// the cells of the columns, rebuilt at every step by calculate()
  LinkCells cells;
  LinkCells::CellCollection collection;
  std::vector<Vector> colpos;
  std::vector<unsigned> colind;
  /// the geometry for the kernels, on the host
  NeighborSumsGeometry geometry;
  /// the sums (problem.nrows x ncomponents) and the forces on them
  std::vector<double> sums, forcesOnSums;
  /// all the rows, to copy sums and forcesOnSums from and to the values (transferStashToValues)
  std::vector<unsigned> allrows;
  /// with the coordination numbers as the last sum of each row (addDenominators), or with only the active rows: the values
  /// (or the forces on them) of all the rows, without the coordination numbers; the coordination numbers and the forces on them
  bool withDenominators=false;
  bool denominatorForcesSet=false;
  std::vector<double> valueStash, denominators, denominatorForces;
  /// the rows of this process: first, number
  std::size_t myfirst=0, mycount=0;
  /// the search around each row is split in nslices parts (see neighborSumsVisit), done by
  /// different threads; this process does the parts slicefirst..sliceend-1
  unsigned nslices=1, slicefirst=0, sliceend=1;
  /// with MPI and few rows, the processes share the columns instead of the rows
  bool splitColumns=false;
  /// the sums of each row and part (mycount x nslices x ncomponents), and the forces on the
  /// atom of each row from each part (mycount x nslices x 3)
  std::vector<double> sliceSums, sliceForces;
  /// with USEGPU: only on the processes that compute. By default only the first one does, on its GPU; with MULTIGPU
  /// the rows are split between the processes
  bool usegpu=false;
  bool multigpu=false;
  std::unique_ptr<NeighborSumsBackend> backend;
  /// the search of the rows of this process around the columns, for the backends that need it
  NeighborSumsGeometry columnGeometry;
  LinkCells::CellCollection rowCollection;
  std::vector<Vector> rowpos;
  /// the forces on the columns of each thread, and their virials (without GROUP; with nslices>1
  /// the virials of the parts)
  std::vector<std::vector<double> > threadForces;
  std::vector<char> threadUsed;
  std::vector<double> threadVirials;
  /// the pairs need a vector for each atom (VectorPairs)
  static constexpr bool withVectors = PF::maxFeatures>0;
  AtomVectors rowVectors, columnVectors;
  /// the forces on the atoms, the virial, and then the forces on the normalised vectors of the rows and of the columns (not
  /// with GROUP: they are the same)
  std::vector<double> vectorForces;
  /// split the rows between the MPI processes
  bool splitRows() const {
    return !serial && comm.Get_size()>1 && (!usegpu || multigpu);
  }
  /// without the split, only the first process computes and sends the results to the others
  /// (otherwise every process computes everything)
  bool firstProcessOnly() const {
    return usegpu;
  }
  /// the number of parts of the search around each row of this step (nslices): on the CPU 1,
  /// or (all the pairs, few rows) chunks of about columnChunk columns, so that the threads share
  /// the columns. It does not depend on the number of threads.
  /// On the GPU, with few rows, the columns are split between the GPU threads
  unsigned numberOfSlices() const;
  /// the sums of rows myfirst..myfirst+mycount-1 into sums (on all the others there are zeros)
  void computeSums();
  /// the forces of the rows of this process (whole array, zero elsewhere), from forcesOnSums
  void computeForces( std::vector<double>& outforces );
  /// the same for the pairs with vectors: the forces on the columns are gathered from the rows
  void computeForcesWithVectors( std::vector<double>& outforces );
  /// the input of the backend, and the search around the columns (a null pointer if it is not needed)
  NeighborSumsInput gpuInput() const;
  const NeighborSumsGeometry* buildColumnGeometry();
  /// the cells and the geometry of this step
  void buildCells();
  /// the OpenMP threads for n tasks (at least 8 tasks per thread)
  static unsigned numberOfThreads( const std::size_t n ) {
    return std::max<unsigned>( 1, std::min<std::size_t>( OpenMP::getNumThreads(), n/8 ) );
  }
  /// without GROUP, at most this many rows are computed without the cells: all the pairs,
  /// the columns shared between the threads (and the processes). On the CPU the number of
  /// threads (at least 4): building the cells and searching them costs about as much as one
  /// distance per column for 1.4 rows per thread (measured with 32 threads, 100000 columns).
  /// On the GPU building the cells on the CPU and uploading them costs more than all the distances
  /// up to several hundred rows (measured with OpenACC on an A100, 100000 columns)
  /// Never with a vector for each atom (see NeighborSums.h)
  std::size_t fewRows() const {
    if( withVectors ) {
      return 0;
    }
    return usegpu ? 512 : std::max<std::size_t>( 4, OpenMP::getNumThreads() );
  }
  /// the columns of a part of the search with all the pairs, on the CPU
  static constexpr std::size_t columnChunk=1024;
  void setMyRows();
  /// finds the active rows of this step
  void selectRows();
  /// The row of the action of row r of the calculation
  std::size_t rowOfAction( const std::size_t r ) const {
    return problem.subset ? activeRows[r] : r;
  }
  /// The number of atoms of the calculation
  std::size_t numberOfAtoms() const {
    return problem.positions->size();
  }
  /// the sums to valueStash and denominators, and the reverse
  void splitSums();
  void mergeForcesOnSums();
  /// Adds the forces of the calculation with only the active rows (on the atoms, the virial and the forces on the vectors) to those of the action
  void addSubsetForces( std::vector<double>& forces ) const;
public:
  static void registerKeywords( Keywords& keys );
  explicit NeighborSums( const ActionOptions& );
  unsigned getNumberOfDerivatives() override {
    unsigned n = 3*getNumberOfAtoms()+9;
    for(unsigned i=0; i<getNumberOfArguments(); ++i) {
      n += getPntrToArgument(i)->getNumberOfStoredValues();
    }
    return n;
  }
  void calculate() override;
  void applyNonZeroRankForces( std::vector<double>& outforces ) override;
  bool addDenominators() override {
    if( !pairs.addDenominator() ) {
      return false;
    }
    withDenominators=true;
    return true;
  }
  const std::vector<double>& getDenominators() const override {
    return denominators;
  }
  void setDenominatorForces( const std::vector<double>& f ) override {
    denominatorForces=f;
    denominatorForcesSet=true;
    // the backward pass runs also if the sums have no forces
    getPntrToComponent(0)->addForce();
  }
};

template <class PF>
void NeighborSums<PF>::registerKeywords( Keywords& keys ) {
  ActionWithVector::registerKeywords( keys );
  // created by the shortcut whose name is before the suffix
  const std::string name = keys.getDisplayName();
  keys.setDisplayName( name.substr( 0, name.find("_SUMS") ) );
  keys.add("atoms","GROUP","the atoms: the sums are over the other atoms of the group");
  keys.add("atoms-2","GROUPA","the atoms for which the sums are computed");
  keys.add("atoms-2","GROUPB","the atoms over which the sums are done, for each atom in GROUPA");
  keys.add("compulsory","NN","6","The n parameter of the switching function ");
  keys.add("compulsory","MM","0","The m parameter of the switching function; 0 implies 2*NN");
  keys.add("compulsory","D_0","0.0","The d_0 parameter of the switching function");
  keys.add("compulsory","R_0","The r_0 parameter of the switching function");
  keys.add("optional","SWITCH","the switching function. When this keyword is present you no longer need the NN, MM, D_0 and R_0 keywords.");
  keys.linkActionInDocs("SWITCH","LESS_THAN");
  keys.addFlag("SERIAL",false,"do the calculation in serial: with MPI, do not share the atoms between the processes");
  // not MASK: the results are complete, because the sums of the other atoms are zero, and can be used by all the actions
  keys.addInputKeyword("optional","ACTIVE","vector","compute only the sums of the atoms for which one of these vectors is not zero: those of the others are zero");
  CoordinationNumbers::gpuKeywords( keys, "compute the sums on the GPU" );
  PF::registerKeywords( keys );
}

template <class PF>
NeighborSums<PF>::NeighborSums( const ActionOptions& ao ):
  Action(ao),
  ActionWithVector(ao) {
  std::vector<AtomNumber> ga, gb;
  parseAtomList("GROUP",ga);
  if( ga.size()>0 ) {
    nrows=ncols=ga.size();
    symmetric=true;
    log.printf("  sums over the neighbours of the atoms of a group of %zu atoms\n",nrows);
  } else {
    parseAtomList("GROUPA",ga);
    parseAtomList("GROUPB",gb);
    if( ga.size()==0 || gb.size()==0 ) {
      error("the atoms should be given with GROUP, or with GROUPA and GROUPB");
    }
    nrows=ga.size();
    colstart=ga.size();
    ncols=gb.size();
    log.printf("  sums over the neighbours in a group of %zu atoms of the atoms of a group of %zu atoms\n",ncols,nrows);
    ga.insert( ga.end(), gb.begin(), gb.end() );
  }
  std::string swinput, errors;
  parse("SWITCH",swinput);
  if( swinput.length()>0 ) {
    pairs.switchingFunction.set( swinput, errors );
    if( errors.length()!=0 ) {
      error("problem reading switching function description " + errors);
    }
  } else {
    int nn=0, mm=0;
    double r_0=-1.0, d_0=0.0;
    parse("NN",nn);
    parse("MM",mm);
    parse("R_0",r_0);
    parse("D_0",d_0);
    if( r_0<0.0 ) {
      error("you must set a value for R_0");
    }
    pairs.switchingFunction.set(nn,mm,r_0,d_0);
  }
  log.printf("  switching function: %s\n",pairs.switchingFunction.description().c_str());
  dmax2 = pairs.switchingFunction.get_dmax2();
  pairs.read( this );
  plumed_assert( pairs.ncomponents<=PF::maxComponents );
  parseArgumentList("ACTIVE",masks);
  for(const Value* mask : masks) {
    if( mask->getRank()!=1 || mask->hasDerivatives() || mask->getNumberOfValues()!=nrows ) {
      error("the mask " + mask->getName() + " should be a vector with an element for each of the " + std::to_string(nrows) + " atoms for which the sums are computed");
    }
    log.printf("  only for the atoms for which %s is not zero\n",mask->getName().c_str());
  }
  parseFlag("SERIAL",serial);
  parseFlag("USEGPU",usegpu);
  parseFlag("MULTIGPU",multigpu);
  std::string gpuBackend;
  parse("GPU_BACKEND",gpuBackend);
  if( usegpu ) {
    backend = createGpuBackend<NeighborSumsBackend>( *this, gpuBackend, "", comm.Get_rank()==0 || splitRows() );
    if( splitRows() ) {
      log.printf("  with MPI the atoms are shared between the processes, each using its GPU\n");
    }
  }
  if constexpr( withVectors ) {
    // the arguments of the rows, read by ActionWithArguments, and those of the columns
    std::vector<Value*> args( getArguments() ), columnargs;
    parseArgumentList( "ARGB", columnargs );
    if( rowVectors.setup( args, pairs.nfeatures )!=nrows ) {
      error("ARG should have " + std::to_string(pairs.nfeatures) + " vectors with an element for each atom of " + (symmetric ? "GROUP" : "GROUPA"));
    }
    if( symmetric!=columnargs.empty() || ( !symmetric && columnVectors.setup( columnargs, pairs.nfeatures )!=ncols ) ) {
      error("ARGB should have " + std::to_string(pairs.nfeatures) + " vectors with an element for each atom of GROUPB, and is not used with GROUP");
    }
    args.insert( args.end(), columnargs.begin(), columnargs.end() );
    requestArguments( args );
  }
  // the dependency on the arguments is kept
  requestAtoms( ga, false );
  // the masks are not arguments: there are no forces on them
  for(Value* mask : masks) {
    addDependency( mask->getPntrToAction() );
  }
  const std::vector<std::size_t> shape(1,nrows);
  const auto names = pairs.componentNames();
  if( names.empty() ) {
    addValue( shape );
    setNotPeriodic();
    // with terms of different sign (FCCUBIC, LOCAL_Qn) the sum can be zero and its derivatives different from zero
    if( PF::notNegative ) {
      getPntrToComponent(0)->setDerivativeIsZeroWhenValueIsZero();
    }
  }
  for(const auto & name : names) {
    addComponent( name, shape );
    componentIsNotPeriodic( name );
  }
  // the cells: the neighbours are within D_MAX; two cells per cutoff (fewer candidates)
  if( dmax2<0.25*std::numeric_limits<double>::max() ) {
    // a little more, for the pairs exactly at D_MAX (see NeighborSumsCutoff)
    cells.setCutoff( std::sqrt(dmax2)*(1.0+neighborSumsTolerance) );
  }
  cells.setSubdivision( LinkCells::maxSubdivision );
  cells.setLimitCellsByAtoms( true );
  colind.resize( ncols );
  for(unsigned c=0; c<ncols; ++c) {
    colind[c]=c;
  }
  allrows.resize( nrows );
  for(unsigned r=0; r<nrows; ++r) {
    allrows[r]=r;
  }
  checkRead();
}

template <class PF>
void NeighborSums<PF>::selectRows() {
  problem = Problem{&getPositions(),nrows,colstart,symmetric,false};
  if( masks.empty() ) {
    return;
  }
  activeRows.clear();
  for(unsigned r=0; r<nrows; ++r) {
    double largest=0.0;
    for(const Value* mask : masks) {
      largest = std::max( largest, std::fabs(mask->get(r)) );
    }
    if( largest>0.0 ) {
      activeRows.push_back( r );
    }
  }
  const std::size_t n = activeRows.size();
  if( n==nrows ) {
    return;
  }
  const auto & pos = getPositions();
  subsetPositions.resize( n+ncols );
  for(std::size_t r=0; r<n; ++r) {
    subsetPositions[r] = pos[rowstart+activeRows[r]];
  }
  std::copy( pos.begin()+colstart, pos.begin()+colstart+ncols, subsetPositions.begin()+n );
  problem = Problem{&subsetPositions,n,n,false,true};
}

template <class PF>
void NeighborSums<PF>::setMyRows() {
  const std::size_t size=comm.Get_size(), rank=comm.Get_rank(), n=problem.nrows;
  splitColumns = splitRows() && !problem.symmetric && n<=fewRows();
  if( splitColumns ) {
    myfirst = 0;
    mycount = n;
  } else if( splitRows() ) {
    myfirst = (n*rank)/size;
    mycount = (n*(rank+1))/size - myfirst;
  } else {
    myfirst = 0;
    mycount = ( firstProcessOnly() && rank>0 ) ? 0 : n;
  }
}

template <class PF>
void NeighborSums<PF>::splitSums() {
  const std::size_t n=problem.nrows, ncomp=pairs.ncomponents, nv=ncomp-(withDenominators ? 1 : 0);
  plumed_assert( sums.size()>=n*ncomp );
  valueStash.resize( nrows*nv );
  if( withDenominators ) {
    denominators.resize( nrows );
    if( problem.subset ) {
      std::fill( denominators.begin(), denominators.end(), 0.0 );
    }
  }
  #pragma omp parallel for num_threads(std::max<unsigned>( 1, std::min<std::size_t>( OpenMP::getNumThreads(), n/256 ) )) schedule(static)
  for(std::size_t r=0; r<n; ++r) {
    const std::size_t row = rowOfAction(r);
    std::copy( sums.begin()+r*ncomp, sums.begin()+r*ncomp+nv, valueStash.begin()+row*nv );
    if( withDenominators ) {
      denominators[row] = sums[r*ncomp+nv];
    }
  }
}

template <class PF>
void NeighborSums<PF>::mergeForcesOnSums() {
  const std::size_t n=problem.nrows, ncomp=pairs.ncomponents, nv=ncomp-(withDenominators ? 1 : 0);
  plumed_assert( valueStash.size()>=nrows*nv && ( !denominatorForcesSet || denominatorForces.size()==nrows ) );
  #pragma omp parallel for num_threads(std::max<unsigned>( 1, std::min<std::size_t>( OpenMP::getNumThreads(), n/256 ) )) schedule(static)
  for(std::size_t r=0; r<n; ++r) {
    const std::size_t row = rowOfAction(r);
    std::copy( valueStash.begin()+row*nv, valueStash.begin()+(row+1)*nv, forcesOnSums.begin()+r*ncomp );
    if( withDenominators ) {
      forcesOnSums[r*ncomp+nv] = denominatorForcesSet ? denominatorForces[row] : 0.0;
    }
  }
}

template <class PF>
void NeighborSums<PF>::addSubsetForces( std::vector<double>& forces ) const {
  // adds n sets of size values from the calculation, for consecutive atoms or for those of the active rows
  auto add=[]( const double* from, double* to, const std::size_t n, const std::size_t size, const unsigned* atoms ) {
    for(std::size_t i=0; i<n; ++i) {
      double* f = to+(atoms ? atoms[i] : i)*size;
      for(std::size_t k=0; k<size; ++k) {
        f[k] += from[i*size+k];
      }
    }
  };
  const std::size_t n=problem.nrows, nf=pairs.nfeatures;
  const double* from = subsetForces.data();
  add( from, forces.data()+3*rowstart, n, 3, activeRows.data() );
  add( from+3*n, forces.data()+3*colstart, ncols, 3, nullptr );
  from += 3*(n+ncols);
  double* to = forces.data()+3*getNumberOfAtoms();
  add( from, to, 1, 9, nullptr );
  if( withVectors ) {
    add( from+9, to+9, n, nf, activeRows.data() );
    // with GROUP the vectors of the rows are those of the columns
    add( from+9+n*nf, to+9+(symmetric ? 0 : nrows*nf), ncols, nf, nullptr );
  }
}

template <class PF>
unsigned NeighborSums<PF>::numberOfSlices() const {
  if( usegpu ) {
    // With the cells, one GPU thread per row: splitting the search of a row between several
    // threads was slower in all the cases measured (A100, 20000 and 100000 rows, CN and Q6).
    // With few rows (no cells), the columns in blocks of at least 32, for about 131k threads
    if( geometry.usecells || mycount>fewRows() ) {
      return 1;
    }
    constexpr std::size_t tasks=std::size_t(1)<<17;
    return std::max<std::size_t>( 1, std::min( tasks/std::max<std::size_t>( 1, mycount ), ncols/32 ) );
  }
  if( geometry.usecells || problem.symmetric || mycount>fewRows() ) {
    return 1;
  }
  return std::max<std::size_t>( 1, (ncols+columnChunk/2)/columnChunk );
}

template <class PF>
void NeighborSums<PF>::buildCells() {
  const std::vector<Vector>& pos = *problem.positions;
  geometry.positions = &pos[0][0];
  geometry.rowstart = rowstart;
  geometry.colstart = problem.colstart;
  geometry.ncols = ncols;
  geometry.symmetric = problem.symmetric;
  geometry.dmax2 = dmax2;
  geometry.pbc = &getPbc();
  geometry.usecells = false;
  if( dmax2>=0.25*std::numeric_limits<double>::max() ) {
    // no D_MAX: all the pairs
    return;
  }
  if( !problem.symmetric && mycount<=fewRows() ) {
    // few rows: one distance per column costs less than sorting all the columns in the cells
    return;
  }
  colpos.assign( pos.begin()+problem.colstart, pos.begin()+problem.colstart+ncols );
  // without pbc the box around all the atoms (the rows must be inside it too)
  cells.setupCells( pos, getPbc() );
  if( !cells.cellsFixImages() ) {
    // the box is too small: all the pairs, with Pbc::distance
    return;
  }
  cells.resetCollection( collection, make_const_view(colpos), make_const_view(colind), true );
  geometry.cells = cells.getView( collection, getPbc().isSet() );
  geometry.usecells = true;
}

template <class PF>
NeighborSumsInput NeighborSums<PF>::gpuInput() const {
  return NeighborSumsInput{geometry,numberOfAtoms(),problem.nrows,myfirst,mycount,nslices,slicefirst,sliceend};
}

template <class PF>
const NeighborSumsGeometry* NeighborSums<PF>::buildColumnGeometry() {
  if( problem.symmetric || ( backend && !backend->gathersColumns() ) ) {
    return nullptr;
  }
  columnGeometry = geometry;
  columnGeometry.rowstart = problem.colstart;
  columnGeometry.colstart = rowstart+myfirst;
  columnGeometry.ncols = mycount;
  if( geometry.usecells ) {
    // the grid of the cells is that of the forward pass of this step
    const auto first = problem.positions->begin()+rowstart+myfirst;
    rowpos.assign( first, first+mycount );
    cells.resetCollection( rowCollection, make_const_view(rowpos), View<const unsigned>(allrows.data(),mycount), true );
    columnGeometry.cells = cells.getView( rowCollection, getPbc().isSet() );
  }
  return &columnGeometry;
}

template <class PF>
void NeighborSums<PF>::calculate() {
  selectRows();
  setMyRows();
  const unsigned ncomp = pairs.ncomponents;
  // the rows of the other processes are zero (for the sum)
  if( mycount<problem.nrows ) {
    sums.assign( problem.nrows*ncomp, 0.0 );
  } else {
    sums.resize( problem.nrows*ncomp );
  }
  if constexpr( withVectors ) {
    // on all the processes: all of them pass the forces to the arguments
    pairs.rowFeatures = rowVectors.calculate();
    pairs.columnFeatures = symmetric ? pairs.rowFeatures : columnVectors.calculate();
    if( problem.subset ) {
      const std::size_t nf=pairs.nfeatures;
      subsetFeatures.resize( problem.nrows*nf );
      for(std::size_t r=0; r<problem.nrows; ++r) {
        std::copy_n( pairs.rowFeatures+activeRows[r]*nf, nf, subsetFeatures.begin()+r*nf );
      }
      pairs.rowFeatures = subsetFeatures.data();
    }
  }
  const auto prepare = [&]() {
    buildCells();
    nslices = numberOfSlices();
    slicefirst = 0;
    sliceend = nslices;
    if( splitColumns ) {
      // the processes share the parts of the search (at least one each)
      const unsigned size=comm.Get_size(), rank=comm.Get_rank();
      nslices = std::max( nslices, size );
      slicefirst = (nslices*rank)/size;
      sliceend = (nslices*(rank+1))/size;
    }
  };
  if( usegpu ) {
    // also an error while the cells are built must stop all the processes
    runOnGpu( *this, mycount>0, [&]() {
      prepare();
      backend->calculate( gpuInput(), pairs, sums.data()+myfirst*ncomp );
    } );
  } else if( mycount>0 ) {
    prepare();
    computeSums();
  }
  if( splitRows() ) {
    comm.Sum( sums );
  } else if( firstProcessOnly() && comm.Get_size()>1 ) {
    comm.Bcast( sums, 0 );
  }
  // sums has the layout of the stash of the task manager (the components of a row together)
  if( !withDenominators && !problem.subset ) {
    transferStashToValues( allrows, sums );
    return;
  }
  // the coordination numbers are the last sum of each row: they are not values of this action
  denominatorForcesSet=false;
  splitSums();
  // the values of the rows that are not active are zero since the beginning of the step
  transferStashToValues( problem.subset ? activeRows : allrows, valueStash );
}

template <class PF>
void NeighborSums<PF>::computeSums() {
  const unsigned ncomp = pairs.ncomponents;
  const std::size_t first=myfirst, count=mycount;
  if( nslices==1 ) {
    #pragma omp parallel for num_threads(numberOfThreads(count)) schedule(static)
    for(std::size_t rr=0; rr<count; ++rr) {
      const std::size_t r = first+rr;
      neighborSumsRow( pairs, geometry, r, sums.data()+r*ncomp );
    }
    return;
  }
  // the parts of the search, then their sums in order (the result does not depend on the threads)
  const unsigned S=nslices, s0=slicefirst, ns=sliceend-slicefirst;
  sliceSums.resize( count*ns*ncomp );
  #pragma omp parallel num_threads(numberOfThreads(count*ns))
  {
    #pragma omp for schedule(static)
    for(std::size_t t=0; t<count*ns; ++t) {
      neighborSumsRow( pairs, geometry, first+t/ns, sliceSums.data()+t*ncomp, s0+t%ns, S );
    }
    #pragma omp for schedule(static)
    for(std::size_t rr=0; rr<count; ++rr) {
      double* sum = sums.data()+(first+rr)*ncomp;
      for(unsigned k=0; k<ncomp; ++k) {
        double v=0.0;
        for(unsigned s=0; s<ns; ++s) {
          v += sliceSums[(rr*ns+s)*ncomp+k];
        }
        sum[k]=v;
      }
    }
  }
}

/// The forces on the columns of a thread (no GROUP)
struct NeighborSumsThreadColumns {
  double* forces;
  inline void add( const unsigned c, const double g0, const double g1, const double g2 ) {
    forces[3*c] += g0;
    forces[3*c+1] += g1;
    forces[3*c+2] += g2;
  }
};

/// The forces on the columns written directly: each column is visited by one thread
struct NeighborSumsDirectColumns {
  double* forces;
  inline void add( const unsigned c, const double g0, const double g1, const double g2 ) {
    forces[3*c] += g0;
    forces[3*c+1] += g1;
    forces[3*c+2] += g2;
  }
};

template <class PF>
void NeighborSums<PF>::computeForces( std::vector<double>& outforces ) {
  const std::size_t natoms = numberOfAtoms();
  if( nslices>1 ) {
    // the threads share the parts of the search (all the pairs: each part is a block of
    // columns): the forces on the columns are written directly, those on the rows are
    // summed over the parts in order
    plumed_assert( !geometry.usecells );
    const unsigned S=nslices, s0=slicefirst, ns=sliceend-slicefirst;
    const std::size_t first=myfirst, count=mycount;
    const double* G = forcesOnSums.data();
    sliceForces.resize( 3*count*ns );
    threadVirials.assign( 9*ns, 0.0 );
    #pragma omp parallel num_threads(std::max<unsigned>( 1, std::min<unsigned>( OpenMP::getNumThreads(), ns ) ))
    {
      NeighborSumsDirectColumns cols{outforces.data()+3*problem.colstart};
      #pragma omp for schedule(static)
      for(unsigned s=0; s<ns; ++s) {
        double* virial = threadVirials.data()+9*s;
        for(std::size_t rr=0; rr<count; ++rr) {
          const Vector fr = neighborForcesRow( pairs, geometry, G, first+rr, cols, virial, s0+s, S );
          for(unsigned k=0; k<3; ++k) {
            sliceForces[3*(rr*ns+s)+k] = fr[k];
          }
        }
      }
      #pragma omp for schedule(static)
      for(std::size_t rr=0; rr<count; ++rr) {
        for(unsigned k=0; k<3; ++k) {
          double f=0.0;
          for(unsigned s=0; s<ns; ++s) {
            f += sliceForces[3*(rr*ns+s)+k];
          }
          outforces[3*(rowstart+first+rr)+k] += f;
        }
      }
    }
    // the virials of the parts, in order
    for(unsigned s=0; s<ns; ++s) {
      for(unsigned k=0; k<9; ++k) {
        outforces[3*natoms+k] += threadVirials[9*s+k];
      }
    }
    return;
  }
  const unsigned nt = numberOfThreads(mycount);
  threadVirials.assign( 9*nt, 0.0 );
  if( !problem.symmetric ) {
    threadForces.resize( nt );
    // the team can have fewer threads than nt (e.g. without OpenMP, where getNumThreads() still
    // returns PLUMED_NUM_THREADS): only the buffers of the threads that ran are summed
    threadUsed.assign( nt, 0 );
  }
  const std::size_t first=myfirst, count=mycount;
  const double* G = forcesOnSums.data();
  #pragma omp parallel num_threads(nt)
  {
    const unsigned t = OpenMP::getThreadNum();
    plumed_dbg_assert( t<nt );
    double virial[9]= {0,0,0,0,0,0,0,0,0};
    NeighborSumsThreadColumns cols{nullptr};
    if( !problem.symmetric ) {
      threadForces[t].assign( 3*ncols, 0.0 );
      threadUsed[t] = 1;
      cols.forces = threadForces[t].data();
    }
    #pragma omp for schedule(static)
    for(std::size_t rr=0; rr<count; ++rr) {
      const std::size_t r = first+rr;
      const Vector fr = neighborForcesRow( pairs, geometry, G, r, cols, virial );
      // every row is a different atom
      for(unsigned k=0; k<3; ++k) {
        outforces[3*(rowstart+r)+k] += fr[k];
      }
    }
    // the forces on the columns, summed over the threads in order
    if( !problem.symmetric ) {
      #pragma omp for schedule(static)
      for(std::size_t c=0; c<3*ncols; ++c) {
        double s=0.0;
        for(unsigned u=0; u<nt; ++u) {
          if( threadUsed[u] ) {
            s += threadForces[u][c];
          }
        }
        outforces[3*problem.colstart+c] += s;
      }
    }
    std::copy( virial, virial+9, threadVirials.begin()+9*t );
  }
  for(unsigned t=0; t<nt; ++t) {
    for(unsigned k=0; k<9; ++k) {
      outforces[3*natoms+k] += threadVirials[9*t+k];
    }
  }
}

template <class PF>
void NeighborSums<PF>::computeForcesWithVectors( std::vector<double>& outforces ) {
  // for the columns of the forces of a row
  struct NoColumns {
    void add( unsigned, double, double, double ) const {}
  };
  const std::size_t first=myfirst, count=mycount, nf=pairs.nfeatures;
  const double* G = forcesOnSums.data();
  double* rowForces = outforces.data()+3*numberOfAtoms()+9;
  double* columnForces = rowForces+problem.nrows*nf;
  const NeighborSumsGeometry* columns = buildColumnGeometry();
  // in the search around the columns the rows are numbered from the first one of this process
  PF columnPairs = pairs;
  columnPairs.rowFeatures += first*nf;
  const unsigned nt = numberOfThreads( std::max( count, columns ? ncols : 0 ) );
  std::vector<std::array<double,9> > virials( nt );
  #pragma omp parallel num_threads(nt)
  {
    std::array<double,9> virial{};
    NoColumns none;
    #pragma omp for schedule(static)
    for(std::size_t r=first; r<first+count; ++r) {
      const Vector f = neighborForcesRow( pairs, geometry, G, r, none, virial.data(), 0, 1, rowForces+r*nf );
      for(unsigned k=0; k<3; ++k) {
        outforces[3*(rowstart+r)+k] = f[k];
      }
    }
    if( columns ) {
      #pragma omp for schedule(static)
      for(std::size_t c=0; c<ncols; ++c) {
        const Vector f = neighborForcesColumn( columnPairs, *columns, G+first*pairs.ncomponents, c, columnForces+c*nf );
        for(unsigned k=0; k<3; ++k) {
          outforces[3*(problem.colstart+c)+k] = f[k];
        }
      }
    }
    virials[OpenMP::getThreadNum()] = virial;
  }
  for(const auto & virial : virials) {
    for(unsigned k=0; k<9; ++k) {
      outforces[3*numberOfAtoms()+k] += virial[k];
    }
  }
}

template <class PF>
void NeighborSums<PF>::applyNonZeroRankForces( std::vector<double>& outforces ) {
  const unsigned ncomp = pairs.ncomponents;
  // the forces on the sums are the same on all the processes
  forcesOnSums.resize( problem.nrows*ncomp );
  if( withDenominators || problem.subset ) {
    // the forces on the coordination numbers (from Qn_DENOM_SUMS) are those on the last sum
    transferForcesToStash( problem.subset ? activeRows : allrows, valueStash );
    mergeForcesOnSums();
    denominatorForcesSet=false;
  } else {
    transferForcesToStash( allrows, forcesOnSums );
  }
  std::fill( outforces.begin(), outforces.end(), 0.0 );
  // the forces on the atoms are the last ones of outforces, after those on the arguments
  std::vector<double>& atomForces = withVectors ? vectorForces : outforces;
  if constexpr( withVectors ) {
    atomForces.assign( 3*getNumberOfAtoms()+9+(nrows+(symmetric ? 0 : ncols))*pairs.nfeatures, 0.0 );
  }
  std::vector<double>& computed = problem.subset ? subsetForces : atomForces;
  if( problem.subset ) {
    computed.assign( 3*numberOfAtoms()+9+numberOfAtoms()*pairs.nfeatures, 0.0 );
  }
  // the cells and the geometry are those of the forward pass of this step
  if( usegpu ) {
    runOnGpu( *this, mycount>0, [&]() {
      backend->apply( gpuInput(), pairs, buildColumnGeometry(), forcesOnSums, computed );
    } );
  } else if( mycount>0 ) {
    if constexpr( withVectors ) {
      computeForcesWithVectors( computed );
    } else {
      computeForces( computed );
    }
  }
  if( splitRows() ) {
    comm.Sum( computed );
  } else if( firstProcessOnly() && comm.Get_size()>1 ) {
    comm.Bcast( computed, 0 );
  }
  if( problem.subset ) {
    addSubsetForces( atomForces );
  }
  if constexpr( withVectors ) {
    const std::size_t natomforces = 3*getNumberOfAtoms()+9;
    const double* f = atomForces.data()+natomforces;
    std::size_t n = rowVectors.apply( f, outforces.data() );
    if( !symmetric ) {
      n += columnVectors.apply( f+n, outforces.data()+n );
    }
    plumed_assert( n+natomforces==outforces.size() );
    std::copy( atomForces.begin(), atomForces.begin()+natomforces, outforces.begin()+n );
  }
}

// The names are those of the shortcuts that create these actions, with a suffix
typedef NeighborSums<ContactPairs> ContactSums;
PLUMED_REGISTER_ACTION(ContactSums,"COORDINATIONNUMBER_SUMS")
typedef NeighborSums<MomentPairs> MomentSums;
PLUMED_REGISTER_ACTION(MomentSums,"COORDINATION_MOMENTS_SUMS")
typedef NeighborSums<SphericalHarmonicPairs> SphericalHarmonicSums;
PLUMED_REGISTER_ACTION(SphericalHarmonicSums,"Q1_SUMS")
PLUMED_REGISTER_ACTION(SphericalHarmonicSums,"Q3_SUMS")
PLUMED_REGISTER_ACTION(SphericalHarmonicSums,"Q4_SUMS")
PLUMED_REGISTER_ACTION(SphericalHarmonicSums,"Q6_SUMS")
typedef NeighborSums<VectorPairs> VectorSums;
PLUMED_REGISTER_ACTION(VectorSums,"LOCAL_Q1_SUMS")
PLUMED_REGISTER_ACTION(VectorSums,"LOCAL_Q3_SUMS")
PLUMED_REGISTER_ACTION(VectorSums,"LOCAL_Q4_SUMS")
PLUMED_REGISTER_ACTION(VectorSums,"LOCAL_Q6_SUMS")
typedef NeighborSums<FccubicPairs> FccubicSums;
PLUMED_REGISTER_ACTION(FccubicSums,"FCCUBIC_SUMS")

/// Qn_DENOM_SUMS SUMS=label (and LOCAL_Qn_DENOM_SUMS, FCCUBIC_DENOM_SUMS): the coordination numbers of Q1,...,Q6,
/// computed by the action Qn_SUMS label in the same pass over the neighbours as the sums of the
/// spherical harmonics. The forces on them are passed back to that action, whose backward pass
/// comes after this one (the actions apply their forces in reverse order).
class NeighborSumsDenominator : public ActionWithValue {
  NeighborSumsDenominators* sums=nullptr;
  Value* sumsValue=nullptr;
  std::vector<double> forces;
public:
  static void registerKeywords( Keywords& keys ) {
    Action::registerKeywords( keys );
    ActionWithValue::registerKeywords( keys );
    keys.remove("NUMERICAL_DERIVATIVES");
    // created by the shortcut whose name is before the suffix
    const std::string name = keys.getDisplayName();
    keys.setDisplayName( name.substr( 0, name.find("_DENOM_SUMS") ) );
    keys.add("compulsory","SUMS","the label of the action that computes the other sums over the neighbours, which also computes the coordination numbers");
    keys.setValueDescription("vector","the coordination numbers: the sums of the switching function over the neighbours of each atom");
  }
  explicit NeighborSumsDenominator( const ActionOptions& ao ):
    Action(ao),
    ActionWithValue(ao) {
    std::string label;
    parse("SUMS",label);
    ActionWithValue* av = plumed.getActionSet().selectWithLabel<ActionWithValue*>( label );
    if( !av ) {
      error("cannot find the action " + label);
    }
    sums = dynamic_cast<NeighborSumsDenominators*>( av );
    if( !sums || !sums->addDenominators() ) {
      error("the action " + label + " cannot compute the coordination numbers");
    }
    log.printf("  the coordination numbers computed by %s\n",label.c_str());
    addDependency( av );
    sumsValue = av->copyOutput(0);
    addValue( sumsValue->getShape() );
    setNotPeriodic();
    // as the output of MATRIX_VECTOR_PRODUCT in the shortcuts without the sums
    getPntrToComponent(0)->setDerivativeIsZeroWhenValueIsZero();
    checkRead();
  }
  unsigned getNumberOfDerivatives() override {
    return 0;
  }
  void calculate() override {
    const std::vector<double>& d = sums->getDenominators();
    Value* v = getPntrToComponent(0);
    for(std::size_t i=0; i<d.size(); ++i) {
      v->set( i, d[i] );
    }
  }
  void apply() override {
    Value* v = getPntrToComponent(0);
    if( doNotCalculateDerivatives() || !v->forcesWereAdded() ) {
      return;
    }
    forces.resize( v->getNumberOfValues() );
    for(std::size_t i=0; i<forces.size(); ++i) {
      forces[i] = v->getForce(i);
    }
    sums->setDenominatorForces( forces );
  }
};

PLUMED_REGISTER_ACTION(NeighborSumsDenominator,"Q1_DENOM_SUMS")
PLUMED_REGISTER_ACTION(NeighborSumsDenominator,"Q3_DENOM_SUMS")
PLUMED_REGISTER_ACTION(NeighborSumsDenominator,"Q4_DENOM_SUMS")
PLUMED_REGISTER_ACTION(NeighborSumsDenominator,"Q6_DENOM_SUMS")
PLUMED_REGISTER_ACTION(NeighborSumsDenominator,"LOCAL_Q1_DENOM_SUMS")
PLUMED_REGISTER_ACTION(NeighborSumsDenominator,"LOCAL_Q3_DENOM_SUMS")
PLUMED_REGISTER_ACTION(NeighborSumsDenominator,"LOCAL_Q4_DENOM_SUMS")
PLUMED_REGISTER_ACTION(NeighborSumsDenominator,"LOCAL_Q6_DENOM_SUMS")
PLUMED_REGISTER_ACTION(NeighborSumsDenominator,"FCCUBIC_DENOM_SUMS")

/// Qn_NORM ARG=...: the norm of the vector of the arguments of each element,
/// sqrt(sum_k x_k(i)^2), as COMBINE with POWERS=2 and the square root in one action
/// (the norms of the sums of the spherical harmonics in Q1,...,Q6)
class NeighborSumsNorm :
  public ActionWithValue,
  public ActionWithArguments {
  std::size_t n=0;
  /// the arguments (n values each), the norms, the forces on the arguments
  std::vector<double> x, norms, f;
  /// the OpenMP threads (at least 256 elements per thread)
  unsigned numberOfThreads() const {
    return std::max<unsigned>( 1, std::min<std::size_t>( OpenMP::getNumThreads(), n/256 ) );
  }
public:
  static void registerKeywords( Keywords& keys ) {
    Action::registerKeywords( keys );
    ActionWithValue::registerKeywords( keys );
    ActionWithArguments::registerKeywords( keys );
    keys.remove("NUMERICAL_DERIVATIVES");
    const std::string name = keys.getDisplayName();
    keys.setDisplayName( name.substr( 0, name.find("_NORM") ) );
    keys.addInputKeyword("compulsory","ARG","vector","the vectors whose elements are the components of the vectors of which the norms are computed");
    keys.setValueDescription("vector","the norms");
  }
  explicit NeighborSumsNorm( const ActionOptions& ao ):
    Action(ao),
    ActionWithValue(ao),
    ActionWithArguments(ao) {
    if( getNumberOfArguments()==0 ) {
      error("no arguments");
    }
    n = getPntrToArgument(0)->getNumberOfValues();
    for(unsigned k=0; k<getNumberOfArguments(); ++k) {
      if( getPntrToArgument(k)->getRank()!=1 || getPntrToArgument(k)->getNumberOfValues()!=n ) {
        error("the arguments should be vectors with the same number of elements");
      }
    }
    log.printf("  the norms of the vectors of %u components\n",getNumberOfArguments());
    addValue( getPntrToArgument(0)->getShape() );
    setNotPeriodic();
    checkRead();
  }
  unsigned getNumberOfDerivatives() override {
    return 0;
  }
  void calculate() override {
    const unsigned nargs = getNumberOfArguments();
    x.resize( nargs*n );
    norms.resize( n );
    #pragma omp parallel num_threads(numberOfThreads())
    {
      #pragma omp for schedule(static)
      for(unsigned k=0; k<nargs; ++k) {
        getPntrToArgument(k)->assignValues( View<double>( x.data()+k*n, n ) );
      }
      #pragma omp for schedule(static)
      for(std::size_t i=0; i<n; ++i) {
        double s=0.0;
        for(unsigned k=0; k<nargs; ++k) {
          s += x[k*n+i]*x[k*n+i];
        }
        norms[i] = std::sqrt(s);
      }
    }
    Value* v = getPntrToComponent(0);
    for(std::size_t i=0; i<n; ++i) {
      v->set( i, norms[i] );
    }
  }
  void apply() override {
    Value* v = getPntrToComponent(0);
    if( doNotCalculateDerivatives() || !v->forcesWereAdded() ) {
      return;
    }
    const unsigned nargs = getNumberOfArguments();
    f.resize( nargs*n );
    // the forces on the norms
    for(std::size_t i=0; i<n; ++i) {
      f[i] = v->getForce(i);
    }
    #pragma omp parallel num_threads(numberOfThreads())
    {
      // d|x|/dx_k = x_k/|x| (zero for a zero vector); the force on the norm of i is f[i],
      // overwritten last (by the argument 0)
      #pragma omp for schedule(static)
      for(std::size_t i=0; i<n; ++i) {
        const double g = norms[i]>0.0 ? f[i]/norms[i] : 0.0;
        for(unsigned k=nargs; k-->0;) {
          f[k*n+i] = g*x[k*n+i];
        }
      }
      #pragma omp for schedule(static)
      for(unsigned k=0; k<nargs; ++k) {
        getPntrToArgument(k)->addForces( View<const double>( f.data()+k*n, n ) );
      }
    }
  }
};

PLUMED_REGISTER_ACTION(NeighborSumsNorm,"Q1_NORM")
PLUMED_REGISTER_ACTION(NeighborSumsNorm,"Q3_NORM")
PLUMED_REGISTER_ACTION(NeighborSumsNorm,"Q4_NORM")
PLUMED_REGISTER_ACTION(NeighborSumsNorm,"Q6_NORM")

}
}
