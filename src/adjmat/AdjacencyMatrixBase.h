/* +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
   Copyright (c) 2015-2020 The plumed team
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
#ifndef __PLUMED_adjmat_AdjacencyMatrixBase_h
#define __PLUMED_adjmat_AdjacencyMatrixBase_h

#include <vector>
#include <limits>
#include "core/ParallelTaskManager.h"
#include "core/ActionWithMatrix.h"
#include "core/PlumedMain.h"
#include "tools/LinkCells.h"
#include "tools/OpenMP.h"

namespace PLMD {
namespace adjmat {

struct ContactMatrix;

template <class T>
struct AdjacencyMatrixData {
  T matrixdata;
  bool usepbc{true};
  bool components{false};
  bool no_thread_gather{false};
  bool gatherForceOnColumns{false};
  unsigned fbsize{0};
  RequiredMatrixElements outmat;
  std::size_t nlists{0};
  unsigned natoms_per_three_list{0};
  std::vector<std::size_t> nlist_three_v;
  std::size_t* nlist_three{nullptr};
  void update() {
    nlist_three=nlist_three_v.data();
  }
#ifdef _OPENACC
  void toACCDevice() const {
#pragma acc enter data copyin(this[0:1],usepbc,components,no_thread_gather,gatherForceOnColumns,fbsize, \
                              nlists,natoms_per_three_list, \
                              nlist_three[0:nlist_three_v.size()])
    matrixdata.toACCDevice();
    outmat.toACCDevice();
  }
  void removeFromACCDevice() const {
    matrixdata.removeFromACCDevice();
    outmat.removeFromACCDevice();
#pragma acc exit data delete(nlist_three[0:nlist_three_v.size()], \
                             natoms_per_three_list,nlists, \
                             fbsize,gatherForceOnColumns,no_thread_gather,components,usepbc,this[0:1])
  }
#endif //_OPENACC
};

struct AdjacencyMatrixInput {
  bool noderiv{false};
  const Pbc* pbc;
  Vector pos;
  std::size_t natoms{0};
  VectorView extra_positions;
};

struct MatrixOutput {
  View<double,1> val;
  View<double> deriv;

  ///doing t= Tensor(v1,v2); deriv[x:x+9]=t with no extra memory allocation
  template <typename Iterable1, typename Iterable2>
  void assignOuterProduct(const std::size_t startingIndex,
                          const Iterable1& v1,
                          const Iterable2& v2 ) {
    deriv[startingIndex + 0] = v1[0] * v2[0];
    deriv[startingIndex + 1] = v1[0] * v2[1];
    deriv[startingIndex + 2] = v1[0] * v2[2];
    deriv[startingIndex + 3] = v1[1] * v2[0];
    deriv[startingIndex + 4] = v1[1] * v2[1];
    deriv[startingIndex + 5] = v1[1] * v2[2];
    deriv[startingIndex + 6] = v1[2] * v2[0];
    deriv[startingIndex + 7] = v1[2] * v2[1];
    deriv[startingIndex + 8] = v1[2] * v2[2];
  }
};

template <class CV, typename myPTM=defaultPTM>
class AdjacencyMatrixBase : public ActionWithMatrix {
public:
  using input_type = AdjacencyMatrixData<CV>;
  using PTM = typename myPTM::template PTM<AdjacencyMatrixBase<CV, myPTM>>;
  typedef typename PTM::ParallelActionsInput ParallelActionsInput;
  typedef typename PTM::ParallelActionsOutput ParallelActionsOutput;
private:
  PTM taskmanager;
  bool nopbc, read_one_group;
  unsigned natoms_per_list;
  std::vector<std::size_t> nlist_v;
  LinkCells linkcells, threecells;
/// True if the matrix elements are exactly zero beyond the link cell cutoff: the
/// neighbour lists then hold only the atoms within the cutoff
  bool exact_cutoff{false};
/// The same for the third atoms (GROUPC, HYDROGENS, ...): only those within the cutoff of the
/// central atom are in the lists
  bool exact_three_cutoff{false};
  std::vector<unsigned> ablocks, threeblocks;
  double nl_cut, nl_cut2;
  unsigned nl_stride;
/// NL_SKIN: the lists are built with the cutoffs plus the skin and kept until an atom
/// could have come within a cutoff (see listsNeedRebuild)
  double nl_skin{0.0};
/// The positions of the atoms, the box and the active tasks when the lists were built
  bool lists_built{false};
  std::vector<Vector> list_positions;
  Tensor list_box;
  std::vector<unsigned> list_tasks;
/// The number of steps and of the builds of the lists, logged at the end with NL_SKIN
  unsigned long list_steps{0}, list_builds{0};
  bool listsNeedRebuild( const std::vector<unsigned>& tasks );
  void setupThirdAtomBlock( const std::vector<AtomNumber>& tc,
                            std::vector<AtomNumber>& t );
public:
  static constexpr size_t virialSize = 9;
  static void registerKeywords( Keywords& keys );
  explicit AdjacencyMatrixBase(const ActionOptions&);
  unsigned getNumberOfDerivatives() override ;
  void calculate() override ;
  void runFinalJobs() override ;
  void applyNonZeroRankForces( std::vector<double>& outforces ) override ;
/// With MPI each row of the matrix can be computed by one process only (not on the GPU, where the rows are not shared)
  bool canDistributeRows() const override {
    return std::is_same_v<myPTM,defaultPTM> && !taskmanager.runInSerial() && !no_thread_gather;
  }
  void getAtomicInputData( std::vector<double>& inputdata ) const override;
  void getAtomicInputData( std::vector<float>& inputdata ) const override;
  std::string writeInGraph() const override {
    if constexpr ( std::is_same_v<ContactMatrix,CV> ) {
      //TODO:this will change to  std::is_same_v<ContactMatrix<precision>,CV> when adding the mixed precision to the contact matrix
      return "CONTACT_MATRIX";
    }
    // the CPU and GPU versions of the actions with USEGPU (NAME_CPU, NAME_ACC) are shown as NAME
    const std::string& name=getName();
    const std::size_t n=name.size();
    if( n>4 && (name.compare(n-4,4,"_CPU")==0 || name.compare(n-4,4,"_ACC")==0) ) {
      return name.substr(0,n-4);
    }
    return name;
  }
/// Set the cutoff of the link cells. With exact=true the matrix elements are
/// known to be zero when the atoms are further apart than lcut, so the rows of
/// the sparse matrix hold only the atoms within the cutoff instead of all the
/// atoms in the neighbouring link cells (many more at short cutoffs).
/// tcut is the cutoff for the third atoms (lcut if negative); with exactThree=true
/// a third atom further than tcut from the central atom contributes exactly zero,
/// so the lists of the third atoms hold only the atoms within tcut
  void setLinkCellCutoff( const bool& symmetric, const double& lcut, double tcut=-1.0, const bool exact=false, const bool exactThree=false );
  static void performTask( std::size_t task_index,
                           const AdjacencyMatrixData<CV>& actiondata,
                           ParallelActionsInput& input,
                           ParallelActionsOutput output );
  static int getNumberOfValuesPerTask( std::size_t task_index,
                                       const AdjacencyMatrixData<CV>& actiondata );
  static void getForceIndices( std::size_t task_index,
                               std::size_t colno,
                               std::size_t ntotal_force,
                               const AdjacencyMatrixData<CV>& actiondata,
                               const ParallelActionsInput& input,
                               ForceIndexHolder force_indices );
  void getMatrixColumnTitles( std::vector<std::string>& argnames ) const override ;
};

template <class CV, typename myPTM>
void AdjacencyMatrixBase<CV, myPTM>::registerKeywords( Keywords& keys ) {
  ActionWithMatrix::registerKeywords( keys );
  keys.addInputKeyword("optional","MASK","vector","a vector that is used to used to determine which rows of the adjancency matrix to compute");
  keys.add("atoms","GROUP","the atoms for which you would like to calculate the adjacency matrix");
  keys.add("atoms","GROUPA","when you are calculating the adjacency matrix between two sets of atoms this keyword is used to specify the atoms along with the keyword GROUPB");
  keys.add("atoms","GROUPB","when you are calculating the adjacency matrix between two sets of atoms this keyword is used to specify the atoms along with the keyword GROUPA");
  keys.addDeprecatedKeyword("ATOMS","GROUP");
  keys.reserve("atoms","GROUPC","a group of atoms that must be summed over when calculating each element of the adjacency matrix");
  keys.addFlag("COMPONENTS",false,"also calculate the components of the vector connecting the atoms in the contact matrix");
  keys.addFlag("NOPBC",false,"don't use pbc");
  keys.add("compulsory","NL_CUTOFF","0.0","The cutoff for the neighbor list.  A value of 0 means we are not using a neighbor list");
  keys.add("compulsory","NL_STRIDE","1","The frequency with which we are updating the atoms in the neighbor list");
  keys.add("compulsory","NL_SKIN","0.0","build the neighbor lists with the cutoffs plus this skin, and keep them until an atom could have come within a cutoff. "
           "The results are the same as without it. Only for the matrices whose elements are exactly zero beyond the cutoff (such as CONTACT_MATRIX with D_MAX and HBOND_MATRIX). "
           "With 0 the lists are built at every step");
  CV::registerKeywords( keys );
  PTM::registerKeywords( keys );
  keys.addOutputComponent("w","COMPONENTS","matrix","a matrix containing the weights for the bonds between each pair of atoms");
  keys.addOutputComponent("x","COMPONENTS","matrix","the projection of the bond on the x axis");
  keys.addOutputComponent("y","COMPONENTS","matrix","the projection of the bond on the y axis");
  keys.addOutputComponent("z","COMPONENTS","matrix","the projection of the bond on the z axis");
  keys.setValueDescription("matrix","a matrix containing the weights for the bonds between each pair of atoms");
  keys.addDOI("10.1021/acs.jctc.6b01073");
}

template <class CV, typename myPTM>
AdjacencyMatrixBase<CV, myPTM>::AdjacencyMatrixBase(const ActionOptions& ao):
  Action(ao),
  ActionWithMatrix(ao),
  taskmanager(this),
  read_one_group(false),
  natoms_per_list(0),
  linkcells(comm),
  threecells(comm) {
  checkThreadGatherWithMPI( taskmanager.runInSerial() );
  std::vector<std::size_t> shape(2);
  std::vector<AtomNumber> t;
  parseAtomList("GROUP", t );
  // HBOND_MATRIX (and its CPU and GPU versions) reads DONORS and ACCEPTORS instead of GROUPA and GROUPB
  const bool donorsAcceptors=keywords.exists("DONORS");
  if( !donorsAcceptors ) {
    if( t.size()==0 ) {
      parseAtomList("ATOMS", t);
      if( t.size()>0 ) {
        warning("using deprecated syntax for contact matrix.  You are strongly recommended to use GROUP instead of ATOMS");
      }
    }
  } else if( t.size()>0 ) {
    warning("GROUP keyword has been deprecated for HBOND_MATRIX as it may lead users to wrongly assume that the matrices calculated by this action are symmetric.  We strongly recommend using DONORS/ACCEPTORS instead");
  }

  if( t.size()==0 ) {
    std::vector<AtomNumber> ta;
    if( donorsAcceptors ) {
      parseAtomList("DONORS",ta);
    } else {
      parseAtomList("GROUPA",ta);
    }
    std::vector<AtomNumber> tb;
    if( donorsAcceptors ) {
      parseAtomList("ACCEPTORS",tb);
    } else {
      parseAtomList("GROUPB",tb);
    }
    if( ta.size()==0 || tb.size()==0 ) {
      error("no atoms have been specified in input");
    }

    // Create list of tasks
    log.printf("  atoms in GROUPA ");
    for(unsigned i=0; i<ta.size(); ++i) {
      log.printf("%d ", ta[i].serial());
      t.push_back(ta[i]);
    }
    log.printf("\n");
    log.printf("  atoms in GROUPB ");
    ablocks.resize( tb.size() );
    unsigned n=0;
    for(unsigned i=0; i<tb.size(); ++i) {
      log.printf("%d ", tb[i].serial());
      ablocks[i]=ta.size()+n;
      t.push_back(tb[i]);
      n++;
    }
    log.printf("\n");
    shape[0]=ta.size();
    shape[1]=tb.size();
  } else {
    // Create list of tasks
    log.printf("  atoms in GROUP ");
    ablocks.resize( t.size() );
    for(unsigned i=0; i<t.size(); ++i) {
      log.printf("%d ", t[i].serial());
      ablocks[i]=i;
    }
    log.printf("\n");
    shape[0]=shape[1]=t.size();
    read_one_group=true;
  }
  if( keywords.exists("GROUPC") ) {
    std::vector<AtomNumber> tc;
    parseAtomList("GROUPC",tc);
    if( tc.size()==0 ) {
      error("no atoms in GROUPC specified");
    }
    log.printf("  atoms in GROUPC ");
    setupThirdAtomBlock( tc, t );
  } else if( keywords.exists("BRIDGING_ATOMS") ) {
    std::vector<AtomNumber> tc;
    parseAtomList("BRIDGING_ATOMS",tc);
    if( tc.size()==0 ) {
      error("no BRIDGING_ATOMS specified");
    }
    log.printf("  bridging atoms are ");
    setupThirdAtomBlock( tc, t );
  } else if( keywords.exists("HYDROGENS") ) {
    std::vector<AtomNumber> tc;
    parseAtomList("HYDROGENS",tc);
    if( tc.size()==0 ) {
      error("no HYDROGEN atoms specified");
    }
    log.printf("  hydrogen atoms are ");
    setupThirdAtomBlock( tc, t );
  }
  // Request the atoms from the ActionAtomistic
  requestAtoms( t, false );
  bool components;
  parseFlag("COMPONENTS",components);
  parseFlag("NOPBC",nopbc);
  if( !components ) {
    addValue( shape );
    setNotPeriodic();
  } else {
    addComponent( "w", shape );
    componentIsNotPeriodic("w");
  }
  getPntrToComponent(0)->setDerivativeIsZeroWhenValueIsZero();
  // Stuff for neighbor list
  parse("NL_CUTOFF",nl_cut);
  nl_cut2=nl_cut*nl_cut;
  parse("NL_STRIDE",nl_stride);
  // calculate() rebuilds the neighbor list at every step and cannot reuse it:
  // reject NL_STRIDE>1 here, so that the input fails at setup and not at the first step
  if( nl_stride!=1 ) {
    error("NL_STRIDE different from 1 is not implemented: the neighbor list is rebuilt at every step with link cells (cutoff from D_MAX, or NL_CUTOFF if set). Remove NL_STRIDE from the input; NL_SKIN keeps the lists between steps");
  }
  parse("NL_SKIN",nl_skin);
  if( nl_skin<0 ) {
    error("NL_SKIN should not be negative");
  }
  if( nl_cut>0 ) {
    log.printf("  using neighbor list with cutoff %f.  List is updated every %u steps.\n",nl_cut,nl_stride);
  }

  if( components ) {
    addComponent( "x", shape );
    componentIsNotPeriodic("x");
    addComponent( "y", shape );
    componentIsNotPeriodic("y");
    addComponent( "z", shape );
    componentIsNotPeriodic("z");
  }
  log<<"  Bibliography "<<plumed.cite("Tribello, Giberti, Sosso, Salvalaglio and Parrinello, J. Chem. Theory Comput. 13, 1317 (2017)")<<"\n";
  AdjacencyMatrixData<CV> matdata;
  matdata.usepbc = !nopbc;
  matdata.components = components;
  matdata.nlists = getPntrToComponent(0)->getShape()[0];
  matdata.fbsize = 0;
  if( ablocks[0]>=getConstPntrToComponent(0)->getShape()[0] ) {
    matdata.fbsize = getConstPntrToComponent(0)->getShape()[0];
  }
  matdata.matrixdata.parseInput( this );
  matdata.gatherForceOnColumns = false;
  matdata.no_thread_gather = no_thread_gather;
  if( no_thread_gather && threeblocks.size()>0 ) {
    error("AVOID_THREAD_GATHER flag cannot be used with this action");
  }
  taskmanager.setActionInput( matdata );
}

template <class CV, typename myPTM>
unsigned AdjacencyMatrixBase<CV, myPTM>::getNumberOfDerivatives() {
  return 3*getNumberOfAtoms() + 9;
}

template <class CV, typename myPTM>
void AdjacencyMatrixBase<CV, myPTM>::setupThirdAtomBlock( const std::vector<AtomNumber>& tc,
    std::vector<AtomNumber>& t ) {
  threeblocks.resize( tc.size() );
  unsigned base=t.size();
  for(unsigned i=0; i<tc.size(); ++i) {
    log.printf("%d ", tc[i].serial());
    t.push_back(tc[i]);
    threeblocks[i]=base+i;
  }
  log.printf("\n");
}

template <class CV, typename myPTM>
void AdjacencyMatrixBase<CV, myPTM>::setLinkCellCutoff( const bool& symmetric,
    const double& lcut,
    double tcut,
    const bool exact,
    const bool exactThree ) {
  if( read_one_group && symmetric ) {
    getPntrToComponent(0)->setSymmetric( true );
  }
  exact_cutoff = exact;
  if( nl_cut>0 && lcut>nl_cut ) {
    error("D_MAX for switching functions should be shorter than neighbor list cutoff");
  }

  if( tcut<0 ) {
    tcut=lcut;
  }
  // with the skin the lists are kept while no pair beyond the cutoff can have come within it:
  // the elements beyond the cutoff must be exactly zero, or the results would change
  if( nl_skin>0 && (!exact || (threeblocks.size()>0 && !exactThree)) ) {
    error("NL_SKIN can be used only with the matrices whose elements are exactly zero beyond the cutoff of the link cells (such as CONTACT_MATRIX with D_MAX and HBOND_MATRIX)");
  }
  if( nl_cut>0 ) {
    linkcells.setCutoff( nl_cut + nl_skin );
  } else {
    if( !(lcut>0) ) {
      error("the cutoff for the link cells should be positive: check the parameters of the switching function, or LINKCELL_CUTOFF");
    }
    linkcells.setCutoff( lcut + nl_skin );
  }
  tcut += nl_skin;
  if( linkcells.getCutoff()<std::numeric_limits<double>::max() ) {
    log.printf("  set link cell cutoff to %f \n", linkcells.getCutoff() );
    if( exact_cutoff ) {
      log.printf("  only atoms within the cutoff are stored in the rows of the matrix \n");
    }
  }
  threecells.setCutoff( tcut );
  exact_three_cutoff = exactThree;
  if( threeblocks.size()>0 && tcut<std::numeric_limits<double>::max() ) {
    log.printf("  set link cell cutoff for the third atoms to %f \n", tcut );
    if( exact_three_cutoff ) {
      log.printf("  only the third atoms within this cutoff of the central atom are used \n");
    }
  }
  if( nl_skin>0 ) {
    log.printf("  the cutoffs above include a skin of %f: the lists are kept until an atom could have come within a cutoff \n", nl_skin );
  }
}

template <class CV, typename myPTM>
bool AdjacencyMatrixBase<CV, myPTM>::listsNeedRebuild( const std::vector<unsigned>& tasks ) {
  if( !(nl_skin>0) || !lists_built || tasks!=list_tasks ) {
    return true;
  }
  // A pair (or a central and a third atom) beyond the cutoff plus the skin at the last build is
  // still beyond the cutoff if 2*(largest displacement) + (change of the box vectors) <= skin:
  // the minimum image of a pair within reach uses at most one box vector in each direction,
  // and the displacements include the rescaling of the positions by a barostat
  double boxshift=0.0;
  if( !nopbc ) {
    const Tensor dbox = getBox() - list_box;
    for(unsigned k=0; k<3; ++k) {
      boxshift += dbox.getRow(k).modulo();
    }
  }
  const double budget = 0.5*( nl_skin - boxshift );
  if( !(budget>0) ) {
    return true;
  }
  const double budget2 = budget*budget;
  const Pbc& pbc = getPbc();
  const unsigned nat = getNumberOfAtoms();
  // a minimum image distance per atom: cheap, threaded only for many atoms
  constexpr unsigned minAtomsPerThread=1024;
  unsigned moved=0;
  OpenMP::parallel( OpenMP::getGoodNumThreads( nat, minAtomsPerThread ), [&]() {
    unsigned mymoved=0;
    #pragma omp for schedule(static) nowait
    for(unsigned i=0; i<nat; ++i) {
      // the minimum image: the MD code may have moved an atom to another periodic image
      const Vector d = nopbc ? delta( list_positions[i], getPosition(i) ) : pbc.distance( list_positions[i], getPosition(i) );
      if( d.modulo2()>budget2 ) {
        mymoved=1;
      }
    }
    #pragma omp atomic
    moved |= mymoved;
  } );
  return moved>0;
}

template <class CV, typename myPTM>
void AdjacencyMatrixBase<CV, myPTM>::runFinalJobs() {
  if( nl_skin>0 ) {
    log.printf("  %s: the neighbor lists were built %lu times in %lu steps (NL_SKIN)\n", getLabel().c_str(), list_builds, list_steps );
  }
}

template <class CV, typename myPTM>
void AdjacencyMatrixBase<CV, myPTM>::getAtomicInputData( std::vector<double>& inputdata ) const {
  if( inputdata.size()!=3*getNumberOfAtoms() ) {
    inputdata.resize( 3*getNumberOfAtoms() );
  }

  std::size_t k=0;
  for(unsigned i=0; i<getNumberOfAtoms(); ++i) {
    Vector mypos( ActionAtomistic::getPosition(i) );
    inputdata[k] = mypos[0];
    k++;
    inputdata[k] = mypos[1];
    k++;
    inputdata[k] = mypos[2];
    k++;
  }
}

template <class CV, typename myPTM>
void AdjacencyMatrixBase<CV, myPTM>::getAtomicInputData( std::vector<float>& inputdata ) const {
  if( inputdata.size()!=3*getNumberOfAtoms() ) {
    inputdata.resize( 3*getNumberOfAtoms() );
  }

  std::size_t k=0;
  for(unsigned i=0; i<getNumberOfAtoms(); ++i) {
    Vector mypos( ActionAtomistic::getPosition(i) );
    inputdata[k] = mypos[0];
    k++;
    inputdata[k] = mypos[1];
    k++;
    inputdata[k] = mypos[2];
    k++;
  }
}

template <class CV, typename myPTM>
void AdjacencyMatrixBase<CV, myPTM>::getMatrixColumnTitles( std::vector<std::string>& argnames ) const {
  std::string num;
  for(unsigned i=0; i<getConstPntrToComponent(0)->getShape()[1]; ++i) {
    Tools::convert( i+1, num );
    argnames.push_back( num );
  }
}

template <class CV, typename myPTM>
void AdjacencyMatrixBase<CV, myPTM>::calculate() {
  Value* myval = getPntrToComponent(0);
  // Retrieve the task list
  std::vector<unsigned> & pTaskList( getListOfActiveTasks() );
  // Get the number of tasks we have to deal with
  unsigned ntasks=myval->getShape()[0];
  if( nl_stride==1 ) {
    ntasks=pTaskList.size();
  } else {
    error("neighbour list non updates are not actually implemented or tested");
  }

  ++list_steps;
  // With NL_SKIN the lists, the bookkeeping of the matrix and the input of the task manager
  // are kept until an atom could have come within a cutoff. The input of the task manager is
  // then not touched (the GPU keeps its copy).
  if( !listsNeedRebuild( pTaskList ) ) {
    // AVOID_THREAD_GATHER: the backward pass left the bookkeeping of the columns in outmat
    if( no_thread_gather ) {
      copyMatrixBookeepingFromFirstComponent( taskmanager.getActionInput().outmat );
    }
    taskmanager.runAllTasks();
    return;
  }
  ++list_builds;
  // Get the atoms
  std::vector<Vector> ltmp_pos2( ntasks );
  for(unsigned i=0; i<ntasks; ++i) {
    ltmp_pos2[i] = ActionAtomistic::getPosition(pTaskList[i]);
  }
  auto & matdata = taskmanager.getActionInput();
  // Now update the neighbor lists
  if( getStep()%nl_stride==0 ) {
    // Build the link cells
    std::vector<Vector> ltmp_pos( ablocks.size() );
    for(unsigned i=0; i<ablocks.size(); ++i) {
      ltmp_pos[i]=ActionAtomistic::getPosition( ablocks[i] );
    }
    linkcells.createNeighborList( getConstPntrToComponent(0)->getShape()[0],
                                  make_const_view(ltmp_pos2),
                                  make_const_view(pTaskList),
                                  make_const_view(pTaskList),
                                  make_const_view(ltmp_pos),
                                  make_const_view(ablocks),
                                  getPbc(),
                                  natoms_per_list,
                                  nlist_v,
                                  exact_cutoff );
    if( threeblocks.size()>0 ) {
      std::vector<Vector> ltmp_pos3( threeblocks.size() );
      for(unsigned i=0; i<threeblocks.size(); ++i) {
        ltmp_pos3[i]=ActionAtomistic::getPosition( threeblocks[i] );
      }
      threecells.createNeighborList( getConstPntrToComponent(0)->getShape()[0],
                                     make_const_view(ltmp_pos2),
                                     make_const_view(pTaskList),
                                     make_const_view(pTaskList),
                                     make_const_view(ltmp_pos3),
                                     make_const_view(threeblocks),
                                     getPbc(),
                                     matdata.natoms_per_three_list,
                                     matdata.nlist_three_v,
                                     exact_three_cutoff );
    }
    matdata.update();
  } else {
    error("neighbour list non updates are not actually implemented or tested");
  }
  if( nl_skin>0 ) {
    list_positions = getPositions();
    list_box = getBox();
    list_tasks = pTaskList;
    lists_built = true;
  }
  // And finally work out maximum number of columns to use
  unsigned maxcol = nlist_v[0];
  for(unsigned i=1; i<getConstPntrToComponent(0)->getShape()[0]; ++i) {
    if( nlist_v[i]>maxcol ) {
      maxcol = nlist_v[i];
    }
  }
  // The first element returned by the neighbour list is the central atom.  The
  // neighbour list thus always has one more atom in it than there are atoms in the
  // neighbourhood of the central atom
  maxcol = maxcol-1;
  // A matrix with no elements at all (no atom within the cutoff of any other)
  // still needs one column of storage: zero columns is the flag of the
  // lower-triangular storage in Value and leaves the data array empty
  if( maxcol<1 ) {
    maxcol = 1;
  }

  // Reshape the matrix store if the number of columns has changed
  if( maxcol!=myval->getNumberOfColumns() ) {
    for(unsigned i=0; i<getNumberOfComponents(); ++i) {
      getPntrToComponent(i)->reshapeMatrixStore( maxcol );
    }
  }
  // Transfer neighbor list data to the bookeeping arrays
  unsigned lstart = getConstPntrToComponent(0)->getShape()[0];
  if( ntasks<lstart ) {
    for(unsigned i=0; i<lstart; ++i) {
      myval->setMatrixBookeepingElement( i*(1+maxcol), 0 );
    }
  }
  for(unsigned i=0; i<ntasks; ++i) {
    unsigned bstart = pTaskList[i]*(1+maxcol);
    unsigned rstart = lstart + pTaskList[i]*(1+natoms_per_list);
    myval->setMatrixBookeepingElement( bstart, nlist_v[pTaskList[i]] - 1 );
    for(unsigned j=1; j<nlist_v[pTaskList[i]]; ++j) {
      myval->setMatrixBookeepingElement( bstart+j, nlist_v[rstart+j] - matdata.fbsize );
    }
  }
  copyMatrixBookeepingFromFirstComponent( taskmanager.getActionInput().outmat );
  for(unsigned i=1; i<getNumberOfComponents(); ++i) {
    getPntrToComponent(i)->copyBookeepingArrayFromArgument( getPntrToComponent(0) );
  }
  // We need to setup the task manager here because at this point we know the size of the sparse matrices
  if( no_thread_gather ) {
    unsigned maxatoms = maxcol;
    if( maxcolsize>maxatoms ) {
      maxatoms = maxcolsize;
    }
    taskmanager.setupParallelTaskManager( 3 + 3*matdata.natoms_per_three_list + virialSize, 3*threeblocks.size()+virialSize );
    taskmanager.setWorkspaceSize(3*(maxatoms + 1 + matdata.natoms_per_three_list) + 3*(6+matdata.natoms_per_three_list)+virialSize );
  } else {
    taskmanager.setupParallelTaskManager( 6 + 3*matdata.natoms_per_three_list + virialSize, getNumberOfDerivatives() );
    taskmanager.setWorkspaceSize(3*(maxcol + 1 + matdata.natoms_per_three_list) );
  }
  // And run all the tasks
  taskmanager.runAllTasks();
}

template <class CV, typename myPTM>
void AdjacencyMatrixBase<CV, myPTM>::performTask( std::size_t task_index,
    const AdjacencyMatrixData<CV>& actiondata,
    ParallelActionsInput& input,
    ParallelActionsOutput output ) {
  const unsigned fstart=task_index*(1+actiondata.outmat.ncols);
  const unsigned nneigh=actiondata.outmat[fstart];
  const unsigned n3neigh=(actiondata.natoms_per_three_list>0) ?
                         actiondata.nlist_three[task_index]:0;
  VectorView atoms(output.buffer.data(), nneigh + n3neigh );

  if( actiondata.gatherForceOnColumns ) {
    const View<double,3> pos0( input.inputdata + 3 * (task_index+actiondata.fbsize) );
    for(unsigned i=0; i<nneigh; ++i) {
      atoms[i][0] = pos0[0] - input.inputdata[3*actiondata.outmat[fstart+1+i]+0];
      atoms[i][1] = pos0[1] - input.inputdata[3*actiondata.outmat[fstart+1+i]+1];
      atoms[i][2] = pos0[2] - input.inputdata[3*actiondata.outmat[fstart+1+i]+2];
    }
  } else {
    const View<double,3> pos0( input.inputdata + 3 * task_index);
    for(unsigned i=0; i<nneigh; ++i) {
      atoms[i][0] = input.inputdata[3*(actiondata.outmat[fstart+1+i]+actiondata.fbsize)+0] - pos0[0];
      atoms[i][1] = input.inputdata[3*(actiondata.outmat[fstart+1+i]+actiondata.fbsize)+1] - pos0[1];
      atoms[i][2] = input.inputdata[3*(actiondata.outmat[fstart+1+i]+actiondata.fbsize)+2] - pos0[2];
    }

    if( actiondata.natoms_per_three_list>0 ) {
      // Retrieve the set of third atoms
      unsigned fstart3 = actiondata.nlists
                         + task_index*(1+actiondata.natoms_per_three_list);
      for(unsigned i=1; i<n3neigh; ++i) {
        atoms[nneigh+i-1][0] =
          input.inputdata[3*actiondata.nlist_three[fstart3+i]+0] - pos0[0];
        atoms[nneigh+i-1][1] =
          input.inputdata[3*actiondata.nlist_three[fstart3+i]+1] - pos0[1];
        atoms[nneigh+i-1][2] =
          input.inputdata[3*actiondata.nlist_three[fstart3+i]+2] - pos0[2];
      }
    }
  }


  // Apply periodic boundary conditions to all the atoms
  if( actiondata.usepbc ) {
    input.pbc->apply( atoms, atoms.size() );
  }
  AdjacencyMatrixInput adjinp {input.noderiv,
                               input.pbc,
                               Vector{0.0,0.0,0.0},
                               0,
                               VectorView{ atoms.data() + 3*nneigh,n3neigh}};

  if( n3neigh>1 ) {
    adjinp.natoms = n3neigh-1;
  }

  // And calculate this row of the matrices
  std::size_t nderiv(6 + 3*adjinp.natoms + virialSize);
  if( actiondata.no_thread_gather ) {
    nderiv = 3 + + 3*adjinp.natoms + virialSize;
  }
  const unsigned ncomponents =(actiondata.components) ? 4 : 1;

  // Must clear the derivatives here as otherwise sparsity pattern
  // of derivatives does not match sparsity pattern for forces
  if( !input.noderiv ) {
    for(unsigned i=0; i<output.derivatives.size(); ++i) {
      output.derivatives[i] = 0.0;
    }
  }

  if( actiondata.no_thread_gather ) {
    for(unsigned i=0; i<nneigh; ++i ) {
      adjinp.pos = Vector(atoms[i][0],atoms[i][1],atoms[i][2]);
      const std::size_t valpos = static_cast<std::size_t>(i) * ncomponents;
      MatrixOutput adjout{View<double,1>{&output.values[valpos]},
                          View{output.buffer.data() + 3*(nneigh+n3neigh),nderiv+3}};
      CV::calculateWeight( actiondata.matrixdata, adjinp, adjout );
      if( actiondata.components ) {
        output.values[valpos+1] = atoms[i][0];
        output.values[valpos+2] = atoms[i][1];
        output.values[valpos+3] = atoms[i][2];
      }
      if( input.noderiv ) {
        continue;
      }
      if( fabs(adjout.val[0])>epsilon ) {
        if( actiondata.gatherForceOnColumns ) {
          auto derivs  = output.derivatives.template subview_n<3>(valpos*nderiv);
          derivs[0] = adjout.deriv[3];
          derivs[1] = adjout.deriv[4];
          derivs[2] = adjout.deriv[5];
        } else {
          auto derivs  = output.derivatives.template subview_n<3>(valpos*nderiv);
          derivs[0] = adjout.deriv[0];
          derivs[1] = adjout.deriv[1];
          derivs[2] = adjout.deriv[2];
          for(unsigned j=6; j<nderiv+3; ++j) {
            output.derivatives[valpos*nderiv + j - 3] = adjout.deriv[j];
          }
        }
      }
      if( !actiondata.components ) {
        continue;
      }
      if( actiondata.gatherForceOnColumns ) {
        for(int ii=1; ii<4; ++ii) {
          auto derivs  = output.derivatives.template subview_n<1>(valpos*nderiv+ii*nderiv);
          derivs[0] = 1.0;
        }
      } else {
        for(int ii=1; ii<4; ++ii) {
          auto derivs  = output.derivatives.template subview_n<4>(valpos*nderiv+ii*nderiv);
          derivs[0] = -1.0;
          derivs[1] = -atoms[i][0];
          derivs[2] = -atoms[i][1];
          derivs[3] = -atoms[i][2];
        }
      }
    }
  } else {
    // The derivatives of the values are stored with the stride set in calculate()
    // (the longest list of third atoms), and getForceIndices reads them so: this
    // row can have fewer third atoms, so its nderiv can be shorter than the stride
    const std::size_t dstride = 6 + 3*actiondata.natoms_per_three_list + virialSize;
    for(unsigned i=0; i<nneigh; ++i ) {
      adjinp.pos = Vector(atoms[i][0],atoms[i][1],atoms[i][2]);
      const std::size_t valpos = static_cast<std::size_t>(i) * ncomponents;
      MatrixOutput adjout{View<double,1>{&output.values[valpos]},
                          View{output.derivatives.data() + valpos*dstride,nderiv}};
      CV::calculateWeight( actiondata.matrixdata, adjinp, adjout );
      if( !actiondata.components ) {
        continue ;
      }
      output.values[valpos+1] = atoms[i][0];
      output.values[valpos+2] = atoms[i][1];
      output.values[valpos+3] = atoms[i][2];
      if( input.noderiv ) {
        continue ;
      }
      //sugar for not having to repeat [valpos*dstride+something]
      for(int ii=1; ii<4; ++ii) {
        auto derivs  = output.derivatives.template subview_n<5>(valpos*dstride+ii*dstride);
        derivs[0] = -1.0;
        derivs[1] =  1.0;
        derivs[2] = -atoms[i][0];
        derivs[3] = -atoms[i][1];
        derivs[4] = -atoms[i][2];
      }
    }
  }
}

template <class CV, typename myPTM>
void AdjacencyMatrixBase<CV, myPTM>::applyNonZeroRankForces( std::vector<double>& outforces ) {
  taskmanager.applyForces( outforces );
  if( no_thread_gather ) {
    getColumnBookeepingArrays( taskmanager.getActionInput().outmat );
    taskmanager.getActionInput().gatherForceOnColumns = gatherForceOnColumns = true;
    taskmanager.setNForceScalars( getNumberOfComponents()*maxcolsize );
    taskmanager.applyForces( outforces, false );
    taskmanager.setNForceScalars( getNumberOfComponents()*getPntrToComponent(0)->getNumberOfColumns() );
    taskmanager.getActionInput().gatherForceOnColumns = gatherForceOnColumns = false;
  }
}

template <class CV, typename myPTM>
int AdjacencyMatrixBase<CV, myPTM>::getNumberOfValuesPerTask( std::size_t task_index,
    const AdjacencyMatrixData<CV>& actiondata ) {
  return actiondata.outmat[task_index*(1+actiondata.outmat.ncols)];
}

template <class CV, typename myPTM>
void AdjacencyMatrixBase<CV, myPTM>::getForceIndices( const std::size_t task_index,
    const std::size_t colno,
    const std::size_t ntotal_force,
    const AdjacencyMatrixData<CV>& actiondata,
    const ParallelActionsInput& /*input*/,
    ForceIndexHolder force_indices ) {

  // Map a (task, column) pair onto the contiguous force-index ranges used by
  // the parallel force accumulation code.
  //
  // The mapping depends on how partial thread results are gathered:
  // 1) standard gather (!no_thread_gather): use the 3-list decomposition;
  // 2) no-thread-gather + gather-on-columns: use per-column contiguous blocks;
  // 3) no-thread-gather + default layout: use the regular component-major layout.
  //
  // `ntotal_force` is the global scalar-force extent for the current layout and
  // is used to offset into the correct component/column segment.
  if( !actiondata.no_thread_gather ) {
    // Standard threaded gather path: each logical task is expanded into three
    // sub-tasks (three-list bookkeeping), hence the 3*task_index conversion.
    const auto three_task_index= 3 * task_index;
    force_indices.indices[0][0] = three_task_index;
    force_indices.indices[0][1] = three_task_index + 1;
    force_indices.indices[0][2] = three_task_index + 2;

    const unsigned myatom = 3 * (actiondata.outmat[ task_index*(1+actiondata.outmat.ncols) + 1 + colno] + actiondata.fbsize);
    force_indices.indices[0][3] = myatom;
    force_indices.indices[0][4] = myatom + 1;
    force_indices.indices[0][5] = myatom + 2;
    if( actiondata.components ) {
      force_indices.indices[1][0] = three_task_index;
      force_indices.indices[1][1] = myatom;
      force_indices.indices[2][0] = three_task_index + 1;
      force_indices.indices[2][1] = myatom + 1;
      force_indices.indices[3][0] = three_task_index + 2;
      force_indices.indices[3][1] = myatom + 2;
    }

    force_indices.threadsafe_derivatives_end[0] = 0;
    unsigned n = 6;
    if( actiondata.natoms_per_three_list>0 ) {
      const unsigned n3neigh = actiondata.nlist_three[task_index];
      const unsigned fstart3 = actiondata.nlists
                               + task_index*(1 + actiondata.natoms_per_three_list);
      for(unsigned j=1; j<n3neigh; ++j) {
        unsigned my3atom = 3 * actiondata.nlist_three[fstart3 + j];
        force_indices.indices[0][n  ] = my3atom;
        force_indices.indices[0][n+1] = my3atom + 1;
        force_indices.indices[0][n+2] = my3atom + 2;
        n += 3;
      }
    }
    const unsigned virstart = ntotal_force - 9;
    force_indices.indices[0][n  ] = virstart + 0;
    force_indices.indices[0][n+1] = virstart + 1;
    force_indices.indices[0][n+2] = virstart + 2;
    force_indices.indices[0][n+3] = virstart + 3;
    force_indices.indices[0][n+4] = virstart + 4;
    force_indices.indices[0][n+5] = virstart + 5;
    force_indices.indices[0][n+6] = virstart + 6;
    force_indices.indices[0][n+7] = virstart + 7;
    force_indices.indices[0][n+8] = virstart + 8;

    force_indices.tot_indices[0] = n + 9;
    if( actiondata.components ) {
      force_indices.threadsafe_derivatives_end[1] = 0;
      force_indices.threadsafe_derivatives_end[2] = 0;
      force_indices.threadsafe_derivatives_end[3] = 0;
      // The box derivatives of component k of the bond vector r are -r_j for
      // the virial element (j,k), i.e. they are stored in column k of the virial
      force_indices.indices[1][2] = virstart;
      force_indices.indices[1][3] = virstart + 3;
      force_indices.indices[1][4] = virstart + 6;
      force_indices.indices[2][2] = virstart + 1;
      force_indices.indices[2][3] = virstart + 4;
      force_indices.indices[2][4] = virstart + 7;
      force_indices.indices[3][2] = virstart + 2;
      force_indices.indices[3][3] = virstart + 5;
      force_indices.indices[3][4] = virstart + 8;
      force_indices.tot_indices[1] = 5;
      force_indices.tot_indices[2] = 5;
      force_indices.tot_indices[3] = 5;
    }
  } else if( actiondata.gatherForceOnColumns ) {
    // Alternative no-thread-gather layout: forces are grouped by matrix columns.
    // This branch computes indices into column-contiguous storage to reduce
    // gather/scatter overhead when operating on sparse column subsets.
    const auto three_task_index = 3 * (task_index+actiondata.fbsize);
    force_indices.indices[0][0] = three_task_index;
    force_indices.indices[0][1] = three_task_index + 1;
    force_indices.indices[0][2] = three_task_index + 2;
    force_indices.threadsafe_derivatives_end[0] = 3;
    force_indices.tot_indices[0] = 3;
    if( actiondata.components ) {
      force_indices.indices[1][0] = three_task_index;
      force_indices.indices[2][0] = three_task_index + 1;
      force_indices.indices[3][0] = three_task_index + 2;
      force_indices.threadsafe_derivatives_end[1] = 1;
      force_indices.threadsafe_derivatives_end[2] = 1;
      force_indices.threadsafe_derivatives_end[3] = 1;
      force_indices.tot_indices[1] = 1;
      force_indices.tot_indices[2] = 1;
      force_indices.tot_indices[3] = 1;
    }
  } else {
    const auto three_task_index= 3 * task_index;
    force_indices.indices[0][0] = three_task_index;
    force_indices.indices[0][1] = three_task_index + 1;
    force_indices.indices[0][2] = three_task_index + 2;
    force_indices.threadsafe_derivatives_end[0] = 3;
    const unsigned virstart = ntotal_force - 9;
    force_indices.indices[0][3] = virstart + 0;
    force_indices.indices[0][4] = virstart + 1;
    force_indices.indices[0][5] = virstart + 2;
    force_indices.indices[0][6] = virstart + 3;
    force_indices.indices[0][7] = virstart + 4;
    force_indices.indices[0][8] = virstart + 5;
    force_indices.indices[0][9] = virstart + 6;
    force_indices.indices[0][10] = virstart + 7;
    force_indices.indices[0][11] = virstart + 8;
    force_indices.tot_indices[0] = 12;
    if( actiondata.components ) {
      force_indices.indices[1][0] = three_task_index;
      force_indices.indices[2][0] = three_task_index + 1;
      force_indices.indices[3][0] = three_task_index + 2;
      force_indices.threadsafe_derivatives_end[1] = 1;
      force_indices.threadsafe_derivatives_end[2] = 1;
      force_indices.threadsafe_derivatives_end[3] = 1;
      // column k of the virial for component k (see above)
      force_indices.indices[1][1] = virstart;
      force_indices.indices[1][2] = virstart + 3;
      force_indices.indices[1][3] = virstart + 6;
      force_indices.indices[2][1] = virstart + 1;
      force_indices.indices[2][2] = virstart + 4;
      force_indices.indices[2][3] = virstart + 7;
      force_indices.indices[3][1] = virstart + 2;
      force_indices.indices[3][2] = virstart + 5;
      force_indices.indices[3][3] = virstart + 8;
      force_indices.tot_indices[1] = 4;
      force_indices.tot_indices[2] = 4;
      force_indices.tot_indices[3] = 4;
    }
  }
}

} // namespace adjmat
} // namespace PLMD

#endif //__PLUMED_adjmat_AdjacencyMatrixBase_h
