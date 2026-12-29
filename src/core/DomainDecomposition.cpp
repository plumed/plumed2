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
#include "DomainDecomposition.h"
#include "ActionToPutData.h"
#include "ActionAtomistic.h"
#include "ActionRegister.h"
#include "PlumedMain.h"
#include "ActionSet.h"

#include "tools/MergeVectorTools.h"

//+PLUMEDOC ANALYSIS DOMAIN_DECOMPOSITION
/*
Pass domain decomposed properties of atoms to PLUMED

Data is passed from the MD code to PLUMED by creating [PUT](PUT.md) actions.
These PUT actions take the data from a void pointer that is passed to PLUMED from the MD code and transfer it into a
PLMD::Value object. Passing a void pointer and using a PUT action to convert the data within it
to a PLMD::Value is also used when the atomic positions, masses and charges are sent to PLUMED. However,
there are some other subtleties for these quantities because MD codes use a domain decomposition and scatter the properties of atoms across
multiple domains. We thus need to use the action DOMAIN_DECOMPOSITION when passing these quantities to make sense of the
information in the void pointers that the MD code passes.

## Creating a DOMAIN_DECOMPOSITION action

A DOMAIN_DECOMPOSITION can be created by using a call to plumed.cmd as follows:

```c++
plumed.cmd("readInputLine dd: DOMAIN_DECOMPOSITION NATOMS=20 VALUE1=vv UNIT1=length PERIODIC1=NO CONSTANT1=False");
```

The DOMAIN_DECOMPOSTION command above creates a PUT action with the label vv. The pointer to the data that needs to be transferred to the PLMD::Value
object that is created by the PUT action is then set by using the command below:

```c++
plumed.cmd("setInputValue vv, &val);
```

Meanwhile, the pointer to the forces that should be modified is passed as follows:

```c++
plumed.cmd("setValueForces vv", force);
```

In other words, pointers to values and forces in the MD code are passed to PUT actions that are created by the DOMAIN_DECOMPOSION in
[the way you pass data to other PUT actions](PUT.md).

The PLMD::Value objects created by a DOMAIN_DECOMPOSITION action are always vectors with the same number of components as atoms in the system. Furthermore, you can create multiple PUT
actions from a single DOMAIN_DECOMPOSITION action. To see why this is useful, consider the following DOMAIN_DECOMPOSITION command:

```plumed
gromacs: DOMAIN_DECOMPOSITION ...
   NATOMS=2000
   VALUE1=myposx UNIT1=length PERIODIC1=NO CONSTANT1=False ROLE1=x
   VALUE2=myposy UNIT2=length PERIODIC2=NO CONSTANT2=False ROLE2=y
   VALUE3=myposz UNIT3=length PERIODIC3=NO CONSTANT3=False ROLE3=z
   VALUE4=myMasses UNIT4=mass PERIODIC4=NO CONSTANT4=True ROLE4=m
   VALUE5=myCharges UNIT5=charge PERIODIC5=NO CONSTANT5=True ROLE5=q
   PBCLABEL=mybox
...
```

This action is created when you call `plumed.cmd("setNatoms",&natoms)` from gromacs. It makes 5 PLMD::Value called posx, posy, posz, Masses and Charges.
These PLMD::Value objects then hold the x, y and z positions of the atoms and the masses and charges of the atoms. It is important to note that this command will
also, create a PBC_ACTION to hold the cell.

The ROLE keywords above are only needed because the five quantities passed by the command above play a unique role within PLUMED. If you pass
some other quantities, this instruction is not required. PLMD::ActionAtomistic searches for atomic positions, masses and charges by looking for PUT Actions
that have these five particular roles and for ActionWithVirtualAtom objects.

## Differences from regular PUT actions

PUT actions created from a DOMAIN_DECOMPOSITION action behave differently from other PUT actions. In particular:

* If a DOMAIN_DECOMPOSITION action creates a PUT action, then the PUT action depends on the DOMAIN_DECOMPOSITION action. ActionToPutData::apply thus does nothing for these PUT actions.
* Similarly, when DOMAIN_DECOMPOSITION actions create PUT actions, data is transferred from the input pointer to the PLMD::Value object by the DOMAIN_DECOMPOSITION action. When ActionToPutData::wait is called for these PUT Actions `wasset=true`, ActionToPutData::wait does nothing.
* Lastly, if a constant PUT action is created by DOMAIN_DECOMPOSITION, the values in the vector are set during the first step of MD rather than during initialisation.

These differences are necessary because PUT actions cannot understand the information in the pointers that are passed from the MD code. These pointers are only understandable if you know
which atoms are on each processor. This information is only passed to the DOMAIN_DECOMPOSITION action. DOMAIN_DECOMPOSITION must translate the information passed from the MD code before it is
passed back on through PLMD::Value objects created by the PUT actions. DOMAIN_DECOMPOSITION thus keeps pointers to all the PUT actions that it creates. It sets the data in these action's PLMD::Value objects
within `DomainDecomposition::share(const std::vector<AtomNumber>& unique)` and `DomainDecomposition::wait().`  The forces on the PUT actions created by the DOMAIN_DECOMPOSITION action are added in `DomainDecomposition::apply()`.

*/
//+ENDPLUMEDOC

namespace PLMD {

namespace {

enum class Option {automatic, no, yes };

Option interpretEnvString(const char* env,const char* str) {
  if(!str) {
    return Option::automatic;
  }
  if(!std::strcmp(str,"yes")) {
    return Option::yes;
  }
  if(!std::strcmp(str,"no")) {
    return Option::no;
  }
  if(!std::strcmp(str,"auto")) {
    return Option::automatic;
  }
  plumed_error()<<"Cannot understand env var "<<env<<"\nPossible values: yes/no/auto\nActual value: "<<str;
}

/// Use unique list of atoms to manipulate forces and positions.
/// A unique list of atoms is used to manipulate forces and positions in MPI parallel runs.
/// In serial runs, this is done if convenient: with auto, the unique list is used
/// when the atoms needed by all the active actions are less than half of the atoms.
/// An env var can be used to override this decision.
/// export PLUMED_FORCE_UNIQUE=yes  # enforce using the unique list in serial runs
/// export PLUMED_FORCE_UNIQUE=no   # enforce not using the unique list in serial runs
/// export PLUMED_FORCE_UNIQUE=auto # choose heuristically
/// default: auto
Option getenvForceUnique() {
  static const char* name="PLUMED_FORCE_UNIQUE";
  static const auto opt = interpretEnvString(name,std::getenv(name));
  return opt;
}

}

PLUMED_REGISTER_ACTION(DomainDecomposition,"DOMAIN_DECOMPOSITION")

DomainDecomposition::DomainComms::~DomainComms() {
  // MPI may already have been finalized by the host. Otherwise sends must
  // finish before their index/position buffers are destroyed, also at shutdown.
  if((!mpi_request_positions.empty() || !mpi_request_index.empty()) &&
      Communicator::initialized() && !Communicator::finalized()) {
    waitPending();
  }
}

void DomainDecomposition::DomainComms::waitPending() {
  for(auto& request : mpi_request_positions) {
    request.wait();
  }
  for(auto& request : mpi_request_index) {
    request.wait();
  }
  mpi_request_positions.clear();
  mpi_request_index.clear();
}

void DomainDecomposition::DomainComms::enable(Communicator& c) {
  on=true;
  Set_comm(c.Get_comm());
  async=Get_size()<10;
  if(std::getenv("PLUMED_ASYNC_SHARE")) {
    std::string s(std::getenv("PLUMED_ASYNC_SHARE"));
    if(s=="yes") {
      async=true;
    } else if(s=="no") {
      async=false;
    } else {
      plumed_merror("PLUMED_ASYNC_SHARE variable is set to " + s + "; should be yes or no");
    }
  }
}

void DomainDecomposition::registerKeywords(Keywords& keys) {
  ActionForInterface::registerKeywords( keys );
  keys.remove("ROLE");
  keys.add("compulsory","NATOMS","the number of atoms across all the domains");
  keys.add("numbered","VALUE","value to create for the domain decomposition");
  keys.add("numbered","UNIT","unit of the ith value that is being passed through the domain decomposition");
  keys.add("numbered","CONSTANT","is the ith value that is being passed through the domain decomposition constant");
  keys.add("numbered","PERIODIC","if the value being passed to plumed is periodic then you should specify the periodicity of the function.  If the value "
           "is not periodic you must state this using PERIODIC=NO.  Positions are passed with PERIODIC=NO even though special methods are used "
           "to deal with pbc");
  keys.add("numbered","ROLE","Get the role this value plays in the code can be x/y/z/m/q to signify that this is x, y, z positions of atoms or masses or charges of atoms");
  keys.add("compulsory","PBCLABEL","Box","the label to use for the PBC action that will be created");
  keys.remove("NUMERICAL_DERIVATIVES");
  keys.setValueDescription("vector","the domain that each atom is within");
}

DomainDecomposition::DomainDecomposition(const ActionOptions&ao):
  Action(ao),
  ActionForInterface(ao),
  ddStep(0),
  shuffledAtoms(0),
  asyncSent(false),
  unique_serial(false),
  g2lIsValid(false),
  uniqueListsValid(false),
  allActiveValid(false),
  atomsNeeded(false) {
  // Read in the number of atoms
  int natoms;
  parse("NATOMS",natoms);
  std::string str_natoms;
  Tools::convert( natoms, str_natoms );
  // Setup the gat index
  gatindex.resize(natoms);
  for(unsigned i=0; i<gatindex.size(); i++) {
    gatindex[i]=i;
  }
  // Now read in the values we are creating here
  for(unsigned i=1;; ++i) {
    std::string valname;
    if( !parseNumbered("VALUE",i,valname) ) {
      break;
    }
    std::string unit;
    parseNumbered("UNIT",i,unit);
    std::string constant;
    parseNumbered("CONSTANT",i,constant);
    std::string period;
    parseNumbered("PERIODIC",i,period);
    std::string ddrole;
    parseNumbered("ROLE",i,ddrole);
    if( constant=="True") {
      plumed.readInputLine( valname + ": PUT FROM_DOMAINS CONSTANT SHAPE=" + str_natoms + " UNIT=" + unit + " PERIODIC=" + period + " ROLE=" + ddrole, !plumed.hasBeenInitialized() );
    } else if( constant=="False") {
      plumed.readInputLine( valname + ": PUT FROM_DOMAINS SHAPE=" + str_natoms + " UNIT=" + unit + " PERIODIC=" + period + " ROLE=" + ddrole, !plumed.hasBeenInitialized() );
    } else {
      plumed_merror("missing information on whether value is constant");
    }
    // And save the list of values that are set from here
    ActionToPutData* ap=plumed.getActionSet().selectWithLabel<ActionToPutData*>(valname);
    ap->addDependency( this );
    inputs.push_back( ap );
    if( ddrole=="x" ) {
      xyzInputs[0]=ap;
    } else if( ddrole=="y" ) {
      xyzInputs[1]=ap;
    } else if( ddrole=="z" ) {
      xyzInputs[2]=ap;
    }
  }
  std::string pbclabel;
  parse("PBCLABEL",pbclabel);
  plumed.readInputLine(pbclabel + ": PBC",true);
  // Turn on the domain decomposition
  if( Communicator::initialized() ) {
    Set_comm(comm);
  }
}

void DomainDecomposition::Set_comm(Communicator& newcomm) {
  dd.enable(newcomm);
  setAtomsNlocal(getNumberOfAtoms());
  setAtomsContiguous(0);
  if( dd.Get_rank()!=0 ) {
    // The virial computed by PLUMED is added on the first rank only. The virial of the
    // MD code is instead spread over all ranks, so each rank still rescales its share (ENERGY)
    ActionToPutData* ap=plumed.getActionSet().selectWithLabel<ActionToPutData*>("Box");
    ap->forces_added_elsewhere=true;
  }
}

unsigned DomainDecomposition::getNumberOfAtoms() const {
  if( inputs.size()==0 ) {
    return 0;
  }
  return (inputs[0]->getPntrToValue())->getShape()[0];
}

void DomainDecomposition::resetForStepStart() {
  for(const auto & pp : inputs) {
    pp->resetForStepStart();
  }
}

void DomainDecomposition::setStart( const std::string& argName, const unsigned& sss) {
  for(const auto & pp : inputs) {
    if( pp->getLabel()==argName ) {
      pp->setStart(argName, sss);
      return;
    }
  }
  plumed_error();
}

void DomainDecomposition::setStride( const std::string& argName, const unsigned& sss) {
  for(const auto & pp : inputs) {
    if( pp->getLabel()==argName ) {
      pp->setStride(argName, sss);
      return;
    }
  }
  plumed_error();
}

bool DomainDecomposition::setValuePointer( const std::string& argName, const TypesafePtr & val ) {
  wasset=true;  // Once the domain decomposition stuff is transferred moved the setting of this to where the g2l vector is setup
  for(const auto & pp : inputs) {
    if( pp->setValuePointer( argName, val ) ) {
      return true;
    }
  }
  return false;
}

bool DomainDecomposition::setForcePointer( const std::string& argName, const TypesafePtr & val ) {
  for(const auto & pp : inputs) {
    if( pp->setForcePointer( argName, val ) ) {
      return true;
    }
  }
  return false;
}

void DomainDecomposition::setAtomsNlocal(int n) {
  if( static_cast<std::size_t>(n)!=gatindex.size() ) {
    // the local atoms will be set again by setAtomsGatindex or setAtomsContiguous
    g2lIsValid=false;
    invalidateUniqueLists();
  }
  gatindex.resize(n);
  g2l.resize(getNumberOfAtoms(),-1);
  if(dd) {
// Since these vectors are sent with MPI by using e.g.
// &dd.positionsToBeSent[0]
// we make sure they are non-zero-sized so as to
// avoid errors when doing boundary check
    if(n==0) {
      n++;
    }
    std::size_t nvals = inputs.size(), natoms = getNumberOfAtoms();
    // Domain redistribution can resize buffers still used by the previous send.
    if(dd.positionsToBeSent.size()!=n*nvals || dd.indexToBeSent.size()!=static_cast<std::size_t>(n)) {
      dd.waitPending();
    }
    dd.positionsToBeSent.resize(n*nvals,0.0);
    dd.positionsToBeReceived.resize(natoms*nvals,0.0);
    dd.indexToBeSent.resize(n,0);
    dd.indexToBeReceived.resize(natoms,0);
  }
}

void DomainDecomposition::setAtomsGatindex(const TypesafePtr & g,bool fortran) {
  plumed_massert( g || gatindex.size()==0, "NULL gatindex pointer with non-zero local atoms");
  auto gg=g.get<const int*>({gatindex.size()});
  ddStep=getStep();
  // MD codes call this at every step, but the local atoms only change when the
  // domains are redistributed: in that case the lists of atoms are not rebuilt
  bool localAtomsChanged=!g2lIsValid;
  const int shift=fortran ? 1 : 0;
  for(unsigned i=0; i<gatindex.size(); i++) {
    if( gatindex[i]!=gg[i]-shift ) {
      gatindex[i]=gg[i]-shift;
      localAtomsChanged=true;
    }
  }
  const bool wasShuffled=shuffledAtoms>0;
  if( gatindex.size()==getNumberOfAtoms() ) {
    shuffledAtoms=0;
    for(unsigned i=0; i<gatindex.size(); i++) {
      if( gatindex[i]!=static_cast<int>(i) ) {
        shuffledAtoms=1;
        break;
      }
    }
  } else {
    shuffledAtoms=1;
  }
  if(dd) {
    dd.Sum(shuffledAtoms);
  }
  if( !localAtomsChanged && wasShuffled==(shuffledAtoms>0) ) {
    return;
  }
  for(unsigned i=0; i<g2l.size(); i++) {
    g2l[i]=-1;
  }
  for(unsigned i=0; i<gatindex.size(); i++) {
    g2l[gatindex[i]]=i;
  }
  g2lIsValid=true;
  // keep in unique only those atoms that are local
  for(unsigned i=0; i<actions.size(); i++) {
    actions[i]->unique_local_needs_update=true;
  }
  unique.clear();
  forced_unique.clear();
  invalidateUniqueLists();
}

void DomainDecomposition::setAtomsContiguous(int start) {
  ddStep=plumed.getStep();
  for(unsigned i=0; i<gatindex.size(); i++) {
    gatindex[i]=start+i;
  }
  for(unsigned i=0; i<g2l.size(); i++) {
    g2l[i]=-1;
  }
  for(unsigned i=0; i<gatindex.size(); i++) {
    g2l[gatindex[i]]=i;
  }
  g2lIsValid=true;
  if(gatindex.size()<getNumberOfAtoms()) {
    shuffledAtoms=1;
  }
  // keep in unique only those atoms that are local
  for(unsigned i=0; i<actions.size(); i++) {
    actions[i]->unique_local_needs_update=true;
  }
  unique.clear();
  forced_unique.clear();
  invalidateUniqueLists();
}

bool DomainDecomposition::allAtomsAreLocal() const {
  return gatindex.size()==getNumberOfAtoms() && shuffledAtoms==0;
}

void DomainDecomposition::invalidateUniqueLists() {
  uniqueListsValid=false;
  allActiveValid=false;
}

void DomainDecomposition::setIndexesInMDArrays() {
  const bool allLocal=allAtomsAreLocal();
  uniq_index.resize(unique.size());
  for(unsigned i=0; i<unique.size(); i++) {
    // only atoms that the MD code passes to this rank can be in this list
    plumed_dbg_assert( allLocal || g2l[unique[i].index()]>=0 );
    uniq_index[i]=allLocal ? unique[i].index() : g2l[unique[i].index()];
  }
  forced_uniq_index.resize(forced_unique.size());
  for(unsigned i=0; i<forced_unique.size(); i++) {
    plumed_dbg_assert( allLocal || g2l[forced_unique[i].index()]>=0 );
    forced_uniq_index[i]=allLocal ? forced_unique[i].index() : g2l[forced_unique[i].index()];
  }
}

void DomainDecomposition::shareAll() {
  unique.clear();
  const unsigned natoms = getNumberOfAtoms();
  if( allAtomsAreLocal() ) {
    unique.resize(natoms);
    for(unsigned i=0; i<natoms; i++) {
      unique[i]=AtomNumber::index(i);
    }
  } else {
    // only the atoms that the MD code passes to this rank can be read
    for(unsigned i=0; i<natoms; ++i)
      if( g2l[i]>=0 ) {
        unique.push_back( AtomNumber::index(i) );
      }
  }
  forced_unique=unique;
  setIndexesInMDArrays();
  // these lists are not the ones requested by the actions, so they are rebuilt at the next share
  invalidateUniqueLists();
  shareValues( allAtomsAreLocal() && !unique_serial );
}

bool DomainDecomposition::updateUniqueLists() {
  // useunique is false only when the local atoms are a subset of the atoms, scattered across the ranks.
  // It can only change in setAtomsGatindex or setAtomsContiguous, which ask the actions to update unique_local
  const bool useunique=!(dd && shuffledAtoms>0);
  bool changed=!uniqueListsValid;
  if( actionState.size()!=actions.size() ) {
    actionState.assign(actions.size(),0);
    changed=true;
  }
  atomsNeeded=false;
  for(unsigned i=0; i<actions.size(); i++) {
    // atomsNeeded is computed from the global lists of atoms, so it is the same on all ranks
    unsigned char state=0;
    if( actions[i]->isActive() && !actions[i]->getUnique().empty() ) {
      atomsNeeded=true;
      state = actions[i]->actionHasForces() ? 2 : 1;
    }
    if( state!=actionState[i] ) {
      actionState[i]=state;
      changed=true;
    }
    // unique_local_needs_update is set when an action requests new atoms or when the local atoms change
    if( state>0 && actions[i]->unique_local_needs_update ) {
      actions[i]->updateUniqueLocal( useunique, g2l );
      changed=true;
    }
  }
  if( !changed ) {
    return false;
  }
  forcedVectors.clear();
  nonforcedVectors.clear();
  for(unsigned i=0; i<actions.size(); i++) {
    // unique_local are the local atoms
    if( actionState[i]==2 ) {
      forcedVectors.push_back(&actions[i]->getUniqueLocal());
    } else if( actionState[i]==1 ) {
      nonforcedVectors.push_back(&actions[i]->getUniqueLocal());
    }
  }
  // Merge the atoms from the atoms that have a force on
  unique.clear();
  forced_unique.clear();
  mergeVectorTools::mergeSortedVectors(forcedVectors,forced_unique);
  // Merge all the atoms
  nonforcedVectors.push_back( &forced_unique );
  mergeVectorTools::mergeSortedVectors(nonforcedVectors,unique);
  setIndexesInMDArrays();
  allActiveValid=false;
  uniqueListsValid=true;
  return true;
}

bool DomainDecomposition::activeAtomsChangedSinceShare() const {
  if( !uniqueListsValid ) {
    return true;
  }
  for(unsigned i=0; i<actions.size(); i++) {
    // actions that were active with no atoms at share time and still have none are not considered
    if( actions[i]->isActive() && actions[i]->unique_local_needs_update &&
        (actionState[i]>0 || !actions[i]->getUnique().empty()) ) {
      return true;
    }
  }
  return false;
}

void DomainDecomposition::share() {
  // We can no longer set the pointers after the share
  for(const auto & pp : inputs) {
    pp->share();
  }
  // At first step I scatter all the atoms so as to store their mass and charge
  // Notice that this works with the assumption that charges and masses are
  // not changing during the simulation!
  if( firststep ) {
    actions = plumed.getActionSet().select<ActionAtomistic*>();
    actionState.assign(actions.size(),0);
    shareAll();
    return;
  }

  const bool allLocal=allAtomsAreLocal();
  const Option forceUnique=getenvForceUnique();
  if( allLocal && forceUnique==Option::no ) {
    // all the atoms are copied at once, so the lists of atoms are not needed
    unique_serial=false;
    atomsNeeded=false;
    for(unsigned i=0; i<actions.size(); i++) {
      if( actions[i]->isActive() && !actions[i]->getUnique().empty() ) {
        atomsNeeded=true;
        break;
      }
    }
    if( atomsNeeded ) {
      shareValues( true );
    }
    return;
  }

  // The lists are only rebuilt when the set of active actions, the atoms they request,
  // or the atoms that are local to this rank change
  updateUniqueLists();

  if( allLocal ) {
    if( forceUnique==Option::yes ) {
      unique_serial=true;
    } else {
      // Copying only the atoms that are needed is worthwhile when they are a small fraction of
      // all the atoms, as copying all the atoms reads contiguous memory and needs no indexes.
      // The choice is based on the union of the atoms needed by all the active actions.
      // Measured with plumed benchmark (6829 to 10^6 atoms, 1 and 2 threads, positions with and
      // without forces): below half of the atoms the indexed copies are faster everywhere (about
      // 10 times at 5%); above it the two are within about 20%, and which one is faster depends
      // on how the atoms are spread in the arrays and on the number of threads.
      unique_serial = unique.size()*2<getNumberOfAtoms();
    }
  }

  // Now we retrieve the atom numbers we need
  if( atomsNeeded ) {
    shareValues( allLocal && !unique_serial );
  }
}

bool DomainDecomposition::xyzInterleaved( const bool& forces ) const {
  if( !xyzInputs[0] || !xyzInputs[1] || !xyzInputs[2] ) {
    return false;
  }
  return (xyzInputs[0]->mydata)->isInterleavedWith( *(xyzInputs[1]->mydata), *(xyzInputs[2]->mydata), forces );
}

void DomainDecomposition::shareValues( const bool& allAtoms ) {
  // This retrieves what values we need to get. The list is stored, as wait() must receive the same values
  values_to_get.clear();
  // positions in one array of the MD code are copied in one pass, when x is reached
  bool xyz=xyzInterleaved( false );
  for(unsigned k=0; k<3 && xyz; ++k) {
    xyz=(!xyzInputs[k]->fixed || firststep) && xyzInputs[k]->wasset;
  }
  for(const auto & ip : inputs) {
    if( (!ip->fixed || firststep) && ip->wasset ) {
      if( xyz && (ip==xyzInputs[1] || ip==xyzInputs[2]) ) {
        // copied with x
      } else if( xyz && ip==xyzInputs[0] ) {
        Value* x=xyzInputs[0]->copyOutput(0);
        Value* y=xyzInputs[1]->copyOutput(0);
        Value* z=xyzInputs[2]->copyOutput(0);
        if( allAtoms ) {
          (ip->mydata)->share_data_xyz( 0, getNumberOfAtoms(), x, y, z );
        } else {
          (ip->mydata)->share_data_xyz( unique, uniq_index, gatindex.size(), x, y, z );
        }
      } else if( allAtoms ) {
        // faster version, which retrieves all atoms
        (ip->mydata)->share_data( 0, getNumberOfAtoms(), ip->copyOutput(0) );
      } else {
        (ip->mydata)->share_data( unique, uniq_index, gatindex.size(), ip->copyOutput(0) );
      }
      values_to_get.push_back(ip->copyOutput(0));
    }
  }
  const int ndata=values_to_get.size();

  if(dd && shuffledAtoms>0) {
    if(dd.Get_size()==1) {
      // The indexed copies already used global indices. Only the asynchronous
      // receive called Value::set, and only for the atoms in the local list.
      if(dd.async && !unique.empty()) {
        for(auto* value : values_to_get) {
          value->value_set=true;
          if(value->isPeriodic()) {
            for(const auto& atom : unique) {
              value->applyPeriodicity(atom.index());
            }
          }
        }
      }
      return;
    }
    if(dd.async) {
      dd.waitPending();
    }

    int count=0;
    for(const auto & p : unique) {
      dd.indexToBeSent[count]=p.index();
      int dpoint=0;
      for(unsigned i=0; i<values_to_get.size(); ++i) {
        dd.positionsToBeSent[ndata*count+dpoint]=values_to_get[i]->get(p.index());
        dpoint++;
      }
      count++;
    }

    if(dd.async) {
      asyncSent=true;
      dd.mpi_request_positions.resize(dd.Get_size());
      dd.mpi_request_index.resize(dd.Get_size());
      for(int i=0; i<dd.Get_size(); i++) {
        dd.mpi_request_index[i]=dd.Isend(&dd.indexToBeSent[0],count,i,666);
        dd.mpi_request_positions[i]=dd.Isend(&dd.positionsToBeSent[0],ndata*count,i,667);
      }
    } else {
      const int n=(dd.Get_size());
      std::vector<int> counts(n);
      std::vector<int> displ(n);
      std::vector<int> counts5(n);
      std::vector<int> displ5(n);
      dd.Allgather(count,counts);
      displ[0]=0;
      for(int i=1; i<n; ++i) {
        displ[i]=displ[i-1]+counts[i-1];
      }
      for(int i=0; i<n; ++i) {
        counts5[i]=counts[i]*ndata;
      }
      for(int i=0; i<n; ++i) {
        displ5[i]=displ[i]*ndata;
      }
      dd.Allgatherv(&dd.indexToBeSent[0],count,&dd.indexToBeReceived[0],&counts[0],&displ[0]);
      dd.Allgatherv(&dd.positionsToBeSent[0],ndata*count,&dd.positionsToBeReceived[0],&counts5[0],&displ5[0]);
      int tot=displ[n-1]+counts[n-1];
      for(int i=0; i<tot; i++) {
        int dpoint=0;
        for(unsigned j=0; j<values_to_get.size(); ++j) {
          values_to_get[j]->data[dd.indexToBeReceived[i]] = dd.positionsToBeReceived[ndata*i+dpoint];
          dpoint++;
        }
      }
    }
  }
}

void DomainDecomposition::wait() {
  for(const auto & ip : inputs) {
    ip->dataCanBeSet=false;
  }

  if(dd && shuffledAtoms>0) {
    // the values that were sent in share()
    const std::vector<Value*> & values_to_set=values_to_get;
    const std::size_t ndata=values_to_set.size();

// receive toBeReceived
    if(asyncSent) {
      Communicator::Status status;
      std::size_t count=0;
      for(int i=0; i<dd.Get_size(); i++) {
        plumed_assert(count*ndata<=dd.positionsToBeReceived.size() && count<=dd.indexToBeReceived.size());
        const std::size_t remaining=dd.indexToBeReceived.size()-count;
        const std::size_t remainingData=dd.positionsToBeReceived.size()-ndata*count;
        // Empty ranks still send messages after an earlier rank fills the buffer.
        // Avoid indexing one past the end, including for zero-sized storage.
        int* indices=remaining ? dd.indexToBeReceived.data()+count : nullptr;
        double* positionData=remainingData ? dd.positionsToBeReceived.data()+ndata*count : nullptr;
        dd.Recv(indices,remaining,i,666,status);
        const int c=status.Get_count<int>();
        plumed_assert(c>=0 && static_cast<std::size_t>(c)<=remaining);
        dd.Recv(positionData,remainingData,i,667);
        count+=c;
      }
      for(unsigned i=0; i<count; i++) {
        int dpoint=0;
        for(unsigned j=0; j<values_to_set.size(); ++j) {
          values_to_set[j]->set(dd.indexToBeReceived[i], dd.positionsToBeReceived[ndata*i+dpoint] );
          dpoint++;
        }
      }
      asyncSent=false;
    }
  }
}

unsigned DomainDecomposition::getNumberOfForcesToRescale() const {
  return gatindex.size();
}

void DomainDecomposition::apply() {
  // forced_uniq_index was computed together with forced_unique
  const bool allAtoms=!unique_serial && allAtomsAreLocal();
  // forces on positions in one array of the MD code are added in one pass
  bool xyz=xyzInterleaved( true );
  for(unsigned k=0; k<3 && xyz; ++k) {
    ActionToPutData* ip=xyzInputs[k];
    xyz=(ip->getPntrToValue())->forcesWereAdded() && !ip->noforce && ip->wasscaled==xyzInputs[0]->wasscaled;
  }
  if( xyz ) {
    Value* x=xyzInputs[0]->getPntrToValue();
    Value* y=xyzInputs[1]->getPntrToValue();
    Value* z=xyzInputs[2]->getPntrToValue();
    if( xyzInputs[0]->wasscaled || allAtoms ) {
      if( gatindex.size()>0 ) {
        xyzInputs[0]->checkForcePointer();
      }
      (xyzInputs[0]->mydata)->add_force_xyz( gatindex, x, y, z );
    } else {
      if( forced_unique.size()>0 ) {
        xyzInputs[0]->checkForcePointer();
      }
      (xyzInputs[0]->mydata)->add_force_xyz( forced_unique, forced_uniq_index, gatindex.size(), x, y, z );
    }
  }
  for(const auto & ip : inputs) {
    if( xyz && (ip==xyzInputs[0] || ip==xyzInputs[1] || ip==xyzInputs[2]) ) {
      continue;
    } else if( !(ip->getPntrToValue())->forcesWereAdded() || ip->noforce ) {
      continue;
    } else if( ip->wasscaled || allAtoms ) {
      if( gatindex.size()>0 ) {
        ip->checkForcePointer();
      }
      (ip->mydata)->add_force( gatindex, ip->getPntrToValue() );
    } else {
      if( forced_unique.size()>0 ) {
        ip->checkForcePointer();
      }
      (ip->mydata)->add_force( forced_unique, forced_uniq_index, gatindex.size(), ip->getPntrToValue() );
    }
  }
}

void DomainDecomposition::reset() {
  if( !unique_serial && allAtomsAreLocal() ) {
    return;
  }
  // This is an optimisation to ensure that we don't call std::fill over the whole forces
  // array if there are a small number of atoms passed between the MD code and PLUMED.
  // The forces were added by the active actions on the atoms they requested
  const std::vector<AtomNumber>* toclear=&unique;
  if( activeAtomsChangedSinceShare() ) {
    // an action requested different atoms after share (e.g. a neighbor list update)
    // or unique was set by shareAll, so the global list is rebuilt
    if( uniqueListsValid || (dd && shuffledAtoms>0) ) {
      getAllActiveAtoms( activeAtomsBuffer );
      toclear=&activeAtomsBuffer;
    }
  } else if( dd && shuffledAtoms>0 ) {
    // unique only holds the local atoms, but forces can be on all the atoms of the actions
    if( !allActiveValid ) {
      getAllActiveAtoms( allActiveUnique );
      allActiveValid=true;
    }
    toclear=&allActiveUnique;
  }
  for(const auto & ip : inputs) {
    (ip->copyOutput(0))->clearInputForce( *toclear );
  }
}

void DomainDecomposition::writeBinary(std::ostream&o) {
  for(const auto & ip : inputs) {
    ip->writeBinary(o);
  }
}

void DomainDecomposition::readBinary(std::istream&i) {
  for(const auto & ip : inputs) {
    ip->readBinary(i);
  }
}

void DomainDecomposition::broadcastToDomains( Value* val ) {
  if( dd ) {
    dd.Bcast( val->data, 0 );
  }
}

void DomainDecomposition::sumOverDomains( Value* val ) {
  if( dd && shuffledAtoms>0 ) {
    dd.Sum( val->data );
  }
}

const long int& DomainDecomposition::getDdStep() const {
  return ddStep;
}

const std::vector<int>& DomainDecomposition::getGatindex() const {
  return gatindex;
}

void DomainDecomposition::getAllActiveAtoms( std::vector<AtomNumber>& u ) {
  allActiveVectors.clear();
  for(unsigned i=0; i<actions.size(); i++) {
    if(actions[i]->isActive()) {
      if(!actions[i]->getUnique().empty()) {
        // unique are the local atoms
        allActiveVectors.push_back(&actions[i]->getUnique());
      }
    }
  }
  u.clear();
  mergeVectorTools::mergeSortedVectors(allActiveVectors,u);
}

void DomainDecomposition::createFullList(const TypesafePtr & n) {
  if( firststep ) {
    int natoms = getNumberOfAtoms();
    n.set(natoms);
    fullList.resize(natoms);
    for(int i=0; i<natoms; i++) {
      fullList[i]=i;
    }
  } else {
// The list of the atoms needed by the active actions.
// The MD code (e.g. NAMD) then passes only these atoms.
    getAllActiveAtoms( activeAtomsBuffer );
    fullList.clear();
    fullList.reserve(activeAtomsBuffer.size());
    for(const auto & p : activeAtomsBuffer) {
      fullList.push_back(p.index());
    }
    n.set(int(fullList.size()));
  }
}

void DomainDecomposition::getFullList(const TypesafePtr & x) {
  auto xx=x.template get<const int**>();
  if(!fullList.empty()) {
    *xx=&fullList[0];
  } else {
    *xx=NULL;
  }
}

void DomainDecomposition::clearFullList() {
  fullList.resize(0);
}

}
