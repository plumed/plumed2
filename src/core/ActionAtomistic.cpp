/* +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
   Copyright (c) 2011-2026 The plumed team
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
#include "ActionAtomistic.h"
#include "PlumedMain.h"
#include "ActionSet.h"
#include "GenericMolInfo.h"
#include "PbcAction.h"
#include <vector>
#include <string>
#include "ActionWithValue.h"
#include "ActionShortcut.h"
#include "Group.h"
#include "ActionWithVirtualAtom.h"
#include "tools/Exception.h"
#include "tools/Pbc.h"
#include "tools/Tree.h"
#include "tools/OpenMP.h"

namespace PLMD {

namespace {
/// Threads to copy n atoms (see OpenMP.h)
unsigned atomCopyThreads(const std::size_t n) {
  return OpenMP::getGoodNumThreads<Vector>(nullptr,n);
}
}

ActionAtomistic::~ActionAtomistic() {
// empty destructor to delete unique_ptr
}

ActionAtomistic::ActionAtomistic(const ActionOptions&ao):
  Action(ao),
  unique_local_needs_update(true),
  boxValue(NULL),
  lockRequestAtoms(false),
  donotretrieve(false),
  donotforce(false),
  massesWereSet(false),
  chargesWereSet(false) {
  ActionWithValue* bv = plumed.getActionSet().selectWithLabel<ActionWithValue*>("Box");
  actionMoldat=plumed.getActionSet().selectLatest<GenericMolInfo*>(this);
  if( bv ) {
    boxValue=bv->copyOutput(0);
  }
  // We now get all the information about atoms that are lying about
  getAtomValuesFromPlumedObject( plumed, xpos, ypos, zpos, masv, chargev );
  if( xpos.size()!=ypos.size() || xpos.size()!=zpos.size() || xpos.size()!=masv.size() || xpos.size()!=chargev.size() ) {
    error("mismatch between value arrays");
  }
}

void ActionAtomistic::getAtomValuesFromPlumedObject( const PlumedMain& plumed, std::vector<Value*>& xpos, std::vector<Value*>& ypos, std::vector<Value*>& zpos, std::vector<Value*>& masv, std::vector<Value*>& chargev ) {
  // the lists are kept by the ActionSet, so that they are not rebuilt by scanning
  // all the actions every time a new atomistic action is created
  plumed.getActionSet().getAtomValues( xpos, ypos, zpos, masv, chargev );
}

void ActionAtomistic::registerKeywords( Keywords& keys ) {
  (void) keys; // avoid warning
}


void ActionAtomistic::requestAtoms(const std::vector<AtomNumber> & a, const bool clearDep) {
  plumed_massert(!lockRequestAtoms,"requested atom list can only be changed in the prepare() method");
  // this makes the EMST invalid so that it will be regenerated at next request
  tree.reset();
  int nat=a.size();
  indexes=a;
  actionPositions.resize(nat);
  forces.resize(nat);
  masses.resize(nat);
  charges.resize(nat);
  atom_value_ind.resize( a.size() );
  unsigned n=getTotAtoms();
  if(clearDep) {
    clearDependencies();
  }
  unique.clear();
  unique.reserve(nat);
  std::vector<bool> requirements( xpos.size(), false );
  if( boxValue ) {
    addDependency( boxValue->getPntrToAction() );
  }
  // the atoms of the first position value (the atoms of the MD code) are found without a search
  const std::size_t nfirst=xpos.empty() ? 0 : xpos[0]->getNumberOfValues();
  for(unsigned i=0; i<indexes.size(); i++) {
    if(indexes[i].index()>=n) {
      std::string num;
      Tools::convert( indexes[i].serial(),num );
      error("atom " + num + " out of range");
    }
    atom_value_ind[i] = indexes[i].index()<nfirst ? std::pair<std::size_t,std::size_t>(0,indexes[i].index())
                        : getValueIndices( indexes[i] );
    requirements[atom_value_ind[i].first] = true;
    if( atom_value_ind[i].first==0 ) {
      unique.push_back(indexes[i]);
    } else if( atom_value_ind[i].second>0 ) {
      error("action atomistic is not set up to deal with multiple vectors in position input");
    }
  }

  atom_value_ind_grouped.clear();
  massesAndChargesRetrieved=false;

  // consecutive atoms from the same value form a group
  for(std::size_t i=0; i<atom_value_ind.size();) {
    const auto nn=atom_value_ind[i].first;
    std::size_t j=i+1;
    while(j<atom_value_ind.size() && atom_value_ind[j].first==nn) {
      ++j;
    }
    std::vector<std::size_t> kk(j-i);
    for(std::size_t l=i; l<j; ++l) {
      kk[l-i]=atom_value_ind[l].second;
    }
    atom_value_ind_grouped.emplace_back(nn,std::move(kk));
    i=j;
  }

  // Add the dependencies to the actions that we require
  const auto nunique=unique.size();
  Tools::removeDuplicates(unique);
  // (the atoms that are not in unique are virtual atoms, one per value)
  atomsAreUnique=(unique.size()==nunique);
  value_depends.resize(0);
  for(unsigned i=0; i<requirements.size(); ++i ) {
    if( !requirements[i] ) {
      continue;
    }
    value_depends.push_back( i );
    addDependency( xpos[i]->getPntrToAction() );
    addDependency( ypos[i]->getPntrToAction() );
    addDependency( zpos[i]->getPntrToAction() );
    addDependency( masv[i]->getPntrToAction() );
    addDependency( chargev[i]->getPntrToAction() );
  }
  unique_local_needs_update=true;
}

void ActionAtomistic::pbcApply(std::vector<Vector>& dlist, unsigned max_index)const {
  actionPbc.apply(dlist, max_index);
}

void ActionAtomistic::calculateNumericalDerivatives( ActionWithValue* a ) {
  calculateAtomicNumericalDerivatives( a, 0 );
}

void ActionAtomistic::changeBox( const Tensor& newbox ) {
  actionPbc.setBox( newbox );
}

void ActionAtomistic::calculateAtomicNumericalDerivatives( ActionWithValue* a, const unsigned& startnum ) {
  if(!a) {
    a=castToActionWithValue();
    plumed_massert(a,"only Actions with a value can be differentiated");
  }

  const size_t nval=a->getNumberOfComponents();
  const size_t natoms=getNumberOfAtoms();
  std::vector<Vector> value(nval*natoms);
  std::vector<Tensor> valuebox(nval);
  std::vector<Vector> savedPositions(natoms);
  const double delta=std::sqrt(epsilon);

  for(unsigned i=0; i<natoms; i++)
    for(int k=0; k<3; k++) {
      savedPositions[i][k]=actionPositions[i][k];
      actionPositions[i][k]=actionPositions[i][k]+delta;
      a->calculate();
      actionPositions[i][k]=savedPositions[i][k];
      for(unsigned j=0; j<nval; j++) {
        value[j*natoms+i][k]=a->getOutputQuantity(j);
      }
    }
  Tensor box(actionPbc.getBox());
  // Without a cell there are no scaled coordinates: the positions are strained to get the virial
  const bool nocell=!actionPbc.isSet();
  for(int i=0; i<3; i++)
    for(int k=0; k<3; k++) {
      if(nocell) {
        for(unsigned j=0; j<natoms; j++) {
          actionPositions[j][k]+=delta*savedPositions[j][i];
        }
        a->calculate();
        for(unsigned j=0; j<natoms; j++) {
          actionPositions[j]=savedPositions[j];
        }
        for(unsigned j=0; j<nval; j++) {
          valuebox[j](i,k)=a->getOutputQuantity(j);
        }
        continue;
      }
      double arg0=box(i,k);
      for(unsigned j=0; j<natoms; j++) {
        actionPositions[j]=actionPbc.realToScaled(actionPositions[j]);
      }
      box(i,k)=box(i,k)+delta;
      actionPbc.setBox(box);
      for(unsigned j=0; j<natoms; j++) {
        actionPositions[j]=actionPbc.scaledToReal(actionPositions[j]);
      }
      a->calculate();
      box(i,k)=arg0;
      actionPbc.setBox(box);
      for(unsigned j=0; j<natoms; j++) {
        actionPositions[j]=savedPositions[j];
      }
      for(unsigned j=0; j<nval; j++) {
        valuebox[j](i,k)=a->getOutputQuantity(j);
      }
    }

  a->calculate();
  a->clearDerivatives();
  for(unsigned j=0; j<nval; j++) {
    Value* v=a->copyOutput(j);
    double ref=v->get();
    if(v->hasDerivatives()) {
      for(unsigned i=0; i<natoms; i++)
        for(int k=0; k<3; k++) {
          double d=(value[j*natoms+i][k]-ref)/delta;
          v->addDerivative(startnum+3*i+k,d);
        }
      Tensor virial;
      for(int i=0; i<3; i++)
        for(int k=0; k<3; k++) {
          virial(i,k)= (valuebox[j](i,k)-ref)/delta;
        }
// BE CAREFUL WITH NON ORTHORHOMBIC CELL
      virial=nocell ? -1.0*virial : -matmul(box.transpose(),virial);
      for(int i=0; i<3; i++)
        for(int k=0; k<3; k++) {
          v->addDerivative(startnum+3*natoms+3*k+i,virial(k,i));
        }
    }
  }
}

bool ActionAtomistic::actionHasForces() {
  ActionWithValue* av = castToActionWithValue();
  if( av ) {
    return !av->doNotCalculateDerivatives();
  }
  if( indexes.size()>0 ) {
    plumed_merror("you have to overwrite the function actionHasForce to tell plumed if you method applies forces");
  }
  return true;
}

void ActionAtomistic::parseAtomList(const std::string&key, std::vector<AtomNumber> &t) {
  parseAtomList(key,-1,t);
}

void ActionAtomistic::parseAtomList(const std::string&key,const int num, std::vector<AtomNumber> &t) {
  plumed_massert( keywords.style(key,"atoms") || keywords.style(key,"hidden") || keywords.style(key,"deprecated"), "keyword " + key + " should be registered as atoms");
  std::vector<std::string> strings;
  if( num<0 ) {
    parseVector(key,strings);
    if(strings.empty()) {
      return;
    }
  } else {
    if ( !parseNumberedVector(key,num,strings) ) {
      return;
    }
  }
  t.resize(0);
  interpretAtomList( strings, xpos, this, t );
}

void ActionAtomistic::interpretAtomList(std::vector<std::string>& strings, std::vector<AtomNumber> &t) {
  interpretAtomList( strings, xpos, this, t );
}

std::vector<std::string> ActionAtomistic::getAtomIdentifiers(const std::vector<AtomNumber>& atoms, const std::vector<Value*>& xpos) {
  std::vector<std::string> identifiers;
  identifiers.reserve(atoms.size());
  for(const auto& atom : atoms) {
    std::size_t index=atom.index(), source=0;
    while(source<xpos.size() && index>=xpos[source]->getNumberOfValues()) {
      index -= xpos[source]->getNumberOfValues();
      ++source;
    }
    if(source<xpos.size() && xpos[source]->getNumberOfValues()==1) {
      identifiers.push_back(xpos[source]->getPntrToAction()->getLabel());
    } else {
      std::string identifier;
      Tools::convert(atom.serial(),identifier);
      identifiers.push_back(identifier);
    }
  }
  return identifiers;
}

void ActionAtomistic::interpretAtomList(std::vector<std::string>& strings, const std::vector<Value*>& xpos, Action* action, std::vector<AtomNumber> &t) {
  Tools::interpretRanges(strings);
  for(unsigned i=0; i<strings.size(); ++i) {
    AtomNumber atom;
    bool ok=Tools::convertNoexcept(strings[i],atom); // this is converting strings to AtomNumbers
    if(ok) {
      t.push_back(atom);
    }
// a number that is not a valid serial (e.g. the 0 of 0-10) is an error, also if a group has that label
    if(!ok) {
      const std::size_t first=strings[i].find_first_not_of("+-");
      if(first!=std::string::npos && strings[i].find_first_not_of("0123456789",first)==std::string::npos) {
        action->error("invalid atom number " + strings[i] + ": the numbers of the atoms start from 1");
      }
    }
// here we check if this is a special symbol for MOLINFO
    if( !ok && strings[i].compare(0,1,"@")==0 ) {
      std::string symbol=strings[i].substr(1);
      if(symbol=="allatoms") {
        unsigned n=0;
        for(unsigned ii=0; ii<xpos.size(); ++ii) {
          n += xpos[ii]->getNumberOfValues();
        }
        t.reserve(n);
        for(unsigned ii=0; ii<n; ii++) {
          t.push_back(AtomNumber::index(ii));
        }
        ok=true;
      } else if(symbol=="mdatoms") {
        const auto n=xpos[0]->getNumberOfValues();
        t.reserve(t.size()+n);
        for(unsigned ii=0; ii<n; ii++) {
          t.push_back(AtomNumber::index(ii));
        }
        ok=true;
      } else if(Tools::startWith(symbol,"ndx:")) {
        auto words=Tools::getWords(symbol.substr(4));
        std::string ndxfile,ndxgroup;
        if(words.size()==1) {
          ndxfile=words[0];
        } else if(words.size()==2) {
          ndxfile=words[0];
          ndxgroup=words[1];
        } else {
          plumed_error()<<"Cannot interpret selection "<<symbol;
        }

        if(ndxgroup.size()>0) {
          action->log<<"  importing group '"+ndxgroup+"'";
        } else {
          action->log<<"  importing first group";
        }
        action->log<<" from index file "<<ndxfile<<"\n";

        IFile ifile;
        ifile.open(ndxfile,&action->plumed);
        std::string line;
        std::string groupname;
        bool firstgroup=true;
        bool groupfound=false;
        while(ifile.getline(line)) {
          std::vector<std::string> groupWords=Tools::getWords(line);
          if(groupWords.size()>=3 && groupWords[0]=="[" && groupWords[2]=="]") {
            if(groupname.length()>0) {
              firstgroup=false;
            }
            groupname=groupWords[1];
            if(groupname==ndxgroup || ndxgroup.length()==0) {
              groupfound=true;
            }
          } else if(groupname==ndxgroup || (firstgroup && ndxgroup.length()==0)) {
            for(unsigned ii=0; ii<groupWords.size(); ii++) {
              AtomNumber at;
              Tools::convert(groupWords[ii],at);
              t.push_back(at);
            }
          }
        }
        if(!groupfound) {
          plumed_error()<<"group has not been found in index file";
        }
        ok=true;
      } else {
        auto* moldat=action->plumed.getActionSet().selectLatest<GenericMolInfo*>(action);
        if( moldat ) {
          std::vector<AtomNumber> atom_list;
          moldat->interpretSymbol( symbol, atom_list );
          if( atom_list.size()>0 ) {
            ok=true;
            t.insert(t.end(),atom_list.begin(),atom_list.end());
          } else {
            action->error(strings[i] + " is not a label plumed knows");
          }
        } else {
          action->error("atoms specified using @ symbol but no MOLINFO was available");
        }
      }
    }
// here we check if the atom name is the name of a group
    if(!ok) {
      Group* mygrp=action->plumed.getActionSet().selectWithLabel<Group*>(strings[i]);
      if(mygrp) {
        std::vector<std::string> grp_str( mygrp->getGroupAtoms() );
        interpretAtomList( grp_str, xpos, action, t );
        ok=true;
      } else {
        Group* mygrp2=action->plumed.getActionSet().selectWithLabel<Group*>(strings[i]+"_grp");
        if(mygrp2) {
          std::vector<std::string> grp_str( mygrp2->getGroupAtoms() );
          interpretAtomList( grp_str, xpos, action, t );
          ok=true;
        }
      }
    }
// here we check if the atom name is the name of an added virtual atom
    if(!ok) {
      unsigned ind = 0;
      for(unsigned j=0; j<xpos.size(); ++j) {
        if( xpos[j]->getPntrToAction()->getLabel()==strings[i] ) {
          t.push_back( AtomNumber::index(ind) );
          ok=true;
          break;
        }
        ind = ind + xpos[j]->getNumberOfValues();
      }
    }
    if(!ok) {
      action->error("it was not possible to interpret atom name " + strings[i]);
    }
  }
}

std::pair<std::size_t, std::size_t> ActionAtomistic::getValueIndices( const AtomNumber& i ) const {
  std::size_t valno=0, k = i.index();
  for(unsigned j=0; j<xpos.size(); ++j) {
    if( k<xpos[j]->getNumberOfValues() ) {
      valno=j;
      break;
    }
    k = k - xpos[j]->getNumberOfValues();
  }
  return std::pair<std::size_t, std::size_t>( valno, k );
}

void ActionAtomistic::retrieveAtoms( const bool& force ) {
  if( boxValue ) {
    auto* ptr=boxValue->getPntrToAction();
    plumed_assert(ptr); // needed for following calls, see #1046
    PbcAction* pbca = ptr->castToPbcAction();
    plumed_assert( pbca );
    // the copy is needed only when the box changed (or when this action changed its copy, e.g. with changeBox)
    if( actionPbc.getVersion()!=pbca->pbc.getVersion() ) {
      actionPbc=pbca->pbc;
    }
  }
  if( donotretrieve || indexes.size()==0 ) {
    return;
  }
  auto * mtr=masv[0]->getPntrToAction();
  plumed_assert(mtr); // needed for following calls, see #1046
  ActionToPutData* mv = mtr->castToActionToPutData();
  if(mv) {
    massesWereSet=mv->hasBeenSet();
  } else if( (masv[0]->getPntrToAction())->getName()=="CONSTANT" ) {
    massesWereSet=true;  // Read masses from PDB file
  }
  auto * ptr=chargev[0]->getPntrToAction();
  plumed_assert(ptr); // needed for following calls, see #1046
  ActionToPutData* cv = ptr->castToActionToPutData();
  if(cv) {
    chargesWereSet=cv->hasBeenSet();
  } else if( (chargev[0]->getPntrToAction())->getName()=="CONSTANT" ) {
    chargesWereSet=true;  // Read masses from PDB file
  }
  // masses and charges are usually constant: copy them only when they can have changed
  bool constantMassesAndCharges=true;
  for(const auto & a : atom_value_ind_grouped) {
    if( !masv[a.first]->isConstant() || !chargev[a.first]->isConstant() ) {
      constantMassesAndCharges=false;
      break;
    }
  }
  const bool copyMassesAndCharges=!(massesAndChargesRetrieved && constantMassesAndCharges);
  std::size_t j = 0;
  for(const auto & a : atom_value_ind_grouped) {
    const auto nn=a.first;
    const double* const xp=xpos[nn]->data.data();
    const double* const yp=ypos[nn]->data.data();
    const double* const zp=zpos[nn]->data.data();
    const std::size_t* const kk=a.second.data();
    const std::size_t n=a.second.size();
    Vector* const pos=actionPositions.data()+j;
    OpenMP::parallelFor(n,atomCopyThreads(n),[&](std::size_t i) {
      pos[i][0] = xp[kk[i]];
      pos[i][1] = yp[kk[i]];
      pos[i][2] = zp[kk[i]];
    });
    if( copyMassesAndCharges ) {
      const auto & ch=chargev[nn]->data;
      const auto & ma=masv[nn]->data;
      for(std::size_t i=0; i<n; ++i) {
        charges[j+i] = ch[kk[i]];
        masses[j+i] = ma[kk[i]];
      }
    }
    j+=n;
  }
  massesAndChargesRetrieved=constantMassesAndCharges;
}

void ActionAtomistic::setForcesOnAtoms(const std::vector<double>& forcesToApply, unsigned& ind) {
  if( donotforce || (indexes.size()==0 && getName()!="FIXEDATOM") ) {
    return;
  }
  for(unsigned i=0; i<value_depends.size(); ++i) {
    xpos[value_depends[i]]->hasForce = true;
    ypos[value_depends[i]]->hasForce = true;
    zpos[value_depends[i]]->hasForce = true;
  }


  for(const auto & a : atom_value_ind_grouped) {
    const auto nn=a.first;
    plumed_dbg_assert(ind<forcesToApply.size()) << "problem setting forces in " << getLabel();
    double* const xp=xpos[nn]->inputForce.data();
    double* const yp=ypos[nn]->inputForce.data();
    double* const zp=zpos[nn]->inputForce.data();
    const std::size_t* const kk=a.second.data();
    const std::size_t n=a.second.size();
    const double* const f=forcesToApply.data()+ind;
    // an atom requested twice would be written by two threads
    OpenMP::parallelFor(n,atomsAreUnique ? atomCopyThreads(n) : 1,[&](std::size_t i) {
      xp[kk[i]] += f[3*i];
      yp[kk[i]] += f[3*i+1];
      zp[kk[i]] += f[3*i+2];
    });
    ind+=3*n;
  }

  setForcesOnCell( forcesToApply, ind );
}

void ActionAtomistic::setForcesOnCell(const std::vector<double>& forcesToApply, unsigned& ind) {
  setForcesOnCell(forcesToApply.data(),forcesToApply.size(),ind);
}

void ActionAtomistic::setForcesOnCell(const double* forcesToApply, std::size_t size, unsigned& ind) {
  for(unsigned i=0; i<9; ++i) {
    plumed_dbg_massert( ind<size, "problem setting forces in " + getLabel() );
    boxValue->addForce( i, forcesToApply[ind] );
    ind++;
  }
}

Tensor ActionAtomistic::getVirial() const {
  Tensor vir;
  for(unsigned i=0; i<3; ++i)
    for(unsigned j=0; j<3; ++j) {
      vir[i][j] = boxValue->getForce(3*i+j);
    }
  return vir;
}

unsigned ActionAtomistic::getTotAtoms()const {
  unsigned natoms = 0;
  for(unsigned i=0; i<xpos.size(); ++i ) {
    natoms += xpos[i]->getNumberOfValues();
  }
  return natoms;
}

namespace {
/// The loops on all the atoms below copy the coefficients into local variables before the loop:
/// the compiler then knows that the stores into the arrays do not change them, keeps them in
/// registers and vectorizes. The rotation is matmul(rotation,Vector(x,y,z)) written out, with the
/// sums starting from zero and in the same order as in matmul, so that the result is identical.

/// p -> matmul(r,p-before)+after (or matmul(r,p) when shifted is false) for the atoms [b,e)
template<bool shifted>
void rotateRange(double* xp,double* yp,double* zp,const std::size_t b,const std::size_t e,
                 const Tensor& r,const Vector& before,const Vector& after) {
  const double r00=r(0,0), r01=r(0,1), r02=r(0,2);
  const double r10=r(1,0), r11=r(1,1), r12=r(1,2);
  const double r20=r(2,0), r21=r(2,1), r22=r(2,2);
  const double bx=before[0], by=before[1], bz=before[2];
  const double ax=after[0], ay=after[1], az=after[2];
  for(std::size_t i=b; i<e; ++i) {
    double x=xp[i], y=yp[i], z=zp[i];
    if(shifted) {
      x-=bx;
      y-=by;
      z-=bz;
    }
    double rx=((0.0+r00*x)+r01*y)+r02*z;
    double ry=((0.0+r10*x)+r11*y)+r12*z;
    double rz=((0.0+r20*x)+r21*y)+r22*z;
    if(shifted) {
      rx+=ax;
      ry+=ay;
      rz+=az;
    }
    xp[i]=rx;
    yp[i]=ry;
    zp[i]=rz;
  }
}

/// p -> p+shift for the atoms [b,e)
void translateRange(double* xp,double* yp,double* zp,const std::size_t b,const std::size_t e,const Vector shift) {
  const double sx=shift[0], sy=shift[1], sz=shift[2];
  for(std::size_t i=b; i<e; ++i) {
    xp[i]+=sx;
    yp[i]+=sy;
    zp[i]+=sz;
  }
}

/// matmul(rotation,Vector(x,y,z)) written out for the loop on the forces of all the atoms below
inline void rotateVector( const Tensor& r, const double x, const double y, const double z,
                          double& rx, double& ry, double& rz ) {
  rx=((0.0+r(0,0)*x)+r(0,1)*y)+r(0,2)*z;
  ry=((0.0+r(1,0)*x)+r(1,1)*y)+r(1,2)*z;
  rz=((0.0+r(2,0)*x)+r(2,1)*y)+r(2,2)*z;
}

/// The threads for a loop on n atoms (three arrays of n doubles), as for the copies in DataPassingObject
unsigned getAllAtomsNumThreads(const std::size_t n) {
  return OpenMP::getGoodNumThreads<double>(nullptr,3*n);
}

/// body(b,e) on nt contiguous blocks of [0,n), one per thread (or once on the whole range)
template<class F>
void forBlocks(const std::size_t n,const unsigned nt,F&& body) {
  OpenMP::parallelFor(nt,nt,[&](std::size_t c) {
    body(n*c/nt,n*(c+1)/nt);
  });
}
}

void ActionAtomistic::translateAllGlobalPositions(const Vector& shift) {
  modifiesGlobalAtoms=true;
  for(unsigned j=0; j<xpos.size(); ++j) {
    double* xp=xpos[j]->data.data();
    double* yp=ypos[j]->data.data();
    double* zp=zpos[j]->data.data();
    const std::size_t n=xpos[j]->getNumberOfValues();
    forBlocks(n,getAllAtomsNumThreads(n),[&](std::size_t b,std::size_t e) {
      translateRange(xp,yp,zp,b,e,shift);
    });
  }
}

void ActionAtomistic::rotateAllGlobalPositions(const Tensor& rotation) {
  modifiesGlobalAtoms=true;
  for(unsigned j=0; j<xpos.size(); ++j) {
    double* xp=xpos[j]->data.data();
    double* yp=ypos[j]->data.data();
    double* zp=zpos[j]->data.data();
    const std::size_t n=xpos[j]->getNumberOfValues();
    forBlocks(n,getAllAtomsNumThreads(n),[&](std::size_t b,std::size_t e) {
      rotateRange<false>(xp,yp,zp,b,e,rotation,Vector(),Vector());
    });
  }
}

void ActionAtomistic::rotateAllGlobalPositions(const Tensor& rotation, const Vector& shiftBefore, const Vector& shiftAfter) {
  modifiesGlobalAtoms=true;
  for(unsigned j=0; j<xpos.size(); ++j) {
    double* xp=xpos[j]->data.data();
    double* yp=ypos[j]->data.data();
    double* zp=zpos[j]->data.data();
    const std::size_t n=xpos[j]->getNumberOfValues();
    forBlocks(n,getAllAtomsNumThreads(n),[&](std::size_t b,std::size_t e) {
      rotateRange<true>(xp,yp,zp,b,e,rotation,shiftBefore,shiftAfter);
    });
  }
}

Vector ActionAtomistic::getTotalForceOnAllAtoms() const {
  Vector totForce;
  for(unsigned j=0; j<xpos.size(); ++j) {
    const auto & fx=xpos[j]->inputForce;
    const auto & fy=ypos[j]->inputForce;
    const auto & fz=zpos[j]->inputForce;
    const std::size_t n=xpos[j]->getNumberOfValues();
    for(std::size_t i=0; i<n; ++i) {
      totForce+=Vector(fx[i],fy[i],fz[i]);
    }
  }
  return totForce;
}

Vector ActionAtomistic::rotateForcesOnAllAtoms(const Tensor& rotation) {
  Vector totForce;
  for(unsigned j=0; j<xpos.size(); ++j) {
    auto & fx=xpos[j]->inputForce;
    auto & fy=ypos[j]->inputForce;
    auto & fz=zpos[j]->inputForce;
    const std::size_t n=xpos[j]->getNumberOfValues();
    if( n>0 ) {
      xpos[j]->hasForce=true;
      ypos[j]->hasForce=true;
      zpos[j]->hasForce=true;
    }
    double tx=totForce[0], ty=totForce[1], tz=totForce[2];
    for(std::size_t i=0; i<n; ++i) {
      double nx, ny, nz;
      rotateVector( rotation, fx[i], fy[i], fz[i], nx, ny, nz );
      // the difference is added (as addForce would do) so that the result is identical
      fx[i]+=nx-fx[i];
      fy[i]+=ny-fy[i];
      fz[i]+=nz-fz[i];
      tx+=nx;
      ty+=ny;
      tz+=nz;
    }
    totForce=Vector(tx,ty,tz);
  }
  return totForce;
}

void ActionAtomistic::makeWhole() {
  if(actionMoldat && actionMoldat->isWhole()) {
    // make sure the tree has been constructed
    if(!tree) {
      tree=std::make_unique<Tree>(actionMoldat);
      tree->buildTree(getAbsoluteIndexes());
    }
    // link j: from atom root_indexes[j] to atom tree_indexes[j+1]
    const auto & tree_indexes=tree->getTreeIndexes();
    const auto & root_indexes=tree->getRootIndexes();
    if(root_indexes.size()>0) {
      actionPbc.makeWhole(actionPositions, root_indexes.size(), root_indexes.data(), tree_indexes.data()+1);
    }
  } else if(actionPositions.size()>1) {
    // link j: from atom j to atom j+1
    actionPbc.makeWhole(actionPositions, actionPositions.size()-1);
  }
}

void ActionAtomistic::getGradient( const unsigned& ind, Vector& deriv, std::map<AtomNumber,Vector>& gradients ) const {
  std::size_t nn = atom_value_ind[ind].first;
  if( nn==0 ) {
    gradients[indexes[ind]] += deriv;
    return;
  }
  xpos[nn]->passGradients( deriv[0], gradients );
  ypos[nn]->passGradients( deriv[1], gradients );
  zpos[nn]->passGradients( deriv[2], gradients );
}

void ActionAtomistic::updateUniqueLocal( const bool& useunique, const std::vector<int>& g2l ) {
  // The flag is set again when the atoms are requested again or when the local atoms change
  unique_local_needs_update=false;
  if( useunique ) {
    unique_local=unique;
    return;
  }
  unique_local.clear();
  for(auto pp=unique.begin(); pp!=unique.end(); ++pp) {
    if(g2l[pp->index()]>=0) {
      unique_local.push_back(*pp);  // already sorted
    }
  }
}

}
