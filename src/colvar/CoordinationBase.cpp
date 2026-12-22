/* +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
   Copyright (c) 2013-2026 The plumed team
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
#include "CoordinationBase.h"
#include "CoordinationBaseLoops.h"
#include <algorithm>
#include <iterator>
#include <limits>
#include <cmath>
#include "tools/NeighborList.h"
#include "tools/Communicator.h"
#include "tools/OpenMP.h"

namespace PLMD {
namespace colvar {

void CoordinationBase::registerKeywords( Keywords& keys ) {
  Colvar::registerKeywords(keys);
  keys.addFlag("SERIAL",false,"Perform the calculation in serial - for debug purpose");
  keys.addFlag("PAIR",false,"Pair only 1st element of the 1st group with 1st element in the second, etc");
  keys.addFlag("NLIST",false,"Use a neighbor list to speed up the calculation");
  keys.addFlag("NLISTCELLS",false,"Use a neighbor list to speed up the calculation - use the cell list implementation instead of the classical one");
  keys.add("optional","NL_CUTOFF","The cutoff for the neighbor list");
  keys.add("optional","NL_STRIDE","The frequency with which we are updating the atoms in the neighbor list. "
           "If it is not given, the list is updated when an atom has moved by more than half the skin (NL_CUTOFF minus the cutoff of the interactions), "
           "and the positions of all the atoms are requested at every step");
  keys.add("atoms","GROUPA","First list of atoms");
  keys.add("atoms","GROUPB","Second list of atoms (if empty, N*(N-1)/2 pairs in GROUPA are counted)");
}

CoordinationBase::CoordinationBase(const ActionOptions&ao):
  PLUMED_COLVAR_INIT(ao),
  pbc(true),
  serial(false),
  invalidateList(true),
  firsttime(true) {

  parseFlag("SERIAL",serial);

  std::vector<AtomNumber> ga_lista,gb_lista;
  parseAtomList("GROUPA",ga_lista);
  parseAtomList("GROUPB",gb_lista);

  bool nopbc=!pbc;
  parseFlag("NOPBC",nopbc);
  pbc=!nopbc;

// pair stuff
  bool dopair=false;
  parseFlag("PAIR",dopair);

// neighbor list stuff
  bool doneigh_classic=false;
  double nl_cut=0.0;
  int nl_st=0;
  parseFlag("NLIST",doneigh_classic);
  bool doneighcells=false;
  parseFlag("NLISTCELLS",doneighcells);
  //temporary message
  plumed_assert(!(doneighcells && doneigh_classic)) << "Please activate only one of the two version of the NL";
  plumed_assert(!(doneighcells && dopair)) << "Pair is not compatible with the CELLS implementation of the NL";
  bool doneigh=doneighcells||doneigh_classic;
  if(doneigh) {
    parse("NL_CUTOFF",nl_cut);
    if(nl_cut<=0.0) {
      error("NL_CUTOFF should be explicitly specified and positive");
    }
    parse("NL_STRIDE",nl_st);
    if(nl_st==0) {
      // without NL_STRIDE the list is updated when an atom moved more than half the skin
      useSkin=true;
      nl_st=std::numeric_limits<int>::max();
    } else if(nl_st<0) {
      error("NL_STRIDE should be positive");
    }
  }

  addValueWithDerivatives();
  setNotPeriodic();
  // PAIR without GROUPB is ignored, as it always was
  if(doneigh || (dopair && gb_lista.size()>0)) {
    if(gb_lista.size()>0) {
      if(doneigh) {
        nl=Tools::make_unique<NeighborList>(ga_lista,gb_lista,serial,dopair,pbc,getPbc(),comm,nl_cut,nl_st,doneighcells);
      } else {
        nl=Tools::make_unique<NeighborList>(ga_lista,gb_lista,serial,dopair,pbc,getPbc(),comm);
      }
    } else {
      nl=Tools::make_unique<NeighborList>(ga_lista,serial,pbc,getPbc(),comm,nl_cut,nl_st,doneighcells);
    }
    requestAtoms(nl->getFullAtomList());
  } else {
    // without a neighbor list the pairs are taken from the groups, and the list of the pairs is not stored
    std::vector<AtomNumber> all(ga_lista);
    all.insert(all.end(),gb_lista.begin(),gb_lista.end());
    const unsigned na=ga_lista.size();
    const unsigned nb=gb_lista.size();
    if(nb==0) {
      singleGroup=true;
      nrows=ncols=na;
      rowBase=colBase=0;
      rowFirst=true;
    } else {
      // the rows are the larger group: the blocks of rows are what the threads share
      rowFirst=(na>nb);
      nrows=rowFirst?na:nb;
      ncols=rowFirst?nb:na;
      rowBase=rowFirst?0:na;
      colBase=rowFirst?na:0;
    }
    // Blocks of rows with at least 512 pairs, with the contributions of the blocks to the columns
    // (blockColumns) limited to 2^20 vectors. The blocks depend only on the size of the groups,
    // and are summed in order: the result does not depend on the number of threads.
    if(nrows>0 && ncols>0) {
      rowsPerBlock=std::max(16u,(512+ncols-1)/ncols);
      const std::size_t maxColumns=std::size_t(1)<<20;
      if(std::size_t((nrows+rowsPerBlock-1)/rowsPerBlock)*ncols>maxColumns) {
        rowsPerBlock=(std::size_t(nrows)*ncols+maxColumns-1)/maxColumns;
      }
      rowsPerBlock=std::min(rowsPerBlock,nrows);
    }
    // the pairs made of the same atom twice are discarded: look for them only if they can be there
    std::vector<AtomNumber> sa(ga_lista);
    std::sort(sa.begin(),sa.end());
    if(nb==0) {
      samePairsPossible=std::adjacent_find(sa.begin(),sa.end())!=sa.end();
    } else {
      std::vector<AtomNumber> sb(gb_lista);
      std::sort(sb.begin(),sb.end());
      std::vector<AtomNumber> common;
      std::set_intersection(sa.begin(),sa.end(),sb.begin(),sb.end(),std::back_inserter(common));
      samePairsPossible=!common.empty();
    }
    requestAtoms(all);
  }

  log.printf("  between two groups of %u and %u atoms\n",static_cast<unsigned>(ga_lista.size()),static_cast<unsigned>(gb_lista.size()));
  log.printf("  first group:\n");
  for(unsigned int i=0; i<ga_lista.size(); ++i) {
    if ( (i+1) % 25 == 0 ) {
      log.printf("  \n");
    }
    log.printf("  %d", ga_lista[i].serial());
  }
  log.printf("  \n  second group:\n");
  for(unsigned int i=0; i<gb_lista.size(); ++i) {
    if ( (i+1) % 25 == 0 ) {
      log.printf("  \n");
    }
    log.printf("  %d", gb_lista[i].serial());
  }
  log.printf("  \n");
  if(pbc) {
    log.printf("  using periodic boundary conditions\n");
  } else {
    log.printf("  without periodic boundary conditions\n");
  }
  if(dopair) {
    log.printf("  with PAIR option\n");
  }
  if(doneigh) {
    log.printf("  using neighbor lists with\n");
    if(useSkin) {
      log.printf("  cutoff %f, updated when an atom moves by more than half the skin (NL_CUTOFF minus the cutoff of the interactions)\n",nl_cut);
    } else {
      log.printf("  update every %d steps and cutoff %f\n",nl_st,nl_cut);
    }
  }
}

CoordinationBase::~CoordinationBase() {
// destructor required to delete forward declared class
}

void CoordinationBase::prepare() {
  if(nl && nl->getStride()>0 && !neighborCutoffChecked) {
    // the cutoff of the interactions is known only now, after the constructor of the derived class
    const double cut2=pairCutoff2();
    if(std::isfinite(cut2)) {
      const double cutoff=std::sqrt(cut2);
      const double skin=nl->distance()-cutoff;
      if(!(skin>0.0)) {
        error("NL_CUTOFF should be larger than the cutoff of the interactions ("+std::to_string(cutoff)+")");
      }
      if(useSkin) {
        nl->setSkin(skin);
        log.printf("  the skin of the neighbor list is %f\n",skin);
      }
    } else if(useSkin) {
      error("without NL_STRIDE the neighbor list is updated when an atom moves by more than half the skin, "
            "NL_CUTOFF minus the cutoff of the interactions: this needs a cutoff (e.g. D_MAX in the switching function)");
    }
    neighborCutoffChecked=true;
  }
  if(nl) {
    std::tie(firsttime,invalidateList) =nl->prepare(this,firsttime, invalidateList).get();
  }
}

double CoordinationBase::pairCutoff2() const {
  return std::numeric_limits<double>::infinity();
}

bool CoordinationBase::requestedAtomsChange() const {
  return nl && nl->getStride()>0 && !useSkin;
}

double CoordinationBase::pairing(double,double&,unsigned,unsigned)const {
  plumed_merror("actions derived from CoordinationBase should define either calculate, with calculatePairs, or pairing");
}

namespace {
/// The interaction defined by the virtual function pairing
struct VirtualPair {
  const CoordinationBase* action;
  double compute(const double d2,const unsigned first,const unsigned second,double& dfunc) const {
    return action->pairing(d2,dfunc,first,second);
  }
};
}

// calculator
void CoordinationBase::calculate() {
  calculatePairs(VirtualPair{this});
}

void CoordinationBase::sumAndSetDerivatives() {
  comm.Sum(&mpiDeriv[0][0],3*mpiDeriv.size());
  const unsigned n=mpiDeriv.size();
  // all the threads or one, see OpenMP.h
  const unsigned nt=OpenMP::getGoodNumThreads(mpiDeriv);
  OpenMP::parallelFor(n,nt,[&](unsigned i) {
    setAtomsDerivatives(i,mpiDeriv[i]);
  });
}

}
}
