/* +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
   Copyright (c) 2020-2021 of Michele Invernizzi.

   This file is part of the OPES plumed module.

   The OPES plumed module is free software: you can redistribute it and/or modify
   it under the terms of the GNU Lesser General Public License as published by
   the Free Software Foundation, either version 3 of the License, or
   (at your option) any later version.

   The OPES plumed module is distributed in the hope that it will be useful,
   but WITHOUT ANY WARRANTY; without even the implied warranty of
   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
   GNU Lesser General Public License for more details.

   You should have received a copy of the GNU Lesser General Public License
   along with plumed.  If not, see <http://www.gnu.org/licenses/>.
+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++ */
#include "ExpansionCVs.h"
#include "core/ActionRegister.h"

#include <algorithm>

namespace PLMD {
namespace opes {

//+PLUMEDOC OPES_EXPANSION_CV ECV_CUSTOM
/*
Use some given CVs as a set of expansion collective variables (ECVs).

This can be useful e.g. for quickly testing new ECVs, but from a performance point of view it is probably better to implement a new ECV class.

By default the ARGs are expeted to be energies, $\Delta U_i$, and are then multiplied by the inverse temperature $\beta$

$$
  \Delta u_i=\beta \Delta U_i\, .
$$

Use the DIMENSIONLESS flag to avoid this multiplication.

The flag ADD_P0 adds also the unbiased distribution to the target.
It is possible to specify a BARRIER as in [ECV_UMBRELLAS_LINE](ECV_UMBRELLAS_LINE.md), to avoid a too high initial bias.
If you do not set it, the initial guess for these ECVs is not limited, even if they are combined with umbrellas that have a BARRIER.

## Examples

```plumed
ene: ENERGY
t1: CUSTOM PERIODIC=NO ARG=ene FUNC=(300/500-1)*x
t2: CUSTOM PERIODIC=NO ARG=ene FUNC=(300/1000-1)*x
ecv: ECV_CUSTOM ARG=t1,t2 TEMP=300 ADD_P0
opes: OPES_EXPANDED ARG=ecv.* PACE=500
```

It is equivalent to the following:

```plumed
ene: ENERGY
ecv: ECV_MULTITHERMAL ARG=ene TEMP=300 TEMP_SET_ALL=300,500,1000
opes: OPES_EXPANDED ARG=ecv.* PACE=500
```

*/
//+ENDPLUMEDOC

class ECVcustom :
  public ExpansionCVs {
private:
  unsigned P0_contribution_;
  double barrier_;
  double beta0_;

public:
  explicit ECVcustom(const ActionOptions&);
  static void registerKeywords(Keywords& keys);
  void calculateDeltaU(const ExpansionStates&,const unsigned,const unsigned,const double*,double*) const override;
  void addForces(const ExpansionStates&,const unsigned,const unsigned,const double*,const double*,double*) const override;
  bool hasBarrier() const override { //the ARGs could be anything, so the initial DeltaFs are limited only if requested
    return barrier_!=std::numeric_limits<double>::infinity();
  };
  double getBarrier() const override {
    return barrier_*beta0_;
  };
  std::vector<std::string> getLambdas(const bool) const override;
  void initECVs_observ(const std::vector<double>&,const unsigned,const unsigned) override;
  void initECVs_restart(const std::vector<std::string>&) override;
};

PLUMED_REGISTER_ACTION(ECVcustom,"ECV_CUSTOM")

void ECVcustom::registerKeywords(Keywords& keys) {
  ExpansionCVs::registerKeywords(keys);
  keys.addInputKeyword("compulsory","ARG","scalar","the labels of the single ECVs. Delta U_i, in energy units");
  keys.addFlag("ADD_P0",false,"add the unbiased Boltzmann distribution to the target distribution, to make sure to sample it");
  keys.addFlag("DIMENSIONLESS",false,"consider ARG as dimensionless rather than an energy, thus do not multiply it by beta");
  keys.add("optional","BARRIER","a guess of the free energy barrier to be overcome (better to stay higher than lower). It limits the total initial bias, thus it must be the same for all the ECVs with a BARRIER used by the same OPES_EXPANDED");
}

ECVcustom::ECVcustom(const ActionOptions&ao)
  : Action(ao)
  , ExpansionCVs(ao)
  , beta0_(1./kbt_) {
//set beta0_
  bool dimensionless;
  parseFlag("DIMENSIONLESS",dimensionless);
  if(dimensionless) {
    beta0_=1;
  }

//set P0_contribution_
  bool add_P0=false;
  parseFlag("ADD_P0",add_P0);
  if(add_P0) {
    P0_contribution_=1;
  } else {
    P0_contribution_=0;
  }

//set barrier_
  barrier_=std::numeric_limits<double>::infinity();
  parse("BARRIER",barrier_);

  checkRead();

//set ECVs stuff
  states_.size=getNumberOfArguments()+P0_contribution_; //one for each ARG, no parameters are needed

//print some info
  if(dimensionless) {
    log.printf(" -- DIMENSIONLESS: the ARG is not multiplied by beta\n");
  }
  if(barrier_!=std::numeric_limits<double>::infinity()) {
    log.printf("  guess for free energy BARRIER = %g\n",barrier_);
    if(dimensionless) {
      log.printf("    also the BARRIER is considered to be DIMENSIONLESS\n");
    }
  }
  if(P0_contribution_==1) {
    log.printf(" -- ADD_P0: the target includes also the unbiased probability itself\n");
  }
}

//each state depends on a single ARG, and it does not support the neighbor list, thus the states are always all of them
void ECVcustom::calculateDeltaU(const ExpansionStates&,const unsigned begin,const unsigned end,const double* cv,double* deltaU) const {
  for(unsigned k=begin; k<end; k++) {
    deltaU[k]=k<P0_contribution_?0.:beta0_*cv[k-P0_contribution_];
  }
}

void ECVcustom::addForces(const ExpansionStates&,const unsigned begin,const unsigned end,const double*,const double* weight,double* force) const {
  for(unsigned k=std::max(begin,P0_contribution_); k<end; k++) {
    force[k-P0_contribution_]-=beta0_*weight[k];
  }
}

std::vector<std::string> ECVcustom::getLambdas(const bool) const { //always unique
  std::vector<std::string> lambdas(states_.size);
  if(P0_contribution_==1) {
    std::ostringstream subs;
    subs<<"P0";
    for(unsigned j=1; j<getNumberOfArguments(); j++) {
      subs<<"_P0";
    }
    lambdas[0]=subs.str();
  }
  //the lambdas are the ARG names, with '_' replaced, since it separates the lambdas of different CVs
  //the getLambdas method is const, so it complains if one tries to access a non-const pointer, hence the const_cast
  auto argName=[this](unsigned j) {
    std::string name=const_cast<ECVcustom *>(this)->getPntrToArgument(j)->getName();
    std::replace(name.begin(),name.end(),'_','-');
    return name;
  };
  for(unsigned k=P0_contribution_; k<states_.size; k++) {
    const unsigned kk=k-P0_contribution_;
    std::ostringstream subs;
    if(kk==0) {
      subs<<argName(kk);
    } else {
      subs<<"NaN";
    }
    for(unsigned j=1; j<getNumberOfArguments(); j++) {
      if(kk==j) {
        subs<<"_"<<argName(kk);
      } else {
        subs<<"_NaN";
      }
    }
    lambdas[k]=subs.str();
  }
  return lambdas;
}

void ECVcustom::initECVs_observ(const std::vector<double>&,const unsigned,const unsigned) {
  setReady();
  log.printf("  *%4u ECVs for %s\n",states_.size,getName().c_str());
}

void ECVcustom::initECVs_restart(const std::vector<std::string>& lambdas) {
  checkLambdas(lambdas);
  setReady();
  log.printf("  *%4u ECVs for %s\n",states_.size,getName().c_str());
}

}
}
