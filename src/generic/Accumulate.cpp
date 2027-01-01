/* +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
   Copyright (c) 2016-2026 The plumed team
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
#include "core/ActionWithValue.h"
#include "core/ActionWithArguments.h"
#include "core/ActionPilot.h"
#include "core/ActionRegister.h"
#include "core/PlumedMain.h"
#include "core/ActionSet.h"
#include "tools/LogWeights.h"

//+PLUMEDOC GRIDCALC ACCUMULATE
/*
Sum the elements of this value over the course of the trajectory.

With `LOGWEIGHTS`, the reported sum uses weights relative to the largest
log weight seen since the last reset. The sum can decrease when a new
maximum changes this scale. To obtain a weighted average, divide by the
output of an accumulation of the weights with the same `LOGWEIGHTS`,
`STRIDE` and `CLEAR` and the same update window.

\par Examples

*/
//+ENDPLUMEDOC

namespace PLMD {
namespace generic {

class Accumulate :
  public ActionWithValue,
  public ActionWithArguments,
  public ActionPilot,
  public AccumulationLogScale {
private:
  bool clearnextstep;
  unsigned clearstride;
public:
  static void registerKeywords( Keywords& keys );
  Accumulate( const ActionOptions& );
  unsigned getNumberOfDerivatives();
  bool calculateOnUpdate() override {
    return false;
  }
  bool calculateConstantValues( const bool& have_atoms ) override {
    return false;
  }
  void calculate() override {}
  void apply() override {}
  void update() override ;
};

PLUMED_REGISTER_ACTION(Accumulate,"ACCUMULATE")

void Accumulate::registerKeywords( Keywords& keys ) {
  Action::registerKeywords( keys );
  ActionWithValue::registerKeywords( keys );
  ActionWithArguments::registerKeywords( keys );
  ActionPilot::registerKeywords( keys );
  keys.use("ARG");
  keys.add("optional","LOGWEIGHTS","scale the accumulated sum relative to the maximum of this log weight");
  keys.use("UPDATE_FROM");
  keys.use("UPDATE_UNTIL");
  keys.add("compulsory","STRIDE","1","the frequency with which the data should be collected and added to the quantity being averaged");
  keys.add("compulsory","CLEAR","0","the frequency with which to clear all the accumulated data.  The default value "
           "of 0 implies that all the data will be used and that the grid will never be cleared");
  keys.setValueDescription("a sum calculated from the time series of the input quantity");
}

Accumulate::Accumulate( const ActionOptions& ao ):
  Action(ao),
  ActionWithValue(ao),
  ActionWithArguments(ao),
  ActionPilot(ao),
  clearnextstep(true) {
  if( getNumberOfArguments()!=1 ) {
    error("there should only be one argument to this action");
  }
  if( !getPntrToArgument(0)->hasDerivatives() && getPntrToArgument(0)->getRank()!=0 ) {
    error("input to the accumulate action should be a scalar or a grid");
  }

  std::vector<Value*> weights;
  parseArgumentList("LOGWEIGHTS",weights);
  if( weights.size()>1 ) {
    error("LOGWEIGHTS takes one nonperiodic scalar");
  }
  if( !weights.empty() ) {
    if( weights[0]->getRank()!=0 || weights[0]->isPeriodic() ) {
      error("LOGWEIGHTS takes one nonperiodic scalar");
    }
    requestArguments({getPntrToArgument(0),weights[0]});
  }
  parse("CLEAR",clearstride);
  if( clearstride>0 ) {
    if( clearstride%getStride()!=0 ) {
      error("CLEAR parameter must be a multiple of STRIDE");
    }
    log.printf("  clearing average every %u steps \n",clearstride);
  }
  std::vector<unsigned> shape( getPntrToArgument(0)->getShape() );
  addValueWithDerivatives( shape );
  setNotPeriodic();
  if( getPntrToArgument(0)->isPeriodic() ) {
    error("you cannot accumulate a periodic quantity");
  }
}

unsigned Accumulate::getNumberOfDerivatives() {
  if( getPntrToArgument(0)->getRank()>0 ) {
    return getPntrToArgument(0)->getNumberOfGridDerivatives();
  }
  return getPntrToArgument(0)->getNumberOfDerivatives();
}

void Accumulate::update() {
  if( clearnextstep ) {
    if( getPntrToComponent(0)->getNumberOfValues()!=getPntrToArgument(0)->getNumberOfValues() ) {
      getPntrToComponent(0)->setShape( getPntrToArgument(0)->getShape() );
    }
    clearnextstep=false;
    logScale=getNumberOfArguments()==2 ? logZeroWeight() : 0.0;
    getPntrToComponent(0)->set(0,0.0);
    getPntrToComponent(0)->clearDerivatives(true);
  }
  if( getStep()==0 ) {
    return;
  }

  double rescale=1.0, weight=1.0;
  if( getNumberOfArguments()==2 ) {
    const double current=getArgument(1);
    if( std::isinf(current) && current<0.0 ) {
      weight=0.0;
    } else {
      if( !std::isfinite(current) ) {
        error("LOGWEIGHTS must be finite or negative infinity");
      }
      if( current>logScale ) {
        rescale=logWeightRescaleFactor(logScale,current);
        logScale=current;
      }
      weight=std::exp(current-logScale);
    }
  }

  Value* myarg=getPntrToArgument(0);
  Value* myout=getPntrToComponent(0);
  if( weight>0.0 ) {
    if( myarg->getRank()>0 ) {
      unsigned nvals=myarg->getNumberOfValues(), nder=myarg->getNumberOfGridDerivatives();
      for(unsigned i=0; i<nvals; ++i) {
        myout->set(i,rescale*myout->get(i)+weight*myarg->get(i));
        for(unsigned j=0; j<nder; ++j) {
          myout->setGridDerivatives(i,j,rescale*myout->getGridDerivative(i,j)+weight*myarg->getGridDerivative(i,j));
        }
      }
    } else {
      myout->set(rescale*myout->get()+weight*myarg->get());
    }
  }

  // Clear if required
  if( clearstride>0 && getStep()%clearstride==0 ) {
    clearnextstep=true;
  }
}

}
}
