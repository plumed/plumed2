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
#include "core/ActionRegister.h"
#include "core/ActionWithArguments.h"
#include "core/ActionWithValue.h"
#include "core/Value.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

//+PLUMEDOC MCOLVAR SMOOTH_EXTREMUM
/*
Calculate a smooth minimum or maximum of a set of values.

Multicolvar shortcuts use this action to implement their `ALT_MIN`, `MIN` and
`MAX` options. `FORM` selects the formula and `BETA` sets its smoothing parameter.

\par Examples

Calculate the smooth maximum of three input values.

\plumedfile
v: CONSTANT VALUES=1,2,3
m: SMOOTH_EXTREMUM ARG=v FORM=MAX BETA=0.1
PRINT ARG=m
\endplumedfile

*/
//+ENDPLUMEDOC

namespace PLMD {
namespace multicolvar {

// Internal reduction used by the multicolvar shortcuts. Store the shifted
// exponentials once, for both the value and the propagation of forces.
class SmoothExtremum : public ActionWithValue, public ActionWithArguments {
  bool reciprocal_=false;
  double beta_=0.0;
  double scale_=0.0;
  double sum_=0.0;
  std::vector<double> terms_;
public:
  static void registerKeywords(Keywords& keys);
  explicit SmoothExtremum(const ActionOptions& options);
  unsigned getNumberOfDerivatives() override {
    return 0;
  }
  void calculate() override;
  void apply() override;
};

PLUMED_REGISTER_ACTION(SmoothExtremum,"SMOOTH_EXTREMUM")

void SmoothExtremum::registerKeywords(Keywords& keys) {
  Action::registerKeywords(keys);
  ActionWithValue::registerKeywords(keys);
  ActionWithArguments::registerKeywords(keys);
  keys.addInputKeyword("compulsory","ARG","scalar/vector/matrix","the input values");
  keys.add("compulsory","FORM","the smooth extremum formula (ALT_MIN, MIN or MAX)");
  keys.add("compulsory","BETA","the beta parameter of the smooth extremum");
  keys.setValueDescription("scalar","the smooth extremum of the input");
}

SmoothExtremum::SmoothExtremum(const ActionOptions& options):
  Action(options),
  ActionWithValue(options),
  ActionWithArguments(options) {
  if(getNumberOfArguments()!=1) {
    error("the smooth extremum needs one argument");
  }
  std::string form;
  parse("FORM",form);
  parse("BETA",beta_);
  reciprocal_=form=="MIN";
  if(!reciprocal_ && form!="ALT_MIN" && form!="MAX") {
    error("FORM must be ALT_MIN, MIN or MAX");
  }
  scale_=form=="ALT_MIN" ? -beta_ : 1.0/beta_;
  addValue();
  setNotPeriodic();
  checkRead();
}

void SmoothExtremum::calculate() {
  const Value* argument=getPntrToArgument(0);
  const auto size=argument->getNumberOfValues();
  terms_.resize(size);
  double shift=-std::numeric_limits<double>::infinity();
  sum_=0.0;
  if(reciprocal_) {
    for(std::size_t i=0; i<size; ++i) {
      const double x=argument->get(i);
      if(x==0.0) {
        setValue(0.0);
        return;
      }
      terms_[i]=beta_/x;
      shift=std::max(shift,terms_[i]);
    }
  } else {
    for(std::size_t i=0; i<size; ++i) {
      terms_[i]=scale_*argument->get(i);
      shift=std::max(shift,terms_[i]);
    }
  }
  if(std::isfinite(shift)) {
    for(double& term : terms_) {
      term=std::exp(term-shift);
      sum_+=term;
    }
  }
  const double logSum=std::isfinite(shift) ? shift+std::log(sum_) : shift;
  setValue(reciprocal_ ? beta_/logSum : logSum/scale_);
}

void SmoothExtremum::apply() {
  const Value* output=getPntrToComponent(0);
  if(!output->forcesWereAdded() || sum_==0.0) {
    return;
  }
  Value* argument=getPntrToArgument(0);
  const double prefactor=output->getForce(0)/sum_;
  const auto addForce=[&](std::size_t i) {
    double force=prefactor*terms_[i];
    if(reciprocal_ && force!=0.0) {
      const double ratio=output->get()/argument->get(i);
      force*=ratio*ratio;
    }
    argument->addForce(i,force);
  };
  if(argument->getRank()==2 && !argument->hasDerivatives()) {
    // Implicit zero matrix entries are fixed and have no input force.
    for(std::size_t row=0; row<argument->getShape()[0]; ++row) {
      for(std::size_t col=0; col<argument->getRowLength(row); ++col) {
        addForce(row*argument->getShape()[1]+argument->getRowIndex(row,col));
      }
    }
  } else {
    for(std::size_t i=0; i<terms_.size(); ++i) {
      addForce(i);
    }
  }
}

}
}
