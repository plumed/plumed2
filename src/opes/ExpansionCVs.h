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
#ifndef __PLUMED_opes_ExpansionCVs_h
#define __PLUMED_opes_ExpansionCVs_h

#include "core/ActionWithValue.h"
#include "core/ActionWithArguments.h"

namespace PLMD {
namespace opes {

/*
The states of an expansion, one for each Delta u_k. They all have the same number of parameters,
stored in contiguous arrays: parameter p of state k is par[p*size+k]
*/
struct ExpansionStates {
  unsigned size=0;
  std::vector<double> par;
/// Only the states with the given indexes
  ExpansionStates select(const std::vector<unsigned>&) const;
};

/*
\ingroup INHERIT
This is the abstract base class to use for implementing expansion CVs (ECVs).
ECVs should be used together with the OPESexpanded action.
They take as argument regular CVs, and output them as components without modification.

An ECV is a flat list of states, and for each of them it gives a single number, Delta u_k, that can depend on
all its arguments. The OPESexpanded action combines the states of different ECVs.
Most ECVs do not need to inherit directly from this class, see LinearExpansion and UmbrellasExpansion.
*/

class ExpansionCVs:
  public ActionWithValue,
  public ActionWithArguments {
protected:
  bool isReady_; //true only after initECVs
  double kbt_;
  ExpansionStates states_; //all of them, always in the same order as getLambdas(). The size should be set as soon as it is known
  std::vector<double> period_; //of the arguments, zero if not periodic

/// To be called once, when states_ is set
  void setReady();
/// Labels of the states, given the lambdas of each argument (lambdas[j][k]). They are unique, apart from the old ones, see getLambdas()
  static std::vector<std::string> makeLabels(const std::vector<std::vector<double>>& lambdas,const bool old_labels);
/// Add a number to the labels that are repeated, e.g. for umbrellas with same center but different sigma
  static std::vector<std::string> uniqueLabels(std::vector<std::string>);
/// Check that the lambdas read from file are those of this ECV. The old labels are also accepted
  void checkLambdas(const std::vector<std::string>&) const;

//methods useful for linear expansions
  std::vector<double> getSteps(double,double,const unsigned,const std::string&,const bool,const double) const;
  unsigned estimateNumSteps(const double,const double,const std::vector<double>&,const std::string&) const;

public:
  explicit ExpansionCVs(const ActionOptions&);
  virtual ~ExpansionCVs() {};
  std::string getOutputComponentDescription( const std::string& cname, const Keywords& keys ) const override ;
  void apply() override;
  void calculate() override;
  static void registerKeywords(Keywords&);
  inline unsigned getNumberOfDerivatives() override {
    return 1;
  };

  inline double getKbT() const {
    return kbt_;
  };
  inline double getPeriod(const unsigned j) const {
    return period_[j];
  };
  inline const ExpansionStates& getStates() const {
    plumed_massert(isReady_,"cannot access the states before ECV isReady");
    return states_;
  };

/// Zero if it is not known yet, because it is chosen automatically
  inline unsigned getNumStates() const {
    return states_.size;
  };

//The following methods evaluate the ECVs for the given states, from begin to end, that can be all of them or a selection.
//They do not store anything, thus can be called by multiple threads, and for any value of the arguments cv
/// deltaU[k] = Delta u_k(cv)
  virtual void calculateDeltaU(const ExpansionStates&,const unsigned begin,const unsigned end,const double* cv,double* deltaU) const = 0;
/// force[j] -= sum_k weight[k] * d Delta u_k / d cv_j
  virtual void addForces(const ExpansionStates&,const unsigned begin,const unsigned end,const double* cv,const double* weight,double* force) const = 0;

//The initial guess for the DeltaFs is Delta u at the first observation. It is limited by BARRIER, which is about the total bias, thus
//it applies to the sum of all the ECVs with hasBarrier(), and must be the same for all of them. The other ECVs are not limited, e.g.
//in case of multiple temperatures the initial DeltaFs contain an energy offset, that can be very large but gives no force
  virtual bool hasBarrier() const {
    return false;
  };
/// In kbt units, infinity if not set
  virtual double getBarrier() const {
    return std::numeric_limits<double>::infinity();
  };

//Methods for the neighbor list of OPESexpanded. If hasNlist() is false, all the states are always used
  virtual bool hasNlist() const {
    return false;
  };
/// der[j*size+k] = d Delta u_k / d cv_j, for all the states
  virtual void calculateDerivatives(const double* cv,std::vector<double>& der) const;
/// gain[k] >= how much Delta u_m - Delta u_k can increase when each cv_j changes by less than skin[j]. Here for linear expansions
  virtual void calculateMaxGain(const double* cv,const std::vector<double>& der,const std::vector<double>& skin,const unsigned m,std::vector<double>& gain) const;

//Initialization
/// The labels of the states. The old ones are those in the files written before v2.12, with only 6 digits, thus they can be repeated
  virtual std::vector<std::string> getLambdas(const bool old_labels=false) const = 0;
  virtual void initECVs_observ(const std::vector<double>&,const unsigned,const unsigned) = 0; //arg: all the observed CVs, the total numer of CVs, the first CV index referring to this ECV
  virtual void initECVs_restart(const std::vector<std::string>&) = 0; //arg: the lambdas read from DeltaF_name relative to this ECV
};

}
}

#endif

