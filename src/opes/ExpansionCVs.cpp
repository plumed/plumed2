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

#include <map>
#include <set>

namespace PLMD {
namespace opes {

ExpansionStates ExpansionStates::select(const std::vector<unsigned>& index) const {
  ExpansionStates selected;
  selected.size=index.size();
  const std::size_t npar=size>0?par.size()/size:0;
  selected.par.resize(npar*selected.size);
  for(std::size_t p=0; p<npar; p++) {
    for(unsigned k=0; k<selected.size; k++) {
      selected.par[p*selected.size+k]=par[p*size+index[k]];
    }
  }
  return selected;
}

void ExpansionCVs::registerKeywords(Keywords& keys) {
  Action::registerKeywords(keys);
  ActionWithValue::registerKeywords(keys);
  ActionWithArguments::registerKeywords(keys);
  ActionWithValue::useCustomisableComponents(keys);
  keys.add("compulsory","TEMP","-1","temperature. If not specified tries to get it from MD engine");
  keys.addInputKeyword("compulsory","ARG","scalar","the labels of the scalar values that are input to this action");
}

ExpansionCVs::ExpansionCVs(const ActionOptions&ao)
  : Action(ao)
  , ActionWithValue(ao)
  , ActionWithArguments(ao)
  , isReady_(false) {
//set kbt_
  const double kB=getKBoltzmann();
  kbt_=getkBT();
  log.printf("  temperature = %g, beta = %g\n",kbt_/kB,1./kbt_);

//set components
  plumed_massert( getNumberOfArguments()!=0, "you must specify the underlying CV");
  period_.resize(getNumberOfArguments(),0.);
  for(unsigned j=0; j<getNumberOfArguments(); j++) {
    std::string name_j=getPntrToArgument(j)->getName();
    ActionWithValue::addComponentWithDerivatives(name_j);
    getPntrToComponent(j)->resizeDerivatives(1);
    if(getPntrToArgument(j)->isPeriodic()) { //it should not be necessary, but why not
      std::string min,max;
      getPntrToArgument(j)->getDomain(min,max);
      getPntrToComponent(j)->setDomain(min,max);
      double min_val,max_val;
      getPntrToArgument(j)->getDomain(min_val,max_val);
      period_[j]=max_val-min_val;
    } else {
      getPntrToComponent(j)->setNotPeriodic();
    }
  }
  plumed_massert(getNumberOfArguments()==getNumberOfComponents(),"Expansion CVs have same number of arguments and components");
}

std::string ExpansionCVs::getOutputComponentDescription( const std::string& cname, const Keywords& keys ) const {
  return "the value of the argument named " + cname;
}

void ExpansionCVs::calculate() {
  for(unsigned j=0; j<getNumberOfArguments(); j++) {
    getPntrToComponent(j)->set(getArgument(j)); //components are equal to arguments
    getPntrToComponent(j)->addDerivative(0,1.); //the derivative of the identity is 1
  }
}

void ExpansionCVs::apply() {
  for(unsigned j=0; j<getNumberOfArguments(); j++) {
    std::vector<double> force_j(1);
    if(getPntrToComponent(j)->applyForce(force_j)) { //a bias is applied?
      getPntrToArgument(j)->addForce(force_j[0]);  //just tell it to the CV!
    }
  }
}

void ExpansionCVs::setReady() {
  plumed_massert(!isReady_,"initialization should not be called twice");
  plumed_massert(states_.size>0,"an ECV must have at least one state");
  isReady_=true;
}

void ExpansionCVs::calculateDerivatives(const double*,std::vector<double>&) const {
  plumed_merror(getName()+" does not support the neighbor list");
}

void ExpansionCVs::calculateMaxGain(const double*,const std::vector<double>& der,const std::vector<double>& skin,const unsigned m,std::vector<double>& gain) const {
  const unsigned size=states_.size;
  gain.assign(size,0.);
  for(std::size_t j=0; j<getNumberOfArguments(); j++) {
    const double* der_j=&der[j*size];
    for(unsigned k=0; k<size; k++) {
      gain[k]+=std::abs(der_j[k]-der_j[m])*skin[j];
    }
  }
}

std::vector<std::string> ExpansionCVs::makeLabels(const std::vector<std::vector<double>>& lambdas,const bool old_labels) {
  auto labelsWithPrecision=[&lambdas](const int precision) {
    std::vector<std::string> labels(lambdas[0].size());
    for(unsigned k=0; k<labels.size(); k++) {
      std::ostringstream subs;
      subs.precision(precision);
      subs<<lambdas[0][k];
      for(unsigned j=1; j<lambdas.size(); j++) {
        subs<<"_"<<lambdas[j][k];
      }
      labels[k]=subs.str();
    }
    return labels;
  };
  int precision=6;
  if(old_labels) {
    return labelsWithPrecision(precision);
  }
  //6 digits are usually enough, but not for close values of a large lambda, e.g. for umbrellas on the ENERGY.
  //The labels are used at restart, thus they should be unique
  auto countDistinct=[](const std::vector<std::string>& labels) {
    return std::set<std::string>(labels.begin(),labels.end()).size();
  };
  const int max_precision=std::numeric_limits<double>::max_digits10;
  const std::size_t distinct=countDistinct(labelsWithPrecision(max_precision)); //fewer than the states if some lambdas are equal
  while(precision<max_precision && countDistinct(labelsWithPrecision(precision))<distinct) {
    precision++;
  }
  return uniqueLabels(labelsWithPrecision(precision));
}

std::vector<std::string> ExpansionCVs::uniqueLabels(std::vector<std::string> labels) {
  std::map<std::string,unsigned> count;
  for(auto& label : labels) {
    const unsigned c=++count[label];
    if(c>1) {
      label+="("+std::to_string(c)+")";
    }
  }
  return labels;
}

void ExpansionCVs::checkLambdas(const std::vector<std::string>& lambdas) const {
  //checking only lambdas[0] is hopefully enough
  const unsigned found=1+std::count(lambdas[0].begin(),lambdas[0].end(),'_');
  plumed_massert(found==getNumberOfArguments(),"this should not happen, "+std::to_string(getNumberOfArguments())+" CVs are used in "+getName()+", not "+std::to_string(found));
  const std::vector<std::string> myLambdas=getLambdas();
  plumed_massert(myLambdas.size()==lambdas.size(),"RESTART - mismatch in number of "+getName());
  //the old labels can be repeated only in a STATE file, and there it is safe because the states are read in order
  plumed_massert(myLambdas==lambdas || getLambdas(true)==lambdas,"RESTART - mismatch in lambda values of "+getName());
}

//following methods are meant to be used only in case of linear expansions
std::vector<double> ExpansionCVs::getSteps(double lambda_min,double lambda_max,const unsigned lambda_steps,const std::string& msg,const bool geom_spacing, const double shift) const {
  plumed_massert(!(lambda_min==lambda_max && lambda_steps>1),"cannot have multiple "+msg+"_STEPS if "+msg+"_MIN=="+msg+"_MAX");
  std::vector<double> lambda(lambda_steps);
  if(lambda_steps==1) {
    lambda[0]=(lambda_min+lambda_max)/2.;
    log.printf(" +++ WARNING +++ using one single %s as target = %g\n",msg.c_str(),lambda[0]);
  } else {
    if(geom_spacing) { //geometric spacing
      //this way lambda[k]/lambda[k+1] is constant
      lambda_min+=shift;
      lambda_max+=shift;
      plumed_massert(lambda_min>0,"cannot use GEOM_SPACING when "+msg+"_MIN is not greater than zero");
      plumed_massert(lambda_max>0,"cannot use GEOM_SPACING when "+msg+"_MAX is not greater than zero");
      const double log_lambda_min=std::log(lambda_min);
      const double log_lambda_max=std::log(lambda_max);
      for(unsigned k=0; k<lambda.size(); k++) {
        lambda[k]=std::exp(log_lambda_min+k*(log_lambda_max-log_lambda_min)/(lambda_steps-1))-shift;
      }
    } else //linear spacing
      for(unsigned k=0; k<lambda.size(); k++) {
        lambda[k]=lambda_min+k*(lambda_max-lambda_min)/(lambda_steps-1);
      }
  }
  return lambda;
}

unsigned ExpansionCVs::estimateNumSteps(const double left_side,const double right_side,const std::vector<double>& obs,const std::string& msg) const {
  //for linear expansions only, it uses effective sample size (Neff) to estimate the grid spacing
  if(left_side==0 && right_side==0) {
    log.printf(" +++ WARNING +++ %s_MIN and %s_MAX are equal to %s, using single step\n",msg.c_str(),msg.c_str(),msg.c_str());
    return 1;
  }
  auto get_neff_HWHM=[](const double side,const std::vector<double>& observ) { //HWHM = half width at half maximum. neff is in general not symmetric
    //func: Neff/N-0.5 is a function between -0.5 and 0.5
    auto func=[](const double delta,const std::vector<double>& samples) {
      double sum_w=0;
      double sum_w2=0;
      //we could avoid recomputing safe_shift every time, but here speed is not a concern
      const double safe_shift=delta<0?*std::max_element(samples.begin(),samples.end()):*std::min_element(samples.begin(),samples.end());
      for(unsigned t=0; t<samples.size(); t++) {
        const double w=std::exp(-delta*(samples[t]-safe_shift)); //robust to overflow
        sum_w+=w;
        sum_w2+=w*w;
      }
      return sum_w*sum_w/sum_w2/samples.size()-0.5;
    };
    //here we find the root of func using the regula falsi (false position) method
    //but any method would be OK, not much precision is needed. src/tools/RootFindingBase.h looked complicated
    const double tolerance=1e-4; //seems to be a good default
    double a=0; //default is right side case
    double func_a=0.5;
    double b=side;
    double func_b=func(side,observ);
    if(func_b>=0) {
      return 0.0;  //no zero is present!
    }
    if(b<0) { //left side case
      std::swap(a,b);
      std::swap(func_a,func_b);
    }
    double c=a;
    double func_c=func_a;
    while(std::abs(func_c)>tolerance) {
      if(func_a*func_c>0) {
        a=c;
        func_a=func_c;
      } else {
        b=c;
        func_b=func_c;
      }
      c=(a*func_b-b*func_a)/(func_b-func_a);
      func_c=func(c,observ); //func is evaluated only here, it might be expensive
    }
    return std::abs(c);
  };

//estimation
  double left_HWHM=0;
  if(left_side!=0) {
    left_HWHM=get_neff_HWHM(left_side,obs);
  }
  double right_HWHM=0;
  if(right_side!=0) {
    right_HWHM=get_neff_HWHM(right_side,obs);
  }
  if(left_HWHM==0) {
    right_HWHM*=2;
    if(left_side==0) {
      log.printf(" --- %s_MIN is equal to %s\n",msg.c_str(),msg.c_str());
    } else {
      log.printf(" +++ WARNING +++ %s_MIN is very close to %s\n",msg.c_str(),msg.c_str());
    }
  }
  if(right_HWHM==0) {
    left_HWHM*=2;
    if(right_side==0) {
      log.printf(" --- %s_MAX is equal to %s\n",msg.c_str(),msg.c_str());
    } else {
      log.printf(" +++ WARNING +++ %s_MAX is very close to %s\n",msg.c_str(),msg.c_str());
    }
  }
  const double grid_spacing=left_HWHM+right_HWHM;
  log.printf("   estimated %s spacing = %g\n",msg.c_str(),grid_spacing);
  unsigned steps=std::ceil(std::abs(right_side-left_side)/grid_spacing);
  if(steps<2 || grid_spacing==0) {
    log.printf(" +++ WARNING +++ %s range is very narrow, using %s_MIN and %s_MAX as only steps\n",msg.c_str(),msg.c_str(),msg.c_str());
    steps=2;
  }
  return steps;
}

}
}
