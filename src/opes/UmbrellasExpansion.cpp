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
#include "UmbrellasExpansion.h"

namespace PLMD {
namespace opes {

void UmbrellasExpansion::registerKeywords(Keywords& keys) {
  ExpansionCVs::registerKeywords(keys);
  keys.add("optional","BARRIER","a guess of the free energy barrier to be overcome (better to stay higher than lower)");
  keys.addFlag("ADD_P0",false,"add the unbiased Boltzmann distribution to the target distribution, to make sure to sample it");
  keys.addFlag("LOWER_HALF_ONLY",false,"use only the lower half of each umbrella potentials");
}

UmbrellasExpansion::UmbrellasExpansion(const ActionOptions&ao)
  : Action(ao)
  , ExpansionCVs(ao)
  , barrier_(std::numeric_limits<double>::infinity())
  , add_P0_(false)
  , lower_only_(false) {
  parseFlag("ADD_P0",add_P0_);
  parse("BARRIER",barrier_);
  parseFlag("LOWER_HALF_ONLY",lower_only_);
}

void UmbrellasExpansion::setUmbrellas(const std::vector<std::vector<double>>& sigmas) {
  const unsigned ncv=getNumberOfArguments();
  const unsigned P0=add_P0_?1:0;
  states_.size=centers_[0].size()+P0;
  states_.par.assign(2*ncv*states_.size,0.);
  for(unsigned j=0; j<ncv; j++) {
    for(unsigned kk=0; kk<centers_[j].size(); kk++) {
      states_.par[j*states_.size+P0+kk]=centers_[j][kk];
      states_.par[(ncv+j)*states_.size+P0+kk]=1./sigmas[j][kk];
    }
  }
}

void UmbrellasExpansion::printUmbrellasInfo(const std::string& more_info) {
  log.printf("  total number of umbrellas = %lu\n",centers_[0].size());
  log.printf("%s",more_info.c_str());
  if(barrier_!=std::numeric_limits<double>::infinity()) {
    log.printf("  guess for free energy BARRIER = %g\n",barrier_);
  }
  if(add_P0_) {
    log.printf(" -- ADD_P0: the target includes also the unbiased probability itself\n");
  }
  if(lower_only_) {
    log.printf(" -- LOWER_HALF_ONLY: the ECVs are set to zero for values of the CV above the respective center\n");
  }
}

template<bool periodic>
inline double UmbrellasExpansion::distance(const unsigned j,const double cv_j,const double center,const double inv_sigma) const {
  double diff=cv_j-center;
  if(periodic) {
    diff-=period_[j]*std::nearbyint(diff/period_[j]); //no branches, see also OPES_METAD
  }
  return diff*inv_sigma;
}

template<bool periodic>
void UmbrellasExpansion::addDeltaU(const ExpansionStates& states,const unsigned j,const unsigned begin,const unsigned end,const double cv_j,double* deltaU) const {
  const double* center=&states.par[j*states.size];
  const double* inv_sigma=&states.par[(getNumberOfArguments()+j)*states.size];
  if(lower_only_) {
    for(unsigned k=begin; k<end; k++) {
      const double dist=std::min(0.,distance<periodic>(j,cv_j,center[k],inv_sigma[k]));
      deltaU[k]+=0.5*dist*dist;
    }
  } else {
    for(unsigned k=begin; k<end; k++) {
      const double dist=distance<periodic>(j,cv_j,center[k],inv_sigma[k]);
      deltaU[k]+=0.5*dist*dist;
    }
  }
}

template<bool periodic>
double UmbrellasExpansion::sumForces(const ExpansionStates& states,const unsigned j,const unsigned begin,const unsigned end,const double cv_j,const double* weight) const {
  const double* center=&states.par[j*states.size];
  const double* inv_sigma=&states.par[(getNumberOfArguments()+j)*states.size];
  const double max_dist=lower_only_?0.:std::numeric_limits<double>::max();
  double sum=0;
  #pragma omp simd reduction(+:sum)
  for(unsigned k=begin; k<end; k++) {
    sum+=weight[k]*std::min(max_dist,distance<periodic>(j,cv_j,center[k],inv_sigma[k]))*inv_sigma[k];
  }
  return sum;
}

void UmbrellasExpansion::calculateDeltaU(const ExpansionStates& states,const unsigned begin,const unsigned end,const double* cv,double* deltaU) const {
  std::fill(deltaU+begin,deltaU+end,0.);
  for(unsigned j=0; j<getNumberOfArguments(); j++) {
    if(period_[j]>0) {
      addDeltaU<true>(states,j,begin,end,cv[j],deltaU);
    } else {
      addDeltaU<false>(states,j,begin,end,cv[j],deltaU);
    }
  }
}

void UmbrellasExpansion::addForces(const ExpansionStates& states,const unsigned begin,const unsigned end,const double* cv,const double* weight,double* force) const {
  for(unsigned j=0; j<getNumberOfArguments(); j++) {
    if(period_[j]>0) {
      force[j]-=sumForces<true>(states,j,begin,end,cv[j],weight);
    } else {
      force[j]-=sumForces<false>(states,j,begin,end,cv[j],weight);
    }
  }
}

void UmbrellasExpansion::getInitialGuess(const double* cv,double* deltaF) const {
  const unsigned size=getStates().size;
  std::fill(deltaF,deltaF+size,0.);
  std::vector<double> deltaU_j(size);
  for(unsigned j=0; j<getNumberOfArguments(); j++) {
    std::fill(deltaU_j.begin(),deltaU_j.end(),0.);
    if(period_[j]>0) {
      addDeltaU<true>(states_,j,0,size,cv[j],deltaU_j.data());
    } else {
      addDeltaU<false>(states_,j,0,size,cv[j],deltaU_j.data());
    }
    for(unsigned k=0; k<size; k++) {
      deltaF[k]+=std::min(barrier_/kbt_,deltaU_j[k]); //NB: the BARRIER is for each CV
    }
  }
}

bool UmbrellasExpansion::hasNlist() const {
  if(!lower_only_) {
    return true;
  }
  //with LOWER_HALF_ONLY and a periodic CV, Delta u has a jump at half a period from the center
  return std::all_of(period_.begin(),period_.end(),[](const double p) {
    return p==0;
  });
}

void UmbrellasExpansion::calculateDerivatives(const double* cv,std::vector<double>& der) const {
  const unsigned ncv=getNumberOfArguments();
  const unsigned size=states_.size;
  der.resize(ncv*size);
  for(unsigned j=0; j<ncv; j++) {
    for(unsigned k=0; k<size; k++) {
      const double inv_sigma=states_.par[(ncv+j)*size+k];
      double dist=period_[j]>0?distance<true>(j,cv[j],states_.par[j*size+k],inv_sigma):distance<false>(j,cv[j],states_.par[j*size+k],inv_sigma);
      if(lower_only_) {
        dist=std::min(0.,dist);
      }
      der[j*size+k]=dist*inv_sigma;
    }
  }
}

void UmbrellasExpansion::calculateMaxGain(const double*,const std::vector<double>& der,const std::vector<double>& skin,const unsigned m,std::vector<double>& gain) const {
  //if cv_j changes by t, the change of Delta u_k is der_k*t+t^2/2/sigma_k^2. There are two exceptions:
  // - with LOWER_HALF_ONLY it can be just der_k*t
  // - with PBC it can be less than this, if the distance from the center gets larger than half a period.
  //   Moving towards the center is still the worst case, thus Delta u_k cannot decrease more than |der_k*t|
  const unsigned ncv=getNumberOfArguments();
  const unsigned size=states_.size;
  gain.assign(size,0.);
  for(unsigned j=0; j<ncv; j++) {
    const double* der_j=&der[j*size];
    const double* inv_sigma=&states_.par[(ncv+j)*size];
    const double der_m=der_j[m];
    const double curv_m=inv_sigma[m]*inv_sigma[m];
    const double skin_j=skin[j];
    for(unsigned k=0; k<size; k++) {
      const double curv_k=inv_sigma[k]*inv_sigma[k];
      double gain_j=std::abs(der_j[k]-der_m)*skin_j+0.5*std::max(0.,curv_m-(lower_only_?0.:curv_k))*skin_j*skin_j;
      if(period_[j]>0 && std::abs(der_j[k])+skin_j*curv_k>0.5*period_[j]*curv_k) {
        gain_j=std::max(gain_j,(std::abs(der_j[k])+std::abs(der_m))*skin_j+0.5*curv_m*skin_j*skin_j);
      }
      gain[k]+=gain_j;
    }
  }
}

std::vector<std::string> UmbrellasExpansion::addLabelP0(std::vector<std::string> lambdas) const {
  if(add_P0_) {
    std::string label_P0("P0");
    for(unsigned j=1; j<getNumberOfArguments(); j++) {
      label_P0+="_P0";
    }
    lambdas.insert(lambdas.begin(),label_P0);
  }
  return lambdas;
}

std::vector<std::string> UmbrellasExpansion::getLambdas() const {
  //notice that sigmas are not considered!
  return addLabelP0(makeLabels(centers_));
}

void UmbrellasExpansion::initECVs_observ(const std::vector<double>&,const unsigned,const unsigned) {
  //this non-linear exansion never uses automatic initialization
  setReady();
  log.printf("  *%4u windows for %s\n",states_.size,getName().c_str());
}

void UmbrellasExpansion::initECVs_restart(const std::vector<std::string>& lambdas) {
  //a STATE file written before v2.12 can have repeated labels, but it is safe to use because the states are read in order
  if(lambdas!=addLabelP0(makeLabels(centers_,6))) {
    checkLambdas(lambdas);
  }
  setReady();
  log.printf("  *%4u windows for %s\n",states_.size,getName().c_str());
}

}
}
