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
#include "LinearExpansion.h"

namespace PLMD {
namespace opes {

void LinearExpansion::registerKeywords(Keywords& keys) {
  ExpansionCVs::registerKeywords(keys);
}

LinearExpansion::LinearExpansion(const ActionOptions&ao)
  : Action(ao)
  , ExpansionCVs(ao) {
  period_.assign(getNumberOfArguments(),0.); //Delta u is not periodic, even if the CV is
}

void LinearExpansion::calculateDeltaU(const ExpansionStates& states,const unsigned begin,const unsigned end,const double* cv,double* deltaU) const {
  std::fill(deltaU+begin,deltaU+end,0.);
  for(std::size_t j=0; j<getNumberOfArguments(); j++) {
    const double* slope=&states.par[j*states.size];
    const double cv_j=cv[j];
    for(unsigned k=begin; k<end; k++) {
      deltaU[k]+=slope[k]*cv_j;
    }
  }
}

void LinearExpansion::addForces(const ExpansionStates& states,const unsigned begin,const unsigned end,const double*,const double* weight,double* force) const {
  for(std::size_t j=0; j<getNumberOfArguments(); j++) {
    const double* slope=&states.par[j*states.size];
    double sum=0;
    #pragma omp simd reduction(+:sum)
    for(unsigned k=begin; k<end; k++) {
      sum+=weight[k]*slope[k];
    }
    force[j]-=sum;
  }
}

void LinearExpansion::calculateDerivatives(const double*,std::vector<double>& der) const {
  der=states_.par;
}

}
}
