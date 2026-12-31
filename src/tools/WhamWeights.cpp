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
#include "WhamWeights.h"

namespace PLMD {

bool calculateWhamWeights(const std::vector<double>& biases, unsigned replicas,
                          double temperature, unsigned maxIterations, double tolerance,
                          std::vector<double>& weights) {
  const std::size_t frames=biases.size()/replicas;
  if(frames==0) {
    weights.clear();
    return true;
  }
  std::vector<double> reference(biases.begin(),biases.begin()+replicas);
  for(std::size_t frame=1; frame<frames; ++frame) {
    for(unsigned replica=0; replica<replicas; ++replica) {
      reference[replica]=std::min(reference[replica],biases[frame*replicas+replica]);
    }
  }

  std::vector<double> logBias(biases.size());
  for(std::size_t frame=0; frame<frames; ++frame) {
    for(unsigned replica=0; replica<replicas; ++replica) {
      const auto i=frame*replicas+replica;
      logBias[i]=(reference[replica]-biases[i])/temperature;
    }
  }

  std::vector<double> logZ(replicas,0.0), nextLogZ(replicas), logWeights(frames);
  for(unsigned iteration=0; iteration<maxIterations; ++iteration) {
    double largestWeight=logZeroWeight();
    for(std::size_t frame=0; frame<frames; ++frame) {
      double logDenominator=logZeroWeight();
      for(unsigned replica=0; replica<replicas; ++replica) {
        logDenominator=logAddExp(logDenominator,logBias[frame*replicas+replica]-logZ[replica]);
      }
      logWeights[frame]=-logDenominator;
      largestWeight=std::max(largestWeight,logWeights[frame]);
    }
    // A common scale on the frame weights cancels in the replica normalization.
    std::fill(nextLogZ.begin(),nextLogZ.end(),logZeroWeight());
    for(std::size_t frame=0; frame<frames; ++frame) {
      for(unsigned replica=0; replica<replicas; ++replica) {
        const double term=(logWeights[frame]-largestWeight)+logBias[frame*replicas+replica];
        nextLogZ[replica]=logAddExp(nextLogZ[replica],term);
      }
    }
    double logNorm=logZeroWeight();
    for(double value : nextLogZ) {
      logNorm=logAddExp(logNorm,value);
    }
    double change=0.0;
    for(unsigned replica=0; replica<replicas; ++replica) {
      nextLogZ[replica]-=logNorm;
      const double delta=nextLogZ[replica]-logZ[replica];
      change+=delta*delta;
    }
    logZ.swap(nextLogZ);
    if(change<tolerance) {
      double sum=0.0;
      weights.resize(frames);
      for(std::size_t frame=0; frame<frames; ++frame) {
        weights[frame]=std::exp(logWeights[frame]-largestWeight);
        sum+=weights[frame];
      }
      for(double& weight : weights) {
        weight/=sum;
      }
      return true;
    }
  }
  return false;
}

}
