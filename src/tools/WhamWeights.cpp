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

  // Cache factors relative to a per-frame maximum and a reference set of
  // replica normalizations. Between refreshes both WHAM sums use linear
  // arithmetic, with just one scale per replica.
  std::vector<double> logZ(replicas,0.0), nextLogZ(replicas), logZref;
  std::vector<double> factors(biases.size()), frameMax(frames), denominator(frames);
  std::vector<double> scale(replicas), sums(replicas);
  for(unsigned iteration=0; iteration<maxIterations; ++iteration) {
    bool refresh=logZref.empty();
    for(unsigned replica=0; replica<replicas && !refresh; ++replica) {
      // A factor that underflows under this bounded change makes a
      // negligible contribution unless the whole replica sum is tiny.
      refresh=std::abs(logZ[replica]-logZref[replica])>100.0;
    }
    if(refresh) {
      logZref=logZ;
      for(std::size_t frame=0; frame<frames; ++frame) {
        const auto start=frame*replicas;
        double shift=logZeroWeight();
        for(unsigned replica=0; replica<replicas; ++replica) {
          const auto i=start+replica;
          factors[i]=(reference[replica]-biases[i])/temperature-logZref[replica];
          shift=std::max(shift,factors[i]);
        }
        frameMax[frame]=shift;
        for(unsigned replica=0; replica<replicas; ++replica) {
          const auto i=start+replica;
          factors[i]=std::exp(factors[i]-shift);
        }
      }
    }

    for(unsigned replica=0; replica<replicas; ++replica) {
      scale[replica]=std::exp(logZref[replica]-logZ[replica]);
    }
    std::fill(sums.begin(),sums.end(),0.0);
    for(std::size_t frame=0; frame<frames; ++frame) {
      const double* row=&factors[frame*replicas];
      double sum=0.0;
      for(unsigned replica=0; replica<replicas; ++replica) {
        sum+=row[replica]*scale[replica];
      }
      denominator[frame]=sum;
      const double inverse=1.0/sum;
      for(unsigned replica=0; replica<replicas; ++replica) {
        sums[replica]+=row[replica]*inverse;
      }
    }

    for(unsigned replica=0; replica<replicas; ++replica) {
      if(sums[replica]>1e-200) {
        nextLogZ[replica]=logZref[replica]+std::log(sums[replica]);
      } else {
        // With exceptionally poor overlap, recover a replica whose cached
        // linear factors could lose significant terms to underflow.
        nextLogZ[replica]=logZeroWeight();
        for(std::size_t frame=0; frame<frames; ++frame) {
          const double logBias=(reference[replica]-biases[frame*replicas+replica])/temperature;
          const double logTerm=logBias-frameMax[frame]-std::log(denominator[frame]);
          nextLogZ[replica]=logAddExp(nextLogZ[replica],logTerm);
        }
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
      weights.resize(frames);
      double largestWeight=logZeroWeight();
      for(std::size_t frame=0; frame<frames; ++frame) {
        weights[frame]=-frameMax[frame]-std::log(denominator[frame]);
        largestWeight=std::max(largestWeight,weights[frame]);
      }
      double sum=0.0;
      for(double& weight : weights) {
        weight=std::exp(weight-largestWeight);
        sum+=weight;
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
