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
#ifndef __PLUMED_tools_LogWeights_h
#define __PLUMED_tools_LogWeights_h

#include <algorithm>
#include <cmath>
#include <limits>

namespace PLMD {

/// Logarithm of a sum of two nonnegative terms supplied as logarithms.
double logAddExp(double first, double second);

inline double logZeroWeight() {
  return -std::numeric_limits<double>::infinity();
}

/// Scale kept by accumulators that retain sums relative to a running log weight.
class AccumulationLogScale {
protected:
  double logScale=0.0;

public:
  double unscaledSum(double sum) const {
    return logScale==0.0 || sum==0.0 ? sum : std::exp(logScale+std::log(sum));
  }
};

}
#endif
