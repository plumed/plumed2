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
#ifndef __PLUMED_opes_LinearExpansion_h
#define __PLUMED_opes_LinearExpansion_h

#include "ExpansionCVs.h"

namespace PLMD {
namespace opes {

/*
\ingroup INHERIT
Base class for the ECVs that are linear in their arguments, Delta u_k = sum_j a_kj cv_j
The parameters of the states are the slopes, a_kj = states_.par[j*size+k]
*/

class LinearExpansion:
  public ExpansionCVs {
public:
  explicit LinearExpansion(const ActionOptions&);
  static void registerKeywords(Keywords&);
  void calculateDeltaU(const ExpansionStates&,const unsigned,const unsigned,const double*,double*) const override;
  void addForces(const ExpansionStates&,const unsigned,const unsigned,const double*,const double*,double*) const override;
  bool hasNlist() const override {
    return true;
  };
  void calculateDerivatives(const double*,std::vector<double>&) const override;
};

}
}

#endif

