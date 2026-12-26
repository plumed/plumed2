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
#ifndef __PLUMED_opes_UmbrellasExpansion_h
#define __PLUMED_opes_UmbrellasExpansion_h

#include "ExpansionCVs.h"

namespace PLMD {
namespace opes {

/*
\ingroup INHERIT
Base class for the ECVs made of parabolic umbrellas, Delta u_k = sum_j ((cv_j-center_kj)/sigma_kj)^2/2
The parameters of the states are the centers, states_.par[j*size+k], followed by the inverse of the sigmas,
states_.par[(ncv+j)*size+k]. The unbiased state of ADD_P0 is the first one, and has zero inverse sigma.
*/

class UmbrellasExpansion:
  public ExpansionCVs {
private:
  double barrier_;
  bool add_P0_;
  bool lower_only_;
/// Add the label of the unbiased state, if ADD_P0
  std::vector<std::string> addLabelP0(std::vector<std::string>) const;
/// Distance from the center in units of sigma, zero if it should not contribute. PBC might be present
  template<bool periodic> inline double distance(const unsigned j,const double cv_j,const double center,const double inv_sigma) const;
  template<bool periodic> void addDeltaU(const ExpansionStates&,const std::size_t,const unsigned,const unsigned,const double,double*) const;
  template<bool periodic> double sumForces(const ExpansionStates&,const std::size_t,const unsigned,const unsigned,const double,const double*) const;

protected:
  std::vector<std::vector<double>> centers_; //centers_[cv][umbrella]
  void setUmbrellas(const std::vector<std::vector<double>>& sigmas); //centers_ must be already set
  void printUmbrellasInfo(const std::string& more_info=""); //to the log

public:
  explicit UmbrellasExpansion(const ActionOptions&);
  static void registerKeywords(Keywords&);
  void calculateDeltaU(const ExpansionStates&,const unsigned,const unsigned,const double*,double*) const override;
  void addForces(const ExpansionStates&,const unsigned,const unsigned,const double*,const double*,double*) const override;
  bool hasBarrier() const override {
    return true;
  };
  double getBarrier() const override {
    return barrier_/kbt_;
  };
  bool hasNlist() const override;
  void calculateDerivatives(const double*,std::vector<double>&) const override;
  void calculateMaxGain(const double*,const std::vector<double>&,const std::vector<double>&,const unsigned,std::vector<double>&) const override;
  std::vector<std::string> getLambdas(const bool old_labels) const override;
  void initECVs_observ(const std::vector<double>&,const unsigned,const unsigned) override;
  void initECVs_restart(const std::vector<std::string>&) override;
};

}
}

#endif

