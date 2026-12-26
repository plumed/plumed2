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
#ifndef __PLUMED_opes_ExpandedSum_h
#define __PLUMED_opes_ExpandedSum_h

#include <vector>

#include "ExpansionCVs.h"

namespace PLMD {

class Communicator;

namespace opes {

/*
The sum over all the states of an expanded ensemble, obtained by combining those of one or more ECVs:

  -beta*V = log( 1/N sum_i exp(DeltaF_i-Delta u_i) )      Delta u_i = sum_l Delta u^l_{k_l}

where i runs over all the combinations of the states k_l of each ECV l, with the last ECV as the fastest index.
The force on the CVs of an ECV depends only on the total weight of each of its states.

In this class everything is dimensionless, i.e. in units of kbt.

Neighbor list. The states of each ECV that cannot contribute are skipped. A state k of ECV l is skipped if, for all the
combinations of the states of the other ECVs, its contribution is less than exp(-cutoff) times that of another state of
ECV l. The other ECVs cancel out in this comparison, thus the list of an ECV depends only on its own CVs (and on the DeltaFs).
It holds until one of them moves more than a skin from its value when the list was built, or the DeltaFs are updated.
What is missing from the sum is always less than a fraction nlist_tolerance of the total.
*/

class ExpandedSum {
private:
// A note on indexes usage:
//  i -> all the states, combinations of those of each ECV
//  l -> ECVs
//  k -> states of a single ECV
//  j -> CVs
  static constexpr double nlist_tolerance=1e-10;
  static constexpr double negligible=40; //exp(-negligible) is below the double precision
  static constexpr unsigned min_states_per_worker=1000; //with less than this, more threads or MPI processes are slower than serial
  static constexpr unsigned nlist_retry_steps=500; //when the list is not used

  struct Combination {
    std::vector<ExpansionStates> states; //for each ECV
    unsigned size=0; //product of the number of states of each ECV
    std::vector<double> deltaF; //contiguous, for all the combinations
  };
  struct Partial { //contribution to the sum from some of the states
    double max=0; //the terms are scaled with exp(-max), to avoid over/underflow
    double sum=0;
    std::vector<double> force;
    std::vector<std::vector<double>> weight; //buffer, for each ECV
    std::vector<unsigned> k; //buffer
  };

  std::vector<const ExpansionCVs*> ecvs_;
  std::vector<unsigned> first_cv_; //of each ECV
  unsigned ncv_;
  Combination all_;

//parallelization
  unsigned NumOMP_;
  Communicator* comm_; //nullptr if serial

//buffers, to avoid allocations at every step
  std::vector<std::vector<double>> deltaU_; //for each ECV
  std::vector<double> diff_;
  std::vector<Partial> partial_;
  std::vector<double> mpi_buffer_;

//neighbor list
  bool nlist_on_;
  bool nlist_outdated_; //DeltaFs changed since last build
  bool nlist_skip_; //the list is not used until the next update or retry, because it would contain most of the states, or none
  unsigned nlist_skipped_steps_;
  double nlist_cutoff_;
  std::vector<double> nlist_cvs_;
  Combination nlist_;
  struct EcvNlist {
    std::vector<unsigned> index;
    std::vector<double> center;
    std::vector<double> skin;
  };
  std::vector<EcvNlist> ecv_nlist_;
  void checkNlist(const double* cvs);
  void buildEcvNlist(const unsigned l,const double* cvs);
  void combineEcvNlists();

  unsigned getNumRanks(const unsigned size) const;
  unsigned getNumThreads(const unsigned size) const;
/// Call func(i,k,n,shift,k_others) for all the blocks of n contiguous states from begin to end, where k is the first state of the
/// last ECV, shift is the Delta u of the other ECVs, and k_others their states
  template<class F> void loopOverBlocks(const Combination&,const unsigned begin,const unsigned end,std::vector<unsigned>& k_others,const F& func) const;
  void calculateDeltaU(const Combination&,const double* cvs,const unsigned begin,const unsigned end);
  void calculatePartial(const Combination&,const double* cvs,const unsigned begin,const unsigned end,const bool with_force,Partial&);
  double calculate(const Combination&,const double* cvs,double* force);
  static inline double softplus(const double); //log(1+exp(x)), robust to over/underflow

public:
  ExpandedSum();
/// The Communicator is that of the MPI processes of a single simulation, nullptr if serial
  void setup(const std::vector<const ExpansionCVs*>&,const bool use_nlist,const unsigned NumOMP,Communicator*);
/// To be called when all the ECVs are ready
  void init();
/// Total number of states
  unsigned getSize() const {
    return all_.size;
  };
  const std::vector<double>& getDeltaF() const {
    return all_.deltaF;
  };
  void setDeltaF(const std::vector<double>&);
/// Set DeltaF from the first observation. The barrier limits the total contribution of the ECVs with hasBarrier()
  void setInitialGuess(const double* cvs,const double barrier);
/// Update DeltaF with some samples. The cvs of sample s are cvs[s*ncv+j], and log_weight is relative to the sum of the weights of
/// the samples before it. Returns the change of the logarithm of the sum of the weights, for each sample
  static double getLogSumIncrement(const double log_weight);
  void addSamples(const std::vector<double>& cvs,const std::vector<double>& log_weight);
/// Returns -beta*V, and the forces on the CVs. It uses the neighbor list, if any
  double calculate(const std::vector<double>& cvs,std::vector<double>& force);
/// Returns -beta*V only, summing over all states
  double calculate(const std::vector<double>& cvs);
};

}
}

#endif

