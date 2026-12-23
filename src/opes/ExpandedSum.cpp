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
#include "ExpandedSum.h"

#include "tools/Communicator.h"
#include "tools/OpenMP.h"

namespace PLMD {
namespace opes {

ExpandedSum::ExpandedSum()
  : ncv_(0)
  , NumOMP_(1)
  , comm_(nullptr)
  , nlist_on_(false)
  , nlist_outdated_(true)
  , nlist_skip_(false)
  , nlist_skipped_steps_(0)
  , nlist_cutoff_(0) {
}

void ExpandedSum::setup(const std::vector<const ExpansionCVs*>& ecvs,const bool use_nlist,const unsigned NumOMP,Communicator* comm) {
  ecvs_=ecvs;
  nlist_on_=use_nlist;
  NumOMP_=NumOMP;
  comm_=comm;
  ncv_=0;
  first_cv_.clear();
  for(const ExpansionCVs* ecv : ecvs_) {
    first_cv_.push_back(ncv_);
    ncv_+=ecv->getNumberOfArguments();
  }
}

void ExpandedSum::init() {
  const unsigned num_ecvs=ecvs_.size();
  all_.states.resize(num_ecvs);
  deltaU_.resize(num_ecvs);
  std::size_t size=1;
  double sum_sizes=0;
  for(unsigned l=0; l<num_ecvs; l++) {
    all_.states[l]=ecvs_[l]->getStates();
    deltaU_[l].resize(all_.states[l].size);
    size*=all_.states[l].size;
    plumed_massert(size<=static_cast<std::size_t>(std::numeric_limits<int>::max()),"the combination of all the ECVs gives too many DeltaFs");
    sum_sizes+=all_.states[l].size;
  }
  all_.size=size;
  all_.deltaF.assign(size,0.);
  diff_.resize(size);
  partial_.resize(NumOMP_);
  for(Partial& partial : partial_) {
    partial.force.resize(ncv_);
    partial.weight.resize(num_ecvs);
    partial.k.resize(num_ecvs);
  }

  nlist_cutoff_=std::log(sum_sizes/nlist_tolerance);
  ecv_nlist_.resize(num_ecvs);
  nlist_.states.resize(num_ecvs);
  bool any_nlist=false;
  for(unsigned l=0; l<num_ecvs; l++) {
    if(ecvs_[l]->hasNlist()) {
      any_nlist=true;
    } else {
      nlist_.states[l]=all_.states[l];
      ecv_nlist_[l].index.resize(all_.states[l].size);
      for(unsigned k=0; k<all_.states[l].size; k++) {
        ecv_nlist_[l].index[k]=k;
      }
    }
  }
  nlist_on_=(nlist_on_ && any_nlist);
  nlist_outdated_=true;
}

void ExpandedSum::setDeltaF(const std::vector<double>& deltaF) {
  plumed_assert(deltaF.size()==all_.size);
  all_.deltaF=deltaF;
  nlist_outdated_=true;
}

inline double ExpandedSum::softplus(const double x) {
  if(x>0) {
    return x>negligible?x:x+std::log1p(std::exp(-x));
  } else {
    return x<-negligible?0.:std::log1p(std::exp(x));
  }
}

double ExpandedSum::getLogSumIncrement(const double log_weight) {
  return softplus(log_weight);
}

inline unsigned ExpandedSum::getNumRanks(const unsigned size) const {
  if(comm_==nullptr) {
    return 1;
  }
  return std::max(1u,std::min(static_cast<unsigned>(comm_->Get_size()),size/min_states_per_worker));
}

inline unsigned ExpandedSum::getNumThreads(const unsigned size) const {
//all the threads or one, never some of them: it could slow down the MD code, see OpenMP::getGoodNumThreads
  return size/min_states_per_worker>=NumOMP_?NumOMP_:1;
}

template<class F>
inline void ExpandedSum::loopOverBlocks(const Combination& comb,const unsigned begin,const unsigned end,std::vector<unsigned>& k_others,const F& func) const {
  const unsigned last=ecvs_.size()-1;
  const unsigned n_last=comb.states[last].size;
//states of the other ECVs for the first block
  unsigned block=begin/n_last;
  for(unsigned l=last,b=block; l>0; l--) {
    k_others[l-1]=b%comb.states[l-1].size;
    b/=comb.states[l-1].size;
  }
  for(unsigned i=begin; i<end; block++) {
    const unsigned k=i-block*n_last;
    const unsigned n=std::min(n_last-k,end-i);
    double shift=0;
    for(unsigned l=0; l<last; l++) {
      shift+=deltaU_[l][k_others[l]];
    }
    func(i,k,n,shift,k_others);
    i+=n;
    for(unsigned l=last; l>0; l--) {
      if(++k_others[l-1]<comb.states[l-1].size) {
        break;
      }
      k_others[l-1]=0;
    }
  }
}

void ExpandedSum::calculateDeltaU(const Combination& comb,const double* cvs,const unsigned begin,const unsigned end) {
  if(ecvs_.size()==1) { //it might be only a part of the states
    ecvs_[0]->calculateDeltaU(comb.states[0],begin,end,cvs,deltaU_[0].data());
  } else {
    for(unsigned l=0; l<ecvs_.size(); l++) {
      ecvs_[l]->calculateDeltaU(comb.states[l],0,comb.states[l].size,&cvs[first_cv_[l]],deltaU_[l].data());
    }
  }
}

void ExpandedSum::calculatePartial(const Combination& comb,const double* cvs,const unsigned begin,const unsigned end,const bool with_force,Partial& partial) {
  const unsigned last=ecvs_.size()-1;
  if(last==0) { //with more ECVs it is done only once, before splitting the sum
    calculateDeltaU(comb,cvs,begin,end);
  }
  const double* deltaU=deltaU_[last].data();
  double max=-std::numeric_limits<double>::max();
  loopOverBlocks(comb,begin,end,partial.k,[&](const unsigned i,const unsigned k,const unsigned n,const double shift,const std::vector<unsigned>&) {
    const double* deltaF_i=&comb.deltaF[i];
    const double* deltaU_k=&deltaU[k];
    double* diff_i=&diff_[i];
    double max_i=-std::numeric_limits<double>::max();
    #pragma omp simd reduction(max:max_i)
    for(unsigned q=0; q<n; q++) {
      diff_i[q]=deltaF_i[q]-shift-deltaU_k[q];
      max_i=diff_i[q]>max_i?diff_i[q]:max_i;
    }
    max=std::max(max,max_i);
  });

  if(last==0) { //only its own part, the others are done by other threads
    partial.weight[0].resize(all_.size);
    std::fill(partial.weight[0].begin()+begin,partial.weight[0].begin()+end,0.);
  } else {
    for(unsigned l=0; l<=last; l++) {
      partial.weight[l].assign(comb.states[l].size,0.);
    }
  }
  double* weight_last=partial.weight[last].data();
  double sum=0;
  loopOverBlocks(comb,begin,end,partial.k,[&](const unsigned i,const unsigned k,const unsigned n,const double,const std::vector<unsigned>& k_others) {
    double sum_i=0;
    for(unsigned q=0; q<n; q++) {
      const double arg=diff_[i+q]-max;
      if(arg>-negligible) {
        const double add=std::exp(arg);
        sum_i+=add;
        weight_last[k+q]+=add;
      }
    }
    sum+=sum_i;
    for(unsigned l=0; l<last; l++) {
      partial.weight[l][k_others[l]]+=sum_i;
    }
  });
  partial.max=max;
  partial.sum=sum;

  if(with_force) {
    std::fill(partial.force.begin(),partial.force.end(),0.);
    if(last==0) {
      ecvs_[0]->addForces(comb.states[0],begin,end,cvs,weight_last,partial.force.data());
    } else {
      for(unsigned l=0; l<=last; l++) {
        ecvs_[l]->addForces(comb.states[l],0,comb.states[l].size,&cvs[first_cv_[l]],partial.weight[l].data(),&partial.force[first_cv_[l]]);
      }
    }
  }
}

double ExpandedSum::calculate(const Combination& comb,const double* cvs,double* force) {
  if(ecvs_.size()>1) {
    calculateDeltaU(comb,cvs,0,0);
  }
  const bool with_force=(force!=nullptr);
//split over MPI processes
  const unsigned NumRanks=getNumRanks(comb.size);
  unsigned begin=0;
  unsigned end=comb.size;
  if(NumRanks>1) {
    const std::size_t rank=std::min(static_cast<unsigned>(comm_->Get_rank()),NumRanks);
    begin=(comb.size*rank)/NumRanks;
    end=(comb.size*std::min(rank+1,static_cast<std::size_t>(NumRanks)))/NumRanks;
  }
//split over threads. They are combined always in the same order, so that all the MPI processes get the same result
  const unsigned nt=getNumThreads(end-begin);
  if(nt==1) {
    calculatePartial(comb,cvs,begin,end,with_force,partial_[0]);
  } else {
    #pragma omp parallel for num_threads(nt) schedule(static,1)
    for(unsigned t=0; t<nt; t++) {
      const std::size_t size=end-begin;
      calculatePartial(comb,cvs,begin+(size*t)/nt,begin+(size*(t+1))/nt,with_force,partial_[t]);
    }
  }
  auto merge=[&](const double max_b,const double sum_b,const double* force_b,double& max_a,double& sum_a,double* force_a) {
    if(max_b>max_a) {
      const double scale=std::exp(max_a-max_b);
      sum_a=sum_a*scale+sum_b;
      for(unsigned j=0; with_force && j<ncv_; j++) {
        force_a[j]=force_a[j]*scale+force_b[j];
      }
      max_a=max_b;
    } else {
      const double scale=std::exp(max_b-max_a);
      sum_a+=sum_b*scale;
      for(unsigned j=0; with_force && j<ncv_; j++) {
        force_a[j]+=force_b[j]*scale;
      }
    }
  };
  Partial& total=partial_[0];
  for(unsigned t=1; t<nt; t++) {
    merge(partial_[t].max,partial_[t].sum,partial_[t].force.data(),total.max,total.sum,total.force.data());
  }
  if(NumRanks>1) {
    const std::size_t size=2+(with_force?ncv_:0);
    std::vector<double> my_part(size);
    my_part[0]=total.max;
    my_part[1]=total.sum;
    std::copy(total.force.begin(),total.force.begin()+(size-2),my_part.begin()+2);
    mpi_buffer_.resize(size*comm_->Get_size());
    comm_->Allgather(my_part,mpi_buffer_);
    total.max=-std::numeric_limits<double>::max();
    total.sum=0;
    std::fill(total.force.begin(),total.force.end(),0.);
    for(unsigned r=0; r<NumRanks; r++) {
      const double* part=&mpi_buffer_[r*size];
      merge(part[0],part[1],part+2,total.max,total.sum,total.force.data());
    }
  }
  for(unsigned j=0; with_force && j<ncv_; j++) {
    force[j]=total.force[j]/total.sum;
  }
  return total.max+std::log(total.sum/all_.size);
}

double ExpandedSum::calculate(const std::vector<double>& cvs) {
  return calculate(all_,cvs.data(),nullptr);
}

double ExpandedSum::calculate(const std::vector<double>& cvs,std::vector<double>& force) {
  if(!nlist_on_) {
    return calculate(all_,cvs.data(),force.data());
  }
  nlist_cvs_=cvs;
  if(getNumRanks(all_.size)>1) {
//the CVs might differ by a rounding error between MPI processes, but the list must be the same, or they would not split the sum in
//the same way, and wait for each other forever
    comm_->Bcast(nlist_cvs_,0);
  }
  checkNlist(nlist_cvs_.data());
  return calculate(nlist_skip_?all_:nlist_,nlist_cvs_.data(),force.data());
}

void ExpandedSum::setInitialGuess(const double* cvs,const double barrier) {
//only positive Delta u are limited. Umbrellas are never negative, but ECV_CUSTOM can be, e.g. if it contains an energy offset
  calculateDeltaU(all_,cvs,0,all_.size);
  const unsigned last=ecvs_.size()-1;
  const bool last_limited=ecvs_[last]->hasBarrier();
  loopOverBlocks(all_,0,all_.size,partial_[0].k,[&](const unsigned i,const unsigned k,const unsigned n,const double,const std::vector<unsigned>& k_others) {
    double limited=0;
    double unlimited=0;
    for(unsigned l=0; l<last; l++) {
      const double deltaU=deltaU_[l][k_others[l]];
      if(ecvs_[l]->hasBarrier()) {
        limited+=std::max(deltaU,0.);
        unlimited+=std::min(deltaU,0.);
      } else {
        unlimited+=deltaU;
      }
    }
    for(unsigned q=0; q<n; q++) {
      const double deltaU=deltaU_[last][k+q];
      if(last_limited) {
        all_.deltaF[i+q]=unlimited+std::min(deltaU,0.)+std::min(barrier,limited+std::max(deltaU,0.));
      } else {
        all_.deltaF[i+q]=unlimited+deltaU+std::min(barrier,limited);
      }
    }
  });
  nlist_outdated_=true;
}

void ExpandedSum::addSamples(const std::vector<double>& cvs,const std::vector<double>& log_weight) {
  const unsigned NumRanks=getNumRanks(all_.size);
  auto getBegin=[&](const std::size_t r) -> unsigned {
    return (all_.size*std::min(r,static_cast<std::size_t>(NumRanks)))/NumRanks;
  };
  const unsigned rank=NumRanks>1?comm_->Get_rank():0;
  const unsigned begin=getBegin(rank);
  const std::size_t size=getBegin(rank+1)-begin;
  const unsigned nt=getNumThreads(size);
  for(std::size_t s=0; s<log_weight.size(); s++) {
    const double* cvs_s=&cvs[s*ncv_];
    const double log_w=log_weight[s];
    const double increment=softplus(log_w);
    if(ecvs_.size()>1) {
      calculateDeltaU(all_,cvs_s,0,0);
    }
    auto update=[&](const unsigned t_begin,const unsigned t_end,std::vector<unsigned>& k_others) {
      if(ecvs_.size()==1) {
        calculateDeltaU(all_,cvs_s,t_begin,t_end);
      }
      const double* deltaU=deltaU_.back().data();
      loopOverBlocks(all_,t_begin,t_end,k_others,[&](const unsigned i,const unsigned k,const unsigned n,const double shift,const std::vector<unsigned>&) {
        double* deltaF_i=&all_.deltaF[i];
        for(unsigned q=0; q<n; q++) {
          deltaF_i[q]+=increment-softplus(deltaF_i[q]-shift-deltaU[k+q]+log_w);
        }
      });
    };
    if(nt==1) {
      update(begin,begin+size,partial_[0].k);
    } else {
      #pragma omp parallel for num_threads(nt) schedule(static,1)
      for(unsigned t=0; t<nt; t++) {
        update(begin+(size*t)/nt,begin+(size*(t+1))/nt,partial_[t].k);
      }
    }
  }
  if(NumRanks>1) {
    std::vector<int> count(comm_->Get_size());
    std::vector<int> displ(comm_->Get_size());
    for(unsigned r=0; r<count.size(); r++) {
      displ[r]=getBegin(r);
      count[r]=getBegin(r+1)-getBegin(r);
    }
    const std::vector<double> my_deltaF(all_.deltaF.begin()+begin,all_.deltaF.begin()+begin+size);
    comm_->Allgatherv(my_deltaF,all_.deltaF,count.data(),displ.data());
  }
  nlist_outdated_=true;
}

void ExpandedSum::checkNlist(const double* cvs) {
  if(nlist_outdated_ || (nlist_skip_ && ++nlist_skipped_steps_>=nlist_retry_steps)) {
    for(unsigned l=0; l<ecvs_.size(); l++) {
      if(ecvs_[l]->hasNlist()) {
        buildEcvNlist(l,&cvs[first_cv_[l]]);
      }
    }
    nlist_outdated_=false;
    nlist_skipped_steps_=0;
    combineEcvNlists();
    return;
  }
  if(nlist_skip_) {
    return;
  }
  bool changed=false;
  for(unsigned l=0; l<ecvs_.size(); l++) {
    if(!ecvs_[l]->hasNlist()) {
      continue;
    }
    const double* cvs_l=&cvs[first_cv_[l]];
    for(unsigned j=0; j<ecv_nlist_[l].center.size(); j++) {
      double displacement=cvs_l[j]-ecv_nlist_[l].center[j];
      const double period=ecvs_[l]->getPeriod(j);
      if(period>0) {
        displacement-=period*std::nearbyint(displacement/period);
      }
      if(!(std::abs(displacement)<ecv_nlist_[l].skin[j])) {
        buildEcvNlist(l,cvs_l);
        changed=true;
        break;
      }
    }
  }
  if(changed) {
    combineEcvNlists();
  }
}

void ExpandedSum::buildEcvNlist(const unsigned l,const double* cvs) {
//the states are i=(b*n+k)*n_after+a, and for each combination of b and a we compare the n states of this ECV
  const unsigned n=all_.states[l].size;
  const unsigned ncv=ecvs_[l]->getNumberOfArguments();
  unsigned n_after=1;
  for(unsigned ll=l+1; ll<ecvs_.size(); ll++) {
    n_after*=all_.states[ll].size;
  }
  const std::size_t n_before=all_.size/n/n_after;
  EcvNlist& list=ecv_nlist_[l];
  list.center.assign(cvs,cvs+ncv);

  std::vector<double>& deltaU=deltaU_[l];
  ecvs_[l]->calculateDeltaU(all_.states[l],0,n,cvs,deltaU.data());
  std::vector<double> der;
  ecvs_[l]->calculateDerivatives(cvs,der);

//find the largest contribution for each combination
  std::vector<double> max(n_before*n_after,-std::numeric_limits<double>::max());
  std::vector<unsigned> k_max(n_before*n_after,0);
  for(std::size_t b=0; b<n_before; b++) {
    double* max_b=&max[b*n_after];
    unsigned* k_max_b=&k_max[b*n_after];
    for(unsigned k=0; k<n; k++) {
      const double* deltaF_k=&all_.deltaF[(b*n+k)*n_after];
      for(unsigned a=0; a<n_after; a++) {
        const double diff=deltaF_k[a]-deltaU[k];
        if(diff>max_b[a]) {
          max_b[a]=diff;
          k_max_b[a]=k;
        }
      }
    }
  }

//set the skin such that it is about the typical fluctuation of the CVs in a single state: if all states are Gaussians in the CVs with
//the same width, the farthest ones that contribute are at sqrt(2*cutoff) widths from the center
  std::vector<double> max_slope(ncv,0.); //difference of the derivative, between states that contribute
  std::vector<double> min_slope(ncv,std::numeric_limits<double>::max()); //in case only one contributes
  for(std::size_t b=0; b<n_before; b++) {
    for(unsigned k=0; k<n; k++) {
      const double* deltaF_k=&all_.deltaF[(b*n+k)*n_after];
      for(unsigned a=0; a<n_after; a++) {
        const bool contributes=(deltaF_k[a]-deltaU[k]>=max[b*n_after+a]-nlist_cutoff_);
        if(contributes || a==0) {
          const unsigned m=k_max[b*n_after+a];
          for(unsigned j=0; j<ncv; j++) {
            const double slope=std::abs(der[j*n+k]-der[j*n+m]);
            if(contributes) {
              max_slope[j]=std::max(max_slope[j],slope);
            }
            if(slope>0) {
              min_slope[j]=std::min(min_slope[j],slope);
            }
          }
        }
      }
    }
  }
  list.skin.resize(ncv);
  for(unsigned j=0; j<ncv; j++) {
    if(max_slope[j]==0) {
      max_slope[j]=min_slope[j]<std::numeric_limits<double>::max()?min_slope[j]:1e-100; //all states are the same for this CV
    }
    list.skin[j]=std::sqrt(2*nlist_cutoff_/ncv)/max_slope[j];
  }

//select the states that might contribute when the CVs are within the skin
  std::vector<char> selected(n,0);
  std::vector<std::vector<double>> gain(n); //only few of them are needed
  for(std::size_t b=0; b<n_before; b++) {
    for(unsigned a=0; a<n_after; a++) {
      const unsigned m=k_max[b*n_after+a];
      if(gain[m].size()==0) {
        ecvs_[l]->calculateMaxGain(cvs,der,list.skin,m,gain[m]);
      }
    }
    for(unsigned k=0; k<n; k++) {
      if(selected[k]) {
        continue;
      }
      const double* deltaF_k=&all_.deltaF[(b*n+k)*n_after];
      for(unsigned a=0; a<n_after; a++) {
        const std::size_t ba=b*n_after+a;
        if(deltaF_k[a]-deltaU[k]+gain[k_max[ba]][k]>=max[ba]-nlist_cutoff_) {
          selected[k]=1;
          break;
        }
      }
    }
  }
  list.index.clear();
  for(unsigned k=0; k<n; k++) {
    if(selected[k]) {
      list.index.push_back(k);
    }
  }
  nlist_.states[l]=all_.states[l].select(list.index);
}

void ExpandedSum::combineEcvNlists() {
  std::size_t size=1;
  for(const EcvNlist& list : ecv_nlist_) {
    size*=list.index.size();
  }
  nlist_skip_=(size==0 || size>all_.size/2); //zero only if a CV is not finite
  if(nlist_skip_) {
    return;
  }
  nlist_.size=size;
  nlist_.deltaF.resize(size);
  const unsigned last=ecvs_.size()-1;
  const std::vector<unsigned>& index_last=ecv_nlist_[last].index;
  std::vector<unsigned> k_others(ecvs_.size(),0);
  for(unsigned i=0; i<size;) {
    std::size_t first=0;
    for(unsigned l=0; l<last; l++) {
      first=first*all_.states[l].size+ecv_nlist_[l].index[k_others[l]];
    }
    first*=all_.states[last].size;
    for(const unsigned k : index_last) {
      nlist_.deltaF[i++]=all_.deltaF[first+k];
    }
    for(unsigned l=last; l>0; l--) {
      if(++k_others[l-1]<ecv_nlist_[l-1].index.size()) {
        break;
      }
      k_others[l-1]=0;
    }
  }
}

}
}
