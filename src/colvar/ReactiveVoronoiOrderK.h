/* +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
   Copyright (c) 2026 Reactive Voronoi contributors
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
#ifndef __PLUMED_colvar_ReactiveVoronoiOrderK_h
#define __PLUMED_colvar_ReactiveVoronoiOrderK_h

// PLUMED_HEADER_ONLY

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <vector>

namespace PLMD {
namespace colvar {

/// Fixed-size subset distribution for one assigned atom. Scores are in group
/// order, with each center in exactly one group. Reuse one workspace per thread.
/// Each unordered set I of k distinct centers has weight exp(sum_{i in I} s_i).
/// The partition function is the degree-k coefficient of the product of
/// (1 + t exp(s_i)). The graph stores only feasible truncated coefficients.
/// A sweep uses O(M min(k, M-k)) nodes for M centers and 0 < k < M.
/// Log is the reference. Bernoulli retries in log space on unsafe scaling.
class ReactiveVoronoiOrderK {
public:
  enum class Method { Log, Bernoulli };
  enum class Quantity { LogPartition, Pattern, Within, Between, Projection };

  /// Upstream derivatives for a single contraction of compatible outputs.
  struct Weights {
    double logPartition=0, pattern=0, within=0, between=0, projection=0;
  };

  struct Result {
    // Pattern is the probability of the requested counts (one if omitted).
    // For two independent draws, within counts distinct sets with identical
    // group counts, between counts unequal group counts.
    double logPartition, pattern, within, between, projection;
    Method method;
  };

private:
  template<typename T> static bool isFinite(T x) {
#if defined(__INTEL_LLVM_COMPILER)
    // The default Intel FP mode can fold std::isfinite to true.
#pragma float_control(precise, on)
    return __builtin_isfinite(x);
#else
    return std::isfinite(x);
#endif
  }

  // Two independent draws can coincide, differ only within a group, or
  // differ in group counts. Keep these three masses separately near saturation.
  struct State {
    double z=0, equal=0, within=0, between=0, pattern=0, projection=0;
  };
  enum class Op { Product, Mismatch, AtomChoice, GroupChoice };
  struct Node {
    std::size_t left, right;
    Op op;
  };
  struct Split {
    double p, q;
  };
  std::vector<Node> nodes_;
  std::vector<State> value_, adjoint_;
  std::vector<Split> split_;
  std::vector<double> sorted_;
  std::size_t count_=0, order_, degree_=0, leaves_=0, root_=0;
  bool ready_=false, hasPattern_=false;

  std::size_t add(std::size_t a, std::size_t b, Op op) {
    nodes_.push_back({a,b,op});
    return leaves_+nodes_.size()-1;
  }

  // Each coefficient is a conditional distribution. A product combines
  // independent blocks. A choice mixes disjoint ways of reaching one degree.
  using Row = std::vector<std::size_t>;
  Row merge(const Row& left, const Row& right, std::size_t size, bool groups,
            std::size_t target=0) {
    const std::size_t none=std::numeric_limits<std::size_t>::max();
    Row row(std::min(size,degree_)+1,none);
    const std::size_t omitted=count_-degree_;
    const std::size_t lower=size>omitted ? size-omitted : 0;
    for(std::size_t j=lower; j<row.size(); ++j) {
      const std::size_t first=j>=left.size() ? j-left.size()+1 : 0;
      for(std::size_t r=first; r<=j && r<right.size(); ++r) {
        if(left[j-r]==none || right[r]==none) {
          continue;
        }
        const bool miss=groups && hasPattern_ && r!=target;
        const auto term=add(left[j-r],right[r],miss ? Op::Mismatch : Op::Product);
        row[j]=row[j]==none ? term : add(row[j],term,groups ? Op::GroupChoice : Op::AtomChoice);
      }
    }
    return row;
  }

  template<bool scaled>
  bool propagate() {
    for(std::size_t t=0; t<nodes_.size(); ++t) {
      const auto& node=nodes_[t];
      const auto& a=value_[node.left];
      const auto& b=value_[node.right];
      auto& c=value_[leaves_+t];
      if(node.op==Op::Product || node.op==Op::Mismatch) {
        c.z=scaled ? a.z*b.z : a.z+b.z;
        c.equal=a.equal*b.equal;
        // The right block is always one center or one group. Its selected
        // count is fixed, so it cannot contribute a between-group mismatch.
        c.within=a.within+a.equal*b.within;
        c.between=a.between;
        c.pattern=node.op==Op::Mismatch ? 0 : a.pattern*b.pattern;
        c.projection=a.projection+b.projection;
      } else {
        auto& s=split_[t];
        if constexpr(scaled) {
          c.z=a.z+b.z;
          const double inv=1/c.z;
          s= {a.z*inv,b.z*inv};
        } else {
          const bool larger=a.z>b.z;
          const double e=std::exp(-std::abs(a.z-b.z));
          const double u=1/(1+e);
          // Computing the smaller weight as 1-u loses force in the tails.
          s=larger ? Split{u,e*u} :
            Split{e*u,u};
          c.z=std::max(a.z,b.z)+std::log1p(e);
        }
        const double pp=s.p*s.p, qq=s.q*s.q, cross=2*s.p*s.q;
        c.equal=pp*a.equal+qq*b.equal;
        c.within=pp*a.within+qq*b.within+(node.op==Op::AtomChoice ? cross : 0);
        c.between=pp*a.between+qq*b.between+(node.op==Op::GroupChoice ? cross : 0);
        c.pattern=s.p*a.pattern+s.q*b.pattern;
        c.projection=s.p*a.projection+s.q*b.projection;
      }
      if constexpr(scaled) {
        // Keep products and their reciprocals well inside the normal FP64
        // range. A rejected intermediate invalidates the entire scaled pass.
        if(!(c.z>=1e-295)) {
          return false;
        }
      } else if(!isFinite(c.z)) {
        throw std::overflow_error("nonfinite subset log partition");
      }
      if(!isFinite(c.projection)) {
        throw std::overflow_error("nonfinite subset projection");
      }
    }
    return true;
  }

  // p/(1-p)=exp(score-shift). Conditioning on the order removes the shift
  // and all per-center scale factors from the distribution.
  bool scale(const std::vector<double>& scores, double shift, long double& offset) {
    for(std::size_t i=0; i<count_; ++i) {
      const double x=scores[i]-shift;
      // exp(-675) exceeds the internal mass floor even after normalization.
      if(std::abs(x)>675) {
        return false;
      }
      const double e=std::exp(-std::abs(x));
      const double u=1/(1+e);
      value_[2*i].z=x>0 ? e*u : u;
      value_[2*i+1].z=x>0 ? u : e*u;
      offset+=std::log1p(e);
    }
    value_[leaves_-1].z=1;
    return isFinite(offset) && propagate<true>();
  }

  static void scatter(State& dst, const State& d, double p, double dz) {
    dst.z+=p*d.z+dz;
    dst.equal+=p*p*d.equal;
    dst.within+=p*p*d.within;
    dst.between+=p*p*d.between;
    dst.pattern+=p*d.pattern;
    dst.projection+=p*d.projection;
  }

public:
  /// Pattern counts are ordered like groupSizes and sum to order. Singleton
  /// groups represent an exact target set. Omit counts for competition alone.
  ReactiveVoronoiOrderK(std::size_t order, const Row& groupSizes,
                        const Row& pattern= {}) : order_(order), hasPattern_(!pattern.empty()) {
    if(!order || (hasPattern_ && pattern.size()!=groupSizes.size())) {
      throw std::invalid_argument("invalid subset order or group pattern length");
    }
    std::size_t total=0;
    for(std::size_t i=0; i<groupSizes.size(); ++i) {
      const auto size=groupSizes[i];
      if(!size || size>(value_.max_size()-1)/2-count_) {
        throw std::invalid_argument("empty or oversized subset group");
      }
      count_+=size;
      if(hasPattern_) {
        if(pattern[i]>size) {
          throw std::invalid_argument("subset group multiplicity exceeds group size");
        }
        total+=pattern[i];
      }
    }
    if(order_>count_ || (hasPattern_ && total!=order_)) {
      throw std::invalid_argument("subset cardinality mismatch");
    }
    if(order_==count_) {
      return;
    }
    leaves_=2*count_+1;
    // Count omissions when fewer than selections. Swap the leaf degrees
    // rather than subtracting an almost-unit membership from one. The
    // original selected leaf still carries the score and its derivative.
    degree_=std::min(order_,count_-order_);
    const bool complement=degree_!=order_;
    const auto atom=[complement](std::size_t i) {
      return complement ? Row{2*i+1,2*i} :
             Row{2*i,2*i+1};
    };
    const auto unit=leaves_-1;
    Row all{unit};
    std::size_t n=0;
    for(std::size_t g=0; g<groupSizes.size(); ++g) {
      Row group=atom(n);
      ++n;
      for(std::size_t j=1; j<groupSizes[g]; ++j,++n) {
        group=merge(group,atom(n),j+1,false);
      }
      const auto target=hasPattern_ ? pattern[g] : 0;
      all=merge(all,group,n,true,complement ? groupSizes[g]-target : target);
    }
    root_=all[degree_];
    value_.resize(leaves_+nodes_.size());
    adjoint_.resize(value_.size());
    split_.resize(nodes_.size());
  }

  /// Current reusable vector storage, excluding allocator overhead.
  std::size_t workspaceBytes() const {
    return nodes_.capacity()*sizeof(Node)+(value_.capacity()+adjoint_.capacity())*sizeof(State)
           +split_.capacity()*sizeof(Split)+sorted_.capacity()*sizeof(double);
  }

  /// Projection is the expectation of the sum of the supplied direction over
  /// selected centers. Its score gradient is a Hessian-vector product.
  Result evaluate(const std::vector<double>& scores, const std::vector<double>& direction= {},
                  Method method=Method::Log) {
    ready_=false;
    if(scores.size()!=count_ || (!direction.empty() && direction.size()!=count_)) {
      throw std::invalid_argument("subset input size mismatch");
    }
    if(order_==count_) {
      // The complete set is deterministic. Avoid a quadratic sequence of
      // growing rows for a large order with only one feasible assignment.
      long double z=0, total=0;
      for(std::size_t i=0; i<count_; ++i) {
        const double v=direction.empty() ? 0 : direction[i];
        if(!isFinite(scores[i]) || !isFinite(v)) {
          throw std::invalid_argument("nonfinite subset input");
        }
        z+=scores[i];
        total+=v;
      }
      if(!isFinite(double(z)) || !isFinite(double(total))) {
        throw std::overflow_error("complete set overflow");
      }
      ready_=true;
      return {double(z),1,0,0,double(total),method};
    }
    // Adding a constant to every direction shifts the projection by k
    // times that constant. Remove a shared sign offset without expanding
    // the range, so a constant direction has exactly zero curvature.
    double origin=0;
    if(!direction.empty()) {
      const auto bounds=std::minmax_element(direction.begin(),direction.end());
      origin=std::max(0.0,*bounds.first)+std::min(0.0,*bounds.second);
    }
    for(std::size_t j=0; j<leaves_; ++j) {
      value_[j]= {0,1,0,0,1,0};
    }
    for(std::size_t i=0; i<count_; ++i) {
      const double v=direction.empty() ? 0 : direction[i];
      if(!isFinite(scores[i]) || !isFinite(v)) {
        throw std::invalid_argument("nonfinite subset input");
      }
      value_[2*i+1].projection=v-origin;
    }
    // Center on the kth score, then remove the positive part from BOTH
    // alternatives at each leaf. The largest complete log weight is zero,
    // even when a compulsory center outweighs several nearly tied partners.
    sorted_=scores;
    const auto start=sorted_.begin()+(count_-order_);
    std::nth_element(sorted_.begin(),start,sorted_.end());
    const double shift=*start;
    long double maximum=0;
    for(auto i=start; i!=sorted_.end(); ++i) {
      maximum+=*i;
    }
    long double offset=0;
    const bool scaled=method==Method::Bernoulli && scale(scores,shift,offset);
    if(!scaled) {
      value_[leaves_-1].z=0;
      for(std::size_t i=0; i<count_; ++i) {
        const double x=scores[i]-shift;
        if(!isFinite(x)) {
          throw std::overflow_error("subset score range overflow");
        }
        value_[2*i].z=std::min(-x,0.0);
        value_[2*i+1].z=std::min(x,0.0);
      }
      propagate<false>();
    }
    const auto& x=value_[root_];
    const double logZ=static_cast<double>(maximum+(scaled ? std::log(x.z)+offset : x.z));
    if(!isFinite(logZ)) {
      throw std::overflow_error("subset log partition overflow");
    }
    const double projection=static_cast<double>(x.projection+static_cast<long double>(order_)*origin);
    if(!isFinite(projection)) {
      throw std::overflow_error("subset projection overflow");
    }
    ready_=true;
    return {logZ,hasPattern_ ? x.pattern : 1,x.within,x.between,projection,scaled ? Method::Bernoulli : Method::Log};
  }

  /// Differentiate one result with respect to all input scores. Each z
  /// adjoint is a log-mass derivative regardless of the forward representation.
  /// LogPartition returns all inclusion probabilities in one reverse sweep.
  void gradient(Quantity quantity, std::vector<double>& result) {
    Weights weights;
    switch(quantity) {
    case Quantity::LogPartition:
      weights.logPartition=1;
      break;
    case Quantity::Pattern:
      weights.pattern=1;
      break;
    case Quantity::Within:
      weights.within=1;
      break;
    case Quantity::Between:
      weights.between=1;
      break;
    case Quantity::Projection:
      weights.projection=1;
      break;
    }
    pullback(weights,result);
  }

  /// One vector-Jacobian product. Accumulate the weights of all consumers
  /// before this call when only the combined score derivative is required.
  void pullback(const Weights& w, std::vector<double>& result) {
    if(!ready_) {
      throw std::logic_error("evaluate subset scores before differentiating");
    }
    if(w.pattern!=0 && !hasPattern_) {
      throw std::logic_error("no subset pattern was requested");
    }
    if(!isFinite(w.logPartition) || !isFinite(w.pattern) ||
        !isFinite(w.within) || !isFinite(w.between) || !isFinite(w.projection)) {
      throw std::invalid_argument("nonfinite subset output weight");
    }
    if(order_==count_) {
      result.assign(count_,w.logPartition);
      return;
    }
    std::fill(adjoint_.begin(),adjoint_.end(),State{});
    adjoint_[root_]= {w.logPartition,0,w.within,w.between,w.pattern,w.projection};
    for(std::size_t t=nodes_.size(); t-->0;) {
      const auto& node=nodes_[t];
      const auto& a=value_[node.left];
      const auto& b=value_[node.right];
      const auto& d=adjoint_[leaves_+t];
      auto& l=adjoint_[node.left];
      auto& r=adjoint_[node.right];
      if(node.op==Op::Product || node.op==Op::Mismatch) {
        l.z+=d.z;
        r.z+=d.z;
        l.equal+=d.equal*b.equal+d.within*b.within;
        l.within+=d.within;
        l.between+=d.between;
        r.equal+=d.equal*a.equal;
        r.within+=d.within*a.equal;
        if(node.op==Op::Product) {
          l.pattern+=d.pattern*b.pattern;
          r.pattern+=d.pattern*a.pattern;
        }
        l.projection+=d.projection;
        r.projection+=d.projection;
      } else {
        const auto s=split_[t];
        // Differentiate the choice probability before branching. In particular
        // neither a dominant choice nor a rounded unit probability is frozen.
        const double same=d.equal*(s.p*a.equal-s.q*b.equal);
        const double within=d.within*(s.p*a.within-s.q*b.within);
        const double between=d.between*(s.p*a.between-s.q*b.between);
        const double cross=(s.q-s.p)*(node.op==Op::AtomChoice ? d.within : d.between);
        const double factor=s.p*s.q;
        double dz=factor*(2*(same+within+between+cross)+d.pattern*(a.pattern-b.pattern));
        if(d.projection!=0) {
          // Preserve the two products. Factoring out scale can overflow
          // when the projections are finite but have opposite signs.
#if defined(__INTEL_LLVM_COMPILER)
#pragma float_control(precise, on)
#endif
          const double scale=factor*d.projection;
          dz+=scale*a.projection-scale*b.projection;
        }
        scatter(l,d,s.p,dz);
        scatter(r,d,s.q,-dz);
      }
    }
    result.resize(count_);
    for(std::size_t i=0; i<count_; ++i) {
      // The two leaf log-mass adjoints sum to w.logPartition. For a
      // nearly full set the omission adjoint is often much more accurate.
      // Use the direct result for small inclusions to avoid cancellation.
      const double take=adjoint_[2*i+1].z;
      const double skip=adjoint_[2*i].z;
      result[i]=degree_!=order_ && w.logPartition!=0 && std::abs(skip)<std::abs(take)
                ? w.logPartition-skip : take;
      if(!isFinite(result[i])) {
        throw std::overflow_error("nonfinite subset score derivative");
      }
    }
  }
};

}
}
#endif
