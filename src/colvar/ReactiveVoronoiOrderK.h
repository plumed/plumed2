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
  struct Result {
    // Probability that two independent draws have different group counts.
    double between;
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

  // Accumulate mismatch directly. Subtracting a collision probability
  // from one would erase the force in the tails.
  struct State {
    double z=0, between=0;
  };
  enum class Op { Product, AtomChoice, GroupChoice };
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
  bool ready_=false;

  std::size_t add(std::size_t a, std::size_t b, Op op) {
    nodes_.push_back({a,b,op});
    return leaves_+nodes_.size()-1;
  }

  // Each coefficient is a conditional distribution. A product combines
  // independent blocks. A choice mixes disjoint ways of reaching one degree.
  using Row = std::vector<std::size_t>;
  Row merge(const Row& left, const Row& right, std::size_t size, bool groups) {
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
        const auto term=add(left[j-r],right[r],Op::Product);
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
      if(node.op==Op::Product) {
        c.z=scaled ? a.z*b.z : a.z+b.z;
        // The right block is always one center or one group. Its selected
        // count is fixed, so it cannot contribute a between-group mismatch.
        c.between=a.between;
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
        c.between=s.p*s.p*a.between+s.q*s.q*b.between+(node.op==Op::GroupChoice ? 2*s.p*s.q : 0);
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
    }
    return true;
  }

  // p/(1-p)=exp(score-shift). Conditioning on the order removes the shift
  // and all per-center scale factors from the distribution.
  bool scale(const std::vector<double>& scores, double shift) {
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
    }
    value_[leaves_-1].z=1;
    return propagate<true>();
  }

  static void scatter(State& dst, const State& d, double p, double dz) {
    dst.z+=p*d.z+dz;
    dst.between+=p*p*d.between;
  }

public:
  ReactiveVoronoiOrderK(std::size_t order, const Row& groupSizes) : order_(order) {
    for(const auto size:groupSizes) {
      if(!size || size>(value_.max_size()-1)/2-count_) {
        throw std::invalid_argument("empty or oversized subset group");
      }
      count_+=size;
    }
    if(!order_ || order_>count_) {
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
    for(const auto size:groupSizes) {
      Row group=atom(n);
      ++n;
      for(std::size_t j=1; j<size; ++j,++n) {
        group=merge(group,atom(n),j+1,false);
      }
      all=merge(all,group,n,true);
    }
    root_=all[degree_];
    value_.resize(leaves_+nodes_.size());
    adjoint_.resize(value_.size());
    split_.resize(nodes_.size());
  }

  Result evaluate(const std::vector<double>& scores, Method method) {
    ready_=false;
    if(scores.size()!=count_) {
      throw std::invalid_argument("subset input size mismatch");
    }
    for(double score:scores) {
      if(!isFinite(score)) {
        throw std::invalid_argument("nonfinite subset input");
      }
    }
    if(order_==count_) {
      ready_=true;
      return {0,method};
    }
    // Center on the kth score, then remove the positive part from BOTH
    // alternatives at each leaf. The largest complete log weight is zero,
    // even when a compulsory center outweighs several nearly tied partners.
    sorted_=scores;
    const auto start=sorted_.begin()+(count_-order_);
    std::nth_element(sorted_.begin(),start,sorted_.end());
    const double shift=*start;
    const bool scaled=method==Method::Bernoulli && scale(scores,shift);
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
    ready_=true;
    return {value_[root_].between,scaled ? Method::Bernoulli : Method::Log};
  }

  // Each z adjoint is a log-mass derivative in both representations.
  void pullback(double weight, std::vector<double>& result) {
    if(!ready_) {
      throw std::logic_error("evaluate subset scores before differentiating");
    }
    if(!isFinite(weight)) {
      throw std::invalid_argument("nonfinite subset output weight");
    }
    if(order_==count_) {
      result.assign(count_,0);
      return;
    }
    std::fill(adjoint_.begin(),adjoint_.end(),State{});
    adjoint_[root_].between=weight;
    for(std::size_t t=nodes_.size(); t-->0;) {
      const auto& node=nodes_[t];
      const auto& a=value_[node.left];
      const auto& b=value_[node.right];
      const auto& d=adjoint_[leaves_+t];
      auto& l=adjoint_[node.left];
      auto& r=adjoint_[node.right];
      if(node.op==Op::Product) {
        l.z+=d.z;
        r.z+=d.z;
        l.between+=d.between;
      } else {
        const auto s=split_[t];
        // Differentiate the choice probability before branching. In particular
        // neither a dominant choice nor a rounded unit probability is frozen.
        const double cross=node.op==Op::GroupChoice ? s.q-s.p : 0;
        const double dz=2*s.p*s.q*d.between*(s.p*a.between-s.q*b.between+cross);
        scatter(l,d,s.p,dz);
        scatter(r,d,s.q,-dz);
      }
    }
    result.resize(count_);
    for(std::size_t i=0; i<count_; ++i) {
      result[i]=adjoint_[2*i+1].z;
      if(!isFinite(result[i])) {
        throw std::overflow_error("nonfinite subset score derivative");
      }
    }
  }
};

}
}
#endif
