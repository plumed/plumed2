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
#ifndef __PLUMED_colvar_ReactiveVoronoiGroup_h
#define __PLUMED_colvar_ReactiveVoronoiGroup_h

#include "core/RegisterBase.h"
#include <cmath>
#include <memory>
#include <vector>

#if defined(__CUDACC__) || defined(__HIPCC__)
#define PLUMED_RVG_HD __host__ __device__
#else
#define PLUMED_RVG_HD
#endif

namespace PLMD {
namespace colvar {
namespace group_monitor {

/// A directed contact needs an unambiguous sign even at a half-cell tie.
/// Use [-L/2,L/2) for both backends. A zero length denotes NOPBC.
PLUMED_RVG_HD inline double imageComponent(double x,double length) {
  if(length==0) {
    return x;
  }
  const double d=fma(-nearbyint(x/length),length,x);
  return d>=0.5*length ? d-length : (d< -0.5*length ? d+length : d);
}

struct Range {
  double reference,on,off,rate;
  bool operator==(const Range& b) const {
    return reference==b.reference && on==b.on && off==b.off && rate==b.rate;
  }
  PLUMED_RVG_HD double value(double r) const {
    if(r>=off) {
      return 0;
    }
    const double a=exp(rate*(reference-r));
    if(r<=on) {
      return a;
    }
    const double x=(off-r)/(off-on);
    return a*x*x*x*(10+x*(-15+6*x));
  }
};
struct Settings {
  int centers=0,queries=0,groups=0,order=0,angular=0;
  double kappa=0;
  Range donor{},partner{};
  bool local=false;
  unsigned orders=0;
  int power=0; // Zero for ordinary multicomponent monitors.
  static constexpr double threshold=1.e-7;
  PLUMED_RVG_HD bool wants(int k) const {
    return k==order || (k<order && k<=4 && (orders & (1u<<k)));
  }
  PLUMED_RVG_HD bool contacts() const {
    return donor.off>0;
  }
};
struct Row {
  double sharing,between,loss,competition,external,projection,mass,environment;
  // The primary value is for the maximum order. K1 is already sharing.
  double lower[2];
  double& subset(int k,int maximum) {
    return k==maximum ? between : lower[k-2];
  }
};

/// Coefficients of degrees 1 through K. The constant term is always one.
/// Append single sites within one group before merging disjoint groups.
template<int K>
struct Polynomial {
  double coefficient[K];
  PLUMED_RVG_HD void append(double w) {
    for(int i=K-1; i>0; --i) {
      coefficient[i]+=coefficient[i-1]*w;
    }
    coefficient[0]+=w;
  }
  PLUMED_RVG_HD void merge(const Polynomial& b) {
    for(int i=K-1; i>=0; --i) {
      double add=b.coefficient[i];
      for(int j=0; j<i; ++j) {
        add+=coefficient[j]*b.coefficient[i-1-j];
      }
      coefficient[i]+=add;
    }
  }
};

/// z sums set weights. q sums squared group-count pattern masses.
/// Sets that take the same number of sites from one group have the same
/// pattern, hence the square must follow the within-group sum.
template<int K>
struct GroupMoments {
  Polynomial<K> z,q;
  PLUMED_RVG_HD void set(const Polynomial<K>& group) {
    z=group;
    for(int i=0; i<K; ++i) {
      q.coefficient[i]=group.coefficient[i]*group.coefficient[i];
    }
  }
  PLUMED_RVG_HD void merge(const GroupMoments& b) {
    z.merge(b.z);
    q.merge(b.q);
  }
  /// A negative result requests the scaled CPU recurrence.
  PLUMED_RVG_HD double between(int order) const {
    const double p=z.coefficient[order-1];
    if(!(p>1e-135 && p<1e135)) {
      return -1;
    }
    return fmax(0.,1-q.coefficient[order-1]/(p*p));
  }
};

// Prefix coefficients before each selected site allow the append recurrence
// to be differentiated without polynomial division or subtracting large terms.
template<int K>
PLUMED_RVG_HD inline Polynomial<K> groupPrefix(const double* w,int lo,int hi,Polynomial<K>* before) {
  Polynomial<K> e{};
  for(int i=lo; i<hi; ++i) {
    if(i!=lo) {
      before[i]=e;
    }
    e.append(w[i]);
  }
  return e;
}

// Z = [t^k] prod E_g. Q uses E_g with each coefficient squared.
// The derivative of 1-Q/Z^2 needs the products outside each group.
// Reverse the within-group append operations to obtain d(sum B^p)/ds_i.
template<int K>
PLUMED_RVG_HD inline void groupReverse(int k,double z,double collision,double scale,
                                       const Polynomial<K>& e,const GroupMoments<K>& outside,
                                       const double* w,int lo,int hi,const Polynomial<K>* before,double* ds) {
  double adj[K]= {};
  for(int j=0; j<k; j++) {
    const int a=k-2-j;
    const double u=a<0 ? 1 : outside.z.coefficient[a];
    const double v=a<0 ? 1 : outside.q.coefficient[a];
    adj[j]=(2*scale/z)*(collision*u-(e.coefficient[j]/z)*v);
  }
  for(int i=hi-1; i>=lo; --i) {
    double d=adj[0];
    if(i!=lo) {
      for(int j=1; j<k; j++) {
        d+=adj[j]*before[i].coefficient[j-1];
        adj[j-1]+=w[i]*adj[j];
      }
    }
    ds[i]=w[i]*d;
  }
}

/// Expected defect of the chosen group after removing this query's own mass.
PLUMED_RVG_HD inline double environmentTerm(double p,double count,double reference) {
  return p*((count-p)-reference);
}

PLUMED_RVG_HD inline double angularWeight(double cosine,int power) {
  double x=cosine>1 ? 0 : (cosine < -1 ? 1 : (1-cosine)*0.5);
  double result=1;
  while(power>0) {
    if(power&1) {
      result*=x;
    }
    power>>=1;
    x*=x;
  }
  return result;
}

/// Distinct external labels, missing contact, signed projection and tagged mass.
/// Exclude the donor's entire group before adding partner masses.
struct Contact {
  double sum,pairs,signedMass,tagged;
  PLUMED_RVG_HD void add(double weight,double coefficient) {
    pairs+=sum*weight;
    sum+=weight;
    signedMass+=weight*coefficient;
    tagged+=weight*fabs(coefficient);
  }
  PLUMED_RVG_HD void contribute(double donor,Row& row) const {
    const double f=1/(1+sum);
    row.loss+=donor*f;
    row.competition+=donor*(2*pairs*f*f);
    row.projection+=donor*(signedMass*f);
    row.mass+=donor*(tagged*f);
  }
};

PLUMED_RVG_HD inline void normalize(Row& row,double donorTotal) {
  row.loss=(1+row.loss)/donorTotal;
  row.competition/=donorTotal;
  row.projection/=donorTotal;
  row.mass/=donorTotal;
}

// Even when the remaining mass is well resolved, removing the second
// largest weight can cancel nearly all pairs. Rebuild only ill-conditioned
// exclusions. At most two qualify since sum_i w_i (sum-w_i) = 2*pairs.
PLUMED_RVG_HD inline double remainingPairs(const double* weights,int n,int i,double pairs,double kept) {
  const double cross=pairs-weights[i]*kept;
  if(pairs==0 || cross>1.e-5*pairs) {
    return cross;
  }
  double sum=0,result=0;
  for(int j=0; j<n; ++j) {
    if(j!=i) {
      result+=weights[j]*sum;
      sum+=weights[j];
    }
  }
  return result;
}

/// Normalize group log masses in place. For exclusion of the largest group
/// use an independent shift so that even a remote second group is resolved.
/// Other exclusions always leave at least half the probability in the pool.
// If the masses have already been scaled by the maximum site weight and the
// runner-up is resolved, reuse them directly, including for top exclusion.
template<bool scaled=false>
PLUMED_RVG_HD inline void summarize(double* logMass,int n,Row& row) {
  int top=0;
  for(int i=1; i<n; i++)
    if(logMass[i]>logMass[top]) {
      top=i;
    }
  double alternate=logMass[top==0 && n>1 ? 1 : 0];
  for(int i=0; i<n; i++)
    if(!scaled && i!=top && logMass[i]>alternate) {
      alternate=logMass[i];
    }
  const double shift=logMass[top];
  double sum=0,pairs=0,rest=0,restPairs=0;
  for(int i=0; i<n; i++) {
    if(i!=top) {
      const double v=scaled ? logMass[i] : exp(logMass[i]-alternate);
      restPairs+=rest*v;
      rest+=v;
    }
    const double w=scaled ? logMass[i] : exp(logMass[i]-shift);
    pairs+=sum*w;
    sum+=w;
    logMass[i]=w;
  }
  row.sharing=2*pairs/(sum*sum);
  row.external=n>2 ? (2*restPairs/(rest*rest))*(logMass[top]/sum) : 0;
  for(int i=0; i<n; i++) {
    const double w=logMass[i];
    if(n>2 && i!=top) {
      const double other=sum-w;
      const double a=remainingPairs(logMass,n,i,pairs,other);
      row.external+=(w/sum)*(2*a/(other*other));
    }
  }
  for(int i=0; i<n; i++) {
    logMass[i]/=sum;
  }
}

/// This private registry identifies the multi-order row layout. A plugin
/// compiled with the original single-order stride cannot be selected.
class Backend {
public:
  virtual ~Backend()=default;
  // With power > 0 rows is null and the final buffer holds the
  // Cartesian gradient, nine box derivatives and the scalar value.
  virtual bool run(const double* xyz,const double* box,Row* rows,double* counts)=0;
};
using Factory=std::unique_ptr<Backend>(*)(const Settings&,const std::vector<int>&,const std::vector<double>&,const std::vector<double>&,int);
using Registry=RegisterBase<Factory>;
Registry& scalarRegistry();

}
}
}
#undef PLUMED_RVG_HD
#endif
