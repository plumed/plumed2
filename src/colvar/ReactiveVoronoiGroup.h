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
  int centers,queries,groups,order,angular;
  double kappa;
  Range donor,partner;
  bool local;
  PLUMED_RVG_HD bool contacts() const {
    return donor.off>0;
  }
};
struct Row {
  double sharing,between,loss,competition,external,projection,mass,environment;
};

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

/// Normalize group log masses in place. For exclusion of the largest group
/// use an independent shift so that even a remote second group is resolved.
/// Other exclusions always leave at least half the probability in the pool.
PLUMED_RVG_HD inline void summarize(double* logMass,int n,Row& row) {
  int top=0;
  for(int i=1; i<n; i++)
    if(logMass[i]>logMass[top]) {
      top=i;
    }
  double alternate=logMass[top==0 && n>1 ? 1 : 0];
  for(int i=0; i<n; i++)
    if(i!=top && logMass[i]>alternate) {
      alternate=logMass[i];
    }
  const double shift=logMass[top];
  double sum=0,pairs=0,rest=0,restPairs=0;
  for(int i=0; i<n; i++) {
    if(i!=top) {
      const double v=exp(logMass[i]-alternate);
      restPairs+=rest*v;
      rest+=v;
    }
    const double w=exp(logMass[i]-shift);
    pairs+=sum*w;
    sum+=w;
    logMass[i]=w;
  }
  row.sharing=2*pairs/(sum*sum);
  row.external=n>2 ? (2*restPairs/(rest*rest))/sum : 0;
  for(int i=0; i<n; i++) {
    const double w=logMass[i];
    if(n>2 && i!=top) {
      const double other=sum-w;
      const double a=pairs-w*other;
      if(a>0) {
        row.external+=(w/sum)*(2*a/(other*other));
      }
    }
    logMass[i]/=sum;
  }
}

/// Separate plugin capability. The original assignment backend ABI is unchanged.
class Backend {
public:
  virtual ~Backend()=default;
  virtual bool run(const double* xyz,const double* box,Row* rows,double* counts)=0;
};
using Factory=std::unique_ptr<Backend>(*)(const Settings&,const std::vector<int>&,const std::vector<double>&,const std::vector<double>&,int);
using Registry=RegisterBase<Factory>;
Registry& groupRegistry();

}
}
}
#undef PLUMED_RVG_HD
#endif
