// The inner loop of the Debye sum of the GPU backends of SAXS and SANS (isdb/DebyeKernel.h), run on the CPU:
// the way sin(q r) and cos(q r) are computed depends on the q values, the results are compared with
// the direct formula in long double. Then the same in single precision.
#include "plumed/isdb/DebyeKernel.h"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <string>
#include <vector>

using namespace PLMD::isdb;

struct System {
  std::vector<double> pos;
  std::vector<double> ff;
  double diameter;
};

// n particles in a sphere, with form factors of both signs that depend on q
System makeSystem(const std::size_t n,const double radius,const std::vector<double>& q) {
  System s;
  s.diameter=2.0*radius;
  unsigned long long seed=2026;
  auto random=[&seed]() {
    seed=(16807*seed)%2147483647;
    return 2.0*seed/2147483647.0-1.0;
  };
  while(s.pos.size()<3*n) {
    const double x=random();
    const double y=random();
    const double z=random();
    if(x*x+y*y+z*z<1.0) {
      s.pos.insert(s.pos.end(), {radius*x,radius*y,radius*z});
    }
  }
  for(std::size_t i=0; i<n; ++i) {
    for(const auto k : q) {
      s.ff.push_back((i%3==0 ? -0.6 : 1.0+i%3)*std::exp(-0.01*k*k));
    }
  }
  return s;
}

struct Result {
  std::vector<double> intensity;
  std::vector<double> gradient;
};

template<typename T,DebyeVariant variant>
Result compute(const System& s,const std::vector<double>& q_,const DebyeGrid& grid) {
  // the numbers of q values that are used on the GPUs
  constexpr std::size_t nq=sizeof(T)==sizeof(float) ? 16 : 8;
  const std::vector<T> q(q_.begin(),q_.end());
  const std::vector<T> eps(grid.eps.begin(),grid.eps.end());
  const std::vector<T> pos(s.pos.begin(),s.pos.end());
  const std::vector<T> ff(s.ff.begin(),s.ff.end());
  const std::size_t n=s.pos.size()/3;
  const std::size_t numq=q.size();
  Result r{std::vector<double>(numq,0.0),std::vector<double>(3*n*numq,0.0)};
  for(std::size_t i=0; i<n; ++i) {
    for(std::size_t k0=0; k0<numq; k0+=nq) {
      DebyeSums<T,nq,variant> sums(&ff[i*numq],q.data(),eps.data(),numq,k0,T(grid.q0),T(grid.dq));
      for(std::size_t j=0; j<n; ++j) {
        if(j!=i) {
          sums.add(pos[3*j]-pos[3*i],pos[3*j+1]-pos[3*i+1],pos[3*j+2]-pos[3*i+2],&ff[j*numq+k0]);
        }
      }
      for(std::size_t l=0; l<sums.size(); ++l) {
        r.intensity[k0+l]+=sums.intensity[l];
        r.gradient[3*(i*numq+k0+l)]=sums.gx[l];
        r.gradient[3*(i*numq+k0+l)+1]=sums.gy[l];
        r.gradient[3*(i*numq+k0+l)+2]=sums.gz[l];
      }
    }
  }
  return r;
}

template<typename T>
Result compute(const DebyeVariant variant,const System& s,const std::vector<double>& q,const DebyeGrid& grid) {
  return variant==DebyeVariant::uniform ? compute<T,DebyeVariant::uniform>(s,q,grid) :
         variant==DebyeVariant::taylor ? compute<T,DebyeVariant::taylor>(s,q,grid) :
         compute<T,DebyeVariant::exact>(s,q,grid);
}

// toleranceG is larger for very small q r, where the derivatives are the differences of nearly equal terms
void check(std::ofstream& out,const std::string& name,const std::vector<double>& q,const double toleranceG=1e-11,const double diameter=6.0) {
  const std::size_t n=60;
  const std::size_t numq=q.size();
  const auto s=makeSystem(n,0.5*diameter,q);
  const DebyeGrid grid(q);
  const auto variant=grid.variant(s.diameter);
  const std::size_t precisions=2;
  const Result results[precisions]= {compute<double>(variant,s,q,grid),compute<float>(variant,s,q,grid)};
  out<<name<<": "<<(variant==DebyeVariant::uniform ? "uniform" : variant==DebyeVariant::taylor ? "taylor" : "exact");
  for(std::size_t p=0; p<precisions; ++p) {
    const auto & r=results[p];
    // for each q the largest error, relative to the self term and to the largest derivative
    double errorI=0.0;
    double errorG=0.0;
    // a nan would not change the maxima below
    const auto finite=[](const double x) {
      return std::isfinite(x);
    };
    const bool finiteI=std::all_of(r.intensity.begin(),r.intensity.end(),finite);
    const bool finiteG=std::all_of(r.gradient.begin(),r.gradient.end(),finite);
    for(std::size_t k=0; k<numq; ++k) {
      long double intensity=0.0;
      long double self=0.0;
      long double largest=0.0;
      long double difference=0.0;
      for(std::size_t i=0; i<n; ++i) {
        self+=s.ff[i*numq+k]*s.ff[i*numq+k];
        long double g[3]= {0.0,0.0,0.0};
        for(std::size_t j=0; j<n; ++j) {
          if(j==i) {
            continue;
          }
          long double d[3];
          long double r2=0.0;
          for(unsigned a=0; a<3; ++a) {
            d[a]=static_cast<long double>(s.pos[3*j+a])-s.pos[3*i+a];
            r2+=d[a]*d[a];
          }
          const long double x=q[k]*std::sqrt(r2);
          const long double w=static_cast<long double>(s.ff[i*numq+k])*s.ff[j*numq+k];
          intensity+=w*std::sin(x)/x;
          for(unsigned a=0; a<3; ++a) {
            g[a]+=2.0*w*(std::sin(x)/x-std::cos(x))/r2*d[a];
          }
        }
        for(unsigned a=0; a<3; ++a) {
          largest=std::max(largest,std::fabs(g[a]));
          difference=std::max(difference,std::fabs(g[a]-r.gradient[3*(i*numq+k)+a]));
        }
      }
      errorI=std::max(errorI,static_cast<double>(std::fabs(intensity-r.intensity[k])/self));
      errorG=std::max(errorG,static_cast<double>(difference/largest));
    }
    // in single precision there is no cancellation at small q r, but the phases q r have the relative error of the distances
    const double limitI = p==0 ? 1e-12 : 1e-5;
    const double limitG = p==0 ? toleranceG : std::max(1e-5,1.2e-7*q.back()*diameter);
    out<<(p==0 ? "" : "; single precision")<<", intensities "<<(finiteI && errorI<limitI ? "ok" : "WRONG")<<", derivatives "<<(finiteG && errorG<limitG ? "ok" : "WRONG");
  }
  out<<"\n";
}

// Form factors of both signs, as for SANS near a contrast match: the error relative to the intensity itself, that is small.
// The backends use the double precision if debyeSinglePrecisionIsEnough is false. ratio is (sum f)^2/(sum |f|)^2
void checkContrast(std::ofstream& out,const std::string& name,const double ratio,const std::size_t n,const double radius,const std::vector<double>& q) {
  System s=makeSystem(n,radius,q);
  const double positive=(1.0+std::sqrt(ratio))/(1.0-std::sqrt(ratio));
  for(std::size_t i=0; i<n; ++i) {
    for(std::size_t k=0; k<q.size(); ++k) {
      s.ff[i*q.size()+k] = 1e4*(i%2==0 ? positive : -1.0);
    }
  }
  const bool single=debyeSinglePrecisionIsEnough(s.ff,q.size());
  const DebyeGrid grid(q);
  const auto r = single ? compute<float>(grid.variant(s.diameter),s,q,grid) : compute<double>(grid.variant(s.diameter),s,q,grid);
  double error=0.0;
  for(std::size_t k=0; k<q.size(); ++k) {
    long double pairs=0.0;
    long double self=0.0;
    for(std::size_t i=0; i<n; ++i) {
      const long double fi=s.ff[i*q.size()+k];
      self+=fi*fi;
      for(std::size_t j=0; j<i; ++j) {
        const long double x=s.pos[3*j]-s.pos[3*i];
        const long double y=s.pos[3*j+1]-s.pos[3*i+1];
        const long double z=s.pos[3*j+2]-s.pos[3*i+2];
        const long double qr=q[k]*std::sqrt(x*x+y*y+z*z);
        pairs+=2.0*fi*s.ff[j*q.size()+k]*std::sin(qr)/qr;
      }
    }
    // SAXS adds the terms with i=j in double precision
    const double intensity=static_cast<double>(self)+r.intensity[k];
    error=std::max(error,static_cast<double>(std::fabs(intensity/(self+pairs)-1.0L)));
  }
  out<<name<<": "<<(single ? "single" : "double")<<" precision, intensities "<<(error<2e-5 ? "ok" : "WRONG")<<"\n";
}

// Two particles at a distance of 1e-7 and a far one: in single precision the positions of the first two are the same
void checkSamePosition(std::ofstream& out,const std::vector<double>& q) {
  System s;
  s.pos= {-5.0,0.0,0.0,1e-7-5.0,0.0,0.0,5.0,0.0,0.0};
  s.ff.assign(3*q.size(),1.0);
  s.diameter=10.0;
  const DebyeGrid grid(q);
  const auto variant=grid.variant(s.diameter);
  const auto a=compute<double>(variant,s,q,grid);
  const auto b=compute<float>(variant,s,q,grid);
  bool ok=true;
  // written so that nan is an error
  for(std::size_t i=0; i<a.intensity.size(); ++i) {
    ok = ok && std::fabs(a.intensity[i]-b.intensity[i])<1e-5;
  }
  for(std::size_t i=0; i<a.gradient.size(); ++i) {
    ok = ok && std::fabs(a.gradient[i]-b.gradient[i])<1e-5;
  }
  out<<"two particles with the same position in single precision, "<<q.size()<<" q values: "<<(ok ? "ok" : "WRONG")<<"\n";
}

int main() {
  std::ofstream out("output");
  // the q values as SAXS has them: read as decimal numbers in 1/A and converted to 1/nm
  std::vector<double> even;
  std::vector<double> almost;
  std::vector<double> irregular;
  for(unsigned k=0; k<19; ++k) {
    even.push_back(10.0*std::stod("0."+std::string(k<3 ? "0" : "")+std::to_string(3*(k+1))));
    almost.push_back(even.back()+(k%3==1 ? 1e-3 : 0.0));
    irregular.push_back(0.1+0.015*k*k);
  }
  check(out,"evenly spaced",even);
  check(out,"evenly spaced, 8 values",std::vector<double>(even.begin(),even.begin()+8));
  check(out,"almost evenly spaced",almost);
  check(out,"almost evenly spaced, 9 values",std::vector<double>(almost.begin(),almost.begin()+9));
  check(out,"irregular",irregular);
  check(out,"three values",std::vector<double>(even.begin(),even.begin()+3));
  check(out,"one value",std::vector<double>(1,0.3));
  // small q values: a deviation from the grid must be small in comparison with its own q value
  check(out,"very small, evenly spaced", {1e-5,2e-5,3e-5,4e-5},1e-4);
  check(out,"very small, with a deviation of 5e-14", {1e-5,2e-5+5e-14,3e-5,4e-5},1e-4);
  check(out,"small, with a relative deviation of 5e-13", {0.01,0.02*(1.0+5e-13),0.03,0.04});
  check(out,"small, with a relative deviation of 2e-12", {0.01,0.02*(1.0+2e-12),0.03,0.04});
  // the same q values with a larger system: a deviation that can be neglected at short distances
  // needs the correction, and one that is corrected needs the direct calculation
  const std::vector<double> large {0.01,0.02*(1.0+5e-13),0.03,0.04};
  const double uniformLimit=1e-13/DebyeGrid(large).maxeps;
  check(out,"just below the limit of the uniform grid",large,1e-11,0.99*uniformLimit);
  check(out,"just above the limit of the uniform grid",large,1e-11,1.01*uniformLimit);
  const double taylorLimit=0.1/DebyeGrid(almost).maxeps;
  check(out,"just below the limit of the correction",almost,1e-11,0.99*taylorLimit);
  check(out,"just above the limit of the correction",almost,1e-11,1.01*taylorLimit);
  const std::vector<double> small {1e-3,0.02,0.1,0.4};
  checkContrast(out,"no contrast match",0.1,200,2.0,small);
  checkContrast(out,"close to a contrast match",2e-3,200,2.0,small);
  checkContrast(out,"closer to a contrast match",5e-4,200,2.0,small);
  checkContrast(out,"at a contrast match",1e-9,200,2.0,small);
  checkContrast(out,"two atoms at a contrast match",2.5e-9,2,0.1,std::vector<double>(1,1e-3));
  checkContrast(out,"sum equal to zero",0.0,200,2.0, {0.1,0.4,1.0});
  // the point of the grid is much larger than the q value: the correction would cancel all the digits
  checkContrast(out,"tiny q values among larger ones",0.25,2,0.5, {1e-10,1e-9,0.125,0.1875});
  checkContrast(out,"tiny q values among larger ones, 200 particles",0.25,200,0.2, {1e-10,1.5e-9,0.125,0.1875});
  checkSamePosition(out, {1.0});
  checkSamePosition(out, {0.5,1.0,1.5,2.0});
  return 0;
}
