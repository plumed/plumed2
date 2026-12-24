
#include "plumed/tools/SwitchingFunction.h"
#include "plumed/tools/RationalSwitch.h"
#include <cmath>
#include <fstream>
#include <iostream>
#include <iomanip>
#include <ostream>
#include <sstream>
#include <string>
#include <utility>
#include <vector>
#include "plumed/tools/Keywords.h"


using PLMD::SwitchingFunction;
using PLMD::SwitchingFunctionAccelerable;


struct callSQR {
  template<typename T>
  static std::pair <double,double> call(const T& sw, double point) {
    double deriv;
    point *= point;
    double value = sw.calculateSqr(point,deriv);
    return std::make_pair(value,deriv);
  }
};

struct callplain {
  template<typename T>
  static std::pair <double,double> call(const T& sw, const double point) {
    double deriv;
    double value = sw.calculate(point,deriv);
    return std::make_pair(value,deriv);
  }
};

template<typename caller,typename SW>
std::ostream& calculateAndSubtract(const SW& sw,
                                   const double point,
                                   const double value,
                                   const double derivative,
                                   std::ostream& out) {
  auto [myval,mydev] = caller::call(sw,point);
  out << (myval -value)<< " " << (mydev - derivative) << " " ;
  return out;
}


static std::string checkRational(const SwitchingFunction& sw);

// description, copies (copy and move assignment) and accessors of each switching function
static std::ofstream copies;

void test(const std::string& name, std::string definition,std::string custom,bool stretch=true) {
  if (!stretch) {
    definition += " NOSTRETCH ";
    custom += " NOSTRETCH ";
  }

  std::ofstream os("out_"+name+(stretch ? "" : "_nostretch"));
  os <<std::fixed<<std::setprecision(6);
  SwitchingFunction sw;
  std::string error;
  sw.set(definition,error);
  if (!error.empty()) {
    std::cerr<<error<<"\n";
  }
  error.clear();

  SwitchingFunction swc;
  swc.set(custom,error);
  if (!error.empty()) {
    std::cerr<<error<<"\n";
  }
  error.clear();
  SwitchingFunctionAccelerable swa;
  swa.set(definition,error);
  if (!error.empty()) {
    std::cerr<<error<<"\n";
  }
  os << "point : value deriv vsq_delta dsq_delta "
     "vAcc_delta dAcc_delta "
     "vAccsq_delta dAccsq_delta "
     "vcus_delta dcus_delta "
     "vsqcus_delta dsqcus_delta\n";
  for (int i=0; i<10; i++) {
    double point=i/2.50;
    double derivative;
    double value;
    os<< point <<" : ";
    std::tie(value,derivative) = callplain::call(sw, point);
    os << value << " " << derivative <<" ";
    calculateAndSubtract<callSQR>(sw,point, value, derivative,os) << " ";
    calculateAndSubtract<callplain>(swa,point, value, derivative,os) << " ";
    calculateAndSubtract<callSQR>(swa,point, value, derivative,os) << " ";
    calculateAndSubtract<callplain>(swc,point, value, derivative,os) << " ";
    calculateAndSubtract<callSQR>(swc,point, value, derivative,os) << "\n";
  }
  SwitchingFunction cp;
  cp=sw;
  SwitchingFunction mv;
  mv=std::move(cp);
  SwitchingFunction cc(mv);
  bool same=true;
  for (int i=0; i<10; i++) {
    const double point=i/2.50;
    double d1,d2;
    same = same && sw.calculate(point,d1)==cc.calculate(point,d2) && d1==d2;
  }
  copies << name << (stretch ? "" : "_nostretch") << ": " << sw.description()
         << " | copies " << (same ? "identical" : "DIFFERENT")
         << " | r0 " << swa.get_r0() << " d0 " << swa.get_d0() << " dmax " << swa.get_dmax()
         << " | same r0 " << (sw.get_r0()==swa.get_r0())
         << " | getRational " << checkRational(sw) << "\n";
}


// getRational: only for the rational functions, and with the same results
// (also at zero, around r_0, where the Taylor expansion is used, and at and beyond d_max)
static std::string checkRational(const SwitchingFunction& sw) {
  PLMD::switchContainers::RationalSwitch<double> r;
  if(!sw.getRational(r)) {
    return "not rational";
  }
  const double r1=sw.get_d0()+sw.get_r0();
  std::vector<double> points={0.0,sw.get_d0(),r1,r1*(1.0+1e-7),r1*(1.0-1e-7),r1*(1.0+1e-4),2.6,2.7};
  for (int i=1; i<400; i++) {
    points.push_back(i/100.0);
  }
  for (const double point : points) {
    double d1,d2;
    const double v1=sw.calculateSqr(point*point,d1);
    const double v2=r.calculateSqr(point*point,d2);
    // (a tolerance, since the compiler can round in different ways the two copies of the code)
    // (written so that NaN is not accepted)
    if(!(std::fabs(v1-v2)<=1e-9 && std::fabs(d1-d2)<=1e-9)) {
      return "DIFFERENT at "+std::to_string(point);
    }
  }
  return "same";
}

// (1-x^N)/(1-x^M) and its derivative as the ratio of two sums of powers: with positive terms only,
// it is exact also around x=1 and it does not share code with the library
static std::pair<double,double> exactRational(const double x,const int N,const int M) {
  double num=0.0,dnum=0.0,den=0.0,dden=0.0;
  for(int i=0; i<N; i++) {
    dnum=dnum*x+num;
    num=num*x+1.0;
  }
  for(int i=0; i<M; i++) {
    dden=dden*x+den;
    den=den*x+1.0;
  }
  return {num/den,(dnum-num/den*dden)/den};
}

// tolValue is absolute and tolDerivative is relative (plus the rounding of the sums of exactRational, for small x)
template<typename T>
static std::string checkExact(const PLMD::switchContainers::RationalSwitch<T>& r,const int N,const int M,
                              const double r0,const double d0,const double dmax,const bool stretch,
                              const double tolValue,const double tolDerivative) {
  const double last=exactRational((dmax-d0)/r0,N,M).first;
  const double scale=stretch ? 1.0/(1.0-last) : 1.0;
  const double shift=stretch ? -last*scale : 0.0;
  std::vector<double> points={dmax*0.99999,dmax*1.00001};
  // around x=1, where the functions are computed in another way
  for (const double t : {0.0,1e-6,1.1e-5,1.12e-5,2e-5,1e-4,3e-4,9.9e-4,1.01e-3,2.5e-3,4.5e-3,8e-3,1e-2,1.8e-2,3e-2}) {
    points.push_back(d0+r0*(1.0+t));
    points.push_back(d0+r0*(1.0-t));
  }
  for (int i=1; i<1000; i++) {
    points.push_back(i*dmax/1000.0);
  }
  for (const double point : points) {
    const T point2=point*point;
    const double distance=std::sqrt(double(point2));
    double v=0.0,d=0.0;
    if(distance<=d0) {
      v=scale+shift;
    } else if(distance<=dmax) {
      std::tie(v,d)=exactRational((distance-d0)/r0,N,M);
      v=v*scale+shift;
      d*=scale/(r0*distance);
    }
    T dfunc;
    const T value=r.calculateSqr(point2,dfunc);
    // (also written so that NaN is not accepted)
    if(!(std::fabs(value-v)<=tolValue && std::fabs(dfunc-d)<=tolDerivative*std::fabs(d)+1e-12)) {
      return "WRONG at "+std::to_string(point);
    }
  }
  return "ok";
}

// RationalSwitch in double and in single precision, against independent values
static void testExact() {
  std::ofstream os("exact");
  struct Parameters {
    int nn,mm;
    double r0,d0,dmax;
  };
  // at the largest distances the powers of x overflow in single precision for 30/32, 12/30, 31/33, 30/60 and 31/62
  for (const Parameters& p : std::vector<Parameters> {
  {30,32,1.0,0.0,40.0},{12,30,0.5,0.0,20.0},{6,10,1.3,0.0,2.6},{31,33,1.0,0.5,40.0},{5,11,1.3,0.0,2.6},{2,3,1.0,0.0,30.0},
    {30,60,0.5,0.0,12.0},{31,62,0.5,0.1,12.0},{6,12,1.0,0.3,10.0},{12,24,0.5,0.0,12.0},{6,12,0.5,0.0,12.0},{2,4,0.5,0.0,12.0},
    // steep functions, with x^N that changes a lot close to x=1
    {101,199,1.0,0.0,1.1},{501,999,1.0,0.0,1.02},{100,102,1.0,0.0,1.5}
  }) {
    for (const bool stretch : {true,false}) {
      std::ostringstream definition;
      definition << "RATIONAL NN=" << p.nn << " MM=" << p.mm << " R_0=" << p.r0 << " D_0=" << p.d0 << " D_MAX=" << p.dmax
                 << (stretch ? "" : " NOSTRETCH");
      SwitchingFunction sw;
      std::string error;
      sw.set(definition.str(),error);
      PLMD::switchContainers::RationalSwitch<double> r;
      if(!error.empty() || !sw.getRational(r)) {
        os << definition.str() << ": ERROR " << error << "\n";
        continue;
      }
      os << definition.str()
         << ": double " << checkExact(r,p.nn,p.mm,p.r0,p.d0,p.dmax,stretch,1e-8,2e-5)
         << " float " << checkExact(r.convert<float>(),p.nn,p.mm,p.r0,p.d0,p.dmax,stretch,2e-5,5e-4) << "\n";
    }
  }
  // x^16 (x is the square of the distance) is larger than the largest float: value 1/1024, derivative/distance -2/1024^2
  SwitchingFunction sw;
  std::string error;
  sw.set("RATIONAL NN=30 MM=32 R_0=1 D_MAX=40 NOSTRETCH",error);
  PLMD::switchContainers::RationalSwitch<double> r;
  sw.getRational(r);
  float dfunc;
  const float value=r.convert<float>().calculateSqr(1024.0f,dfunc);
  os << std::scientific << std::setprecision(4) << "30/32 at 32, float: " << value << " " << dfunc << "\n";
  // the same with the precompiled powers, very far away: the value and the derivative must be negligible and not NaN
  for(int n=2; n<=12; n+=2) {
    sw.set("RATIONAL NN="+std::to_string(n)+" R_0=1 D_MAX=1e9 NOSTRETCH",error);
    sw.getRational(r);
    const float farValue=r.convert<float>().calculateSqr(1e16f,dfunc);
    os << n << "/" << 2*n << " at 1e8, float: " << (r.fixedPower==n && std::fabs(farValue)<=1.1e-16 && std::fabs(dfunc)<=3e-32 ? "ok" : "WRONG") << "\n";
  }
}

int main() {
  copies.open("copies");
  copies << std::setprecision(6);
  {
    PLMD::Keywords keys;
    SwitchingFunction::registerKeywords(keys);
    PLMD::Keywords keysa;
    SwitchingFunctionAccelerable::registerKeywords(keysa);
    copies << "registerKeywords: " << keys.exists("R_0") << keys.exists("NN") << keysa.exists("D_MAX") << "\n";
  }
//the test will output the value of the switch along with de difference of it and
//the same calculation under different settings (with squared/non squared input,
//with the "accelerable version and with custom)
  for(const auto &x: {
  std::tuple<std::string,std::string,std::string> {
  "COSINUS R_0=2.6",
  "CUSTOM FUNC=0.5*(cos(x*pi)+1) R_0=2.6 D_MAX=2.6",
  "cosinus"
}, {
  "EXP R_0=0.8 D_0=0.5 D_MAX=2.6",
  "CUSTOM FUNC=exp(-x) R_0=0.8 D_0=0.5 D_MAX=2.6",
  "exp"
}, {
  "GAUSSIAN R_0=1.0 D_0=0.0 D_MAX=2.6",
  "CUSTOM FUNC=exp(-x^2/2) R_0=1.0 D_0=0.0 D_MAX=2.6",
  "fastgaussian"
}, {
  "GAUSSIAN R_0=1.0 D_0=0.3 D_MAX=2.6",
  "CUSTOM FUNC=exp(-x^2/2) R_0=1.0 D_0=0.3 D_MAX=2.6",
  "gaussian"
}, {
  "RATIONAL R_0=1.3 NN=6 MM=10 D_MAX=2.6",
  "CUSTOM FUNC=(1-x^6)/(1-x^10) D_MAX=2.6 R_0=1.3",
  "fastrational"
}, {
  "RATIONAL R_0=1.3 D_MAX=2.6",
  "CUSTOM FUNC=(1-x^6)/(1-x^12) D_MAX=2.6 R_0=1.3",
  "fastrational_NNeq2MM"
}, {
  "RATIONAL R_0=1.3 NN=5 MM=11 D_MAX=2.6",
  "CUSTOM FUNC=(1-x^5)/(1-x^11) D_MAX=2.6 R_0=1.3",
  "rational"
}, {
  "RATIONAL R_0=1.3 NN=5 D_MAX=2.6",
  "CUSTOM FUNC=(1-x^5)/(1-x^10) D_MAX=2.6 R_0=1.3",
  "rational_NNeq2MM"
}, {
  "Q R_0=1.0 D_0=0.3 BETA=5.0 LAMBDA=1.0 REF=1.3 D_MAX=2.6",
  "CUSTOM FUNC=1/(1+exp(5.0*((x+0.3)-1.3))) R_0=1.0 D_0=0.3 D_MAX=2.6",
  "q"
}, {
  "TANH R_0=1.3 D_MAX=2.6",
  "CUSTOM FUNC=1-tanh(x) R_0=1.3 D_MAX=2.6",
  "tanh"
}, {
  "SMAP R_0=1.3 A=3 B=2 D_MAX=2.6",
  "CUSTOM FUNC=(1+(2^(3/2)-1)*x^3)^(-2/3) R_0=1.3 D_MAX=2.6",
  "smap"
}, {
  "CUBIC D_MAX=2.6 D_0=0.6",
//Here R_O = DMAX-D_0
  "CUSTOM FUNC=(x-1)^2*(1+2*x) R_0=2.0 D_0=0.6 D_MAX=2.6",
  "cubic"
}, {
  "RATIONAL R_0=1.3 NN=2 D_MAX=2.6",
  "CUSTOM FUNC=(1-x^2)/(1-x^4) D_MAX=2.6 R_0=1.3",
  "rational_fixed2"
}, {
  "RATIONAL R_0=1.3 NN=4 MM=8 D_MAX=2.6",
  "CUSTOM FUNC=(1-x^4)/(1-x^8) D_MAX=2.6 R_0=1.3",
  "rational_fixed4"
}, {
  "RATIONAL R_0=1.3 NN=8 D_MAX=2.6",
  "CUSTOM FUNC=(1-x^8)/(1-x^16) D_MAX=2.6 R_0=1.3",
  "rational_fixed8"
}, {
  "RATIONAL R_0=1.3 NN=10 D_MAX=2.6",
  "CUSTOM FUNC=(1-x^10)/(1-x^20) D_MAX=2.6 R_0=1.3",
  "rational_fixed10"
}, {
  "RATIONAL R_0=1.3 NN=12 D_MAX=2.6",
  "CUSTOM FUNC=(1-x^12)/(1-x^24) D_MAX=2.6 R_0=1.3",
  "rational_fixed12"
}, {
  "RATIONAL R_0=1.3 NN=14 D_MAX=2.6",
  "CUSTOM FUNC=(1-x^14)/(1-x^28) D_MAX=2.6 R_0=1.3",
  "fastrational_NNeq2MM_14"
}, {
  "RATIONAL R_0=1.0 D_0=0.3 NN=6 MM=12 D_MAX=2.6",
  "CUSTOM FUNC=(1-x^6)/(1-x^12) R_0=1.0 D_0=0.3 D_MAX=2.6",
  "rational_NNeq2MM_d0"
}
    }) {
    auto [definition, custom, name] = x;
    test (name,definition,custom);
    test (name,definition,custom,false);

  }
  testExact();

  // the powers returned by get_data(), also when they are known by the compiler (NN from 2 to 12, even, MM=2*NN)
  std::ofstream powers("powers");
  for (int nn=2; nn<=14; ++nn) {
    const std::string definition="RATIONAL R_0=1.3 D_MAX=2.6 NN="+std::to_string(nn);
    std::string error;
    SwitchingFunction sw;
    sw.set(definition,error);
    SwitchingFunctionAccelerable swa;
    swa.set(definition,error);
    powers << definition << ": " << error << sw.get_data().nn << " " << sw.get_data().mm
           << " accelerable " << swa.get_data().nn << " " << swa.get_data().mm << "\n";
  }

  return 0;
}
