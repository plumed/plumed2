
#include "plumed/tools/SwitchingFunction.h"
#include "plumed/tools/RationalSwitch.h"
#include <cmath>
#include <fstream>
#include <iostream>
#include <iomanip>
#include <ostream>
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
    if(std::fabs(v1-v2)>1e-9 || std::fabs(d1-d2)>1e-9) {
      return "DIFFERENT at "+std::to_string(point);
    }
  }
  return "same";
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

  return 0;
}
