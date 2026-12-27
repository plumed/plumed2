#include "plumed/wrapper/Plumed.h"
#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>

namespace {

struct Observables {
  double bias=0;
  std::array<double,9> forces{}, virial{};
};

struct System {
  PLMD::Plumed p;
  std::array<double,9> x{},box{{10,0,0,0,10,0,0,0,10}};
  std::array<double,3> masses{{1,1,1}};
  explicit System(const std::string& name) {
    p.cmd("setNatoms",3);
    p.cmd("setTimestep",.001);
    p.cmd("setLogFile",(name+".log").c_str());
    p.cmd("init");
  }
  Observables evaluate(int step,bool trial=false) {
    Observables result;
    p.cmd("setStep",step);
    p.cmd("setPositions",x.data());
    p.cmd("setBox",box.data());
    p.cmd("setMasses",masses.data());
    p.cmd("setForces",result.forces.data());
    p.cmd("setVirial",result.virial.data());
    if(trial) {
      p.cmd("prepareCalc");
      p.cmd("performCalcNoForces");
    } else {
      p.cmd("calc");
    }
    p.cmd("getBias",&result.bias);
    return result;
  }
};

Observables afterTrial(bool slowFirst,bool fresh) {
  System s(std::string(slowFirst ? "slow" : "fast")+(fresh ? "-fresh" : "-shared"));
  const std::string common=": VORONOI_COORDINATION CENTERS=1,2 ASSIGNED=3 SELECT=1 REFERENCE=0 KAPPA=2 NOPBC NLIST NL_CUTOFF=1.1 ";
  const auto options=common+(fresh ? "NL_STRIDE=1 NO_SHARE" : "NL_STRIDE=5");
  const std::string slow="slow"+options,fast="fast"+options;
  s.p.cmd("readInputLine",(slowFirst ? slow : fast).c_str());
  s.p.cmd("readInputLine",(slowFirst ? fast : slow).c_str());
  s.p.cmd("readInputLine","RESTRAINT ARG=slow AT=0 KAPPA=1 STRIDE=2");
  s.p.cmd("readInputLine","RESTRAINT ARG=fast AT=0 KAPPA=1");
  s.x[3]=1;
  s.x[6]=.2;
  s.evaluate(0);
  // Only fast runs in the trial. Its new list excludes center 1.
  s.x[6]=1.2;
  s.evaluate(1,true);
  // The first ordinary consumer may have been inactive during the trial.
  s.x[6]=.2;
  return s.evaluate(2);
}

bool near(double a,double b) {
#if defined(__INTEL_LLVM_COMPILER)
  // An unordered comparison must fail the check.
#pragma float_control(precise, on)
#endif
  return std::abs(a-b)<=1.e-12;
}

bool checkTrial(bool slowFirst) {
  const auto a=afterTrial(slowFirst,false), b=afterTrial(slowFirst,true);
  std::cout<<std::setprecision(16)<<"slow_first "<<slowFirst<<" shared/fresh bias "<<a.bias<<" "<<b.bias
           <<" assigned force "<<a.forces[6]<<" "<<b.forces[6]<<" virial xx "<<a.virial[0]<<" "<<b.virial[0]<<"\n";
  if(!near(a.bias,b.bias) || !(b.bias>0)) {
    return false;
  }
  for(unsigned k=0; k<9; ++k) {
    if(!near(a.forces[k],b.forces[k]) || !near(a.virial[k],b.virial[k])) {
      return false;
    }
  }
  return true;
}

bool checkSkin() {
  System s("skin");
  s.p.cmd("readInputLine","v: VORONOI_COORDINATION CENTERS=1,2 ASSIGNED=3 SELECT=1 REFERENCE=0 KAPPA=2 NOPBC NLIST NL_CUTOFF=1 NL_SKIN=0.4 NL_STRIDE=5");
  s.p.cmd("readInputLine","BIASVALUE ARG=v");
  // Center 2 is in the buffer but beyond the physical cutoff.
  s.x= {{1,0,0, 3,0,0, 1.8,0,0}};
  const auto result=s.evaluate(0);
  std::cout<<"skin bias "<<result.bias<<" force "<<result.forces[0]<<" virial "<<result.virial[0]<<"\n";
  for(unsigned i=0; i<9; ++i) {
    if(!near(result.forces[i],0) || !near(result.virial[i],0)) {
      return false;
    }
  }
  return near(result.bias,1);
}

bool checkPosition(const std::string& axis,bool nopbc,bool tilt=true) {
  const auto name=axis+(nopbc ? "-direct" : "-pbc")+(tilt ? "-tilted" : "-aligned");
  {
    System s(name);
    const auto command="v: VORONOI_POSITION CENTERS=1 ASSIGNED=3 REFERENCE=0 KAPPA=2 ORIGIN=0 NORMALIZE AXIS="+axis+(nopbc ? " NOPBC" : "");
    s.p.cmd("readInputLine",command.c_str());
    s.p.cmd("readInputLine","BIASVALUE ARG=v");
    // Unit defect at x=z=1. The second lattice vector tilts towards x.
    s.x= {{1,1,1, 2,2,2, 1,1.2,1}};
    if(!near(s.evaluate(0).bias,1)) {
      return false;
    }
    s.box[3]=tilt ? 2 : 0;
    if(!near(s.evaluate(1).bias,1)) {
      return false;
    }
    for(unsigned k=0; k<9; ++k) {
      s.x[k]+=s.box[3+k%3];
    }
    // Keep the fixed Cartesian definition, including its image dependence.
    const double shifted=s.evaluate(2).bias;
    std::cout<<name<<" after lattice shift "<<shifted<<"\n";
    if(!near(shifted,axis=="X" && tilt ? 3 : 1)) {
      return false;
    }
  }
  std::ifstream in(name+".log");
  unsigned warnings=0;
  for(std::string line; std::getline(in,line);) {
    if(line.find("Cartesian projection can depend on the periodic image")!=std::string::npos) {
      ++warnings;
    }
  }
  std::cout<<name<<" warnings "<<warnings<<"\n";
  return in.eof() && warnings==unsigned(axis=="X" && !nopbc && tilt);
}

}

int main() {
  std::ofstream out("output");
  const bool slowFirst=checkTrial(true),fastFirst=checkTrial(false);
  const bool trial=slowFirst && fastFirst;
  const bool position=checkPosition("X",true) && checkPosition("Z",false) &&
                      checkPosition("X",false,false) && checkPosition("X",false);
  out<<(trial ? "PASS shared list after trial" : "trial mismatch")<<"\n";
  out<<(position ? "PASS Cartesian projection and warning" : "warning mismatch")<<"\n";
  const bool skin=checkSkin();
  out<<(skin ? "PASS skin excludes outer pairs" : "skin mismatch")<<"\n";
  return trial && position && skin ? 0 : 1;
}
