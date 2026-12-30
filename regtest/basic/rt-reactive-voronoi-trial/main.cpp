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

}

int main() {
  std::ofstream out("output");
  const bool slowFirst=checkTrial(true),fastFirst=checkTrial(false);
  const bool trial=slowFirst && fastFirst;
  out<<(trial ? "PASS shared list after trial" : "trial mismatch")<<"\n";
  return trial ? 0 : 1;
}
