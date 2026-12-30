#include "plumed/wrapper/Plumed.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>

struct Sample {
  PLMD::Plumed p;
  std::vector<double> x{1,1,1,3.5,1.2,1,2.1,3.3,1.4,1.1,2.2,3.4,
        2.2,1.1,1.05,.9,1.7,1.2,3.1,1.9,1.1,3.9,.8,1.3,
        2,3,2.2,1.6,3.8,1.2,1.3,2.3,2.6,.8,2.8,3.7};
  std::vector<double> f=std::vector<double>(36),mass=std::vector<double>(12,1);
  std::array<double,9> box{{9,0,0,0,10,0,0,0,11}},virial{};
  double value=0;
  Sample(const std::string& options,const std::string& groups,unsigned id,const std::string& extra="") {
    int precision=8,n=12;
    double dt=.001;
    p.cmd("setRealPrecision",&precision);
    p.cmd("setNatoms",&n);
    p.cmd("setTimestep",&dt);
    p.cmd("setLogFile",("chord-"+std::to_string(id)+".log").c_str());
    p.cmd("init");
    const std::string deck="c: VORONOI_DISTANCE KAPPA=3 CENTERS=1-4 ASSIGNED=5-12 REFERENCE=2 REDUCTION="+options+" "+groups+" "+extra;
    p.cmd("readInputLine",deck.c_str());
    p.cmd("readInputLine","b: BIASVALUE ARG=c");
    long rank=-1;
    p.cmd("getDataRank c",&rank);
    p.cmd("setMemoryForData c",&value);
  }
  void calc() {
    int step=5;
    std::fill(f.begin(),f.end(),0);
    virial.fill(0);
    p.cmd("setStep",&step);
    p.cmd("setPositions",x.data());
    p.cmd("setMasses",mass.data());
    p.cmd("setBox",box.data());
    p.cmd("setForces",f.data());
    p.cmd("setVirial",virial.data());
    p.cmd("prepareCalc");
    p.cmd("performCalcNoUpdate");
  }
};

int main() {
  unsigned id=0;
  double fd=0,vd=0,periodic=0;
  for(const std::string mode: {
        "CHORD_PAIR","FOURIER","DIPOLE NOPBC"
      }) {
    for(const std::string groups: {
          "GROUP1=1-4","GROUP1=1,2 GROUP2=3,4"
        }) {
      if(mode!="CHORD_PAIR" && groups!="GROUP1=1-4") {
        continue;
      }
      Sample a(mode,groups,id++);
      a.box= {{9,.7,.2,.3,10,.4,.1,.2,11}};
      a.calc();
      const auto x=a.x,f=a.f;
      const auto box=a.box,v=a.virial;
      const double original=a.value,h=1e-6;
      for(unsigned k=0; k<x.size(); ++k) {
        a.x=x;
        a.x[k]+=h;
        a.calc();
        const double plus=a.value;
        a.x[k]-=2*h;
        a.calc();
        fd=std::max(fd,std::fabs(f[k]+(plus-a.value)/(2*h)));
      }
      for(unsigned i=0; i<3; ++i)
        for(unsigned j=0; j<3; ++j) {
          double val[2];
          for(unsigned side=0; side<2; ++side) {
            a.x=x;
            a.box=box;
            const double e=side==0 ? h : -h;
            for(unsigned atom=0; atom<12; ++atom) {
              a.x[3*atom+j]+=e*x[3*atom+i];
            }
            for(unsigned row=0; row<3; ++row) {
              a.box[3*row+j]+=e*box[3*row+i];
            }
            a.calc();
            val[side]=a.value;
          }
          vd=std::max(vd,std::fabs(v[3*i+j]-(val[0]-val[1])/(2*h)));
        }
      if(mode=="DIPOLE NOPBC") {
        continue;
      }
      a.x=x;
      a.box=box;
      for(unsigned atom=0; atom<12; ++atom)
        for(unsigned axis=0; axis<3; ++axis) {
          a.x[3*atom+axis]+=.37;
          for(unsigned row=0; row<3; ++row) {
            a.x[3*atom+axis]+=(int((atom+row)%3)-1)*box[3*row+axis];
          }
        }
      a.calc();
      periodic=std::max(periodic,std::fabs(a.value-original));
      for(unsigned k=0; k<x.size(); ++k) {
        periodic=std::max(periodic,std::fabs(f[k]-a.f[k]));
      }
    }
  }
  unsigned rejected=0;
  for(const auto& extra: {
        "CHORD_EPS=-1","CHORD_EPS=1e-200","CHORD_EPS=1e200","NOPBC"
      }) {
    try {
      Sample bad("CHORD_PAIR","GROUP1=1,2,3,4",id++,extra);
    } catch(const std::exception& e) {
      const std::string message=e.what();
      if(message.find("CHORD_EPS must")!=std::string::npos || message.find("requires PBC")!=std::string::npos) {
        ++rejected;
      }
    }
  }
  // Symmetric assignments give defects +1 and -1. The centers are
  // 16 apart without wrapping, but only 4 apart across the periodic boundary.
  for(const std::string mode : {
        "CHORD_PAIR","FOURIER","DIPOLE NOPBC","DIPOLE","direct","indirect"
      }) {
    PLMD::Plumed p;
    int n=4,step=0;
    double dt=.001;
    std::array<double,9> box{{20,0,0,0,20,0,0,0,20}},virial{};
    std::array<double,12> x{{1,2,2, 17,2,2, 1,2.1,2, 17,2.1,2}}, f{};
    std::array<double,4> mass{{1,1,1,1}};
    p.cmd("setNatoms",&n);
    p.cmd("setTimestep",&dt);
    p.cmd("init");
    const bool bias=mode=="direct" || mode=="indirect";
    const std::string input="d: VORONOI_DISTANCE KAPPA=3 CENTERS=1,2 ASSIGNED=3,4 GROUP1=1,2 REFERENCE=0,2 REDUCTION=";
    p.cmd("readInputLine",(input+(bias ? "DIPOLE" : mode)).c_str());
    double value=0;
    if(bias) {
      if(mode=="indirect") {
        p.cmd("readInputLine","u: COMBINE ARG=d COEFFICIENTS=2 PERIODIC=NO");
      }
      p.cmd("readInputLine",mode=="indirect" ? "b: BIASVALUE ARG=u" : "b: BIASVALUE ARG=d");
    } else {
      long rank=-1;
      p.cmd("getDataRank d",&rank);
      p.cmd("setMemoryForData d",&value);
    }
    p.cmd("setStep",&step);
    p.cmd("setPositions",x.data());
    p.cmd("setMasses",mass.data());
    p.cmd("setBox",box.data());
    p.cmd("setForces",f.data());
    p.cmd("setVirial",virial.data());
    if(!bias) {
      p.cmd("calc");
      const double pi=std::acos(-1.);
      const bool dipole=mode=="DIPOLE" || mode=="DIPOLE NOPBC";
      const double length=dipole ? (mode=="DIPOLE" ? 4. : 16.) : 20.*std::sin(pi/5.)/pi;
      const double eps=dipole ? 1.e-6 : 0.01;
      if(!(std::fabs(value-(std::hypot(length,eps)-eps))<1.e-11)) {
        throw std::runtime_error("incorrect reference value for "+mode);
      }
      continue;
    }
    try {
      p.cmd("calc");
      throw std::runtime_error("accepted a periodic dipole bias");
    } catch(const std::exception& error) {
      if(std::string(error.what()).find("periodic DIPOLE is observation-only")==std::string::npos) {
        throw;
      }
    }
  }
  std::ofstream("metrics")<<fd<<" "<<vd<<" "<<periodic<<"\n";
  if(!(fd<=2e-6 && vd<=2e-6 && periodic<=2e-9 && rejected==4)) {
    throw std::runtime_error("distance reduction regression failed");
  }
  std::ofstream("output")<<"PASS distance reductions, atom and box derivatives, dipole guards\n";
}
