// SAXS and SANS with ONEBEAD and a solvation stride: an auxiliary evaluation
// (trial, repeated force, calculation-only) with other coordinates at a solvation
// update must not change the following steps, so that they also match a restart
// from the checkpoint, which rebuilds the form factors of the last regular update.
#define __PLUMED_WRAPPER_LIBCXX11 1
#define __PLUMED_WRAPPER_LIBCXX17 1
#include "plumed/wrapper/Plumed.h"
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

// the frames of traj.xyz, converted from A to nm
std::vector<std::vector<double>> readFrames() {
  std::ifstream in("traj.xyz");
  std::vector<std::vector<double>> frames;
  unsigned n;
  while(in>>n) {
    std::string line;
    std::getline(in,line);
    std::getline(in,line);
    std::vector<double> x(3*n);
    for(unsigned i=0; i<n; ++i) {
      std::string name;
      in>>name>>x[3*i]>>x[3*i+1]>>x[3*i+2];
    }
    for(auto & v : x) {
      v*=0.1;
    }
    frames.push_back(x);
  }
  return frames;
}

std::string slurp(const std::string& name) {
  std::ifstream in(name);
  std::stringstream ss;
  ss<<in.rdbuf();
  return ss.str();
}

// mode 0: no auxiliary evaluation; 1: repeated force evaluation (evaluation mode 1);
// 2: replica-exchange trial; 3: energy of a trial geometry (calculation without forces);
// 4: auxiliary potential with unchanged geometry (evaluation mode 2)
std::string run(const std::vector<std::vector<double>>& frames,int mode) {
  const std::string out="SCATTERING"+std::to_string(mode);
  {
    const unsigned natoms=frames[0].size()/3;
    PLMD::Plumed p;
    std::vector<double> x,f(3*natoms),masses(natoms,1.0),box(9,0.0),virial(9);
    p.cmd("setNatoms",natoms);
    p.cmd("setTimestep",0.001);
    p.cmd("setLogFile","plumed.log");
    p.cmd("init");
    p.cmd("readInputLine","MOLINFO STRUCTURE=protein.pdb");
    p.cmd("readInputLine","saxs: SAXS NOPBC ATOMS=1-792 ONEBEAD SOLVATION_CORRECTION=0.25 SOLVATION_STRIDE=4 SASA_CUTOFF=1.15 QVALUE1=0.02 QVALUE2=0.10 QVALUE3=0.25");
    p.cmd("readInputLine","sans: SANS NOPBC ATOMS=1-792 ONEBEAD SOLVATION_CORRECTION=0.1 DEUTER_CONC=0.5 SOLVATION_STRIDE=4 SASA_CUTOFF=1.15 QVALUE1=0.02 QVALUE2=0.10 QVALUE3=0.25");
    p.cmd("readInputLine","PRINT ARG=saxs.q-0,saxs.q-1,saxs.q-2,sans.q-0,sans.q-1,sans.q-2 FILE="+out+" FMT=%.17g");
    auto bind=[&](int step,unsigned frame) {
      x=frames[frame];
      std::fill(f.begin(),f.end(),0.0);
      std::fill(virial.begin(),virial.end(),0.0);
      p.cmd("setStep",step);
      p.cmd("setPositions",x.data());
      p.cmd("setMasses",masses.data());
      p.cmd("setBox",box.data());
      p.cmd("setForces",f.data());
      p.cmd("setVirial",virial.data());
    };
    for(int step=0; step<10; ++step) {
      bind(step,step%frames.size());
      p.cmd("calc");
      if(mode>0 && step==4) {
        // another frame, with other exposed residues (the same one in mode 4)
        bind(step,mode==4 ? step : 7);
        if(mode==1 || mode==4) {
          p.cmd("setEvaluationMode",mode==1 ? 1 : 2);
        }
        if(mode==2) {
          p.cmd("setExchangeStep",1);
        }
        p.cmd("prepareCalc");
        p.cmd(mode==1 || mode==2 ? "performCalcNoUpdate" : "performCalcNoForces");
        if(mode==1 || mode==4) {
          p.cmd("setEvaluationMode",0);
        }
        if(mode==2) {
          p.cmd("setExchangeStep",0);
        }
      }
    }
  }
  return slurp(out);
}

int main() {
  const auto frames=readFrames();
  const auto control=run(frames,0);
  for(int mode : {
        1,2,3,4
      }) {
    if(run(frames,mode)!=control) {
      throw std::runtime_error("auxiliary evaluation "+std::to_string(mode)+" changed the following steps");
    }
  }
  std::ofstream("output")<<"SAXS/SANS ONEBEAD: auxiliary evaluations at a solvation update do not change the following steps: OK\n";
}
