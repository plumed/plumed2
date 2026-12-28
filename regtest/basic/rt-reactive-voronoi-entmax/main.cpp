#include "plumed/wrapper/Plumed.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>

struct Result {
  double value=0;
  std::vector<double> forces;
  std::array<double,9> virial{};
};

Result evaluate(const std::vector<double>& positions, const std::string& options, double tilt=0.0, double height=20.0) {
  PLMD::Plumed p;
  int natoms=positions.size()/3, step=0;
  double dt=0.001;
  std::array<double,9> box{{20,0,0,tilt,20,0,0,0,height}};
  std::vector<double> masses(natoms,1.0);
  Result result;
  result.forces.resize(positions.size());
  p.cmd("setNatoms",&natoms);
  p.cmd("setTimestep",&dt);
  p.cmd("init");
  p.cmd("readInputLine",("v: VORONOI_DISTANCE KAPPA=3 ASSIGNMENT=ENTMAX15 "+options).c_str());
  p.cmd("readInputLine","b: BIASVALUE ARG=v");
  p.cmd("setStep",&step);
  p.cmd("setPositions",positions.data());
  p.cmd("setBox",box.data());
  p.cmd("setMasses",masses.data());
  p.cmd("setForces",result.forces.data());
  p.cmd("setVirial",result.virial.data());
  p.cmd("calc");
  p.cmd("getBias",&result.value);
  return result;
}

void near(double a, double b, double tolerance) {
  if(!(std::abs(a-b)<=tolerance)) {
    throw std::runtime_error("distance reduction mismatch");
  }
}
// Atom 7 has n equidistant owners, while atom 8 belongs to center 6.
// The two x-directed scores have opposite slopes, so dp_1/dx_7=3/sqrt(n).
void checkEqualCompetitors() {
  const std::string options="NOPBC CENTERS=1-6 ASSIGNED=7,8 GROUP1=1 GROUP2=6 REFERENCE=0";
  for(unsigned n=2; n<=5; ++n) {
    std::vector<double> x{1,0,0, -1,0,0, 0,1,0, 0,-1,0, 0,0,1, 5,0,0, 0,0,0, 5,0.1,0};
    // Move all other competitors beyond the exact support threshold.
    for(unsigned i=3*n; i<15; ++i) {
      x[i]*=2;
    }
    const auto result=evaluate(x,options);
    const double force=12./std::sqrt(double(n));
    near(result.value,-4./n,1.e-11);
    near(result.forces[18],force,1.e-11);
    // The MD interface returns the strain derivative of the applied bias.
    near(result.virial[0],force*(1.-2./n)-4./n,1.e-11);
  }
}


int main() {
  checkEqualCompetitors();
  std::vector<double> x;
  for(unsigned i=0; i<512; ++i) {
    x.insert(x.end(), {2.5*(i%8),2.5*((i/8)%8),2.5*(i/64)});
  }
  x.insert(x.end(), {1.25,0.0,0.0});
  const std::string options="CENTERS=1-512 ASSIGNED=513 GROUP1=1-512 REFERENCE=0 BACKEND=AUTO";
  // Include asymmetric assignments without changing the relevant images.
  for(double offset : {
        0.,0.125,-0.125
      }) {
    x[3*512]=1.25+offset;
    const auto local=evaluate(x,options);
    const auto complete=evaluate(x,options,0.01);
    const auto left=evaluate(x,options,0.01,-20.0);
    near(left.value,complete.value,1.e-13);
    near(local.value,complete.value,1.e-13);
    if(offset==0.) {
      near(local.value,-0.625,1.e-13);
    } else if(!(std::abs(local.forces[3*512])>0.1)) {
      throw std::runtime_error("missing asymmetric transfer force");
    }
    for(unsigned i=0; i<x.size(); ++i) {
      near(local.forces[i],complete.forces[i],1.e-12);
      near(left.forces[i],complete.forces[i],1.e-12);
    }
    for(unsigned i=0; i<9; ++i) {
      near(local.virial[i],complete.virial[i],1.e-12);
      near(left.virial[i],complete.virial[i],1.e-12);
    }
  }
  // The first defect is zero but its derivative contributes to the force.
  const auto zero=evaluate({0,0,0,2.5,0,0,1.25,0,0},
                           "CENTERS=1,2 ASSIGNED=3 REFERENCE=0.5,0 GROUP1=1 GROUP2=2");
  near(zero.value,0.,1.e-13);
  near(zero.forces[6],-1.25*3/std::sqrt(2.),1.e-12);
  // A distant query outside the NOPBC bins must still get an owner.
  const auto far=evaluate({0,0,0,1,0,0,1.e10,0,0},
                          "CENTERS=1,2 ASSIGNED=3 REFERENCE=1,0 GROUP1=1,2 NOPBC");
  near(far.value,1.,1.e-13);
  std::ofstream("output")<<"Entmax15 values, forces and virials OK\n";
}
