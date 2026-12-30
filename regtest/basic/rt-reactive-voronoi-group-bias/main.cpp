#include "plumed/wrapper/Plumed.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>

using Coordinates=std::array<double,24>;
using Matrix=std::array<double,9>;

struct Frame {
  // Two centers are across the x boundary from both queries, far from image ties.
  Coordinates x{{
      .8,1.1,1.8, 6.45,1.9,1.05, 1.7,2.4,1.3, 6.3,1.05,2.35,
      .9,2.9,2.6, 1.6,.7,.6, .05,1.4,1.1, .7,2.3,1.85
    }};
  Matrix box{{7,0,0,0,8,0,0,0,9}};
};

struct System {
  PLMD::Plumed p;
  std::array<double,8> mass;
  Coordinates force;
  Matrix virial;

  explicit System(unsigned order,bool numerical=false) {
    int precision=8,atoms=mass.size();
    double dt=.001;
    mass.fill(1);
    p.cmd("setRealPrecision",&precision);
    p.cmd("setNatoms",&atoms);
    p.cmd("setTimestep",&dt);
    p.cmd("setLogFile",("group-"+std::to_string(order)+(numerical ? "-numerical.log" : ".log")).c_str());
    p.cmd("init");
    // The built-in forward difference perturbs box elements by sqrt(epsilon)
    // in internal units. Keep those elements near unity and rescale KAPPA
    // inversely so that scores, forces in MD units and strain are unchanged.
    if(numerical) {
      p.cmd("readInputLine","UNITS LENGTH=8");
    }
    const std::string action="v: VORONOI_GROUP CENTERS=1-6 ASSIGNED=7,8 GROUPS=1,2,1,3,2,3 "
                             "REFERENCE=0 POWER=2 BIASABLE ORDER="+std::to_string(order)+
                             (numerical ? " KAPPA=13.6 NUMERICAL_DERIVATIVES" : " KAPPA=1.7");
    p.cmd("readInputLine",action.c_str());
    p.cmd("readInputLine","b: RESTRAINT ARG=v AT=0 KAPPA=2");
  }

  double energy(Frame frame) {
    int step=7;
    force.fill(0);
    virial.fill(0);
    p.cmd("setStep",&step);
    p.cmd("setPositions",frame.x.data());
    p.cmd("setMasses",mass.data());
    p.cmd("setBox",frame.box.data());
    p.cmd("setForces",force.data());
    p.cmd("setVirial",virial.data());
    p.cmd("prepareCalc");
    p.cmd("performCalcNoUpdate");
    double bias=0;
    p.cmd("getBias",&bias);
    const auto finite=[](double x) {
      return std::isfinite(x);
    };
    if(!finite(bias) || !std::all_of(force.begin(),force.end(),finite) ||
        !std::all_of(virial.begin(),virial.end(),finite)) {
      throw std::runtime_error("non-finite group bias, force or virial");
    }
    return bias;
  }
};

bool check(unsigned order,double expected) {
  System system(order);
  const Frame initial;
  const double bias=system.energy(initial);
  const auto force=system.force;
  const auto virial=system.virial;
  const double h=1e-6;
  double fd=0,vd=0;
  for(unsigned i=0; i<force.size(); ++i) {
    Frame plus=initial,minus=initial;
    plus.x[i]+=h;
    minus.x[i]-=h;
    const double ep=system.energy(plus);
    const double em=system.energy(minus);
    fd=std::max(fd,std::abs(force[i]+(ep-em)/(2*h)));
  }
  // PLUMED returns +dE/dstrain. Deform positions and box rows together.
  for(unsigned i=0; i<3; ++i) {
    for(unsigned j=0; j<3; ++j) {
      const auto deformed=[&](double strain) {
        Frame frame=initial;
        for(unsigned k=0; k<frame.x.size(); k+=3) {
          frame.x[k+j]+=strain*initial.x[k+i];
        }
        for(unsigned k=0; k<frame.box.size(); k+=3) {
          frame.box[k+j]+=strain*initial.box[k+i];
        }
        return system.energy(frame);
      };
      const double ep=deformed(h);
      const double em=deformed(-h);
      vd=std::max(vd,std::abs(virial[3*i+j]-(ep-em)/(2*h)));
    }
  }
  // Check PLUMED's forward differences as well as the independent central ones.
  System numerical(order,true);
  const double ndBias=numerical.energy(initial);
  double nd=0;
  for(unsigned i=0; i<force.size(); ++i) {
    nd=std::max(nd,std::abs(force[i]-numerical.force[i]));
  }
  for(unsigned i=0; i<virial.size(); ++i) {
    nd=std::max(nd,std::abs(virial[i]-numerical.virial[i]));
  }
  std::cout<<"order "<<order<<" bias_error "<<std::abs(bias-expected)
           <<" coordinate_fd "<<fd<<" strain_fd "<<vd<<" plumed_fd "<<nd<<"\n";
  const auto nonzero=[](double x) {
    return std::abs(x)>1e-4;
  };
  return std::abs(bias-expected)<1e-12 && fd<2e-6 && vd<2e-6 &&
         std::abs(ndBias-expected)<1e-12 && nd<2e-6 &&
         std::any_of(force.begin(),force.end(),nonzero) && std::any_of(virial.begin(),virial.end(),nonzero);
}

int main() {
  // Reference energies from exhaustive subset enumeration by group multiplicity.
  // With b_h=1-sum_c P_h(c)^2, POWER=2 gives E=(b_7^2+b_8^2)^2.
  const bool small=check(2,0.8976692851763025);
  const bool general=check(5,0.4353216089848422);
  const bool pass=small && general;
  std::ofstream("output")<<(pass ? "PASS" : "FAIL")<<" group bias, forces and virial\n";
  return pass ? 0 : 1;
}
