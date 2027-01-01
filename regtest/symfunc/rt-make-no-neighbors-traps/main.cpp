#include "plumed/wrapper/Plumed.h"
#include <cfenv>
#include <cmath>
#include <fstream>
#include <string>
#include <vector>

int main() {
  std::ifstream traj("trajectory.xyz");
  int natoms;
  traj>>natoms;
  traj.seekg(0);
  PLMD::Plumed p;
  p.cmd("setNatoms",&natoms);
  p.cmd("setLogFile","log");
  p.cmd("setPlumedDat","plumed.dat");
  p.cmd("init");
#ifdef __GLIBC__
  feenableexcept(FE_DIVBYZERO|FE_INVALID);
#endif
  int step=0;
  bool finite=true;
  while(traj>>natoms) {
    std::vector<double> x(3*natoms),f(3*natoms,0.0),m(natoms,1.0),box(9,0.0),virial(9,0.0);
    traj>>box[0]>>box[4]>>box[8];
    for(int i=0; i<natoms; ++i) {
      std::string name;
      traj>>name>>x[3*i]>>x[3*i+1]>>x[3*i+2];
    }
    p.cmd("setStep",&step);
    p.cmd("setPositions",x.data());
    p.cmd("setMasses",m.data());
    p.cmd("setBox",box.data());
    p.cmd("setForces",f.data());
    p.cmd("setVirial",virial.data());
    p.cmd("calc");
    for(const auto & v : f) {
      finite=finite && std::isfinite(v);
    }
    step++;
  }
  std::ofstream output("output");
  output<<step<<" steps, forces "<<(finite ? "finite" : "not finite")<<"\n";
}
