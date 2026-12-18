#include "plumed/wrapper/Plumed.h"

void run(bool unitsFirst, int step) {
  PLMD::Plumed p;
  p.cmd("setNatoms", 0);
  p.cmd("setTimestep", 1.0);
  if(unitsFirst) {
    p.cmd("setMDEnergyUnits", 4.184);
    p.cmd("setKbT", 0.5);
  } else {
    p.cmd("setKbT", 0.5);
    p.cmd("setMDEnergyUnits", 4.184);
  }
  p.cmd("setPlumedDat", "plumed.dat");
  p.cmd("init");
  p.cmd("setStep", step);
  p.cmd("calc");
}

int main() {
  run(true, 0);
  run(false, 1);
}
