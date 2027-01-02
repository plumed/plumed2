#include "plumed/wrapper/Plumed.h"
#include <fstream>
#include <string>

// Invalid widths and deposition strides must fail at input parsing, before
// their first division or modulo in a simulation.
// A restart of OPES_EXPANDED from a DELTAFS file with repeated names, or from an empty STATE file, must fail too.
int main() {
  std::ofstream output("output");
  bool passed=true;
  for(const std::string mode : {
        "OPES_METAD", "OPES_METAD_EXPLORE"
      }) {
    for(const std::string parameters : {
          "PACE=0 SIGMA=0.25",
          "PACE=-1 SIGMA=0.25",
          "PACE=1 SIGMA=0",
          "PACE=1 SIGMA=-0.25",
          "PACE=1 SIGMA=0.25 SIGMA_MIN=0",
          "PACE=1 SIGMA=0.25 SIGMA_MIN=-0.1"
        }) {
      bool rejected=false;
      try {
        PLMD::Plumed p;
        const int natoms=2;
        const double timestep=0.001, kbt=2.49433863;
        p.cmd("setNatoms",&natoms);
        p.cmd("setTimestep",&timestep);
        p.cmd("setKbT",&kbt);
        p.cmd("init");
        p.cmd("readInputLine","d: DISTANCE ATOMS=1,2 NOPBC");
        const std::string input="b: "+mode+" ARG=d TEMP=300 BARRIER=10 "+parameters;
        p.cmd("readInputLine",input.c_str());
      } catch(const std::exception& e) {
        rejected=std::string(e.what()).find("greater than zero")!=std::string::npos;
      }
      output << mode << " " << parameters << " " << (rejected ? "PASS" : "FAIL") << "\n";
      passed=passed && rejected;
    }
  }
  {
    std::ofstream deltafs("deltafs_repeated.data");
    deltafs << "#! FIELDS time rct DeltaF_300 DeltaF_400 DeltaF_400 print_stride\n0 0 0 1 2 10\n";
  }
  bool rejected=false;
  try {
    PLMD::Plumed p;
    const int natoms=2;
    p.cmd("setNatoms",&natoms);
    p.cmd("init");
    p.cmd("readInputLine","RESTART");
    p.cmd("readInputLine","d: DISTANCE ATOMS=1,2 NOPBC");
    p.cmd("readInputLine","e: ECV_MULTITHERMAL ARG=d TEMP=300 TEMP_SET_ALL=300,400,400.0001");
    p.cmd("readInputLine","b: OPES_EXPANDED ARG=e.* PACE=10 FILE=deltafs_repeated.data");
  } catch(const std::exception& e) {
    rejected=std::string(e.what()).find("have the same name")!=std::string::npos;
  }
  output << "OPES_EXPANDED restart with repeated names " << (rejected ? "PASS" : "FAIL") << "\n";
  passed=passed && rejected;
  // the STATE file can be empty if the run was stopped while writing it
  for(const std::string content : {
        "", "#! FIELDS time d DeltaF\n#! SET counter 10\n#! SET rct 0\n"
      }) {
    {
      std::ofstream state("state_empty.data");
      state << content;
    }
    rejected=false;
    try {
      PLMD::Plumed p;
      const int natoms=2;
      p.cmd("setNatoms",&natoms);
      p.cmd("init");
      p.cmd("readInputLine","RESTART");
      p.cmd("readInputLine","d: DISTANCE ATOMS=1,2 NOPBC");
      p.cmd("readInputLine","e: ECV_MULTITHERMAL ARG=d TEMP=300 TEMP_SET_ALL=300,400");
      p.cmd("readInputLine","b: OPES_EXPANDED ARG=e.* PACE=10 STATE_RFILE=state_empty.data");
    } catch(const std::exception& e) {
      rejected=std::string(e.what()).find("no DeltaF values found")!=std::string::npos;
    }
    output << "OPES_EXPANDED restart from a STATE file " << (content.empty() ? "that is empty " : "with only the header ") << (rejected ? "PASS" : "FAIL") << "\n";
    passed=passed && rejected;
  }
  return passed ? 0 : 1;
}
