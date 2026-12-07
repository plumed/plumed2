#include "plumed/wrapper/Plumed.h"
#include <array>
#include <cstring>
#include <fstream>
#include <functional>
#include <string>
#include <vector>

// Less frequently used commands of the cmd interface (PlumedMain, GREX and CLTool),
// and the errors that they give when used incorrectly.

static std::ofstream out("output");

// runs f and reports whether it throws an exception whose message contains msg
static void throws(const std::string& what,const std::function<void()>& f,const std::string& msg) {
  std::string result="no error";
  try {
    f();
  } catch(const std::exception& e) {
    result=std::strstr(e.what(),msg.c_str())?"expected error":std::string("unexpected error: ")+e.what();
  }
  out<<what<<": "<<result<<"\n";
}

static void initialized(PLMD::Plumed& p,int natoms=2) {
  p.cmd("setNatoms",natoms);
  p.cmd("setLogFile","/dev/null");
  p.cmd("init");
}

int main() {
  // natural units: kB=1, so that the temperature in the log is kT
  {
    PLMD::Plumed p;
    p.cmd("setNaturalUnits");
    p.cmd("setNatoms",2);
    p.cmd("setLogFile","natural.log");
    p.cmd("init");
    p.cmd("readInputLine","kt: CONSTANT VALUE=1");
    p.cmd("readInputLine","t: EXTRACV NAME=t");
  }

  // read with a file name, and the rank of a value with its type
  {
    std::ofstream dat("other.dat");
    dat<<"d: DISTANCE ATOMS=1,2 NOPBC\n";
  }
  {
    PLMD::Plumed p;
    initialized(p);
    p.cmd("read","other.dat");
    long rank=-1;
    p.cmd("getDataRank d value",&rank);
    out<<"rank of d: "<<rank<<"\n";
  }

  // read without a file name reads plumed.dat
  {
    std::ofstream dat("plumed.dat");
    dat<<"d: DISTANCE ATOMS=1,2 NOPBC\n";
    dat<<"PRINT ARG=d FILE=colvar\n";
  }
  {
    PLMD::Plumed p;
    initialized(p);
    p.cmd("read");
    std::array<double,6> pos{{0,0,0,1,2,2}},forces{};
    std::array<double,2> masses{{1,1}};
    std::array<double,9> box{},virial{};
    p.cmd("setStep",0);
    p.cmd("setPositions",pos.data(),6);
    p.cmd("setForces",forces.data(),6);
    p.cmd("setMasses",masses.data(),2);
    p.cmd("setBox",box.data(),9);
    p.cmd("setVirial",virial.data(),9);
    p.cmd("calc");
  }

  // a value passed with PUT and its force
  {
    PLMD::Plumed p;
    initialized(p,0);
    p.cmd("readInputLines","ext: PUT UNIT=number PERIODIC=NO MUTABLE\nRESTRAINT ARG=ext AT=0 KAPPA=2\n");
    double val=1.5,force=0.0;
    p.cmd("setStep",0);
    p.cmd("setValue ext",&val);
    p.cmd("setValueForces ext",&force);
    p.cmd("calc");
    out<<"force on a PUT value: "<<force<<"\n";
  }

  // ENERGY: the energy is needed only at the steps where it is used
  {
    PLMD::Plumed p;
    initialized(p);
    int needed=-1;
    p.cmd("isEnergyNeeded",&needed);
    out<<"energy needed without ENERGY: "<<needed<<"\n";
    p.cmd("readInputLines","e: ENERGY\nPRINT ARG=e FILE=energy STRIDE=2\n");
    std::array<double,6> pos{{0,0,0,1,2,2}},forces{};
    std::array<double,2> masses{{1,1}};
    std::array<double,9> box{},virial{};
    for(int step=0; step<2; step++) {
      double energy=10.0+step;
      p.cmd("setStep",step);
      p.cmd("setPositions",pos.data(),6);
      p.cmd("setForces",forces.data(),6);
      p.cmd("setMasses",masses.data(),2);
      p.cmd("setBox",box.data(),9);
      p.cmd("setVirial",virial.data(),9);
      p.cmd("prepareDependencies");
      p.cmd("isEnergyNeeded",&needed);
      out<<"energy needed at step "<<step<<": "<<needed<<"\n";
      p.cmd("setEnergy",&energy);
      p.cmd("shareData");
      p.cmd("performCalc");
    }
  }

  // exchange patterns and module checks
  {
    PLMD::Plumed p;
    initialized(p);
    p.cmd("readInputLine","RANDOM_EXCHANGES SEED=7");
    int flag=-1;
    p.cmd("getExchangesFlag",&flag);
    out<<"exchange flag with RANDOM_EXCHANGES: "<<flag<<"\n";
    p.cmd("setExchangesSeed",11);
    int available=-1;
    p.cmd("checkModule colvar",&available);
    out<<"module colvar available: "<<available<<"\n";
    p.cmd("checkModule not-a-module",&available);
    out<<"module not-a-module available: "<<available<<"\n";
  }

  // error handler: set and reset
  {
    PLMD::Plumed p;
    // same layout as the handler stored by PlumedMain (kept for backward compatibility)
    struct {
      void* ptr;
      void(*handler)(void* ptr,int code,const char*);
    } handler{nullptr,nullptr};
    p.cmd("setErrorHandler",&handler);
    p.cmd("setErrorHandler",nullptr);
  }

  // metadata for the input builder
  throws("getInputBuilderJSON before getInputBuilderJSONLength",[]() {
    PLMD::Plumed p;
    std::vector<int> buffer(10);
    p.cmd("getInputBuilderJSON",buffer.data(),buffer.size());
  },"call getInputBuilderJSONLength before");
  throws("getInputBuilderJSON with a small buffer",[]() {
    PLMD::Plumed p;
    int length=0;
    p.cmd("getInputBuilderJSONLength",&length);
    std::vector<int> buffer(10);
    p.cmd("getInputBuilderJSON",buffer.data(),buffer.size());
  },"is too small");

  {
    PLMD::Plumed p;
    int length=0;
    p.cmd("getInputBuilderJSONLength",&length);
    std::vector<int> buffer(length);
    p.cmd("getInputBuilderJSON",buffer.data(),buffer.size());
    out<<"input builder metadata starts with {: "<<(length>0 && buffer[0]=='{')<<"\n";
  }

  // GREX
  {
    PLMD::Plumed p;
    int init=-1;
    p.cmd("GREX initialized",&init);
    out<<"GREX initialized before init: "<<init<<"\n";
    p.cmd("GREX init");
    p.cmd("GREX initialized",&init);
    out<<"GREX initialized after init: "<<init<<"\n";
    double delta=-1.0;
    p.cmd("GREX getForeignDeltaBias",&delta);
    out<<"GREX foreign delta bias before any exchange: "<<delta<<"\n";
  }
  throws("unknown GREX command",[]() {
    PLMD::Plumed p;
    p.cmd("GREX not-a-command");
  },"cannot interpret cmd");
  throws("unknown CLTool command",[]() {
    PLMD::Plumed p;
    p.cmd("CLTool not-a-command");
  },"cannot interpret cmd");

  // inputs that are not valid
  throws("setValueForces before init",[]() {
    PLMD::Plumed p;
    double force=0.0;
    p.cmd("setValueForces ext",&force);
  },"init");
  throws("setNaturalUnits after init",[]() {
    PLMD::Plumed p;
    initialized(p);
    p.cmd("setNaturalUnits");
  },"init");
  throws("stop requested without a stop flag",[]() {
    PLMD::Plumed p;
    initialized(p);
    p.cmd("readInputLines","d: DISTANCE ATOMS=1,2 NOPBC\nCOMMITTOR ARG=d BASIN_LL1=0 BASIN_UL1=10 STRIDE=1\n");
    std::array<double,6> pos{{0,0,0,1,0,0}},forces{};
    std::array<double,2> masses{{1,1}};
    std::array<double,9> box{},virial{};
    p.cmd("setStep",0);
    p.cmd("setPositions",pos.data(),6);
    p.cmd("setForces",forces.data(),6);
    p.cmd("setMasses",masses.data(),2);
    p.cmd("setBox",box.data(),9);
    p.cmd("setVirial",virial.data(),9);
    p.cmd("calc");
  },"stop events");
  return 0;
}
