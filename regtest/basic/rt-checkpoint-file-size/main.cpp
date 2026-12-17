#include "plumed/wrapper/Plumed.h"
#include <exception>
#include <fstream>
#include <iostream>
#include <iterator>
#include <string>

static void setup(PLMD::Plumed& p,const char* checkpoint,const char* log) {
  p.cmd("setNatoms",0);
  p.cmd("setTimestep",1.0);
  p.cmd("setLogFile",log);
  p.cmd("init");
  p.cmd("readInputLine",checkpoint);
  p.cmd("readInputLines",
        "x: CONSTANT VALUE=1\n"
        "PRINT ARG=x FILE=COLVAR1\n"
        "PRINT ARG=x FILE=COLVAR2\n");
}

static std::string readFile(const char* path) {
  std::ifstream in(path,std::ios::binary);
  return {std::istreambuf_iterator<char>(in),std::istreambuf_iterator<char>()};
}

int main() {
  {
    PLMD::Plumed p;
    setup(p,"CHECKPOINT STRIDE=1","original.log");
    for(int step=0; step<2; ++step) {
      p.cmd("setStep",step);
      p.cmd("calc");
    }
  }

  PLMD::Plumed p;
  setup(p,"CHECKPOINT RESTART_FROM=plumed.cpt","restart.log");
  // Both files contain the step-1 output. Grow the second file after validation.
  const auto first=readFile("COLVAR1");
  const auto second=readFile("COLVAR2");
  const char extra[]="data written after validation\n";
  std::ofstream("COLVAR2",std::ios::app | std::ios::binary)<<extra;
  p.cmd("setStep",1);
  std::ofstream out("output");
  try {
    p.cmd("prepareDependencies");
    std::cerr<<"Restart unexpectedly accepted\n";
    return 1;
  } catch(const std::exception& e) {
    if(std::string(e.what()).find("file COLVAR2 changed size after checkpoint validation")==std::string::npos) {
      std::cerr<<e.what()<<"\n";
      return 1;
    }
    out<<"Restart rejected after COLVAR2 changed size\n";
  }
  if(readFile("COLVAR1")!=first || readFile("COLVAR2")!=second+extra) {
    std::cerr<<"Output changed during the rejected restart\n";
    return 1;
  }
  out<<"Both output files preserved\n";
}
