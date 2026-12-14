#define __PLUMED_WRAPPER_LINK_RUNTIME 1
#define __PLUMED_WRAPPER_IMPLEMENTATION 1
#define __PLUMED_HAS_DLOPEN 1
#include "plumed/wrapper/Plumed.h"
#include <stdexcept>
#include <string>

namespace {
using PLMD::Plumed;

void require(bool condition,const char* message) {
  if(!condition) {
    throw std::runtime_error(message);
  }
}

Plumed instance(const char* kernel) {
  auto plumed=Plumed::dlopen(kernel);
  require(plumed.valid(),"Cannot create PLUMED");
  plumed.cmd("setNatoms",0);
  plumed.cmd("setLogFile","/dev/null");
  plumed.cmd("init");
  return plumed;
}

bool has(Plumed& plumed,const char* query) {
  int value=0;
  plumed.cmd(query,&value);
  return value!=0;
}

void expectInputError(Plumed& plumed,const char* line,const char* message) {
  try {
    plumed.cmd("readInputLine",line);
  } catch(const std::exception& error) {
    if(std::string(error.what()).find(message)==std::string::npos) {
      throw;
    }
    return;
  }
  throw std::runtime_error("Expected failure for input "+std::string(line));
}

void checkVisibility(Plumed& plumed,bool loaded) {
  require(has(plumed,"checkModule refdist")==loaded,"Unexpected refdist module visibility");
  require(has(plumed,"checkModule function")==loaded,"Unexpected dependency visibility");
  require(has(plumed,"checkAction AUTOLOAD_PROBE")==loaded,"Unexpected action visibility");
}
}

int main(int argc,char** argv) {
  require(argc==3,"Expected a kernel path and autoload mode");
  const std::string mode=argv[2];
  auto first=instance(argv[1]);
  auto second=instance(argv[1]);
  checkVisibility(first,mode=="eager");
  checkVisibility(second,mode=="eager");
  first.cmd("readInputLine","LOAD MODULE=setup");
  if(mode=="explicit") {
    expectInputError(first,"probe: AUTOLOAD_PROBE","is not known");
    checkVisibility(first,false);
    first.cmd("readInputLine","LOAD MODULE=refdist");
    first.cmd("readInputLine","probe: AUTOLOAD_PROBE");
  } else if(mode=="ambiguous") {
    expectInputError(first,"probe: AUTOLOAD_PROBE","Possible providers: drr refdist");
    checkVisibility(first,false);
    first.cmd("readInputLine","LOAD MODULE=refdist");
    first.cmd("readInputLine","probe: AUTOLOAD_PROBE");
    checkVisibility(first,true);
    checkVisibility(second,false);
    return 0;
  } else {
    if(mode=="on-demand") {
      expectInputError(first,"probe: AUTOLOAD_NOT_COMPILED",
                       "did not register action AUTOLOAD_NOT_COMPILED");
      checkVisibility(first,false);
    }
    first.cmd("readInputLine","shortcut: AUTOLOAD_SHORTCUT");
  }
  checkVisibility(first,true);
  checkVisibility(second,mode=="eager");
  if(mode=="explicit") {
    second.cmd("readInputLine","LOAD MODULE=refdist");
  }
  second.cmd("readInputLine","probe: AUTOLOAD_PROBE");
  checkVisibility(second,true);
}
