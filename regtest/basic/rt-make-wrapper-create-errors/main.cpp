#include "plumed/wrapper/Plumed.h"

#include <cstdlib>
#include <fstream>
#include <stdexcept>
#include <string>

static void require(bool condition) {
  if(!condition) {
    std::abort();
  }
}

int main() {
  PLMD::Plumed valid;
  valid.checkValid();

#ifdef _WIN32
  require(_putenv_s("PLUMED_AUTOLOAD","invalid")==0);
#else
  require(setenv("PLUMED_AUTOLOAD","invalid",1)==0);
#endif
  PLMD::Plumed failed;
  require(!failed.valid());
  try {
    failed.checkValid();
    return 1;
  } catch(const std::runtime_error& error) {
    require(std::string(error.what()).find("Invalid PLUMED_AUTOLOAD")!=std::string::npos);
  }
  try {
    failed.cmd("getApiVersion");
    return 1;
  } catch(const std::runtime_error& error) {
    require(std::string(error.what()).find("Invalid PLUMED_AUTOLOAD")!=std::string::npos);
  }
  try {
    PLMD::Plumed::makeInvalid().checkValid();
    return 1;
  } catch(const PLMD::Plumed::Invalid&) {
  }
  std::ofstream output("output");
  output<<"OK\n";
}
