#include "plumed/wrapper/Plumed.h"

#include <cstdlib>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <utility>

static void require(bool condition) {
  if(!condition) {
    std::abort();
  }
}

static void check_nested_errors(PLMD::Plumed& p) {
  p.cmd("setNestedExceptions",1);
  try {
    p.cmd("throw","test_nested1");
  } catch(const PLMD::Plumed::Exception& outer) {
    const std::string message(outer.what());
    require(message.find("outer test_nested1")!=std::string::npos);
    if(const auto* nested=dynamic_cast<const std::nested_exception*>(&outer)) {
      require(nested->nested_ptr()!=nullptr);
      try {
        nested->rethrow_nested();
      } catch(const PLMD::Plumed::Exception& middle) {
        require(std::string(middle.what()).find("middle test_nested1")!=std::string::npos);
        return;
      }
    } else {
      const auto inner=message.find("inner test_nested1");
      const auto middle=message.find("middle test_nested1");
      require(inner<middle && middle<message.find("outer test_nested1"));
      return;
    }
  }
  std::abort();
}

int main() {
  PLMD::Plumed valid;
  valid.checkValid();
  PLMD::Plumed moved=std::move(valid);
  moved.checkValid();
  check_nested_errors(moved);
  require(!valid.valid());
  require(valid.useCount()==0);
  PLMD::Plumed empty=valid;
  require(!empty.valid());
  require(valid.toVoid()==nullptr);
  PLMD::Plumed empty_from_void(valid.toVoid());
  require(!empty_from_void.valid());
  require(empty_from_void.useCount()==0);
  require(empty==empty_from_void);
  require(moved!=empty_from_void);
  try {
    valid.checkValid();
    return 1;
  } catch(const PLMD::Plumed::Invalid&) {
  }
  try {
    valid.cmd("getApiVersion");
    return 1;
  } catch(const PLMD::Plumed::Invalid&) {
  }

#ifdef _WIN32
  require(_putenv_s("PLUMED_AUTOLOAD","invalid")==0);
#else
  require(setenv("PLUMED_AUTOLOAD","invalid",1)==0);
#endif
  // Error logging must survive a host stream configured to throw on output.
  std::cerr.setstate(std::ios::badbit);
  try {
    std::cerr.exceptions(std::ios::badbit);
  } catch(const std::ios_base::failure&) {
  }
  PLMD::Plumed failed;
  std::cerr.exceptions(std::ios::goodbit);
  std::cerr.clear();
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
