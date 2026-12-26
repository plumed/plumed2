// Optional Linux regression with a dynamically loaded PLUMED kernel.
// Build separately so the allocator is confined to this small parser test.
// c++ -std=c++17 -rdynamic -I"$prefix/include" check-storage.cpp "$prefix/lib/libplumedWrapper.a" -ldl -o check-storage
// PLUMED_KERNEL="$prefix/lib/libplumedKernel.so" PLUMED_LOAD_NODEEPBIND=1 ./check-storage
#include "plumed/wrapper/Plumed.h"
#include <cstdlib>
#include <iostream>
#include <new>
#include <string>
#include <utility>

namespace {
// A short NLIST row uses the full table and verifies interposition.
constexpr std::size_t tableBytes=157*23*sizeof(std::pair<unsigned,unsigned>);
unsigned requests=0;
}

void* operator new(std::size_t n) {
  if(n==tableBytes) {
    ++requests;
  }
  if(void* p=std::malloc(n ? n : 1)) {
    return p;
  }
  throw std::bad_alloc();
}

void operator delete(void* p) noexcept {
  std::free(p);
}

void operator delete(void* p,std::size_t) noexcept {
  std::free(p);
}

int main() {
  PLMD::Plumed p;
  p.cmd("setNatoms",180);
  p.cmd("setTimestep",0.001);
  p.cmd("setLogFile","storage.log");
  p.cmd("init");
  const std::string input=": VORONOI_COORDINATION CENTERS=1-157 ASSIGNED=158-180 REFERENCE=0 KAPPA=3 ";
  const auto parse=[&](const std::string& line) {
    requests=0;
    p.cmd("readInputLine",line.c_str());
    return requests;
  };
  if(!parse("nl"+input+"NLIST NL_CUTOFF=1 NL_STRIDE=1")) {
    std::cerr<<"No positive control for allocation counting\n";
    return 2;
  }
  if(parse("a"+input+"BACKEND=AUTO") || parse("b"+input+"BACKEND=AUTO") ||
      parse("c"+input+"BACKEND=CUDA") || parse("d"+input+"BACKEND=CPU NO_SHARE")) {
    std::cerr<<"Dense Softmax allocated a host pair table during setup\n";
    return 1;
  }
}
