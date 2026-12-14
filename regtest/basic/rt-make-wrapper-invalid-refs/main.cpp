#define __PLUMED_WRAPPER_IMPLEMENTATION 1
#define __PLUMED_WRAPPER_EXTERN 0
#define __PLUMED_WRAPPER_LINK_RUNTIME 1
#include "plumed/wrapper/Plumed.h"
#include <fstream>
#include <stdexcept>
#include <thread>
#include <vector>

int main() {
  plumed p=plumed_create_invalid();
  // Also models the fallback after a modern kernel's create returned null.
  std::vector<std::thread> workers;
  for(int i=0; i<8; ++i) {
    workers.emplace_back([p]() {
      for(int j=0; j<10000; ++j) {
        plumed q=plumed_create_reference(p);
        if(plumed_use_count(q)<2) {
          throw std::runtime_error("lost a live reference");
        }
        plumed_finalize(q);
      }
    });
  }
  for(auto& thread : workers) {
    thread.join();
  }
  if(plumed_use_count(p)!=1 || plumed_valid(p)) {
    throw std::runtime_error("invalid-object reference count corrupted");
  }
  plumed_finalize(p);
  std::ofstream("output") << "OK\n";
}
