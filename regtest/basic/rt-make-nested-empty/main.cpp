#include "plumed/wrapper/Plumed.h"
#include <cstring>
#include <fstream>
#include <stdexcept>

static void rejectNested(void* ptr,int code,const char*,const void*) {
  // A legacy handler or allocation failure supplies no nested-error storage.
  if(code==0) {
    throw std::runtime_error("unexpected empty exception");
  }
  ++*static_cast<int*>(ptr);
}

int main() {
  PLMD::Plumed p;
  for(int mode=0; mode<2; ++mode) {
    p.cmd("setNestedExceptions",mode);
    bool caught=false;
    try {
      p.cmd("throw","test_nested_empty");
    } catch(const std::runtime_error& e) {
      caught=std::strstr(e.what(),"test_nested_empty");
    }
    if(!caught) {
      throw std::runtime_error("null nested exception was not translated");
    }
    for(const char* message : {
          "test_nested_empty","test_nested1","test_nested2","test_nested3"
        }) {
      plumed_safeptr safe= {message,0,nullptr,0,nullptr};
      int count=0;
      plumed_nothrow_handler handler= {&count,rejectNested};
      plumed_cmd_safe_nothrow(p,"throw",safe,handler);
      if(count!=1) {
        throw std::runtime_error("handler without nested storage was not respected");
      }
    }
  }
  std::ofstream("output") << "OK\n";
}
