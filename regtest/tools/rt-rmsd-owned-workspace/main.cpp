#include "plumed/tools/RMSD.h"
#include "plumed/tools/ThreadContext.h"
#include "plumed/tools/OpenMP.h"
#include <array>
#include <atomic>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <stdexcept>
#include <thread>
#include <vector>

using namespace PLMD;
namespace {
void require(bool value) {
  if(!value) {
    throw std::runtime_error("RMSD caller-owned workspace check failed");
  }
}
void test(const RMSD& rmsd,std::vector<Vector> positions,bool squared) {
  const unsigned size=positions.size();
  std::vector<Vector> vector,scratch;
  std::array<Vector,32> buffer;
  buffer.front()=Vector(123,456,789);
  buffer.back()=Vector(321,654,987);
  View<Vector> view(buffer.data()+1,size);
  const double expected=rmsd.calculate(positions,vector,squared);
  const double actual=rmsd.calculate(make_view(positions),view,squared);
  require(std::abs(actual-expected)<1e-12);
  require(buffer.front()[0]==123 && buffer.back()[2]==987);
  for(unsigned i=0; i<size; ++i) {
    for(unsigned j=0; j<3; ++j) {
      require(std::abs(vector[i][j]-view[i][j])<1e-12);
      auto displaced=positions;
      const double h=1e-6;
      displaced[i][j]+=h;
      const double plus=rmsd.calculate(displaced,scratch,squared);
      displaced[i][j]-=2*h;
      const double minus=rmsd.calculate(displaced,scratch,squared);
      if(std::abs((plus-minus)/(2*h)-view[i][j])>=1e-6) {
        std::fprintf(stderr,"derivative size=%u method=%s squared=%d atom=%u component=%u numeric=%.15g analytic=%.15g\n",size,rmsd.getMethod().c_str(),squared,i,j,(plus-minus)/(2*h),view[i][j]);
        require(false);
      }
    }
  }
}
}
int main() {
  struct ContextTag;
  using Context=ThreadContext<const int,ContextTag>;
  const int outer=7,inner=11;
  require(!Context::get());
  {
    Context::Scope first(&outer);
    require(Context::get()==&outer);
    try {
      Context::Scope second(&inner);
      require(Context::get()==&inner);
      throw 1;
    } catch(int) {
      require(Context::get()==&outer);
    }
  }
  require(!Context::get());
  std::vector<std::thread> contexts;
  for(int worker=0; worker<8; ++worker) {
    contexts.emplace_back([&,worker] {
      require(!Context::get());
      {
        Context::Scope scope(&worker);
        for(int repeat=0; repeat<100; ++repeat) {
          require(Context::get()==&worker);
        }
      }
      require(!Context::get());
    });
  }
  for(auto& context:contexts) {
    context.join();
  }
  require(!Context::get());
  for(const char* method: {
        "SIMPLE","OPTIMAL","OPTIMAL-FAST"
      }) {
    for(unsigned size: {
          4,12,30
        }) {
      std::vector<Vector> positions(size),reference(size);
      std::vector<double> align(size),displace(size);
      for(unsigned i=0; i<size; ++i) {
        align[i]=i+1;
        displace[i]=size-i;
        for(unsigned j=0; j<3; ++j) {
          reference[i][j]=std::sin(0.3*(i+1)*(j+1));
          positions[i][j]=reference[i][j]+0.05*std::cos(0.2*(i+2)*(j+3));
        }
      }
      for(bool different: {
            false,true
          }) {
        RMSD rmsd;
        rmsd.set(align,different?displace:align,reference,method,true,true);
        for(bool squared: {
              false,true
            }) {
          test(rmsd,positions,squared);
        }
        std::atomic<int> failures{0};
        std::vector<std::thread> threads;
        for(int thread=0; thread<4; ++thread) {
          threads.emplace_back([&] {
            try {
              for(int repeat=0; repeat<3; ++repeat) {
                test(rmsd,positions,repeat%2);
              }
            } catch(...) {
              ++failures;
            }
          });
        }
        for(auto& thread:threads) {
          thread.join();
        }
        require(failures==0);
        OpenMP::parallel(4,[&] {
          try {
            test(rmsd,positions,false);
            test(rmsd,positions,true);
          } catch(...) {
            ++failures;
          }
        });
        require(failures==0);
      }
    }
  }
  std::ofstream("output")<<"RMSD owned buffers, finite differences and concurrent evaluations passed\n";
}
