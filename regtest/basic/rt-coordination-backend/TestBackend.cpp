/* A backend for USEGPU that runs on the CPU, to test core/GpuBackend.h and the part of CoordinationBase that uses it.
   It fails at the step given by TEST_BACKEND_FAILS (TESTASYNC also at that given by TEST_BACKEND_FAILS_LATER, in finish()).
   TESTASYNC is asynchronous: it copies its input and computes in finish(). It writes in the file "order" what is called */
#include "colvar/CoordinationBackend.h"
#include "core/Action.h"
#include "tools/Exception.h"
#include "tools/Pbc.h"
#include <cstdlib>
#include <cstdio>
#include <functional>

namespace PLMD {
namespace colvar {

class TestBackend :
  public CoordinationBackend {
  int step=0;
  template<class Pair>
  void run(const CoordinationInput& in,const Pair& pair,CoordinationResult& result) {
    const char* fails=std::getenv("TEST_BACKEND_FAILS");
    plumed_massert(!fails || step<std::atoi(fails),"the test backend fails");
    ++step;
    result.value=0.0;
    result.virial.zero();
    result.derivatives.assign(in.positions.size(),Vector(0.0,0.0,0.0));
    const bool single=in.natomsB==0;
    for(unsigned i=0; i<in.natomsA; ++i) {
      for(unsigned j=single ? i+1 : in.natomsA; j<in.positions.size(); ++j) {
        if((in.pairs && j!=i+in.natomsA) || (!in.absoluteIndexes.empty() && in.absoluteIndexes[i]==in.absoluteIndexes[j])) {
          continue;
        }
        const Vector d=in.pbc ? in.pbc->distance(in.positions[i],in.positions[j]) : delta(in.positions[i],in.positions[j]);
        if(d.modulo2()>in.cutoff2) {
          continue;
        }
        double dfunc;
        result.value+=pair.compute(d.modulo2(),i,j,dfunc);
        result.derivatives[i]-=dfunc*d;
        result.derivatives[j]+=dfunc*d;
        result.virial-=dfunc*Tensor(d,d);
      }
    }
  }
public:
  explicit TestBackend(Action&) {}
  void calculate(const CoordinationInput& in,const CoordinationPair<double>& pair,CoordinationResult& result) override {
    run(in,pair,result);
  }
  void calculate(const CoordinationInput& in,const AccelerableSwitchPair& pair,CoordinationResult& result) override {
    run(in,pair,result);
  }
  void calculate(const CoordinationInput& in,const DHEnergyPair<double>& pair,CoordinationResult& result) override {
    run(in,pair,result);
  }
  void calculate(const CoordinationInput& in,const LennardJonesPair<double>& pair,CoordinationResult& result) override {
    run(in,pair,result);
  }
  void calculate(const CoordinationInput& in,const GHBFIXPair<double>& pair,CoordinationResult& result) override {
    run(in,pair,result);
  }
};

/// As a GPU: the input is copied, and the work is done later
class TestAsynchronousBackend :
  public CoordinationBackend {
  Action& action;
  TestBackend backend;
  std::function<void(CoordinationResult&)> queued;
  void write(const char* what) {
    std::FILE* f=std::fopen("order","a");
    std::fprintf(f,"%lld %s %s\n",action.getStep(),action.getLabel().c_str(),what);
    std::fclose(f);
  }
  template<class Pair>
  void queue(const CoordinationInput& in,const Pair& pair) {
    plumed_assert(!queued);
    const char* fails=std::getenv("TEST_BACKEND_FAILS");
    plumed_massert(!fails || action.getStep()<std::atoi(fails),"the test backend fails");
    write("queue");
    // the box and the positions can be changed by other actions before finish() is called
    queued=[this,positions=in.positions,pbc=in.pbc ? *in.pbc : Pbc(),in,pair](CoordinationResult& result) {
      backend.calculate(CoordinationInput{positions,in.natomsA,in.natomsB,in.pairs,in.absoluteIndexes,in.pbc ? &pbc : nullptr,in.cutoff2},pair,result);
    };
  }
public:
  explicit TestAsynchronousBackend(Action& action): action(action), backend(action) {}
  bool asynchronous() const override {
    return true;
  }
  void finish(CoordinationResult& result) override {
    plumed_assert(queued);
    write("finish");
    const char* fails=std::getenv("TEST_BACKEND_FAILS_LATER");
    plumed_massert(!fails || action.getStep()<std::atoi(fails),"the test backend fails later");
    queued(result);
    queued=nullptr;
  }
  void cancel() override {
    write("cancel");
    queued=nullptr;
  }
  void calculate(const CoordinationInput& in,const CoordinationPair<double>& pair,CoordinationResult&) override {
    queue(in,pair);
  }
  void calculate(const CoordinationInput& in,const AccelerableSwitchPair& pair,CoordinationResult&) override {
    queue(in,pair);
  }
  void calculate(const CoordinationInput& in,const DHEnergyPair<double>& pair,CoordinationResult&) override {
    queue(in,pair);
  }
  void calculate(const CoordinationInput& in,const LennardJonesPair<double>& pair,CoordinationResult&) override {
    queue(in,pair);
  }
  void calculate(const CoordinationInput& in,const GHBFIXPair<double>& pair,CoordinationResult&) override {
    queue(in,pair);
  }
};

static GpuBackendRegistration<CoordinationBackend,TestBackend> registration("TEST");
static GpuBackendRegistration<CoordinationBackend,TestAsynchronousBackend> registrationAsynchronous("TESTASYNC");
/// to test an action that does not say which one it needs
static GpuBackendRegistration<CoordinationBackend,TestBackend> registrationOther("OTHER");

}
}
