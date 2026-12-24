/* A backend for USEGPU that runs on the CPU, to test core/GpuBackend.h and the part of CoordinationBase that uses it.
   It fails at the step given by TEST_BACKEND_FAILS */
#include "colvar/CoordinationBackend.h"
#include "tools/Exception.h"
#include "tools/Pbc.h"
#include <cstdlib>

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

static GpuBackendRegistration<CoordinationBackend,TestBackend> registration("TEST");
/// to test an action that does not say which one it needs
static GpuBackendRegistration<CoordinationBackend,TestBackend> registrationOther("OTHER");

}
}
