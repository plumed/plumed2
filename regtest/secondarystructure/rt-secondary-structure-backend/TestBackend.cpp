/* Backends of ALPHARMSD, ANTIBETARMSD and PARABETARMSD (secondarystructure/SecondaryStructureBackend.h) that run on the CPU, with the
   functions that the GPU modules use. They fail at the step given by TEST_BACKEND_FAILS, if it is set */
#include "secondarystructure/SecondaryStructureBackend.h"
#include "secondarystructure/SecondaryStructureCount.h"
#include "core/Action.h"
#include "tools/Communicator.h"
#include "tools/Exception.h"
#include <array>
#include <cstdlib>
#include <vector>

namespace PLMD {
namespace secondarystructure {

class TestBackend :
  public SecondaryStructureBackend {
  Action& action;
  /// true between start and finish (or cancel)
  bool queued=false;
  double sum=0.0;
  std::vector<double> der;
public:
  explicit TestBackend(Action& a): action(a) {}
  void start(const SecondaryStructureSegments& in,const std::vector<Vector>& positions,const Pbc* pbc) override {
    plumed_assert(!queued);
    const char* fails=std::getenv("TEST_BACKEND_FAILS");
    plumed_massert(!fails || action.getStep()<std::atoi(fails) || action.comm.Get_rank()+1<action.comm.Get_size(),"the test backend fails");
    const std::size_t natoms=positions.size();
    const double* x=&positions[0][0];
    std::vector<double> radius;
    if(in.skipDistance>=0) {
      radius.resize(natoms);
      for(const auto s : in.strands) {
        radius[s]=sscount::strandRadius(x,s,pbc);
      }
    }
    sum=0.0;
    der.assign(3*natoms+9,0.0);
    std::size_t n=0;
    for(std::size_t p=in.first; p<in.pairs.size(); p+=in.stride) {
      ++n;
      const unsigned s1=in.pairs[p].first, s2=in.pairs[p].second;
      if((in.cutoff>0 || in.skipDistance>=0) && !sscount::segmentActive(x,s1,s2,pbc,in.cutoff,radius.empty() ? nullptr : radius.data(),in.skipDistance)) {
        continue;
      }
      std::array<Vector,maxAtomsInSegment> pos;
      std::array<double,2*sscount::segmentDerivatives> d;
      unsigned best=0;
      double g=0.0;
      sscount::segmentPositions(x,s1,s2,pbc,in.alignStrands,pos);
      sum+=sscount::segmentSwitch(in.drmsd,in.nstructures,in.switchingFunction,pos,d,best,g);
      if(g==0.0) {
        continue;
      }
      for(unsigned k=0; k<maxAtomsInSegment; ++k) {
        const std::size_t a=k<sscount::strandAtoms ? s1+k : s2+k-sscount::strandAtoms;
        for(unsigned j=0; j<3; ++j) {
          der[3*a+j]+=g*d[best*sscount::segmentDerivatives+3*k+j];
        }
      }
      for(unsigned j=0; j<9; ++j) {
        der[3*natoms+j]+=g*d[best*sscount::segmentDerivatives+3*maxAtomsInSegment+j];
      }
    }
    // a process without segments has no backend
    plumed_assert(n==in.size() && n>0);
    queued=true;
  }
  void finish(double& value,std::vector<double>& derivatives) override {
    plumed_assert(queued);
    queued=false;
    value=sum;
    derivatives=der;
  }
  void cancel() override {
    plumed_assert(queued);
    queued=false;
    // the results are not those of the next calculation
    sum=1e10;
    // an error of the work that is thrown away does not stop PLUMED
    plumed_merror("the test backend fails in cancel");
  }
};

static GpuBackendRegistration<SecondaryStructureBackend,TestBackend> registration("TEST");
static GpuBackendRegistration<SecondaryStructureBackend,TestBackend> registrationOther("OTHER");

}
}
