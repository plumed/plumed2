/* Backends of COORDINATIONNUMBER, COORDINATION_MOMENTS, Q1,...,Q6, FCCUBIC and LOCAL_Q1,...,LOCAL_Q6 (symfunc/NeighborSumsBackend.h) that run on the
   CPU, with the functions that the GPU modules use. TEST gathers the forces on the columns, as gpu_cuda_hip, and OTHER adds them
   pair by pair, as gpu_openacc, without LOCAL_Q1,...,LOCAL_Q6. They fail at the step given by TEST_BACKEND_FAILS, if it is set */
#include "symfunc/NeighborSumsBackend.h"
#include "core/Action.h"
#include "tools/Communicator.h"
#include "tools/Exception.h"
#include <cstdlib>
#include <vector>

namespace PLMD {
namespace symfunc {

struct AddColumns {
  double* forces;
  void add(const unsigned c,const double x,const double y,const double z) {
    forces[3*c]+=x;
    forces[3*c+1]+=y;
    forces[3*c+2]+=z;
  }
};

struct NoColumns {
  void add(unsigned,double,double,double) {}
};

template<bool gather>
class TestBackend :
  public NeighborSumsBackend {
  Action& action;
  template<class PF>
  void sums(const NeighborSumsInput& in,const PF& pairs,double* result) {
    const char* fails=std::getenv("TEST_BACKEND_FAILS");
    plumed_massert(!fails || action.getStep()<std::atoi(fails) || action.comm.Get_rank()+1<action.comm.Get_size(),"the test backend fails");
    const unsigned ncomp=pairs.ncomponents;
    std::vector<double> sum(ncomp);
    for(std::size_t r=0; r<in.count; ++r) {
      for(unsigned k=0; k<ncomp; ++k) {
        result[r*ncomp+k]=0.0;
      }
      for(unsigned s=in.firstSlice; s<in.endSlice; ++s) {
        neighborSumsRow(pairs,in.geometry,in.first+r,sum.data(),s,in.slices);
        for(unsigned k=0; k<ncomp; ++k) {
          result[r*ncomp+k]+=sum[k];
        }
      }
    }
  }
  template<class PF>
  void addForces(const NeighborSumsInput& in,const PF& pairs,const NeighborSumsGeometry* columns,const std::vector<double>& forcesOnSums,std::vector<double>& forces) {
    const auto & g=in.geometry;
    // it is needed only with two groups
    plumed_assert((columns!=nullptr)==(gather && !g.symmetric));
    plumed_assert(forcesOnSums.size()==in.nrows*pairs.ncomponents && forces.size()==3*in.natoms+9+(in.nrows+(g.symmetric ? 0 : g.ncols))*pairs.nfeatures);
    AddColumns rows{forces.data()+3*g.rowstart};
    AddColumns add{forces.data()+3*g.colstart};
    NoColumns none;
    double* virial=forces.data()+3*in.natoms;
    // only for LOCAL_Q1,...,LOCAL_Q6
    double* rowFeatures=virial+9;
    double* columnFeatures=rowFeatures+in.nrows*pairs.nfeatures;
    for(std::size_t r=in.first; r<in.first+in.count; ++r) {
      for(unsigned s=in.firstSlice; s<in.endSlice; ++s) {
        const Vector f=gather ? neighborForcesRow(pairs,g,forcesOnSums.data(),r,none,virial,s,in.slices,rowFeatures+r*pairs.nfeatures)
                       : neighborForcesRow(pairs,g,forcesOnSums.data(),r,add,virial,s,in.slices);
        rows.add(r,f[0],f[1],f[2]);
      }
    }
    if(columns) {
      // the rows of the search are numbered from the first one of this process
      PF columnPairs=pairs;
      if constexpr(PF::maxFeatures>0) {
        columnPairs.rowFeatures+=in.first*pairs.nfeatures;
      }
      for(std::size_t c=(in.firstSlice*g.ncols)/in.slices; c<(in.endSlice*g.ncols)/in.slices; ++c) {
        const Vector f=neighborForcesColumn(columnPairs,*columns,forcesOnSums.data()+in.first*pairs.ncomponents,c,columnFeatures+c*pairs.nfeatures);
        add.add(c,f[0],f[1],f[2]);
      }
    }
  }
public:
  explicit TestBackend(Action& a): action(a) {}
  bool gathersColumns() const override {
    return gather;
  }
  void calculate(const NeighborSumsInput& in,const ContactPairs& pairs,double* result) override {
    sums(in,pairs,result);
  }
  void calculate(const NeighborSumsInput& in,const MomentPairs& pairs,double* result) override {
    sums(in,pairs,result);
  }
  void calculate(const NeighborSumsInput& in,const SphericalHarmonicPairs& pairs,double* result) override {
    sums(in,pairs,result);
  }
  void calculate(const NeighborSumsInput& in,const FccubicPairs& pairs,double* result) override {
    sums(in,pairs,result);
  }
  void calculate(const NeighborSumsInput& in,const VectorPairs& pairs,double* result) override {
    plumed_massert(gather,"the backend OTHER does not have the scalar products");
    sums(in,pairs,result);
  }
  void apply(const NeighborSumsInput& in,const ContactPairs& pairs,const NeighborSumsGeometry* columns,
             const std::vector<double>& forcesOnSums,std::vector<double>& forces) override {
    addForces(in,pairs,columns,forcesOnSums,forces);
  }
  void apply(const NeighborSumsInput& in,const MomentPairs& pairs,const NeighborSumsGeometry* columns,
             const std::vector<double>& forcesOnSums,std::vector<double>& forces) override {
    addForces(in,pairs,columns,forcesOnSums,forces);
  }
  void apply(const NeighborSumsInput& in,const SphericalHarmonicPairs& pairs,const NeighborSumsGeometry* columns,
             const std::vector<double>& forcesOnSums,std::vector<double>& forces) override {
    addForces(in,pairs,columns,forcesOnSums,forces);
  }
  void apply(const NeighborSumsInput& in,const FccubicPairs& pairs,const NeighborSumsGeometry* columns,
             const std::vector<double>& forcesOnSums,std::vector<double>& forces) override {
    addForces(in,pairs,columns,forcesOnSums,forces);
  }
  void apply(const NeighborSumsInput& in,const VectorPairs& pairs,const NeighborSumsGeometry* columns,
             const std::vector<double>& forcesOnSums,std::vector<double>& forces) override {
    addForces(in,pairs,columns,forcesOnSums,forces);
  }
};

static GpuBackendRegistration<NeighborSumsBackend,TestBackend<true>> registration("TEST");
static GpuBackendRegistration<NeighborSumsBackend,TestBackend<false>> registrationOther("OTHER");

}
}
