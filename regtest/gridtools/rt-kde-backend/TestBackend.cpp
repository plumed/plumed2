/* A backend of KDE (gridtools/KDEBackend.h) that runs on the CPU, with the functions that the GPU modules use. Each kernel is shared
   between the threads of the GPU, whose number is given by TEST_BACKEND_LANES. It fails at the step given by TEST_BACKEND_FAILS, if it is set */
#include "gridtools/KDEBackend.h"
#include "core/Action.h"
#include "tools/Communicator.h"
#include "tools/Exception.h"
#include <algorithm>
#include <cstdlib>
#include <vector>

namespace PLMD {
namespace gridtools {

struct AddToArray {
  double* array;
  void operator()(const std::size_t i,const double v) const {
    array[i]+=v;
  }
};

class TestBackend :
  public KDEBackend {
  Action& action;
/// The arrays are copied, as on the GPU
  std::vector<double> params;
  std::vector<unsigned> ranges;
  std::vector<unsigned> nbin;
  std::vector<double> coordinates;
  KDEKernels kernels;
public:
  explicit TestBackend(Action& a): action(a) {}
  void calculate(const KDEKernels& in,const KDEKernelType& type,double* grid) override {
    const char* fails=std::getenv("TEST_BACKEND_FAILS");
    plumed_massert(!fails || action.getStep()<std::atoi(fails) || action.comm.Get_rank()+1<action.comm.Get_size(),"the test backend fails");
    params.assign(in.params,in.params+in.getNumberOfParams());
    ranges.assign(in.ranges,in.ranges+in.getNumberOfRanges());
    nbin.assign(in.nbin,in.nbin+in.ndim);
    coordinates.assign(in.coordinates,in.coordinates+in.getNumberOfCoordinates());
    kernels=in;
    kernels.params=params.data();
    kernels.ranges=ranges.data();
    kernels.nbin=nbin.data();
    kernels.coordinates=coordinates.data();
    // with few kernels there are several threads for each of them, if they have more than a point
    plumed_assert(in.lanes>1 || std::holds_alternative<const DiscreteKernel*>(type));
    if(const char* lanes=std::getenv("TEST_BACKEND_LANES")) {
      kernels.lanes=std::atoi(lanes);
    }
    std::fill(grid,grid+in.getGridSize(),0.0);
    std::visit([&](const auto* p) {
      for(std::size_t t=0; t<kernels.nkernels*kernels.lanes; ++t) {
        addKDEKernelToGrid(kernels,*p,t/kernels.lanes,t%kernels.lanes,AddToArray{grid});
      }
    },type);
  }
  void apply(const KDEKernels& in,const KDEKernelType& type,const double* gridforces,double* forces) override {
    std::fill(forces,forces+in.getNumberOfParams(),0.0);
    std::visit([&](const auto* p) {
      for(std::size_t t=0; t<kernels.nkernels*kernels.lanes; ++t) {
        addGridForcesToKDEKernel(kernels,*p,t/kernels.lanes,t%kernels.lanes,gridforces,AddToArray{forces});
      }
    },type);
  }
};

GpuBackendRegistration<KDEBackend,TestBackend> registration("TEST");

}
}
