// Exercise the actual backend constructors and cleanup, with host-only CUDA API doubles.
// No device code is run. All CUDA calls reachable in the tests are wrapped at link time.
#include <cuda_runtime.h>
#include <cstdlib>
#include <cstdio>
#include <exception>
#include <string>
#include <cstring>
namespace sim {
int current=0, allocations=0, releases=0, streams=0, cleanupErrors=0, calls=0;
bool fault=false, failSwitch=false, failUpload=false, failAllocation=false;
}
extern "C" {
  cudaError_t __wrap_cudaGetDeviceCount(int* n) {
    *n=2;
    return cudaSuccess;
  }
  cudaError_t __wrap_cudaGetDevice(int* n) {
    if(sim::fault && !sim::failSwitch) {
      ++sim::cleanupErrors;
      return cudaErrorUnknown;
    }
    *n=sim::current;
    return cudaSuccess;
  }
  cudaError_t __wrap_cudaSetDevice(int n) {
    if(sim::fault && sim::failSwitch && n==1) {
      ++sim::cleanupErrors;
      return cudaErrorInvalidDevice;
    }
    sim::current=n;
    return cudaSuccess;
  }
  cudaError_t __wrap_cudaStreamCreateWithFlags(cudaStream_t* p,unsigned) {
    *p=reinterpret_cast<cudaStream_t>(&sim::streams);
    ++sim::streams;
    return cudaSuccess;
  }
  cudaError_t __wrap_cudaStreamDestroy(cudaStream_t) {
    --sim::streams;
    return cudaSuccess;
  }
  cudaError_t __wrap_cudaStreamSynchronize(cudaStream_t) {
    return cudaSuccess;
  }
  cudaError_t __wrap_cudaMalloc(void** p,size_t n) {
    if(++sim::calls==3 && sim::failAllocation) {
      sim::fault=true;
      return cudaErrorMemoryAllocation;
    }
    *p=std::malloc(n);
    if(!*p) {
      return cudaErrorMemoryAllocation;
    }
    ++sim::allocations;
    return cudaSuccess;
  }
  cudaError_t __wrap_cudaMallocHost(void** p,size_t n) {
    return __wrap_cudaMalloc(p,n);
  }
  cudaError_t __wrap_cudaHostAlloc(void** p,size_t n,unsigned) {
    return __wrap_cudaMalloc(p,n);
  }
  cudaError_t __wrap_cudaFree(void* p) {
    if(p) {
      ++sim::releases;
    }
    std::free(p);
    return cudaSuccess;
  }
  cudaError_t __wrap_cudaFreeHost(void* p) {
    return __wrap_cudaFree(p);
  }
  cudaError_t __wrap_cudaMemcpyAsync(void*,const void*,size_t,cudaMemcpyKind,cudaStream_t) {
    if(sim::failUpload) {
      sim::fault=true;
      return cudaErrorUnknown;
    }
    return cudaSuccess;
  }
  cudaError_t __wrap_cudaGetLastError() {
    return cudaSuccess;
  }
  const char* __wrap_cudaGetErrorString(cudaError_t) {
    return "injected failure";
  }
}
#ifdef GROUP
#include "gpu_voronoi/ReactiveVoronoiGroupCuda.cu"
#else
#include "gpu_voronoi/ReactiveVoronoiCuda.cu"
#endif
int main(int argc,char** argv) {
  if(argc!=3) {
    return 2;
  }
  std::set_terminate([]() {
    std::fprintf(stderr,"host teardown would terminate, cleanup errors=%d\n",sim::cleanupErrors);
    std::_Exit(86);
  });
  const std::string test=argv[1], fault=argv[2];
  sim::failSwitch=fault=="set";
  if(test=="ordinary") {
    sim::fault=true;
    try {
      CUDAHELPERS::deviceGuard guard(1);
      return 90;
    } catch(const std::exception& err) {
      std::fprintf(stderr,"caught %s\n",err.what());
      const auto call=sim::failSwitch ? "cudaSetDevice" : "cudaGetDevice";
      if(std::string(err.what()).find(call)==std::string::npos || sim::current!=0 || sim::cleanupErrors!=1) {
        return 91;
      }
      std::printf("ordinary %s checked\n",argv[2]);
      return 0;
    }
  }
  sim::failUpload=test=="upload";
  sim::failAllocation=test=="allocation";
  bool original=false;
  try {
#ifdef GROUP
    PLMD::colvar::group_monitor::Settings s {};
    s.centers=2;
    s.groups=2;
    s.queries=1;
    s.order=1;
    PLMD::gpu_voronoi::GroupDevice instance(s, {0,1,2}, {1.,2.}, {0.,0.},1);
    sim::fault=fault!="normal";
#else
    if(test=="entmax") {
      PLMD::gpu_voronoi::ReactiveVoronoiEntmaxCuda instance(2,1,1);
      sim::fault=fault!="normal";
    } else {
      PLMD::gpu_voronoi::ReactiveVoronoiCuda instance(2,1,1);
      sim::fault=fault!="normal";
    }
#endif
  } catch(const std::exception& err) {
    const std::string msg(err.what());
    original=msg.find(sim::failUpload ? "copy group offsets" : "cudaMalloc")!=std::string::npos;
    std::fprintf(stderr,"caught %s\n",err.what());
  }
  std::printf("%s %s alloc=%d freed=%d streams=%d current=%d faults=%d original=%d\n",
              argv[1],argv[2],sim::allocations,sim::releases,sim::streams,sim::current,sim::cleanupErrors,original);
  if(original!=(sim::failAllocation||sim::failUpload)) {
    return 87;
  }
  if(!sim::allocations || sim::allocations!=sim::releases || sim::streams || sim::current) {
    return 88;
  }
  if((fault!="normal")!=(sim::cleanupErrors>0)) {
    return 89;
  }
}
