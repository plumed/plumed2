// Argument and lifecycle checks of mpiwrap::launchRanks in a native-MPI build.
// rt-mpiwrap-launcher covers the successful standalone launch; this test covers
// the host-owned launch and the errors reported before and after MPI_Init.
// Run with 2 processes; "standalone" checks a rank-count mismatch when the
// launcher owns MPI (it initializes and finalizes MPI before throwing), and
// "standalone-throw" a callback exception when the launcher owns MPI (the job
// is aborted).
#include <mpi.h>
#include "plumed/mpiwrap/mpiwrap.h"
#include "plumed/tools/Exception.h"

#include <cstdio>
#include <cstring>
#include <stdexcept>
#include <string>
#include <vector>
#include <unistd.h>

namespace {

using PLMD::mpiwrap::launchRanks;
using PLMD::mpiwrap::MPILifecyclePolicy;

std::vector<std::string> lines;
bool failed=false;

int body(int rank,const void* native_world,std::size_t native_size,void*) {
  if(!native_world || native_size!=sizeof(MPI_Comm)) {
    return 1;
  }
  const MPI_Comm world=*static_cast<const MPI_Comm*>(native_world);
  int actual=-1,size=0;
  MPI_Comm_rank(world,&actual);
  MPI_Comm_size(world,&size);
  int sum=0;
  const int one=1;
  MPI_Allreduce(&one,&sum,1,MPI_INT,MPI_SUM,world);
  // the result is per rank: no reduction in the host-owned launch
  return actual==rank && sum==size ? 10+rank : 1;
}

int throwing(int,const void*,std::size_t,void*) {
  throw std::runtime_error("callback error");
}

// Run one launch that must throw: record the exception type and whether the
// message contains the expected text.
template<typename F>
void expectError(const char* name,const char* expected,F launch) {
  std::string what;
  const char* type="none";
  try {
    launch();
  } catch(const PLMD::ExceptionTypeError& e) {
    type="ExceptionTypeError";
    what=e.what();
  } catch(const PLMD::ExceptionError& e) {
    type="ExceptionError";
    what=e.what();
  } catch(const std::exception& e) {
    type="std::exception";
    what=e.what();
  }
  const bool ok=what.find(expected)!=std::string::npos;
  failed=failed || !ok;
  lines.push_back(std::string(name)+": "+type+(ok ? " (expected message)" : " UNEXPECTED: "+what));
}

int write(int rank) {
  if(rank==0) {
    FILE* output=std::fopen("output","w");
    if(!output) {
      return 1;
    }
    for(const auto& l : lines) {
      std::fprintf(output,"%s\n",l.c_str());
    }
    std::fclose(output);
  }
  return failed ? 1 : 0;
}

int standaloneMismatch() {
  int result=-1;
  // The launcher initializes MPI, sees 2 processes and finalizes MPI again.
  expectError("standalone rank mismatch","does not match requested rank count",[&] {
    launchRanks(3,body,nullptr,&result,MPILifecyclePolicy::standalone_owned);
  });
  int finalized=0;
  MPI_Finalized(&finalized);
  lines.push_back(std::string("MPI finalized by the launcher: ")+(finalized ? "yes" : "no"));
  // MPI is finalized and the rank is not known: every process writes its own
  // file, and the config checks that they are all identical.
  const std::string name="standalone-pid."+std::to_string(static_cast<long>(getpid()));
  FILE* output=std::fopen(name.c_str(),"w");
  if(!output) {
    return 1;
  }
  for(const auto& l : lines) {
    std::fprintf(output,"%s\n",l.c_str());
  }
  std::fclose(output);
  return failed || !finalized ? 1 : 0;
}

}

int main(int argc,char** argv) {
  if(argc>1 && std::strcmp(argv[1],"standalone")==0) {
    return standaloneMismatch();
  }
  if(argc>1 && std::strcmp(argv[1],"standalone-throw")==0) {
    // a failing callback must abort the whole job, not leave peers blocked
    int result=-1;
    launchRanks(2,throwing,nullptr,&result,MPILifecyclePolicy::standalone_owned);
    return 0; // not reached
  }
  int result=-1;
  // checks done before MPI_Init
  expectError("zero ranks","rank count, callback, and result output are required",[&] {
    launchRanks(0,body,nullptr,&result,MPILifecyclePolicy::host_owned);
  });
  expectError("null callback","rank count, callback, and result output are required",[&] {
    launchRanks(2,nullptr,nullptr,&result,MPILifecyclePolicy::host_owned);
  });
  expectError("null result","rank count, callback, and result output are required",[&] {
    launchRanks(2,body,nullptr,nullptr,MPILifecyclePolicy::host_owned);
  });
  expectError("internal thread-MPI","unavailable in a native-MPI kernel",[&] {
    launchRanks(2,body,nullptr,&result,MPILifecyclePolicy::internal_thread_mpi);
  });
  expectError("unknown policy","unknown MPI lifecycle policy",[&] {
    launchRanks(2,body,nullptr,&result,static_cast<MPILifecyclePolicy>(42));
  });
  expectError("host-owned before MPI_Init","requires MPI to be initialized",[&] {
    launchRanks(2,body,nullptr,&result,MPILifecyclePolicy::host_owned);
  });

  MPI_Init(&argc,&argv);
  int rank=0,size=0;
  MPI_Comm_rank(MPI_COMM_WORLD,&rank);
  MPI_Comm_size(MPI_COMM_WORLD,&size);
  if(size!=2) {
    std::fprintf(stderr,"this test needs 2 processes\n");
    MPI_Abort(MPI_COMM_WORLD,1);
  }

  const int status=launchRanks(2,body,nullptr,&result,MPILifecyclePolicy::host_owned);
  failed=failed || status!=MPI_SUCCESS || result!=10+rank;
  lines.push_back(std::string("host-owned launch: ")+(status==MPI_SUCCESS ? "MPI_SUCCESS" : "error")+
                  ", result on rank 0: "+std::to_string(result));

  expectError("host-owned rank mismatch","does not match requested rank count",[&] {
    launchRanks(3,body,nullptr,&result,MPILifecyclePolicy::host_owned);
  });
  // a host-owned failure is rethrown to the host, which still owns MPI
  expectError("host-owned callback exception","callback error",[&] {
    launchRanks(2,throwing,nullptr,&result,MPILifecyclePolicy::host_owned);
  });
  expectError("standalone after MPI_Init","requires MPI to be uninitialized",[&] {
    launchRanks(2,body,nullptr,&result,MPILifecyclePolicy::standalone_owned);
  });
  int finalized=0;
  MPI_Finalized(&finalized);
  lines.push_back(std::string("MPI still active after the errors: ")+(finalized ? "no" : "yes"));
  failed=failed || finalized;

  MPI_Finalize();
  expectError("host-owned after MPI_Finalize","MPI is finalized",[&] {
    launchRanks(2,body,nullptr,&result,MPILifecyclePolicy::host_owned);
  });
  expectError("standalone after MPI_Finalize","MPI is finalized",[&] {
    launchRanks(2,body,nullptr,&result,MPILifecyclePolicy::standalone_owned);
  });
  return write(rank);
}
