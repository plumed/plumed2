// Expose the public MPIW frontend to the Fortran host regression.
#include "plumed/mpiwrap/mpi.h"
#include <cstdio>

namespace {
int fail(const char* check, int mode) {
  std::fprintf(stderr,"Fortran provider completion check failed (%d): %s\n",mode,check);
  return 1;
}
}

extern "C" int check_completion(int fcomm, int mode) {
  MPI_Comm comm=MPI_Comm_f2c(fcomm);
  MPI_Request requests[2]= {MPI_REQUEST_NULL,MPI_REQUEST_NULL};
  MPI_Status statuses[2] {};
  int received[2]= {}, sent[2]= {1,2};
  if(MPI_Irecv(&received[0],1,MPI_INT,0,17,comm,&requests[0])!=MPI_SUCCESS) {
    return fail("post first receive",mode);
  }
  if(mode<=2) {
    if(MPI_Irecv(&received[1],1,MPI_INT,0,18,comm,&requests[1])!=MPI_SUCCESS ||
        MPI_Ssend(sent,1,MPI_INT,0,18,comm)!=MPI_SUCCESS) {
      return fail("post and send second message",mode);
    }
  }
  if(MPI_Ssend(sent,1,MPI_INT,0,17,comm)!=MPI_SUCCESS) {
    return fail("send first message",mode);
  }
  int rc=0, flag=0, count=2, indices[2]= {-1,-1};
  switch(mode) {
  case 1:
    rc=MPI_Waitall(2,requests,statuses);
    break;
  case 2:
    do {
      rc=MPI_Testall(2,requests,&flag,statuses);
    } while(rc==MPI_SUCCESS && !flag);
    break;
  case 3:
    rc=MPI_Waitsome(2,requests,&count,indices,statuses);
    break;
  case 4:
    do {
      rc=MPI_Testsome(2,requests,&count,indices,statuses);
    } while(rc==MPI_SUCCESS && count==0);
    break;
  }
  if(rc!=MPI_ERR_IN_STATUS || flag!=(mode==2) || count!=(mode>2 ? 1 : 2)) {
    return fail("return code, flag or completion count",mode);
  }
  if(mode>2 && indices[0]!=0) {
    return fail("completion index",mode);
  }
  if(statuses[0].MPI_ERROR!=MPI_ERR_TRUNCATE ||
      (count==2 && statuses[1].MPI_ERROR!=MPI_SUCCESS)) {
    return fail("status error",mode);
  }
  if(requests[0]!=MPI_REQUEST_NULL || requests[1]!=MPI_REQUEST_NULL) {
    return fail("request completion",mode);
  }
  return 0;
}

extern "C" int check_reduce_scatter(int fcomm, const int input[6], const int counts[],
                                    int count, const int expected[]) {
  const MPI_Comm comm=MPI_Comm_f2c(fcomm);
  int result[3]= {};
  if(MPI_Reduce_scatter(input,result,counts,MPI_INT,MPI_SUM,comm)!=MPI_SUCCESS) {
    return fail("intercommunicator Reduce_scatter",0);
  }
  for(int i=0; i<count; ++i) {
    if(result[i]!=expected[i]) {
      return fail("Reduce_scatter result",0);
    }
  }
  return 0;
}
