// OpenMP::parallelFor and OpenMP::parallel: the same results with one and with two threads,
// no parallel region with one thread, and orphaned constructs that work in every case.
// ChunkedSum, chunkedSum and addThreadBuffers: sums that do not depend on the order of the threads.
// The output is the same with and without OpenMP.
#include <algorithm>
#include <fstream>
#include <vector>

#include "plumed/tools/OpenMP.h"

#ifdef _OPENMP
#include <omp.h>
#endif

using namespace PLMD;

namespace {

const char* tf(bool b) {
  return b ? "true" : "false";
}

// the level of nesting of the active and inactive regions around the caller
int level() {
#ifdef _OPENMP
  return omp_get_level();
#else
  return 0;
#endif
}

int teamSize() {
#ifdef _OPENMP
  return omp_get_num_threads();
#else
  return 1;
#endif
}

// threads expected in a region of nt threads
int expected(unsigned nt) {
#ifdef _OPENMP
  return nt;
#else
  (void) nt;
  return 1;
#endif
}

// sum of 0..n-1 with thread buffers, an orphaned loop and a critical section
double sumWithBuffers(unsigned nt,unsigned n,int& calls,int& maxlevel) {
  double sum=0.0;
  calls=0;
  maxlevel=0;
  OpenMP::parallel(nt,[&]() {
    double mine=0.0;
    #pragma omp for schedule(static)
    for(unsigned i=0; i<n; ++i) {
      mine+=i;
    }
    #pragma omp critical
    {
      sum+=mine;
      calls++;
      maxlevel=std::max(maxlevel,level());
    }
  });
  return sum;
}

// sum of 0..n-1 with an atomic sum of the threads, a barrier after which every thread reads the
// total, and a single section
double sumWithAtomic(unsigned nt,unsigned n,int& singles,int& sawTotal) {
  double sum=0.0;
  singles=0;
  sawTotal=0;
  OpenMP::parallel(nt,[&]() {
    double mine=0.0;
    #pragma omp for schedule(static) nowait
    for(unsigned i=0; i<n; ++i) {
      mine+=i;
    }
    #pragma omp atomic
    sum+=mine;
    #pragma omp barrier
    if(sum==0.5*n*(n-1)) {
      #pragma omp atomic
      sawTotal++;
    }
    #pragma omp single
    singles++;
  });
  return sum;
}

// sum of the terms 1/(i+1) (not exact in floating point) with a ChunkedSum filled by nt threads,
// and of their squares in the second value of each chunk
void chunked(unsigned nt,unsigned n,unsigned chunkSize,double& total,double& total2) {
  OpenMP::ChunkedSum<double> sums(n,chunkSize,2);
  OpenMP::parallel(nt,[&]() {
    #pragma omp for schedule(dynamic,1)
    for(std::size_t c=0; c<sums.chunks(); ++c) {
      double* partial=sums.data(c);
      for(std::size_t i=sums.begin(c); i<sums.end(c); ++i) {
        partial[0]+=1.0/(i+1);
        partial[1]+=1.0/((i+1)*(i+1));
      }
    }
  });
  total=sums.total();
  double both[2]= {0.0,0.0};
  sums.addTotal(both);
  total2=both[1];
}

}

int main() {
  std::ofstream out("output");
  const unsigned n=1000;
  const double exact=0.5*n*(n-1);

  out << "parallelFor\n";
  std::vector<double> v1(n), v2(n);
  int level1=-1, team2=0;
  OpenMP::parallelFor(n,1,[&](std::size_t i) {
    v1[i]=double(i)*i;
    if(i==0) {
      level1=level();
    }
  });
  OpenMP::parallelFor(n,2,[&](std::size_t i) {
    v2[i]=double(i)*i;
    if(i==0) {
      team2=teamSize();
    }
  });
  bool right=true;
  for(unsigned i=0; i<n; ++i) {
    right=right && v1[i]==double(i)*i && v2[i]==v1[i];
  }
  out << "same values with 1 and 2 threads: " << tf(right) << "\n";
  out << "with 1 thread no parallel region: " << tf(level1==0) << "\n";
  out << "with 2 threads a team of 2: " << tf(team2==expected(2)) << "\n";
  int count0=0;
  OpenMP::parallelFor(0,2,[&](std::size_t) {
    count0++;
  });
  out << "no element, no call: " << tf(count0==0) << "\n";

  out << "parallel with thread buffers, omp for and critical\n";
  int calls=0, maxlevel=0;
  double s1=sumWithBuffers(1,n,calls,maxlevel);
  out << "1 thread: right sum " << tf(s1==exact) << ", one call " << tf(calls==1)
      << ", no parallel region " << tf(maxlevel==0) << "\n";
  double s2=sumWithBuffers(2,n,calls,maxlevel);
  out << "2 threads: right sum " << tf(s2==exact) << ", a call per thread " << tf(calls==expected(2)) << "\n";

  out << "parallel with an atomic sum, barrier and single\n";
  int singles=0, saw=0;
  double r1=sumWithAtomic(1,n,singles,saw);
  out << "1 thread: right sum " << tf(r1==exact) << ", total seen " << tf(saw==1) << ", one single " << tf(singles==1) << "\n";
  double r2=sumWithAtomic(2,n,singles,saw);
  out << "2 threads: right sum " << tf(r2==exact) << ", total seen by each thread " << tf(saw==expected(2)) << ", one single " << tf(singles==1) << "\n";

  out << "called with one thread by each thread of an active region of 2 threads\n";
  std::vector<double> sums(2,0.0), fors(2,0.0);
  std::vector<int> ncalls(2,0);
  #pragma omp parallel num_threads(2)
  {
    const unsigned t=OpenMP::getThreadNum();
    int c=0, l=0;
    sums[t]=sumWithBuffers(1,n,c,l);
    ncalls[t]=c;
    double f=0.0;
    OpenMP::parallelFor(n,1,[&](std::size_t i) {
      f+=i;
    });
    fors[t]=f;
  }
  bool nestedRight=true;
  for(unsigned t=0; t<unsigned(expected(2)); ++t) {
    nestedRight=nestedRight && sums[t]==exact && ncalls[t]==1 && fors[t]==exact;
  }
  out << "each thread gets the whole sum: " << tf(nestedRight) << "\n";

  out << "ChunkedSum, chunkedSum and addThreadBuffers\n";
  const unsigned m=10000;
  double c1=0.0, c1sq=0.0, c2=0.0, c2sq=0.0, c3=0.0, c3sq=0.0;
  chunked(1,m,256,c1,c1sq);
  chunked(2,m,256,c2,c2sq);
  chunked(3,m,256,c3,c3sq);
  out << "the same bits with 1, 2 and 3 threads: " << tf(c1==c2 && c1==c3 && c1sq==c2sq && c1sq==c3sq) << "\n";
  // integer terms: their sums are exact in any order, also when the compiler reassociates them
  // (e.g. icpx, whose default floating-point model is not value safe)
  const auto integers=[](std::size_t i,double& acc) {
    acc+=i;
  };
  const bool cover=OpenMP::chunkedSum(100,256,integers)==4950.0 && OpenMP::chunkedSum(1000,256,integers)==499500.0
                   && OpenMP::chunkedSum(1024,256,integers)==523776.0;
  out << "the chunks hold every element once: " << tf(cover) << "\n";
  OpenMP::ChunkedSum<double> none(0,256);
  out << "no element, no chunk: " << tf(none.chunks()==0 && none.total()==0.0) << "\n";
  std::vector<std::vector<double>> buffers(3);
  std::vector<double> merged(n,1.0);
  OpenMP::parallel(2,[&]() {
    auto& mine=buffers[OpenMP::getThreadNum()];
    mine.assign(n,0.0);
    #pragma omp for schedule(static) nowait
    for(unsigned i=0; i<n; ++i) {
      // 0.125*i is exact, so the comparison below does not depend on fused multiply-adds
      mine[i]+=0.125*i;
    }
    OpenMP::addThreadBuffers(buffers,merged.data(),n);
  });
  bool merge=buffers[2].empty();
  for(unsigned i=0; i<n; ++i) {
    merge=merge && merged[i]==1.0+0.125*i;
  }
  out << "addThreadBuffers adds the buffers, an empty one is skipped: " << tf(merge) << "\n";
  return 0;
}
