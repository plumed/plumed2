/* +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
   Copyright (c) 2014-2026 The plumed team
   (see the PEOPLE file at the root of the distribution for a list of names)

   See http://www.plumed.org for more information.

   This file is part of plumed, version 2.

   plumed is free software: you can redistribute it and/or modify
   it under the terms of the GNU Lesser General Public License as published by
   the Free Software Foundation, either version 3 of the License, or
   (at your option) any later version.

   plumed is distributed in the hope that it will be useful,
   but WITHOUT ANY WARRANTY; without even the implied warranty of
   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
   GNU Lesser General Public License for more details.

   You should have received a copy of the GNU Lesser General Public License
   along with plumed.  If not, see <http://www.gnu.org/licenses/>.
+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++ */
#ifndef __PLUMED_tools_OpenMP_h
#define __PLUMED_tools_OpenMP_h

#include <vector>

#include <algorithm>
#include <chrono>
#include <cstddef>
#include <mutex>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace PLMD {

#ifdef _OPENMP
/// Construct one lock for the workers of a parallel invocation.
class OpenMPLock {
  omp_lock_t lock_;

public:
  OpenMPLock() noexcept {
    omp_init_lock(&lock_);
  }

  ~OpenMPLock() {
    omp_destroy_lock(&lock_);
  }

  OpenMPLock(const OpenMPLock&) = delete;
  OpenMPLock& operator=(const OpenMPLock&) = delete;

  void lock() noexcept {
    omp_set_lock(&lock_);
  }

  void unlock() noexcept {
    omp_unset_lock(&lock_);
  }
};
#else
// Use a distinct type so a serial build cannot supply the threaded lock's
// implementation when both builds are loaded in a process.
class SerialOpenMPLock {
public:
  void lock() noexcept {}
  void unlock() noexcept {}
};

using OpenMPLock = SerialOpenMPLock;
#endif

namespace OpenMP {

/// Keep a dynamically linked OpenMP runtime resident when the kernel is unloaded.
/// Currently needed on Linux, where runtime worker threads can outlive dlclose().
/// Set PLUMED_OPENMP_RETAIN_RUNTIME=no before constructing any PLUMED instance
/// to disable retention. Once retained, a runtime cannot be made unloadable again.
void retainRuntime();

/// Set number of threads that can be used by openMP.
/// While an initialized PLUMED instance exists (see lockNumThreads()) the number can only be decreased:
/// a larger value is ignored and false is returned.
bool setNumThreads(const unsigned nt);

/// Called when a PLUMED instance is initialized: until the matching unlockNumThreads() the number of threads
/// cannot grow. The actions size their per-thread storage when they are created, so more threads later
/// would access it out of bounds. The limit is process-wide, as the number of threads is shared by all
/// the PLUMED instances in the process.
void lockNumThreads();

/// Called when a PLUMED instance that called lockNumThreads() is destroyed
void unlockNumThreads();

/// Get number of threads that can be used by openMP
unsigned getNumThreads();

/// Returns a unique thread identification number within the current team
unsigned getThreadNum();

/// Whether the caller is inside an active parallel region (false without OpenMP)
bool inParallel();

/// get cacheline size
unsigned getCachelineSize();

/*
How many threads a parallel loop uses.

All the threads (getNumThreads()) or one, never a number in between. With the GNU
OpenMP runtime a region with fewer threads than the previous one (but more than one)
destroys the threads that are not needed, and the next larger region creates new ones
(issue #415). When PLUMED runs inside an MD code these are the threads of the MD code:
the new ones lose the core the MD code had assigned to each of them and all run on the
core of the calling thread. The functions below return getNumThreads() or 1.

A parallel region costs 1 to 6 microseconds (4 to 32 threads), so a loop uses the threads only
if each thread gets about 10 microseconds of serial work, or more. Measured with GROMACS
(GPU-resident, 4 threads, Leonardo): copy loops with 1 kB per thread made an input with many
small actions 6% slower, 8 kB per thread made an input copying 6829 atoms 16% faster and left
the first unchanged.

These thresholds assume that the threads are awake. Inside an MD code that calls PLUMED at
every step they are: the OpenMP runtime keeps them spinning for about a millisecond after a
region (OMP_WAIT_POLICY=active, which never lets them sleep, changed nothing in the runs above).
If PLUMED is called after a longer idle time, waking them costs 20 to 45 microseconds per
thread, and an input with small actions is faster with one thread (PLUMED_NUM_THREADS=1).

- Loops that do a few operations for each element of an array (copy, zero, sum, scale)
  use getGoodNumThreads(array): at least 2*PLUMED_CACHELINE_SIZE bytes per thread, 8 kB
  with the default.
- Loops whose elements cost much more than reading them (a pair with a switching
  function, a link of a molecule, the search of the neighbors of an atom) use
  getGoodNumThreads(n,minPerThread) with the number of elements each thread needs.
- Loops whose elements have a cost that is not known in advance (the tasks of an action,
  from a fraction of a microsecond to milliseconds) use a TimedLoop.

With one thread no parallel region is opened: with the GNU runtime a region costs about
0.2 microseconds also with num_threads(1) (the if clause does not avoid it), which was 4% of
a small PBMETAD run. The loops are written with parallelFor or parallel (below), which call
the loop directly when nt==1.
*/

/// for(i=0;i<n;++i) body(i) on nt threads (static schedule), or a plain loop when nt==1.
/// The iterations must be independent. Without OpenMP it is the plain loop.
/// \code
/// OpenMP::parallelFor(n,OpenMP::getGoodNumThreads(v),[&](std::size_t i) { v[i]=0.0; });
/// \endcode
template<class F>
void parallelFor(const std::size_t n,[[maybe_unused]] const unsigned nt,F&& body) {
#ifdef _OPENMP
  if(nt>1) {
    #pragma omp parallel for num_threads(nt) schedule(static)
    for(std::size_t i=0; i<n; ++i) {
      body(i);
    }
    return;
  }
#endif
  for(std::size_t i=0; i<n; ++i) {
    body(i);
  }
}

/// body() run by each thread of a parallel region of nt threads, or called directly when nt==1.
/// Inside body use orphaned constructs (omp for, barrier, single): called outside
/// a region they run as a team of one thread, with the iterations in the same order. Called inside
/// an active region (by one of its threads) the region is opened anyway, as a team of one, so that
/// the constructs of body do not bind to the outer team. A variable of the caller cannot appear in a
/// reduction clause inside body (clang rejects it).
///
/// Floating-point sums over the threads must not depend on the order in which the threads finish
/// (an atomic, a lock, a critical section or a reduction clause), or the results change from run to
/// run. Sum the scalars (a value, an energy, a virial, a few derivatives) with a ChunkedSum, which also
/// makes them independent of the number of threads, and long arrays (the derivatives with respect to
/// the atoms) with per-thread buffers and addThreadBuffers, which adds them in thread order:
/// \code
/// ChunkedSum<double> sum(ntasks,256);
/// std::vector<std::vector<double>> buffers(nt);
/// OpenMP::parallel(nt,[&]() {
///   auto & mine=buffers[OpenMP::getThreadNum()];
///   mine.assign(n,0.0);
///   #pragma omp for schedule(static) nowait
///   for(std::size_t c=0; c<sum.chunks(); ++c) {
///     double s=0.0;
///     for(std::size_t i=sum.begin(c); i<sum.end(c); ++i) { ... s+=...; mine[...]+=...; }
///     sum[c]=s;
///   }
///   OpenMP::addThreadBuffers(buffers,merged.data(),n);
/// });
/// const double total=sum.total();
/// \endcode
/// Merges that are exact (integers, max, min, a logical or) can use omp atomic or an OpenMPLock local
/// to the call (an unnamed critical region can serialize unrelated teams in the same process).
template<class F>
void parallel([[maybe_unused]] const unsigned nt,F&& body) {
#ifdef _OPENMP
  if(nt>1 || inParallel()) {
    #pragma omp parallel num_threads(nt)
    body();
    return;
  }
#endif
  body();
}

/// All the threads for an array of n elements of type T (the first argument only gives the
/// type) with at least 2*getCachelineSize() bytes per thread, else one.
template<typename T>
unsigned getGoodNumThreads(const T* /*getTheType*/,unsigned n) {
  const unsigned numThreads=getNumThreads();
  return std::size_t(n)*sizeof(T)/(2*getCachelineSize())>=numThreads ? numThreads : 1;
}

/// All the threads if each of them gets at least minPerThread of the n elements of a loop, else one.
/// For loops whose elements cost much more than reading them, see above.
inline unsigned getGoodNumThreads(const std::size_t n,const std::size_t minPerThread) {
  const unsigned numThreads=getNumThreads();
  return n/(minPerThread>0 ? minPerThread : 1)>=numThreads ? numThreads : 1;
}

/// All the threads or one for a loop whose cost per element is not known in advance: it is
/// measured. The first calibrationRuns runs are serial and timed. Then the loop uses all the
/// threads if its elements give each thread at least minMicrosecondsPerThread of serial work,
/// estimated with the fastest serial run per element. The serial runs are always timed.
/// \code
/// const unsigned nt=timedLoop.getNumThreads(n);
/// const auto start=OpenMP::TimedLoop::now();
/// #pragma omp parallel for num_threads(nt)
/// ...
/// timedLoop.record(start,n,nt);
/// \endcode
class TimedLoop {
public:
  using Clock=std::chrono::steady_clock;
/// Serial work each thread needs (see above)
  static constexpr double minMicrosecondsPerThread=10.0;
/// Serial runs before the threads can be used
  static constexpr unsigned calibrationRuns=2;
/// Number of threads for a run of n elements
  unsigned getNumThreads(const std::size_t n) const {
    const unsigned all=OpenMP::getNumThreads();
    if( all==1 || n==0 || serialRuns<calibrationRuns ) {
      return 1;
    }
    return microsecondsPerElement*n>=minMicrosecondsPerThread*all ? all : 1;
  }
/// The start of a run
  static Clock::time_point now() {
    return Clock::now();
  }
/// Record a run of n elements with nt threads that began at start: only the serial runs are used
  void record(const Clock::time_point start,const std::size_t n,const unsigned nt) {
    if( nt!=1 || n==0 ) {
      return;
    }
    const double us=std::chrono::duration<double,std::micro>(Clock::now()-start).count()/n;
    if( serialRuns==0 || us<microsecondsPerElement ) {
      microsecondsPerElement=us;
    }
    if( serialRuns<calibrationRuns ) {
      serialRuns++;
    }
  }
private:
  unsigned serialRuns=0;
  double microsecondsPerElement=0.0;
};

/// Get a reasonable number of threads so as to access to vector v
template<typename T>
unsigned getGoodNumThreads(const std::vector<T> & v) {
  if(v.size()==0) {
    return 1;
  } else {
    return getGoodNumThreads(&v[0],v.size());
  }
}

/// Partial sums of a loop over fixed chunks of its n elements, added in chunk order (see parallel()).
/// The chunks are filled by any thread in any order. The total depends neither on the number of
/// threads nor on the order in which they finish, and with one chunk (n<=chunkSize) it is the plain
/// serial sum (unless the compiler reassociates floating-point sums, as with -ffast-math or the default
/// floating-point model of icpx). Each chunk holds width values of type T (e.g. a bias and its derivatives), zeroed
/// at construction. The chunk size must not depend on the number of threads.
template<typename T>
class ChunkedSum {
  std::size_t n_;
  std::size_t chunkSize_;
  std::size_t width_;
  std::vector<T> partial_;
public:
  ChunkedSum(const std::size_t n,const std::size_t chunkSize,const std::size_t width=1):
    n_(n),
    chunkSize_(chunkSize>0 ? chunkSize : 1),
    width_(width),
    partial_(((n+chunkSize_-1)/chunkSize_)*width,T()) {}
/// Number of chunks
  std::size_t chunks() const {
    return width_>0 ? partial_.size()/width_ : 0;
  }
/// First element of chunk c
  std::size_t begin(const std::size_t c) const {
    return c*chunkSize_;
  }
/// One past the last element of chunk c
  std::size_t end(const std::size_t c) const {
    return std::min(n_,(c+1)*chunkSize_);
  }
/// The (first) value of chunk c
  T & operator[](const std::size_t c) {
    return partial_[c*width_];
  }
/// The width values of chunk c
  T* data(const std::size_t c) {
    return partial_.data()+c*width_;
  }
/// The sum of the (first) values of the chunks, in chunk order
  T total() const {
    T t=T();
    for(std::size_t c=0; c<chunks(); ++c) {
      t+=partial_[c*width_];
    }
    return t;
  }
/// out[j]+= the sum of the values j of the chunks, in chunk order, for j<width
  void addTotal(T* out) const {
    for(std::size_t j=0; j<width_; ++j) {
      T t=T();
      for(std::size_t c=0; c<chunks(); ++c) {
        t+=partial_[c*width_+j];
      }
      out[j]+=t;
    }
  }
};

/// The sum over i<n of what body(i,acc) adds to acc, a T that is zero at the start of each chunk.
/// It is a ChunkedSum with chunks of chunkSize elements, on getGoodNumThreads(n,chunkSize) threads.
/// body may also write the data of element i.
/// \code
/// const double energy=OpenMP::chunkedSum(n,256,[&](std::size_t i,double& e) { e+=term(i); });
/// \endcode
template<typename T=double,class F>
T chunkedSum(const std::size_t n,const std::size_t chunkSize,F&& body) {
  ChunkedSum<T> sums(n,chunkSize);
  parallel(getGoodNumThreads(n,chunkSize),[&]() {
    #pragma omp for schedule(static)
    for(std::size_t c=0; c<sums.chunks(); ++c) {
      T acc=T();
      for(std::size_t i=sums.begin(c); i<sums.end(c); ++i) {
        body(i,acc);
      }
      sums[c]=acc;
    }
  });
  return sums.total();
}

/// out[i]+= the sum over k of buffers[k][i], in the order of k, for i<n, in parallel over i.
/// Called by every thread of a region (as an orphaned construct) after the loop that fills the
/// buffer of each thread: it begins with a barrier and ends with the one of its loop.
/// The buffers of the threads that are not in the team (a smaller team) are left empty and skipped.
template<typename T>
void addThreadBuffers(const std::vector<std::vector<T>> & buffers,T* out,const std::size_t n) {
  #pragma omp barrier
  #pragma omp for schedule(static)
  for(std::size_t i=0; i<n; ++i) {
    T s=T();
    for(const auto & b : buffers) {
      if(!b.empty()) {
        s+=b[i];
      }
    }
    out[i]+=s;
  }
}

}//namespace OpenMP
}//namespace PLMD

#endif
