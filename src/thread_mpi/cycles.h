/* +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
   This source code file is part of thread_mpi.
   Written by Sander Pronk, Erik Lindahl, and possibly others.

   Copyright (c) 2009, Sander Pronk, Erik Lindahl.
   All rights reserved.

   Redistribution and use in source and binary forms, with or without
   modification, are permitted provided that the following conditions are met:
   1) Redistributions of source code must retain the above copyright
   notice, this list of conditions and the following disclaimer.
   2) Redistributions in binary form must reproduce the above copyright
   notice, this list of conditions and the following disclaimer in the
   documentation and/or other materials provided with the distribution.
   3) Neither the name of the copyright holders nor the
   names of its contributors may be used to endorse or promote products
   derived from this software without specific prior written permission.

   THIS SOFTWARE IS PROVIDED BY US ''AS IS'' AND ANY
   EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED
   WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE
   DISCLAIMED. IN NO EVENT SHALL WE BE LIABLE FOR ANY
   DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES
   (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES;
   LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND
   ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT
   (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS
   SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.

   If you want to redistribute modifications, please consider that
   scientific software is very special. Version control is crucial -
   bugs must be traceable. We will be happy to consider code for
   inclusion in the official distribution, but derived work should not
   be called official thread_mpi. Details are found in the README & COPYING
   files.
+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++ */
/*
 * define GMX_USE_RDTSCP=1 to use the serializing rdtscp instruction instead of rdtsc.
 * This is only supported on newer Intel/AMD hardware, but provides better accuracy.
 */

#ifndef __PLUMED_thread_mpi_cycles_h
#define __PLUMED_thread_mpi_cycles_h
namespace PLMD {
namespace thread_mpi {
#ifdef _MSC_VER
} // namespace thread_mpi
} // namespace PLMD
#    include <intrin.h>
namespace PLMD {
namespace thread_mpi {
#endif

/* check for cycle counters on supported platforms */
#if ((defined(__GNUC__) || defined(__INTEL_COMPILER) || defined(__PATHSCALE__)  || defined(__PGIC__)) && (defined(__i386__) || defined(__x86_64__)))
#define TMPI_CYCLE_COUNT
/* x86 or x86-64 with GCC inline assembly */
typedef unsigned long long tMPI_Cycles_t;

static __inline__ tMPI_Cycles_t tMPI_Cycles_read(void) {
  /* x86 with GCC inline assembly - pentium TSC register */
  tMPI_Cycles_t cycle;
  unsigned      low, high;

#if GMX_USE_RDTSCP
  __asm__ __volatile__("rdtscp" : "=a" (low), "=d" (high) :: "ecx" );
#else
  __asm__ __volatile__("rdtsc" : "=a" (low), "=d" (high));
#endif

  cycle = ((unsigned long long)low) | (((unsigned long long)high)<<32);

  return cycle;
}
#elif (defined(__INTEL_COMPILER) && defined(__ia64__))
#define TMPI_CYCLE_COUNT
typedef unsigned long tMPI_Cycles_t;
static __inline__ tMPI_Cycles_t tMPI_Cycles_read(void) {
  /* Intel compiler on ia64 */
  return __getReg(_IA64_REG_AR_ITC);
}
#elif defined(__GNUC__) && defined(__ia64__)
#define TMPI_CYCLE_COUNT
typedef unsigned long tMPI_Cycles_t;
static __inline__ tMPI_Cycles_t tMPI_Cycles_read(void) {
  /* ia64 with GCC inline assembly */
  tMPI_Cycles_t ret;
  __asm__ __volatile__ ("mov %0=ar.itc" : "=r" (ret));
  return ret;
}
#elif defined(_MSC_VER)
#define TMPI_CYCLE_COUNT
typedef __int64 tMPI_Cycles_t;
static __inline tMPI_Cycles_t tMPI_Cycles_read(void) {
#if GMX_USE_RDTSCP
  unsigned int ui;
  return __rdtscp(&ui);
#else
  return __rdtsc();
#endif
}
#endif
} // namespace thread_mpi
} // namespace PLMD
#endif
