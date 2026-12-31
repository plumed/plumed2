/* +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
   Copyright (c) 2026 The plumed team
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
#ifndef __PLUMED_gridtools_KDEBackend_h
#define __PLUMED_gridtools_KDEBackend_h

// PLUMED_HEADER_ONLY

#include "SumOfKernels.h"
#include "core/GpuBackend.h"
#include "tools/HostDevice.h"
#include "tools/View.h"

#include <cstddef>
#include <variant>

/// \file
/// KDE on a GPU. On the CPU a task is a point of the grid, with the list of the kernels that are not zero there (see KDE.h).
/// Here a task is a kernel, that adds itself to all its points: there are no lists, that take long to be built, and the work is
/// evenly shared also if most of the kernels are around few points.

namespace PLMD {
namespace gridtools {

/// The kernels of a process at a step, and the grid. The arrays are on the CPU, or on the GPU in the copy that is given to the tasks
struct KDEKernels {
/// the largest number of arguments, and of parameters of a kernel (that of NonDiagonalKernelParams)
  static constexpr unsigned maxdim=6;
  static constexpr unsigned maxparams=maxdim*(maxdim+1)+1;
  unsigned ndim=0;
  unsigned nparams=0;
  std::size_t nkernels=0;
/// the parameters of the kernels, nparams for each of them
  const double* params=nullptr;
/// the points of the kernels: for each kernel and direction, the index of the first one and their number. Along a periodic direction
/// they go on from the first point of the grid after the last one
  const unsigned* ranges=nullptr;
/// the grid: the points along each direction, and their coordinates (those of the first direction, then of the second...)
  std::size_t npoints=0;
  const unsigned* nbin=nullptr;
  const double* coordinates=nullptr;
/// the points of each kernel are shared between this number of threads, if there are few kernels
  unsigned lanes=1;
/// The number of numbers of these arrays
  std::size_t getNumberOfParams() const {
    return nkernels*nparams;
  }
  std::size_t getNumberOfRanges() const {
    return 2*nkernels*ndim;
  }
  std::size_t getNumberOfCoordinates() const {
    std::size_t n=0;
    for(unsigned i=0; i<ndim; ++i) {
      n+=nbin[i];
    }
    return n;
  }
/// The numbers on the grid: for each point the density and its derivatives
  std::size_t getGridSize() const {
    return npoints*(1+ndim);
  }
};

/// A point of a kernel
struct KDEPoint {
/// the number of points of the kernel
  unsigned size=1;
/// the index in the grid of the point, and its coordinates
  std::size_t index=0;
  double x[KDEKernels::maxdim];
  PLUMED_HOST_DEVICE KDEPoint( const KDEKernels& in, const std::size_t kernel ) {
    const unsigned* range=in.ranges+2*in.ndim*kernel;
    for(unsigned i=0; i<in.ndim; ++i) {
      size*=range[2*i+1];
      x[i]=0.0;
    }
  }
/// Moves to the p-th point of the kernel
  PLUMED_HOST_DEVICE void set( const KDEKernels& in, const std::size_t kernel, unsigned p ) {
    const unsigned* range=in.ranges+2*in.ndim*kernel;
    const double* coordinates=in.coordinates;
    std::size_t stride=1;
    index=0;
    for(unsigned i=0; i<in.ndim; ++i) {
      unsigned k=range[2*i]+p%range[2*i+1];
      p/=range[2*i+1];
      if( k>=in.nbin[i] ) {
        k-=in.nbin[i];
      }
      x[i]=coordinates[k];
      index+=stride*k;
      stride*=in.nbin[i];
      coordinates+=in.nbin[i];
    }
  }
};

/// The parameters K of the kernels P
template <class P>
struct KDEKernelParams {
  using type=DiagonalKernelParams;
};
template <class SF>
struct KDEKernelParams<RegularKernel<NonDiagonalKernelParams,SF>> {
  using type=NonDiagonalKernelParams;
};

/// A thread of a kernel adds it to its points of the grid: addToGrid(i,v) must add v to the i-th number with an atomic
#pragma acc routine seq
template <class P, class Adder>
PLUMED_HOST_DEVICE
void addKDEKernelToGrid( const KDEKernels& in, const P& kerneltype, const std::size_t kernel, const unsigned lane, const Adder& addToGrid ) {
  double der[KDEKernels::maxdim];
  double paramder[KDEKernels::maxparams];
  const typename KDEKernelParams<P>::type params( View<const double>( in.params+in.nparams*kernel, in.nparams ), in.ndim );
  KDEPoint point( in, kernel );
  for(unsigned p=lane; p<point.size; p+=in.lanes) {
    point.set( in, kernel, p );
    for(unsigned i=0; i<in.ndim; ++i) {
      der[i]=0.0;
    }
    const double value=P::calc( kerneltype, params, View<const double>( point.x, in.ndim ), View<double>( der, in.ndim ), View<double>( paramder, in.nparams ) );
    const std::size_t start=point.index*(1+in.ndim);
    if( value!=0.0 ) {
      addToGrid( start, value );
    }
    for(unsigned i=0; i<in.ndim; ++i) {
      if( der[i]!=0.0 ) {
        addToGrid( start+1+i, der[i] );
      }
    }
  }
}

/// A thread of a kernel adds the forces of its points of the grid to those on the parameters of the kernel (nparams for each kernel)
#pragma acc routine seq
template <class P, class Adder>
PLUMED_HOST_DEVICE
void addGridForcesToKDEKernel( const KDEKernels& in, const P& kerneltype, const std::size_t kernel, const unsigned lane, const double* gridforces, const Adder& addToForce ) {
  double der[KDEKernels::maxdim];
  double paramder[KDEKernels::maxparams];
  double sums[KDEKernels::maxparams];
  for(unsigned j=0; j<in.nparams; ++j) {
    sums[j]=0.0;
  }
  const typename KDEKernelParams<P>::type params( View<const double>( in.params+in.nparams*kernel, in.nparams ), in.ndim );
  KDEPoint point( in, kernel );
  for(unsigned p=lane; p<point.size; p+=in.lanes) {
    point.set( in, kernel, p );
    const double force=gridforces[point.index];
    if( force==0.0 ) {
      continue;
    }
    for(unsigned i=0; i<in.ndim; ++i) {
      der[i]=0.0;
    }
    P::calc( kerneltype, params, View<const double>( point.x, in.ndim ), View<double>( der, in.ndim ), View<double>( paramder, in.nparams ) );
    for(unsigned j=0; j<in.nparams; ++j) {
      sums[j]+=force*paramder[j];
    }
  }
  for(unsigned j=0; j<in.nparams; ++j) {
    if( sums[j]!=0.0 ) {
      addToForce( in.nparams*kernel+j, sums[j] );
    }
  }
}

/// The types of the kernels
using KDEKernelType=std::variant<
                    const DiscreteKernel*,
                    const HistogramBeadKernel*,
                    const RegularKernel<DiagonalKernelParams,SwitchingFunctionAccelerable>*,
                    const RegularKernel<NonDiagonalKernelParams,SwitchingFunctionAccelerable>*>;

/// Interface of the GPU implementations of KDE (see core/GpuBackend.h): they run the two functions above for all the kernels, with
/// lanes threads for each of them
class KDEBackend :
  public GpuBackend {
public:
  static constexpr const char* actions="KDE";
  static constexpr const char* backends="OPENACC CUDA";
/// Sets the grid (getGridSize() numbers)
  virtual void calculate( const KDEKernels& kernels, const KDEKernelType& type, double* grid )=0;
/// Sets the forces on the parameters of the kernels (getNumberOfParams() numbers) from those on the points of the grid.
/// It is called after calculate, at the same step and with the same kernels
  virtual void apply( const KDEKernels& kernels, const KDEKernelType& type, const double* gridforces, double* forces )=0;
};

}
}

#endif
