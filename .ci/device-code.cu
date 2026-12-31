/* This file is not part of PLUMED: it is only compiled in the CI, with the compilers for the GPUs (see .ci/check-device-code).

It instantiates in a kernel the functions that the actions of ParallelTaskManager, the sums over the neighbors
(COORDINATIONNUMBER, Q1-Q6) and the secondary structure variables run for each task, so that the compiler checks that
all the code they call can be compiled for a GPU with CUDA and HIP. The kernels are never run.
When these actions have a version in gpu_cuda_hip that is compiled in the CI, their line here is not needed. */
#include "gpu_cuda_hip/cuda_to_hip.cuh"

#include "core/ParallelTaskManager.h"
#include "tools/SwitchingFunction.h"

#include "adjmat/ContactMatrix.h"
#include "adjmat/HbondMatrix.h"
#include "colvar/MultiColvarTemplate.h"
#include "colvar/Angle.h"
#include "colvar/DihedralCorrelation.h"
#include "colvar/Dipole.h"
#include "colvar/Distance.h"
#include "colvar/Plane.h"
#include "colvar/Position.h"
#include "colvar/Torsion.h"
#include "function/FunctionOfMatrix.h"
#include "function/FunctionOfVector.h"
#include "function/Between.h"
#include "function/Combine.h"
#include "function/LessThan.h"
#include "function/MoreThan.h"
#include "gridtools/KDE.h"
#include "gridtools/KDEBackend.h"
#include "gridtools/SphericalKDEGridTools.h"
#include "matrixtools/MatrixDissimilarities.h"
#include "matrixtools/MatrixProduct.h"
#include "matrixtools/MatrixTimesVectorBase.h"
#include "secondarystructure/SecondaryStructureCount.h"
#include "secondarystructure/SecondaryStructureDRMSD.h"
#include "symfunc/Fccubic.h"
#include "symfunc/NeighborSums.h"
#include "symfunc/SphericalHarmonic.h"
#include "volumes/VolumeAround.h"
#include "volumes/VolumeInCylinder.h"
#include "volumes/VolumeInSphere.h"

#include <array>

namespace PLMD {
namespace deviceCode {

/// The values of a task, its derivatives and its forces
template<class T, typename precision>
__global__ void task( const typename T::input_type* data, ParActionsInput<precision> input, precision* values,
                      precision* derivatives, precision* buffer, std::size_t nderivatives, std::size_t nbuffer,
                      std::size_t* indices, precision* forces, std::size_t nforces ) {
  const std::size_t i=blockIdx.x*blockDim.x+threadIdx.x;
  auto output=ParActionsOutput<precision>::create( input.nscalars, values, nderivatives, derivatives, nbuffer, buffer );
  T::performTask( i, *data, input, output );
  const int n=T::getNumberOfValuesPerTask( i, *data );
  for(int v=0; v<n; ++v) {
    auto force_indices=ForceIndexHolder::create( input, indices );
    T::getForceIndices( i, v, nforces, *data, input, force_indices );
    auto force=ForcesInput<precision>::create( input.nforcescalars, values, input.nderivatives_per_scalar, derivatives );
    ParallelTaskManager<T>::gatherThreadSafeForces( input, force_indices, force, View<precision>( forces, nforces ) );
  }
}

/// The forces on the columns of the sums over the neighbors
struct ColumnForces {
  double* forces;
  PLUMED_HOST_DEVICE void add( const unsigned c, const double x, const double y, const double z ) {
    forces[3*c]+=x;
    forces[3*c+1]+=y;
    forces[3*c+2]+=z;
  }
};

template<class PF>
__global__ void neighborSums( const PF* pairs, const symfunc::NeighborSumsGeometry geometry, double* sums,
                              const double* forcesOnSums, ColumnForces columns, double* forces, double* virial ) {
  const std::size_t r=blockIdx.x*blockDim.x+threadIdx.x;
  symfunc::neighborSumsRow( *pairs, geometry, r, sums );
  double featureForces[PF::maxFeatures+1]= {};
  const Vector f=symfunc::neighborForcesRow( *pairs, geometry, forcesOnSums, r, columns, virial, 0, 1, featureForces );
  // only to compile it: the geometry should be that of the search of the rows
  const Vector g=symfunc::neighborForcesColumn( *pairs, geometry, forcesOnSums, r, featureForces );
  for(unsigned k=0; k<3; ++k) {
    forces[3*r+k]=f[k]+g[k];
  }
  if constexpr( PF::maxFeatures>0 ) {
    for(unsigned k=0; k<PF::maxFeatures; ++k) {
      sums[k]+=featureForces[k];
    }
  }
}

__global__ void secondaryStructure( const secondarystructure::SecondaryStructureDRMSDInput<double>* data,
                                    const SwitchingFunctionAccelerable* switchingFunction, const Pbc* pbc, const double* positions,
                                    const unsigned* segments, double* radii, double* values ) {
  using namespace secondarystructure;
  const std::size_t e=blockIdx.x*blockDim.x+threadIdx.x;
  radii[e]=sscount::strandRadius( positions, segments[2*e], pbc );
  if( !sscount::segmentActive( positions, segments[2*e], segments[2*e+1], pbc, 1.0, radii, 0.1 ) ) {
    return;
  }
  std::array<Vector,maxAtomsInSegment> pos;
  std::array<double,2*sscount::segmentDerivatives> derivatives;
  unsigned best=0;
  double g=0.0;
  sscount::segmentPositions( positions, segments[2*e], segments[2*e+1], pbc, true, pos );
  values[e]=sscount::segmentSwitch( *data, 2, *switchingFunction, pos, derivatives, best, g );
}

/// The forces of SPHERICAL_KDE on the kernels
template<class S>
__global__ void kdeForces( const S* kernelsum, const std::size_t* points, std::size_t npoints, const double* grid,
                           const double* gridForces, const std::size_t* argstarts, std::size_t ndim, std::size_t nparams,
                           double* work, double* forces ) {
  const std::size_t i=blockIdx.x*blockDim.x+threadIdx.x;
  gridtools::accumulateKDEKernelForces( i, *kernelsum, View<const std::size_t>( points, npoints ), grid, gridForces, argstarts,
                                        View<double>( work, ndim ), View<double>( work+ndim, nparams ), forces );
}

struct AddWithoutAtomics {
  double* array;
  __host__ __device__ void operator()( std::size_t i, double v ) const {
    array[i]+=v;
  }
};

/// The kernels of KDE, on the grid and back
template<class P>
__global__ void kdeKernels( const gridtools::KDEKernels kernels, const P* type, const double* gridForces, double* grid, double* forces ) {
  const std::size_t i=blockIdx.x*blockDim.x+threadIdx.x;
  gridtools::addKDEKernelToGrid( kernels, *type, i, 0, AddWithoutAtomics{grid} );
  gridtools::addGridForcesToKDEKernel( kernels, *type, i, 0, gridForces, AddWithoutAtomics{forces} );
}

#define DEVICE_TASK(...) \
  static_assert( sizeof(__VA_ARGS__)>0 ); /* the class is complete before the kernel uses it */ \
  template __global__ void task<__VA_ARGS__,typename ParallelTaskManager<__VA_ARGS__>::precision>( \
    const typename __VA_ARGS__::input_type*, ParActionsInput<typename ParallelTaskManager<__VA_ARGS__>::precision>, \
    typename ParallelTaskManager<__VA_ARGS__>::precision*, typename ParallelTaskManager<__VA_ARGS__>::precision*, \
    typename ParallelTaskManager<__VA_ARGS__>::precision*, std::size_t, std::size_t, std::size_t*, \
    typename ParallelTaskManager<__VA_ARGS__>::precision*, std::size_t );

using SF=SwitchingFunctionAccelerable;

DEVICE_TASK(adjmat::AdjacencyMatrixBase<adjmat::ContactMatrix<SF>>)
DEVICE_TASK(adjmat::AdjacencyMatrixBase<adjmat::HbondMatrix<SF>>)

DEVICE_TASK(colvar::MultiColvarTemplate<colvar::Angle<double>>)
DEVICE_TASK(colvar::MultiColvarTemplate<colvar::DihedralCorrelation<double>>)
DEVICE_TASK(colvar::MultiColvarTemplate<colvar::Dipole<double>>)
DEVICE_TASK(colvar::MultiColvarTemplate<colvar::Distance<float>>)
DEVICE_TASK(colvar::MultiColvarTemplate<colvar::Plane<double>>)
DEVICE_TASK(colvar::MultiColvarTemplate<colvar::Position<double>>)
DEVICE_TASK(colvar::MultiColvarTemplate<colvar::Torsion<float>>)

DEVICE_TASK(function::FunctionOfVector<function::Between>)
DEVICE_TASK(function::FunctionOfMatrix<function::Between>)
DEVICE_TASK(function::FunctionOfVector<function::Combine>)
DEVICE_TASK(function::FunctionOfMatrix<function::Combine>)
DEVICE_TASK(function::FunctionOfVector<function::LessThan<SF>>)
DEVICE_TASK(function::FunctionOfMatrix<function::LessThan<SF>>)
DEVICE_TASK(function::FunctionOfVector<function::MoreThan<SF>>)
DEVICE_TASK(function::FunctionOfMatrix<function::MoreThan<SF>>)
DEVICE_TASK(function::FunctionOfMatrix<symfunc::Fccubic<double>>)
DEVICE_TASK(function::FunctionOfMatrix<symfunc::SphericalHarmonic>)

using gridtools::DiagonalKernelParams;
using gridtools::NonDiagonalKernelParams;
using Gaussian=gridtools::RegularKernel<DiagonalKernelParams,SF>;
using FullGaussian=gridtools::RegularKernel<NonDiagonalKernelParams,SF>;
DEVICE_TASK(gridtools::KDE<gridtools::VonMissesKernelParams,gridtools::UniversalVonMisses,gridtools::SphericalKDEGridTools>)

DEVICE_TASK(matrixtools::MatrixTimesMatrix<matrixtools::Dissimilarities>)
DEVICE_TASK(matrixtools::MatrixTimesMatrix<matrixtools::MatrixProduct>)
DEVICE_TASK(matrixtools::MatrixTimesVectorBase<matrixtools::MatrixTimesVectorRowSums<float>>)
DEVICE_TASK(matrixtools::MatrixTimesVectorBase<matrixtools::MatrixTimesVectorProper<double>>)

DEVICE_TASK(secondarystructure::SecondaryStructureBase<secondarystructure::SecondaryStructureDRMSDInput<double>>)

DEVICE_TASK(volumes::ActionVolume<volumes::VolumeAround>)
DEVICE_TASK(volumes::ActionVolume<volumes::VolumeInCylinder<SF>>)
DEVICE_TASK(volumes::ActionVolume<volumes::VolumeInSphere<SF>>)

#define DEVICE_KDE_FORCES(...) \
  template __global__ void kdeForces<gridtools::SumOfKernels<__VA_ARGS__>>( const gridtools::SumOfKernels<__VA_ARGS__>*, const std::size_t*, \
    std::size_t, const double*, const double*, const std::size_t*, std::size_t, std::size_t, double*, double* );
DEVICE_KDE_FORCES(gridtools::VonMissesKernelParams,gridtools::UniversalVonMisses)

#define DEVICE_KDE_KERNELS(...) \
  template __global__ void kdeKernels<__VA_ARGS__>( const gridtools::KDEKernels, const __VA_ARGS__*, const double*, double*, double* );
DEVICE_KDE_KERNELS(gridtools::DiscreteKernel)
DEVICE_KDE_KERNELS(gridtools::HistogramBeadKernel)
DEVICE_KDE_KERNELS(Gaussian)
DEVICE_KDE_KERNELS(FullGaussian)

template __global__ void neighborSums<symfunc::ContactPairs>( const symfunc::ContactPairs*, const symfunc::NeighborSumsGeometry,
    double*, const double*, ColumnForces, double*, double* );
template __global__ void neighborSums<symfunc::MomentPairs>( const symfunc::MomentPairs*, const symfunc::NeighborSumsGeometry,
    double*, const double*, ColumnForces, double*, double* );
template __global__ void neighborSums<symfunc::SphericalHarmonicPairs>( const symfunc::SphericalHarmonicPairs*,
    const symfunc::NeighborSumsGeometry, double*, const double*, ColumnForces, double*, double* );
template __global__ void neighborSums<symfunc::FccubicPairs>( const symfunc::FccubicPairs*,
    const symfunc::NeighborSumsGeometry, double*, const double*, ColumnForces, double*, double* );
template __global__ void neighborSums<symfunc::VectorPairs>( const symfunc::VectorPairs*,
    const symfunc::NeighborSumsGeometry, double*, const double*, ColumnForces, double*, double* );

} // namespace deviceCode
} // namespace PLMD
