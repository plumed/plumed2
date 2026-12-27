/* +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
   Copyright (c) 2011-2026 The plumed team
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
#include "core/ActionRegister.h"
#include "gridtools/KDE.h"
#include "gridtools/KDEGridTools.h"
#include "gridtools/SphericalKDEGridTools.h"

#include "ACCParallelTaskManager.h"

namespace PLMD {
namespace gridtools {

template <>
class KDEForceCalculator<ACCPTM> {
public:
  template <class K, class P, class G>
  void computeForcesOnKernels( KDE<K,P,G,ACCPTM>& action,
                               AccParallelTaskManager<KDE<K,P,G,ACCPTM>>& taskmanager,
                               Communicator& comm,
                               const std::vector<double>& grid_forces,
                               std::vector<double>& outforces ) {
    const auto& manager = taskmanager;
    const auto& kdeinput = manager.getActionInput();
    unsigned first, count;
    taskmanager.getMyTasks( kdeinput.kernel_id.size(), first, count );
    const std::size_t first_point = kdeinput.kernel_start[first];
    const std::size_t npoints = kdeinput.kernel_start[first+count]-first_point;
    const bool split = taskmanager.splitTasks();
    if( npoints>0 ) {
      ACC::DeviceScope scope( taskmanager.getDevice() );
      const auto* ad = taskmanager.residentActionData();
      auto& ws = *taskmanager.devws;
      const auto input = toDeviceInput( taskmanager.myinput, ws, false );
      const auto* grid = input.inputdata;
      const auto* argstarts = input.argstarts;
      const std::size_t ndim = action.getGridCoordinatesObject().getDimension();
      const std::size_t nparams = K::getNumberOfParameters(ndim);

      // Upload only the kernel-to-grid lists owned by this process.
      ws.indices.resize( 2*std::size_t(count)+1+npoints );
      auto* ids = ws.indices.devicePtr();
      auto* starts = ids+count;
      auto* points = starts+count+1;
      acc_memcpy_to_device_async( ids, const_cast<std::size_t*>(kdeinput.kernel_id.data()+first),
                                  count*sizeof(std::size_t), accQueue );
      acc_memcpy_to_device_async( starts, const_cast<std::size_t*>(kdeinput.kernel_start.data()+first),
                                  (std::size_t(count)+1)*sizeof(std::size_t), accQueue );
      acc_memcpy_to_device_async( points, const_cast<std::size_t*>(kdeinput.kernel_points.data()+first_point),
                                  npoints*sizeof(std::size_t), accQueue );
      ws.value_stash.resize( grid_forces.size() );
      ws.value_stash.copyToDeviceAsync( grid_forces.data(), accQueue );
      const auto* f = ws.value_stash.devicePtr();
      ws.buffer.resize( std::size_t(count)*(ndim+nparams) );
      auto* scratch = ws.buffer.devicePtr();
      ws.forces.resize( outforces.size() );
      auto* forces = ws.forces.devicePtr();
      accZeroAsync( forces, outforces.size() );

#pragma acc parallel loop gang vector async(accQueue) default(none) present(ad[0:1]) \
                         firstprivate(count, first_point, ndim, nparams) \
                         deviceptr(ids, starts, points, grid, argstarts, f, scratch, forces)
      for(unsigned i=0; i<count; ++i) {
        const std::size_t n = starts[i+1]-starts[i];
        if( n>0 ) {
          double* work = scratch+std::size_t(i)*(ndim+nparams);
          accumulateKDEKernelForces( ids[i], ad->kernelsum,
                                     View<const std::size_t>( points+(starts[i]-first_point), n ),
                                     grid, f, argstarts, View<double>( work, ndim ),
                                     View<double>( work+ndim, nparams ), forces );
        }
      }
      ws.forces.copyFromDeviceAsync( outforces.data(), accQueue );
      acc_wait( accQueue );
    } else if( split || comm.Get_rank()==0 ) {
      std::fill( outforces.begin(), outforces.end(), 0.0 );
    }

    // Same rank ownership as the grid-point GPU path, including with SERIAL.
    if( split ) {
      comm.Sum( outforces );
    } else if( comm.Get_size()>1 ) {
      comm.Bcast( outforces, 0 );
    }
  }
};

typedef KDE<DiagonalKernelParams,DiscreteKernel,KDEGridTools<DiagonalKernelParams,DiscreteKernel>,PLMD::ACCPTM> discretekde;
PLUMED_REGISTER_ACTION(discretekde,"KDE_DISCRETEACC")
typedef KDE<DiagonalKernelParams,HistogramBeadKernel,KDEGridTools<DiagonalKernelParams,HistogramBeadKernel>,PLMD::ACCPTM> beadkde;
PLUMED_REGISTER_ACTION(beadkde,"KDE_BEADSACC")
typedef KDE<DiagonalKernelParams,RegularKernel<DiagonalKernelParams,SwitchingFunctionAccelerable>,KDEGridTools<DiagonalKernelParams,RegularKernel<DiagonalKernelParams,SwitchingFunctionAccelerable>>,PLMD::ACCPTM> flatkde;
PLUMED_REGISTER_ACTION(flatkde,"KDE_KERNELSACC")
typedef KDE<VonMissesKernelParams,UniversalVonMisses,SphericalKDEGridTools,PLMD::ACCPTM> sphericalkde;
PLUMED_REGISTER_ACTION(sphericalkde,"SPHERICAL_KDE_ACC")
typedef KDE<NonDiagonalKernelParams,RegularKernel<NonDiagonalKernelParams,SwitchingFunctionAccelerable>,KDEGridTools<NonDiagonalKernelParams,RegularKernel<NonDiagonalKernelParams,SwitchingFunctionAccelerable>>,PLMD::ACCPTM> flatfkde;
PLUMED_REGISTER_ACTION(flatfkde,"KDE_FULLCOVARACC")
} // namespace gridtools
} // namespace PLMD
