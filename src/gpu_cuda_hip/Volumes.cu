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
#include "CudaTaskManager.cuh"

#include "core/ActionRegister.h"
#include "volumes/VolumeAround.h"
#include "volumes/VolumeInCylinder.h"
#include "volumes/VolumeInSphere.h"

namespace PLMD {
namespace volumes {

typedef ActionVolume<VolumeAround, CUDAPTM> AroundCuda;
PLUMED_REGISTER_ACTION (AroundCuda, "AROUND_CUDA")
typedef ActionVolume<VolumeInCylinder<SwitchingFunctionAccelerable>, CUDAPTM> InCylinderCuda;
PLUMED_REGISTER_ACTION (InCylinderCuda, "INCYLINDER_CUDA")
typedef ActionVolume<VolumeInSphere<SwitchingFunctionAccelerable>, CUDAPTM> InSphereCuda;
PLUMED_REGISTER_ACTION (InSphereCuda, "INSPHERE_CUDA")

}
}
