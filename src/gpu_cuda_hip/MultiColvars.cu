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

#include "colvar/Angle.h"
#include "colvar/DihedralCorrelation.h"
#include "colvar/Dipole.h"
#include "colvar/Distance.h"
#include "colvar/MultiColvarTemplate.h"
#include "colvar/Plane.h"
#include "colvar/Position.h"
#include "colvar/Torsion.h"
#include "core/ActionRegister.h"

// The versions for the GPU of the multicolvars, with the same precision as in the module gpu_openacc

namespace PLMD {
namespace colvar {

typedef MultiColvarTemplate<Angle<double>, CUDAPTM> AngleCuda;
PLUMED_REGISTER_ACTION (AngleCuda, "ANGLE_VECTORCUDA")
typedef MultiColvarTemplate<DihedralCorrelation<double>, CUDAPTM> DihedralCorrelationCuda;
PLUMED_REGISTER_ACTION (DihedralCorrelationCuda, "DIHEDRAL_CORRELATION_VECTORCUDA")
typedef MultiColvarTemplate<Dipole<double>, CUDAPTM> DipoleCuda;
PLUMED_REGISTER_ACTION (DipoleCuda, "DIPOLE_VECTORCUDA")
typedef MultiColvarTemplate<Distance<float>, CUDAPTM> DistanceCuda;
PLUMED_REGISTER_ACTION (DistanceCuda, "DISTANCE_VECTORCUDA")
typedef MultiColvarTemplate<Plane<double>, CUDAPTM> PlaneCuda;
PLUMED_REGISTER_ACTION (PlaneCuda, "PLANE_VECTORCUDA")
typedef MultiColvarTemplate<Position<double>, CUDAPTM> PositionCuda;
PLUMED_REGISTER_ACTION (PositionCuda, "POSITION_VECTORCUDA")
typedef MultiColvarTemplate<Torsion<float>, CUDAPTM> TorsionCuda;
PLUMED_REGISTER_ACTION (TorsionCuda, "TORSION_VECTORCUDA")

}
}
