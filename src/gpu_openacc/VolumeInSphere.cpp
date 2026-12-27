/* +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
   Copyright (c) 2015-2026 The plumed team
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
#include "volumes/VolumeInSphere.h"
#include "volumes/VolumeShortcut.h"
#include "core/ActionRegister.h"

#include "ACCParallelTaskManager.h"
namespace PLMD {
namespace volumes {

typedef ActionVolume<VolumeInSphere<SwitchingFunctionAccelerable>, PLMD::ACCPTM> Vols;
PLUMED_REGISTER_ACTION(Vols,"INSPHERE_ACC")
} // namespace PLMD
} // namespace volumes
