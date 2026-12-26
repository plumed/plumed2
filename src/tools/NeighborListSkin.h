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
#ifndef __PLUMED_tools_NeighborListSkin_h
#define __PLUMED_tools_NeighborListSkin_h

#include "Pbc.h"
#include "Vector.h"

#include <optional>
#include <vector>

namespace PLMD {

/// \ingroup TOOLBOX
/// Decides when a neighbor list built with a skin must be rebuilt.
///
/// With periodic boundaries, map the current box and coordinates into the box
/// used to build the list. This maps entire lattice vectors too, so it works
/// for wrapped and unwrapped coordinates. A pair within the interaction cutoff
/// now was at most (1 + ||A-I||_F) * cutoff + 2 * maxDisplacement apart when
/// the list was built. A is the box map, and displacements are measured after
/// mapping, with minimum images in the reference box. Keep the list while
/// this bound fits inside the list cutoff.
///
/// The positions must be those used to build the list, in the same order.
/// The result is the same on all the MPI processes when they have the same positions.
class NeighborListSkin {
  double skin_=0.0;
  double interactionCutoff_=0.0;
  bool hasReference_=false;
  std::vector<Vector> reference_;
  std::optional<Pbc> referencePbc_;
public:
/// Set the skin, the difference between the cutoff of the list and the cutoff of the interactions.
/// With a skin that is not positive the list must be rebuilt at every step.
  void setSkin(double skin,double interactionCutoff);
  double getSkin() const {
    return skin_;
  }
/// Store the positions (and the box, with pbc) used to build the list
  void save(const std::vector<Vector>& positions,const Pbc* pbc);
/// Forget the stored positions: the list must be rebuilt
  void reset() {
    hasReference_=false;
  }
/// True if the list must be rebuilt (pbc is nullptr without periodic boundary conditions)
  bool exceeded(const std::vector<Vector>& positions,const Pbc* pbc) const;
};

}

#endif
