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
#include "core/Action.h"
#include "core/ActionRegister.h"

//+PLUMEDOC MATRIX TOPOLOGY_MATRIX
/*
Removed in PLUMED 2.11: adjacency matrix in which two atoms are adjacent if they are connected topologically.

This action was developed in a project that attempted to study the nucleation of bubbles.
Two gas atoms $i$ and $j$ were considered connected (part of the same bubble) if the maximum
density of the `BACKGROUND_ATOMS` along a cylinder centered on the vector connecting them was
below a threshold. The matrix was meant to be used, as [CONTACT_MATRIX](CONTACT_MATRIX.md) is,
to find the clusters of connected atoms (e.g. with [DFSCLUSTERING](DFSCLUSTERING.md)).

The action was removed from PLUMED 2.11 because we believe that it is not useful:
we abandoned the method and the project, and if you want to drive the formation of bubbles
you are probably better off adding a bias on the volume of the simulation cell
(see [VOLUME](VOLUME.md)) in a constant-pressure simulation.
If you see a use for this code, it is available in the versions of PLUMED older than 2.11.

We kept this page as a record of an idea that did not work.
*/
//+ENDPLUMEDOC

namespace PLMD {
namespace adjmat {

/// TOPOLOGY_MATRIX was removed in PLUMED 2.11: this action only stops with an error that says so
class TopologyMatrix : public Action {
public:
  static void registerKeywords( Keywords& keys ) {
    Action::registerKeywords( keys );
  }
  explicit TopologyMatrix(const ActionOptions& ao):
    Action(ao) {
    error("TOPOLOGY_MATRIX was removed from PLUMED 2.11 because we believe that it is not useful "
          "(see its page in the manual). If you see a use for this code, it is available in the versions of PLUMED older than 2.11");
  }
  void calculate() override {}
  void apply() override {}
};

PLUMED_REGISTER_ACTION(TopologyMatrix,"TOPOLOGY_MATRIX")

}
}
