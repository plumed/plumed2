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
#include "core/ActionToPutData.h"
#include "core/DomainDecomposition.h"
#include "core/PlumedMain.h"
#include "core/ActionSet.h"
#include "core/ActionRegister.h"

namespace PLMD {
namespace colvar {

//+PLUMEDOC COLVAR ENERGY
/*
Calculate the total potential energy of the simulation box.

As is explained in the papers in the bibliography the potential energy can be biased with umbrella sampling.
To print the potential energy from PLUMED you can use an input similar to the one below:

```plumed
ene: ENERGY
PRINT ARG=ene FILE=colvar
```

Notice that this CV is not available with all the MD codes. When
it is available, and when replica exchange is also available,
metadynamics applied to ENERGY can be used to decrease the
number of required replicas.

!!! caution "long tail corrections for energy"

    Some MD engines communicate to PLUMED the energy without the long tail corrections,
    leading to a small mismatch. If this is the case, use the energy from the MD engine for
    reweighting. See \issue{567}.

!!! caution "replica exchange"

    With different Hamiltonians, the foreign bias must use the local Hamiltonian
    evaluated at the foreign configuration. Starting with PLUMED 2.11, the GREX
    interface supports this when the MD engine supplies the current and foreign
    physical energies, as the GROMACS `-hrex` patches do. This also works with older
    GROMACS patches when loading the 2.11 kernel. Older PLUMED kernels retain the
    limitation, even when loaded by a newly patched GROMACS. Updated maintenance
    kernels in the 2.9 and 2.10 series stop with an error when an ENERGY CV is
    defined and the host supplies a foreign physical energy through GREX.

    Native GROMACS lambda replica exchange also requires the engine to supply
    the cross-Hamiltonian potential energy. The updated GROMACS 2026.4 patch uses
    the existing GREX physical-energy caches for this purpose. GROMACS removes
    their physical contribution from the GREX correction because its native
    alchemical acceptance already includes that contribution. Older patches do not supply this value, so loading a
    new kernel alone does not fix lambda exchange with ENERGY. See \issue{115}.

*/
//+ENDPLUMEDOC


class Energy : public ActionToPutData {
private:
/// This is used to sum the data
  DomainDecomposition* interface;
/// This is the list of forces that must be scaled
  std::vector<ActionToPutData*> forces_to_scale;
public:
  explicit Energy(const ActionOptions&);
// active methods:
  static void registerKeywords( Keywords& keys );
  void wait() override;
  void apply() override;
};


PLUMED_REGISTER_ACTION(Energy,"ENERGY")

Energy::Energy(const ActionOptions&ao):
  Action(ao),
  ActionToPutData(ao),
  interface(NULL) {
  plumed.setEnergyValue( getLabel() );
  std::vector<std::size_t> shape;
  addValue( shape );
  setNotPeriodic();
  setUnit( "energy", "default" );
  ActionToPutData* px=plumed.getActionSet().selectWithLabel< ActionToPutData*>("posx");
  plumed_assert(px);
  forces_to_scale.push_back(px);
  addDependency( px );
  ActionToPutData* py=plumed.getActionSet().selectWithLabel< ActionToPutData*>("posy");
  plumed_assert(py);
  forces_to_scale.push_back(py);
  addDependency( py );
  ActionToPutData* pz=plumed.getActionSet().selectWithLabel< ActionToPutData*>("posz");
  plumed_assert(pz);
  forces_to_scale.push_back(pz);
  addDependency( pz );
  ActionToPutData* bx=plumed.getActionSet().selectWithLabel< ActionToPutData*>("Box");
  plumed_assert(bx);
  forces_to_scale.push_back(bx);
  addDependency( bx );
  log<<"  Bibliography ";
  log<<plumed.cite("Bartels and Karplus, J. Phys. Chem. B 102, 865 (1998)");
  log<<plumed.cite("Bonomi and Parrinello, J. Comp. Chem. 30, 1615 (2009)");
  log<<"\n";
}

void Energy::registerKeywords( Keywords& keys ) {
  Action::registerKeywords( keys );
  keys.setValueDescription("scalar","the internal energy");
  keys.addDOI("10.1021/jp972280j");
  keys.addDOI("10.1103/PhysRevLett.104.190601");
}

void Energy::wait() {
  if( !interface ) {
    std::vector<DomainDecomposition*> allput=plumed.getActionSet().select<DomainDecomposition*>();
    if( allput.size()>1 ) {
      warning("found more than one interface so don't know how to sum energy");
    }
    interface = allput[0];
  }
  ActionToPutData::wait();
  if( interface ) {
    interface->sumOverDomains( copyOutput(0) );
  }
}

void Energy::apply() {
  if( getPntrToValue()->forcesWereAdded() ) {
    const double alpha=1.- getPntrToValue()->getForce(0);
    // with no force on the energy (e.g. a bias that is zero at this step) the forces
    // of the MD code would be multiplied by one: they are left as they are
    if( alpha==1.0 ) {
      return;
    }
    for(unsigned i=0; i<forces_to_scale.size(); ++i) {
      forces_to_scale[i]->rescaleForces( alpha );
    }
  }
}

}
}



