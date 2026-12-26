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
#include "CoordinationBaseLoops.h"
#include "CoordinationPairs.h"
#include "core/ActionRegister.h"
#include "core/ActionSet.h"
#include "core/GenericMolInfo.h"
#include "core/PlumedMain.h"
#include "tools/GromacsTopology.h"
#include "tools/Units.h"

#include <algorithm>
#include <cmath>
#include <limits>

namespace PLMD {
namespace colvar {

//+PLUMEDOC COLVAR LENNARD_JONES
/*
Calculate the Lennard-Jones interaction energy between the atoms in GROUPA and GROUPB.

This action calculates

$$
E = \sum_{i\in A} \sum_{j \in B} \left[ V(r_{ij}) - V(r_c) \right] \quad \textrm{for} \quad r_{ij} \le r_c
\qquad \textrm{with} \qquad
V(r) = \frac{C_{12}}{r^{12}} - \frac{C_6}{r^6} = 4\epsilon \left[ \left(\frac{\sigma}{r}\right)^{12} - \left(\frac{\sigma}{r}\right)^6 \right]
$$

The pairs farther than the cutoff $r_c$ (CUTOFF) do not contribute. With MODIFIER=SHIFT (the default) the potential is shifted
by $V(r_c)$, so that the energy goes to zero continuously at the cutoff (the forces do not change, and are not zero at the cutoff).
This is what simplemd does, and what GROMACS does with the Verlet cutoff scheme and its default `vdw-modifier = Potential-shift`.
With MODIFIER=NONE the potential is not shifted.

The parameters are given either as SIGMA and EPSILON, or as C6 and C12 ($C_6=4\epsilon\sigma^6$ and $C_{12}=4\epsilon\sigma^{12}$),
in PLUMED units (see [UNITS](UNITS.md)): SIGMA and CUTOFF are lengths, EPSILON is an energy, C6 is an energy times a length to the sixth power
and C12 an energy times a length to the twelfth power. All the atoms then have the same parameters.

If none of these parameters is given, each pair of atoms has the parameters of its atom types in the GROMACS topology given to [MOLINFO](MOLINFO.md) with TOPOLOGY:
the topology written by `gmx grompp -pp processed.top`, where the `#include` files are expanded. The parameters are those of `[ nonbond_params ]`
when the pair of types is there (e.g. the NBFIX corrections of CHARMM, or Martini 3), otherwise they are obtained from those of the two types in `[ atomtypes ]`
with the combination rule of `[ defaults ]`, as GROMACS does.

The value is an energy, with its derivatives with respect to the positions and to the box: it can be used as a bias with [BIASVALUE](BIASVALUE.md),
so that the atoms feel the Lennard-Jones forces.

If GROUPB is empty, the energy is calculated over the $\frac{N(N-1)}{2}$ pairs of atoms in GROUPA.
If there are common atoms between GROUPA and GROUPB, the interaction of an atom with itself is discarded.
No other pair is excluded: if the atoms of a pair are bonded, or close along a molecule, their interaction is computed anyway.
This action is thus meant for the interaction between different molecules, or between parts of a system that are far along the chain.

For large groups use a neighbor list (NLIST or NLISTCELLS, see [COORDINATION](COORDINATION.md)). NL_CUTOFF must be larger than CUTOFF:
the difference is a skin, and the list is exact as long as no pair of atoms gets closer by more than the skin between two updates.
Without NL_STRIDE the list is updated when an atom has moved by more than half the skin, so that it is always exact.

With USEGPU the pairs are computed on a GPU, with the module [gpu_openacc](module_gpu_openacc.md) or, with `GPU_BACKEND=CUDA`,
[gpu_cuda_hip](module_gpu_cuda_hip.md) (that page has a table that shows when the GPU is faster).

## Examples

The following input calculates the Lennard-Jones energy between the oxygens of a box of water molecules,
with the parameters of the TIP4P oxygens, and prints it

```plumed
ow: GROUP ATOMS=1-1152:3
lj: LENNARD_JONES GROUPA=ow SIGMA=0.315365 EPSILON=0.648520 CUTOFF=0.9 NLISTCELLS NL_CUTOFF=1.0
PRINT ARG=lj FILE=COLVAR STRIDE=100
```

The same parameters can be given as C6 and C12, here between a ligand and a protein, without shifting the potential.
The energy is then added to the potential energy of the system, so that the atoms feel the corresponding forces

```plumed
lj: LENNARD_JONES GROUPA=1-30 GROUPB=31-2000 C6=0.0026 C12=2.6e-6 CUTOFF=1.0 MODIFIER=NONE
BIASVALUE ARG=lj
```

The following input calculates the Lennard-Jones energy between a ligand and the rest of the system with the parameters of the force field,
read from the processed GROMACS topology, with the cutoff of the simulation and a neighbor list updated when an atom moves by more than half the skin

```plumed
#SETTINGS MOLFILE=regtest/basic/rt-lennard-jones-topology/conf.pdb
MOLINFO STRUCTURE=regtest/basic/rt-lennard-jones-topology/conf.pdb TOPOLOGY=regtest/basic/rt-lennard-jones-topology/processed.top
lj: LENNARD_JONES GROUPA=1-10 GROUPB=11-108 CUTOFF=2.5 NLISTCELLS NL_CUTOFF=3.0
PRINT ARG=lj FILE=COLVAR
```

*/
//+ENDPLUMEDOC

class LennardJones : public CoordinationBase {
  double cutoff2=0.0;
/// The number of atom types: 1 with the parameters given in the input
  std::size_t ntypes=1;
/// The type of each atom, by its index in the system (only with more than one type)
  std::vector<unsigned> typeOf;
/// The type of each atom of the action (only with more than one type)
  std::vector<unsigned> atomTypes;
/// C6, C12 and V(cutoff) (subtracted from each pair, zero with MODIFIER=NONE) for each pair of types (ntypes*ntypes)
  std::vector<double> c6;
  std::vector<double> c12;
  std::vector<double> shift;
public:
  explicit LennardJones(const ActionOptions&);
  static void registerKeywords( Keywords& keys );
  void calculate() override;
  double pairCutoff2() const override;
};

PLUMED_REGISTER_ACTION(LennardJones,"LENNARD_JONES")

void LennardJones::registerKeywords( Keywords& keys ) {
  CoordinationBase::registerKeywords(keys);
  keys.add("optional","SIGMA","The distance at which the potential is zero (use it with EPSILON)");
  keys.add("optional","EPSILON","The depth of the potential well (use it with SIGMA)");
  keys.add("optional","C6","The coefficient of the attractive term, 4*EPSILON*SIGMA^6 (use it with C12)");
  keys.add("optional","C12","The coefficient of the repulsive term, 4*EPSILON*SIGMA^12 (use it with C6)");
  keys.add("compulsory","CUTOFF","The distance beyond which the pairs do not contribute");
  keys.add("compulsory","MODIFIER","SHIFT","SHIFT to shift the potential so that it is zero at the cutoff, NONE to leave it as it is");
  keys.setValueDescription("scalar","the Lennard-Jones energy");
}

LennardJones::LennardJones(const ActionOptions&ao):
  Action(ao),
  CoordinationBase(ao) {
  // NaN marks the parameters that are not given
  const double unset=std::numeric_limits<double>::quiet_NaN();
  double sigma=unset;
  double epsilon=unset;
  double c6Input=unset;
  double c12Input=unset;
  parse("SIGMA",sigma);
  parse("EPSILON",epsilon);
  parse("C6",c6Input);
  parse("C12",c12Input);
  const bool sigmaEpsilon=!std::isnan(sigma) || !std::isnan(epsilon);
  const bool cCoefficients=!std::isnan(c6Input) || !std::isnan(c12Input);
  if(sigmaEpsilon && cCoefficients) {
    error("give either SIGMA and EPSILON or C6 and C12, not both");
  }
  if(sigmaEpsilon) {
    if(std::isnan(sigma) || std::isnan(epsilon)) {
      error("SIGMA and EPSILON should be given together");
    }
    if(sigma<=0.0) {
      error("SIGMA should be positive");
    }
    if(epsilon<0.0) {
      error("EPSILON should not be negative");
    }
    const double s6=sigma*sigma*sigma*sigma*sigma*sigma;
    c6.push_back(4.0*epsilon*s6);
    c12.push_back(4.0*epsilon*s6*s6);
  } else if(cCoefficients) {
    if(std::isnan(c6Input) || std::isnan(c12Input)) {
      error("C6 and C12 should be given together");
    }
    if(c12Input<0.0) {
      error("C12 should not be negative");
    }
    c6.push_back(c6Input);
    c12.push_back(c12Input);
  } else {
    // the parameters of each pair of atom types, from the topology of the MOLINFO
    auto* moldat=plumed.getActionSet().selectLatest<GenericMolInfo*>(this);
    if(!moldat || !moldat->getTopology()) {
      error("give the parameters, either SIGMA and EPSILON or C6 and C12, or a MOLINFO with a TOPOLOGY before this action");
    }
    if(usingNaturalUnits()) {
      error("the parameters of the TOPOLOGY are in nm and kJ/mol: they cannot be used with natural units");
    }
    const auto & atoms=moldat->getTopology()->getAtoms();
    // the types of the atoms of this action, numbered in the order in which they appear
    std::vector<std::string> types;
    unsigned maxIndex=0;
    for(const auto & a : getAbsoluteIndexes()) {
      maxIndex=std::max(maxIndex,a.index());
    }
    if(maxIndex>=atoms.size()) {
      error("atom "+std::to_string(maxIndex+1)+" is not in the topology "+moldat->getTopology()->getFileName()+", which has "+std::to_string(atoms.size())+" atoms");
    }
    typeOf.assign(maxIndex+1,0);
    for(const auto & a : getAbsoluteIndexes()) {
      const auto & type=atoms[a.index()].type;
      auto t=std::find(types.begin(),types.end(),type);
      typeOf[a.index()]=t-types.begin();
      if(t==types.end()) {
        types.push_back(type);
      }
    }
    ntypes=types.size();
    // GROMACS units (nm and kJ/mol) to PLUMED units
    const double length6=std::pow(getUnits().getLength(),6);
    const double c6Unit=1.0/(getUnits().getEnergy()*length6);
    const double c12Unit=c6Unit/length6;
    c6.resize(ntypes*ntypes);
    c12.resize(ntypes*ntypes);
    for(unsigned t1=0; t1<ntypes; t1++) {
      for(unsigned t2=0; t2<ntypes; t2++) {
        double pc6,pc12;
        moldat->getTopology()->getLennardJones(types[t1],types[t2],pc6,pc12);
        c6[t1*ntypes+t2]=pc6*c6Unit;
        c12[t1*ntypes+t2]=pc12*c12Unit;
      }
    }
    log<<"  with the parameters of the topology "<<moldat->getTopology()->getFileName()<<" of MOLINFO "<<moldat->getLabel()
       <<": "<<ntypes<<" atom types\n";
    for(unsigned t1=0; t1<ntypes; t1++) {
      for(unsigned t2=t1; t2<ntypes; t2++) {
        log<<"    "<<types[t1]<<" "<<types[t2]<<": C6 "<<c6[t1*ntypes+t2]<<" C12 "<<c12[t1*ntypes+t2]<<"\n";
      }
    }
  }
  if(ntypes==1) {
    log<<"  with C6 "<<c6[0]<<" and C12 "<<c12[0]<<"\n";
  }

  double cutoff=0.0;
  parse("CUTOFF",cutoff);
  if(cutoff<=0.0) {
    error("CUTOFF should be positive");
  }
  cutoff2=cutoff*cutoff;

  std::string modifier;
  parse("MODIFIER",modifier);
  shift.assign(c6.size(),0.0);
  if(modifier=="SHIFT") {
    const double inv6=1.0/(cutoff2*cutoff2*cutoff2);
    for(unsigned k=0; k<c6.size(); k++) {
      shift[k]=inv6*(c12[k]*inv6-c6[k]);
    }
  } else if(modifier!="NONE") {
    error("MODIFIER should be SHIFT or NONE");
  }
  checkRead();

  log<<"  with cutoff "<<cutoff<<", ";
  if(modifier=="SHIFT") {
    log<<"the potential is shifted so that it is zero at the cutoff\n";
  } else {
    log<<"the potential is not shifted\n";
  }
}

void LennardJones::calculate() {
  if(ntypes>1 && (atomTypes.empty() || requestedAtomsChange())) {
    const auto & atoms=getAbsoluteIndexes();
    atomTypes.resize(atoms.size());
    for(unsigned i=0; i<atoms.size(); ++i) {
      atomTypes[i]=typeOf[atoms[i].index()];
    }
  }
  calculatePairs(LennardJonesPair<double> {static_cast<unsigned>(ntypes),atomTypes.data(),c6.data(),c12.data(),shift.data()});
}

double LennardJones::pairCutoff2() const {
  return cutoff2;
}

}
}
