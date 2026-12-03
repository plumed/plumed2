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
#include "CoordinationBase.h"
#include "core/ActionRegister.h"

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
and C12 an energy times a length to the twelfth power.
All the atoms have the same parameters.

The value is an energy, with its derivatives with respect to the positions and to the box: it can be used as a bias with [BIASVALUE](BIASVALUE.md),
so that the atoms feel the Lennard-Jones forces.

If GROUPB is empty, the energy is calculated over the $\frac{N(N-1)}{2}$ pairs of atoms in GROUPA.
If there are common atoms between GROUPA and GROUPB, the interaction of an atom with itself is discarded.
No other pair is excluded: if the atoms of a pair are bonded, or close along a molecule, their interaction is computed anyway.
This action is thus meant for the interaction between different molecules, or between parts of a system that are far along the chain.

For large groups use a neighbor list (NLIST or NLISTCELLS, see [COORDINATION](COORDINATION.md)). NL_CUTOFF must be larger than CUTOFF:
the difference is a skin, and the list is exact as long as no pair of atoms gets closer by more than the skin between two updates.
Without NL_STRIDE the list is updated when an atom has moved by more than half the skin, so that it is always exact.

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

*/
//+ENDPLUMEDOC

class LennardJones : public CoordinationBase {
  double c6=0.0;
  double c12=0.0;
  double cutoff2=0.0;
/// V(cutoff), subtracted from each pair (zero with MODIFIER=NONE)
  double shift=0.0;
public:
  explicit LennardJones(const ActionOptions&);
  static void registerKeywords( Keywords& keys );
  double pairing(double distance2,double&dfunc,unsigned i,unsigned j)const override;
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
  c6=unset;
  c12=unset;
  parse("SIGMA",sigma);
  parse("EPSILON",epsilon);
  parse("C6",c6);
  parse("C12",c12);
  const bool sigmaEpsilon=!std::isnan(sigma) || !std::isnan(epsilon);
  const bool cCoefficients=!std::isnan(c6) || !std::isnan(c12);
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
    c6=4.0*epsilon*s6;
    c12=4.0*epsilon*s6*s6;
  } else if(cCoefficients) {
    if(std::isnan(c6) || std::isnan(c12)) {
      error("C6 and C12 should be given together");
    }
  } else {
    error("give the parameters, either SIGMA and EPSILON or C6 and C12");
  }
  if(c12<0.0) {
    error("C12 should not be negative");
  }

  double cutoff=0.0;
  parse("CUTOFF",cutoff);
  if(cutoff<=0.0) {
    error("CUTOFF should be positive");
  }
  cutoff2=cutoff*cutoff;

  std::string modifier;
  parse("MODIFIER",modifier);
  if(modifier=="SHIFT") {
    const double inv6=1.0/(cutoff2*cutoff2*cutoff2);
    shift=inv6*(c12*inv6-c6);
  } else if(modifier!="NONE") {
    error("MODIFIER should be SHIFT or NONE");
  }
  checkRead();

  if(sigmaEpsilon) {
    log<<"  with SIGMA "<<sigma<<" and EPSILON "<<epsilon<<"\n";
  }
  log<<"  with C6 "<<c6<<" and C12 "<<c12<<"\n";
  log<<"  with cutoff "<<cutoff<<", ";
  if(modifier=="SHIFT") {
    log<<"the potential is shifted by "<<-shift<<" so that it is zero at the cutoff\n";
  } else {
    log<<"the potential is not shifted\n";
  }
}

double LennardJones::pairing(double distance2,double&dfunc,unsigned i,unsigned j)const {
  (void) i; // all the atoms have the same parameters
  (void) j;
  const double inv2=1.0/distance2;
  const double inv6=inv2*inv2*inv2;
  const double repulsion=c12*inv6*inv6;
  const double attraction=c6*inv6;
  // dfunc is the derivative with respect to the distance, divided by the distance
  dfunc=(6.0*attraction-12.0*repulsion)*inv2;
  return repulsion-attraction-shift;
}

double LennardJones::pairCutoff2() const {
  return cutoff2;
}

}
}
