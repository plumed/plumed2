/* +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
   Copyright (c) 2013-2026 The plumed team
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
#include "tools/SwitchingFunction.h"
#include "core/ActionRegister.h"
#include "core/PlumedMain.h"

#include <cmath>
#include <limits>
#include <string>

namespace PLMD {
namespace colvar {

//+PLUMEDOC COLVAR DHENERGY
/*
Calculate Debye-Huckel interaction energy between the atoms in GROUPA and GROUPB.

This variable calculates the electrostatic interaction among GROUPA and GROUPB
using a Debye-Huckel approximation defined as

$$
\frac{1}{4\pi\epsilon_r\epsilon_0}
\sum_{i\in A} \sum_{j \in B} q_i q_j
\frac{e^{-\kappa |r_{ij}|}}{| r_{ij}|}
$$

This collective variable can be used to analyze or induce electrostatically driven reactions and is discussed in the paper in the bibliography below.
Notice that the value of the DHENERGY is returned in plumed units (see [UNITS](UNITS.md)).

If GROUPB is empty, the variable will be calculated based on the $\frac{N(N-1)}{2}$ pairs in GROUPA. This avoids computing
permuted indexes (e.g. pair (i,j) and (j,i)) twice and ensures that the calculation runs at twice the speed.

Notice that if there are common atoms between GROUPA and GROUPB their interaction is discarded.

## Examples

```plumed
# this is printing the electrostatic interaction between two groups of atoms
dh: DHENERGY GROUPA=1-10 GROUPB=11-20 EPSILON=80.0 I=0.1 TEMP=300.0
PRINT ARG=dh
```

## Cutoff

By default all the pairs are computed (with periodic boundary conditions, each pair at its minimum image distance).
The interactions are screened, and decay as $e^{-\kappa r}/r$ beyond the screening length $1/\kappa$, which is written in the log.
With CUTOFF, the pairs farther than $r_c$ are ignored, and with the default MODIFIER=SHIFT each pair is shifted by its value at $r_c$,
so that the energy goes to zero continuously at the cutoff:

$$
\frac{1}{4\pi\epsilon_r\epsilon_0}
\sum_{i\in A} \sum_{j \in B} q_i q_j
\left( \frac{e^{-\kappa |r_{ij}|}}{| r_{ij}|} - \frac{e^{-\kappa r_c}}{r_c} \right) \quad \textrm{for} \quad |r_{ij}| \le r_c
$$

The force does not go to zero at the cutoff: it has a jump, which becomes small as $\kappa r_c$ grows.
With MODIFIER=NONE the pairs are not shifted, and also the energy has a jump at the cutoff.

The cutoff is an approximation, and its effect depends on the distribution of the charges.
As a guide, consider a uniform density of charges of the same sign and write $x=\kappa r_c$.
The pairs beyond the cutoff are a fraction $(1+x)e^{-x}$ of the energy. With MODIFIER=SHIFT the shift of the pairs within the cutoff
removes a further fraction $x^2e^{-x}/3$, so that the energy changes by a fraction $(1+x+x^2/3)e^{-x}$ in total:

| $\kappa r_c$ | beyond the cutoff (NONE) | total with SHIFT |
|---|---|---|
| 5 | 4.0% | 9.7% |
| 7 | 0.73% | 2.2% |
| 10 | 0.050% | 0.20% |

These fractions, which are written in the log, do not bound the error for other distributions: with charges of both signs the energy
can be small and its relative error large, and a pair just beyond the cutoff loses its whole interaction. Check the convergence on a few
frames by comparing with a larger cutoff or with no CUTOFF. The cutoff should be smaller than half the box.
CUTOFF cannot be used with I=0, where the interactions are not screened.

With a cutoff the neighbor lists can be used (see [COORDINATION](COORDINATION.md) for NLIST, NLISTCELLS, NL_CUTOFF and NL_STRIDE),
which is much faster when the groups are large compared to the cutoff. NL_CUTOFF must be larger than CUTOFF, with or without NL_STRIDE:
the difference is a buffer for the motion of the atoms between the updates of the list.

```plumed
# at I=0.1 M the screening length is about 0.97 nm: a cutoff of 7 nm (about 7 screening lengths)
dh: DHENERGY GROUPA=1-1000 GROUPB=1001-5000 I=0.1 CUTOFF=7.0 NLISTCELLS NL_CUTOFF=7.3
PRINT ARG=dh
```

*/
//+ENDPLUMEDOC

class DHEnergy : public CoordinationBase {
  double k; // Inverse Debye screening length
  double constant;
  double epsilon;
/// constant/epsilon
  double prefactor=0.0;
/// The square of the cutoff, infinite without CUTOFF
  double cutoff2=std::numeric_limits<double>::infinity();
/// exp(-k*cutoff)/cutoff, subtracted from each pair (times prefactor and the charges) with MODIFIER=SHIFT
  double shift=0.0;
/// The charges of the atoms of this step
  const double* charges=nullptr;

public:
  explicit DHEnergy(const ActionOptions&);
// active methods:
  static void registerKeywords( Keywords& keys );
  void calculate() override;
  double pairing(double distance,double&dfunc,unsigned i,unsigned j)const override;
  double pairCutoff2() const override;
};

PLUMED_REGISTER_ACTION(DHEnergy,"DHENERGY")

void DHEnergy::registerKeywords( Keywords& keys ) {
  CoordinationBase::registerKeywords(keys);
  keys.add("compulsory","I","1.0","Ionic strength (M)");
  keys.add("compulsory","TEMP","300.0","Simulation temperature (K)");
  keys.add("compulsory","EPSILON","80.0","Dielectric constant of solvent");
  keys.add("optional","CUTOFF","The distance beyond which the pairs are ignored (by default all the pairs are computed)");
  keys.add("optional","MODIFIER","With CUTOFF: SHIFT (the default) to shift each pair so that it is zero at the cutoff, NONE to leave it as it is");
  keys.setValueDescription("scalar","the value of the DHENERGY");
  keys.addDOI("10.1021/ct3009914");
}

/*
Global constants in SI unit used in this calculation:
      N_A = 6.0221412927 * 10^(23) mol^(-1) : Avogadro number
      q = 1.60217656535 * 10^(-19) C : proton charge
      e_0 = 8.854187817620 * 10^(-12) C^2/(N*m^2) : vacuum's dielectric constant
      k_B = 1.380648813 * 10^(-23) N*m/K : Boltzmann constant
In SI unit, Debye Huckel CV is defined as:
      DHen = \sum_i\sum_j (q_i*q_j*q^2*N_A)/(4*pi*eps*e_0) * exp(-k*|f_ij|)/(|f_ij|)
             + \sum_i\sum_j (q_i*q_j*q^2*N_A)/(4*pi*epp*e_0) * (1/|r_ij| - 1/|f_ij|)
           = (q^2*N_A)/(4*pi*e_0) * \sum_i\sum_j q_i*q_j * (exp(-k*|f_ij|)/(eps*|f_ij|) + 1/epp*(1/|r_ij| - 1/|f_ij|))
(in which |f_ij| = \sqrt(|r_ij|^2+\sigma_i*\sigma_j*exp(-|r_ij|^2/4*\sigma_i*\sigma_j)),
 \sigma_i and \sigma_j are the effective Born radius.)
For an efficient calculation, we group constants and variables into groups:
      constant = (q^2*N_A)/(4*pi*e_0)
      tmp = 1/eps*exp(-k*|f_ij|)/(|f_ij|) + 1/epp*(1/|r_ij| - 1/|f_ij|)

To speed up the loop calculation, constant can be modified as followed:
      constant= (q^2*N_A)/(4*pi*e_0*10^(-9))*10^(-3) (kJ/mol)
              = ((1.60217656535*10^(-19))^2*6.0221412927*10^(23)*10^(-3))/(4*3.14159265*8.854187817620*10^(-12)*10^(-9))
              = 138.935458111 (kJ/mol)

*/

DHEnergy::DHEnergy(const ActionOptions&ao):
  Action(ao),
  CoordinationBase(ao),
  k(0.0),
  constant(0.0) {
  double I,T;
  parse("I",I);
  parse("TEMP",T);
  parse("EPSILON",epsilon);
  // NaN marks a CUTOFF that is not given
  double cutoff=std::numeric_limits<double>::quiet_NaN();
  parse("CUTOFF",cutoff);
  const bool withCutoff=!std::isnan(cutoff);
  if(withCutoff && !(cutoff>0.0)) {
    error("CUTOFF should be positive");
  }
  std::string modifier;
  parse("MODIFIER",modifier);
  checkRead();
  if( usingNaturalUnits() ) {
    error("DHENERGY cannot be used for calculations performed with natural units");
  }
  constant=138.935458111/getUnits().getEnergy()/getUnits().getLength()*getUnits().getCharge()*getUnits().getCharge();
  k=std::sqrt(I/(epsilon*T))*502.903741125*getUnits().getLength();
  prefactor=constant/epsilon;
  log<<"  with solvent dielectric constant "<<epsilon<<"\n";
  log<<"  at temperature "<<T<<" K\n";
  log<<"  at ionic strength "<<I<< "M\n";
  log<<"  these parameters correspond to a screening length of "<<(1.0/k)<<"\n";
  if(withCutoff) {
    if(!(k>0.0)) {
      error("CUTOFF cannot be used with I=0: without screening the interactions are long ranged");
    }
    cutoff2=cutoff*cutoff;
    const bool shifted=modifier.empty() || modifier=="SHIFT";
    if(shifted) {
      shift=std::exp(-k*cutoff)/cutoff;
    } else if(modifier!="NONE") {
      error("MODIFIER should be SHIFT or NONE");
    }
    const double kc=k*cutoff;
    log<<"  with cutoff "<<cutoff<<" ("<<kc<<" screening lengths), ";
    if(shifted) {
      log<<"the pairs are shifted so that they are zero at the cutoff\n";
    } else {
      log<<"the pairs are not shifted\n";
    }
    // the effect of the cutoff for a uniform density of charges of the same sign (see the manual)
    const double beyond=(1.0+kc)*std::exp(-kc);
    log<<"  for a uniform density of charges of the same sign, the pairs beyond the cutoff would be a fraction "<<beyond<<" of the energy";
    if(shifted) {
      log<<", and with the shift the energy would change by a fraction "<<beyond+kc*kc*std::exp(-kc)/3.0<<" in total";
    }
    log<<" (this does not bound the error for other distributions of the charges: check the convergence with a larger cutoff)\n";
  } else if(!modifier.empty()) {
    error("MODIFIER can only be used with CUTOFF");
  }
  log<<"  Bibliography "<<plumed.cite("Do, Carloni, Varani and Bussi, J. Chem. Theory Comput. 9, 1720 (2013)")<<" \n";
}

void DHEnergy::calculate() {
  // the charges of the atoms requested at this step (with a neighbor list they can change at each update)
  charges=getCharges().data();
  CoordinationBase::calculate();
}

double DHEnergy::pairCutoff2() const {
  return cutoff2;
}

double DHEnergy::pairing(double distance2,double&dfunc,unsigned i,unsigned j)const {
  // the pairs made of the same atom twice are skipped by CoordinationBase
  const double distance=std::sqrt(distance2);
  const double invdistance=1.0/distance;
  const double qq=prefactor*charges[i]*charges[j];
  const double tmp=std::exp(-k*distance)*invdistance*qq;
  dfunc=-(k+invdistance)*tmp*invdistance;
  return tmp-shift*qq;
}

}

}
