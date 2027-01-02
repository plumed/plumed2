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
#include "core/ActionShortcut.h"
#include "core/ActionRegister.h"

//+PLUMEDOC ANALYSIS LOGSUMEXP
/*
This action converts a vector of log weights to linear weights that sum to one.

If you performed a simulation with a time-independent bias, $V(x)$, you can recover the unbiased distribution from the trajectory
by constructing a histogram in which the $i$th frame of the trajectory is given weight of:

$$
w_i = \frac{e^{\beta V(x_i)}}{\sum_j e^{\beta V(x_j)}}
$$

where $x_i$ denotes the coordinates for frame $i$ and $\beta$ is the inverse thermal energy. For a large bias,
$e^{\beta V(x_i)}$ can overflow. Subtract the largest log weight before exponentiating:

$$
u_i = e^{\beta(V(x_i)-V_\textrm{max})}, \qquad w_i = \frac{u_i}{\sum_j u_j}.
$$

Here, $V_\textrm{max}$ is the maximum bias of the collected frames. Dividing the shifted exponentials
directly by their sum preserves the normalization at large common offsets.

The following example shows how you can write a PLUMED input that exploits this trick.

```plumed
# Calculate some CVs for later analysis
t1: TORSION ATOMS=1,2,3,4
t2: TORSION ATOMS=5,6,7,8
t3: TORSION ATOMS=9,10,11,12

# This computes the bias potential
r: RESTRAINT ARG=t1 AT=pi/2 KAPPA=10
# This calculates the instantaneous reweighting weight
# given the bias potential that is acting upon the system
bw: REWEIGHT_BIAS TEMP=300

# This collects our data for later analysis and the reweighting weights
cc: COLLECT_FRAMES ARG=t1,t2,t3 LOGWEIGHTS=bw

# And this determines the final vector of weights that should be used for histograms and so on.
weights: LOGSUMEXP ARG=cc_logweights

# This outputs the time series of reweighting weights to a file
DUMPVECTOR ARG=weights FILE=weights
```

*/
//+ENDPLUMEDOC

namespace PLMD {
namespace landmarks {

class LogSumExp : public ActionShortcut {
private:
  std::string fixArgumentName( const std::string& argin );
public:
  static void registerKeywords( Keywords& keys );
  explicit LogSumExp( const ActionOptions& ao );
};

PLUMED_REGISTER_ACTION(LogSumExp,"LOGSUMEXP")

void LogSumExp::registerKeywords( Keywords& keys ) {
  ActionShortcut::registerKeywords( keys );
  keys.add("compulsory","ARG","the vector of logweights that you would like to normalise using the logsumexp trick");
  keys.setValueDescription("vector","the normalized linear weights");
  keys.needsAction("HIGHEST");
  keys.needsAction("CUSTOM");
  keys.needsAction("SUM");
}


LogSumExp::LogSumExp( const ActionOptions& ao ):
  Action(ao),
  ActionShortcut(ao) {
  // Find the argument name
  std::string argn;
  parse("ARG",argn);
  // Find the maximum weight
  readInputLine( getShortcutLabel() + "_maxlogweight: HIGHEST ARG=" + argn );
  // Calculate the maximum
  readInputLine( getShortcutLabel() + "_shiftw: CUSTOM ARG=" + argn + "," + getShortcutLabel() + "_maxlogweight FUNC=exp(x-y) PERIODIC=NO");
  // compute the sum of all the exponentials
  readInputLine( getShortcutLabel() + "_sumw: SUM ARG=" + getShortcutLabel() + "_shiftw PERIODIC=NO");
  // and the logsum
  readInputLine( getShortcutLabel() + "_logsum: CUSTOM ARG=" + getShortcutLabel() + "_sumw," + getShortcutLabel() + "_maxlogweight FUNC=y+log(x) PERIODIC=NO");
  // And the final weights
  readInputLine( getShortcutLabel() + ": CUSTOM ARG=" + getShortcutLabel() + "_shiftw," + getShortcutLabel() + "_sumw FUNC=x/y PERIODIC=NO");
}

}
}
