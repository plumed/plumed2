/* +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
   Copyright (c) 2024 Daniele Rapetti, The plumed team

   See http://www.plumed.org for more information.

   This file is part of plumed, version 2.

   cudaOnPlumed is free software: you can redistribute it and/or modify
   it under the terms of the GNU Lesser General Public License as published by
   the Free Software Foundation, either version 3 of the License, or
   (at your option) any later version.

   cudaOnPlumed is distributed in the hope that it will be useful,
   but WITHOUT ANY WARRANTY; without even the implied warranty of
   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
   GNU Lesser General Public License for more details.

   You should have received a copy of the GNU Lesser General Public License
   along with plumed.  If not, see <http://www.gnu.org/licenses/>.
+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++ */

#include "core/ActionRegister.h"
#include "core/ActionShortcut.h"

#include <iomanip>
#include <sstream>
#include <string>
#include <vector>

namespace PLMD {
namespace gpu_cuda_hip {

//+PLUMEDOC COLVAR CUDACOORDINATION
/*
Calculate coordination numbers on a GPU with CUDA or HIP.

CUDACOORDINATION is a shortcut, for the inputs written for the previous versions of PLUMED, to
[COORDINATION](COORDINATION.md) with `USEGPU GPU_BACKEND=CUDA`. These two actions are the same:

````
c1: CUDACOORDINATION GROUPA=1-1000 GROUPB=1001-9000 R_0=0.3 NN=6 MM=12 D_MAX=0.9
c2: COORDINATION GROUPA=1-1000 GROUPB=1001-9000 SWITCH={RATIONAL R_0=0.3 NN=6 MM=12 D_MAX=0.9} USEGPU GPU_BACKEND=CUDA
````

(This example is not highlighted only because the manual is built without the module.)

CUDACOORDINATIONFLOAT is the same calculation in single precision (`PRECISION=FLOAT`): it is faster, in particular on
the GPUs for desktops.

In new inputs use [COORDINATION](COORDINATION.md), whose page also describes the calculation.
*/
//+ENDPLUMEDOC

//+PLUMEDOC COLVAR CUDACOORDINATIONFLOAT
/*
Calculate coordination numbers on a GPU with CUDA or HIP, in single precision.

This is a shortcut to [COORDINATION](COORDINATION.md) with `USEGPU GPU_BACKEND=CUDA PRECISION=FLOAT`, see
[CUDACOORDINATION](CUDACOORDINATION.md).
*/
//+ENDPLUMEDOC

class CudaCoordination : public ActionShortcut {
public:
  static void registerKeywords(Keywords &keys);
  explicit CudaCoordination(const ActionOptions &);
};

/// The words of a list as a single value of the input. Each has its own braces, as those of e.g. @ndx:{file group} have been removed
static std::string list(const std::vector<std::string> &words) {
  std::string result = "{";
  for (const auto & word : words) {
    result += "{" + word + "} ";
  }
  return result + "}";
}

PLUMED_REGISTER_ACTION(CudaCoordination,"CUDACOORDINATION")
PLUMED_REGISTER_ACTION(CudaCoordination,"CUDACOORDINATIONFLOAT")

void CudaCoordination::registerKeywords(Keywords &keys) {
  ActionShortcut::registerKeywords(keys);
  keys.add("atoms", "GROUPA", "First list of atoms");
  keys.add("atoms", "GROUPB", "Second list of atoms (if empty, N*(N-1)/2 pairs in GROUPA are counted)");
  keys.addFlag("PAIR", false, "Pair only 1st element of the 1st group with 1st element in the second, etc");
  keys.addFlag("NOPBC", false, "ignore the periodic boundary conditions when calculating distances");
  keys.addFlag("NUMERICAL_DERIVATIVES", false, "calculate the derivatives for these quantities numerically");
  keys.add("compulsory", "NN", "6", "The n parameter of the switching function");
  keys.add("compulsory", "MM", "0", "The m parameter of the switching function; 0 implies 2*NN");
  keys.add("compulsory", "R_0", "The r_0 parameter of the switching function");
  keys.add("compulsory", "D_0", "0.0", "The d_0 parameter of the switching function");
  keys.add("compulsory", "D_MAX", "-1.0", "The cutoff of the switching function. The default is that of COORDINATION with R_0, NN, MM and D_0");
  // the lists and the number of threads are now chosen by the backend, with the same results
  keys.addDeprecatedKeyword("NL_CUTOFF", "");
  keys.addDeprecatedKeyword("NL_STRIDE", "");
  keys.addDeprecatedKeyword("THREADS", "");
  keys.setValueDescription("scalar", "the value of the coordination");
  keys.needsAction("COORDINATION");
}

CudaCoordination::CudaCoordination(const ActionOptions &ao) :
  Action(ao),
  ActionShortcut(ao) {
  for (const std::string key : {
         "NL_CUTOFF", "NL_STRIDE", "THREADS"
       }) {
    std::string ignored;
    parse(key, ignored);
    if (!ignored.empty()) {
      log << "  " << key << " is ignored: the neighbor lists and the kernels are set up automatically, with the same results\n";
    }
  }

  // these inputs are errors here, while COORDINATION runs with them: an empty first group (after the selections are expanded),
  // PAIR without a second group, and some wrong parameters of the switching function
  std::vector<std::string> groupa, groupb, atoms, partners;
  parseVector("GROUPA", groupa);
  expandAtomList("GROUPA", groupa, atoms);
  if (atoms.empty()) {
    error("GROUPA must contain at least one atom");
  }
  parseVector("GROUPB", groupb);
  bool pair = false;
  parseFlag("PAIR", pair);
  if (pair) {
    expandAtomList("GROUPB", groupb, partners);
    if (partners.empty()) {
      error("PAIR needs the atoms of GROUPB");
    }
    if (partners.size() != atoms.size()) {
      error("GROUPA and GROUPB must have the same number of atoms if the PAIR keyword is present");
    }
  }
  int nn = 6;
  int mm = 0;
  parse("NN", nn);
  parse("MM", mm);
  if (nn <= 0 || mm < 0) {
    error("NN and MM should be positive");
  }
  if (nn == mm) {
    error("NN and MM should be different");
  }
  double r0 = 0.0;
  double d0 = 0.0;
  double dmax = -1.0;
  parse("R_0", r0);
  if (!(r0 > 0.0)) {
    error("R_0 should be explicitly specified and positive");
  }
  parse("D_0", d0);
  if (!(d0 >= 0.0)) {
    error("D_0 should not be negative");
  }
  parse("D_MAX", dmax);
  bool nopbc = false;
  parseFlag("NOPBC", nopbc);
  bool numerical = false;
  parseFlag("NUMERICAL_DERIVATIVES", numerical);
  // the other keywords of COORDINATION are not accepted: they could replace those written below
  checkRead();
  const bool withDmax = dmax != -1.0;
  if (withDmax && !(dmax > 0.0)) {
    error("D_MAX should be positive");
  }

  std::ostringstream input;
  input << std::setprecision(17) << getShortcutLabel() << ": COORDINATION USEGPU GPU_BACKEND=CUDA PRECISION="
        << (getName() == "CUDACOORDINATIONFLOAT" ? "FLOAT" : "DOUBLE") << (pair ? " PAIR" : "") << (nopbc ? " NOPBC" : "")
        << (numerical ? " NUMERICAL_DERIVATIVES" : "") << " GROUPA=" << list(groupa);
  if (!groupb.empty()) {
    input << " GROUPB=" << list(groupb);
  }
  input << (withDmax ? " SWITCH={RATIONAL" : "") << " R_0=" << r0 << " D_0=" << d0 << " NN=" << nn << " MM=" << mm;
  if (withDmax) {
    input << " D_MAX=" << dmax << "}";
  }
  readInputLine(input.str());
}

}

}
