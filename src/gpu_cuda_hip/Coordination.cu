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

#include "colvar/CoordinationPairs.h"
#include "core/ActionRegister.h"
#include "core/Colvar.h"
#include "core/PlumedMain.h"
#include "tools/Communicator.h"
#include "tools/OpenMP.h"
#include "tools/SwitchingFunction.h"
#include "tools/Tools.h"

#include "PairSum.cuh"

#include <algorithm>
#include <exception>
#include <limits>
#include <memory>
#include <string>
#include <utility>
#include <vector>

namespace PLMD {

namespace colvar {
//+PLUMEDOC COLVAR CUDACOORDINATION
/*
Calculate coordination numbers. Like coordination, but on nvdia gpu and with
limited switching.

CUDACOORDINATION can be invoked with CUDACOORDINATIONFLOAT, but that version
will use single floating point precision, while being faster and compatible with
desktop-based Nvidia cards.

This keyword can be used to calculate the number of contacts between two groups
of atoms and is defined as \f[ \sum_{i\in A} \sum_{i\in B} s_{ij} \f] where
\f$s_{ij}\f$ is 1 if the contact between atoms \f$i\f$ and \f$j\f$ is formed,
zero otherwise.
In actuality, \f$s_{ij}\f$ is replaced with a switching function so as to ensure
that the calculated CV has continuous derivatives. The default switching
function is: \f[ s_{ij} = \frac{ 1 - \left(\frac{{\bf r}_{ij}}{r_0}\right)^n
} { 1 - \left(\frac{{\bf r}_{ij}}{r_0}\right)^m } \f].


\par Examples

Here's an example that shows what happens when providing COORDINATION with
a single group:
\plumedfile
# define some huge group:
group: GROUP ATOMS=1-1000
# Here's coordination within a single group:
CUDACOORDINATION GROUPA=group R_0=0.3

\endplumedfile

*/
//+ENDPLUMEDOC

template <typename calculateFloat>
class CudaCoordination : public Colvar {
  /// The calculation on the GPU, only on the process that uses it
  std::unique_ptr<GPU::PairSum<calculateFloat>> pairSum;
  /// The same function as COORDINATION
  CoordinationPair<calculateFloat> pair;
  /// NL_STRIDE: the lists are also updated with this frequency
  int nlStride=-1;
  bool pbc{true};
  /// Only the first process uses the GPU
  bool const mpiActive{true};
  /// an error in the work queued by launch(), or in throwing it away, kept for calculate()
  std::exception_ptr launchFailure;
  /// the derivatives, kept here to avoid reallocating them each step
  std::vector<Vector> deriv;
  /// Runs f on the process that uses the GPU. If it fails the error is raised on all the
  /// processes, that otherwise would wait for its results forever
  template <typename F>
  void onGPUProcess (F &&f) {
    std::exception_ptr failure;
    if (mpiActive) {
      try {
        f();
      } catch (...) {
        failure = std::current_exception();
      }
    }
    int failed = failure ? 1 : 0;
    comm.Bcast (failed, 0);
    if (failure) {
      std::rethrow_exception (failure);
    }
    if (failed) {
      plumed_merror ("the calculation of " + getLabel() + " on the GPU failed on the first process, that has the details");
    }
  }
public:
  explicit CudaCoordination (const ActionOptions &);
  // active methods:
  static void registerKeywords (Keywords &keys);
  /// Queues all the GPU work of the step (lists, kernels, transfers) without waiting for it
  void launch() override;
  void cancelLaunch() override;
  void calculate() override;
};

using CudaCoordination_d = CudaCoordination<double>;
using CudaCoordination_f = CudaCoordination<float>;
PLUMED_REGISTER_ACTION (CudaCoordination_d, "CUDACOORDINATION")
PLUMED_REGISTER_ACTION (CudaCoordination_f, "CUDACOORDINATIONFLOAT")

constexpr auto NNdefault="6";
constexpr auto MMdefault="0";
constexpr auto D_0default="0.0";
constexpr auto D_MAXdefault="-1.0";
template <typename calculateFloat>
void CudaCoordination<calculateFloat>::registerKeywords (Keywords &keys) {
  Colvar::registerKeywords (keys);
  keys.setValueDescription("scalar","the value of the coordination");

  keys.add ("optional", "THREADS", "The upper limit of the number of threads per block (default 512, the cell kernels use at most 256)");
  keys.add ("atoms", "GROUPA", "First list of atoms");
  keys.add ("atoms", "GROUPB", "Second list of atoms, optional");
  keys.addFlag ("PAIR",
                false,
                "Pair only 1st element of the 1st group with 1st element in "
                "the second, etc");

  keys.add (
    "compulsory", "NN", NNdefault, "The n parameter of the switching function ");
  keys.add ("compulsory",
            "MM",
            MMdefault,
            "The m parameter of the switching function; 0 implies 2*NN");
  keys.add ("compulsory", "R_0", "The r_0 parameter of the switching function");
  keys.add (
    "compulsory", "D_MAX", D_MAXdefault, "The cut off of the switching function");
  keys.add (
    "compulsory", "D_0", D_0default, "The value of d_0 in the switching function");
  keys.add("compulsory","NL_CUTOFF","-1.0","The cutoff for the neighbor list. "
           "If larger than D_MAX the lists are updated automatically when an atom moves more than (NL_CUTOFF-D_MAX)/2");
  keys.add("compulsory","NL_STRIDE","-1","The frequency with which we are updating the atoms in the neighbor list, "
           "if NL_CUTOFF is larger than D_MAX the lists are also updated when needed");
}

template <typename calculateFloat>
void CudaCoordination<calculateFloat>::launch() {
  if (!mpiActive || launchFailure) {
    // with an error, the work of a canceled launch may still be using the buffers: nothing is queued, and calculate() raises it
    return;
  }
  // the other processes learn about an error here only in calculate()
  try {
    if (getStep() % nlStride == 0) {
      pairSum->invalidateLists();
    }
    // no makeWhole() here: the kernels apply the minimum image convention
    // themselves and the cells wrap the coordinates, so it is not needed and
    // it would cost an O(nat) serial pass at every step
    pairSum->launch (getPositions(), pbc ? &getPbc() : nullptr, pair);
  } catch (...) {
    launchFailure = std::current_exception();
  }
}

template <typename calculateFloat>
void CudaCoordination<calculateFloat>::cancelLaunch() {
  if (!mpiActive) {
    return;
  }
  // An error in the work that is thrown away does not matter for the one that replaces it
  launchFailure = nullptr;
  // the queued work reads the buffers that are about to be written again, and the neighbor lists may have
  // been built with the atoms as they were before another action moved them
  try {
    pairSum->cancel();
  } catch (...) {
    launchFailure = std::current_exception();
  }
}

template <typename calculateFloat>
void CudaCoordination<calculateFloat>::calculate() {
  // the work of the step is queued here, unless launch() did it already
  if (!takeLaunch()) {
    launch();
  }
  Tensor virial;
  double coordination=0.0;
  onGPUProcess ([&] {
    if (launchFailure) {
      std::rethrow_exception (std::exchange (launchFailure, nullptr));
    }
    pairSum->collect (coordination, virial, deriv);
  });
  comm.Bcast (coordination, 0);
  comm.Bcast (virial, 0);
  comm.Bcast (deriv, 0);
  OpenMP::parallelFor (deriv.size(), OpenMP::getGoodNumThreads (deriv), [&] (const std::size_t i) {
    setAtomsDerivatives (i, deriv[i]);
  });

  setValue (coordination);
  setBoxDerivatives (virial);
}

template <typename calculateFloat>
CudaCoordination<calculateFloat>::CudaCoordination (const ActionOptions &ao)
  : PLUMED_COLVAR_INIT (ao),
    //mpiActive is const
    mpiActive( comm.Get_rank()== 0) {
  // the work on the GPU is queued as soon as the atoms are available, see Action::launch()
  setLaunchable();
  std::vector<AtomNumber> GroupA;
  parseAtomList ("GROUPA", GroupA);
  std::vector<AtomNumber> GroupB;
  parseAtomList ("GROUPB", GroupB);
  if (GroupA.size() == 0) {
    error ("GROUPA must contain at least one atom");
  }

  typename GPU::PairSum<calculateFloat>::Settings settings;
  settings.natomsA = GroupA.size();
  settings.natomsB = GroupB.size();
  if (GroupB.size() > 0) {
    parseFlag ("PAIR", settings.pairs);
    if (settings.pairs && GroupB.size() != GroupA.size()) {
      error ("GROUPA and GROUPB must have the same number of atoms if the "
             "PAIR keyword is present");
    }
    GroupA.insert (GroupA.end(), GroupB.begin(), GroupB.end());
  }
  bool nopbc = !pbc;
  parseFlag ("NOPBC", nopbc);
  pbc = !nopbc;

  parse ("THREADS", settings.maxThreads);
  if (settings.maxThreads == 0) {
    error ("THREADS should be positive");
  }
  addValueWithDerivatives();
  setNotPeriodic();
  requestAtoms (GroupA);
  deriv.resize (GroupA.size());
  // the pairs made of the same atom twice are skipped: they are looked for only if they can be there
  std::vector<AtomNumber> sorted (GroupA);
  std::sort (sorted.begin(), sorted.end());
  if (std::adjacent_find (sorted.begin(), sorted.end()) != sorted.end()) {
    for (const auto & atom : GroupA) {
      settings.absoluteIndexes.push_back (atom.index());
    }
  }

  log.printf ("  \n");
  if (pbc) {
    log.printf ("  using periodic boundary conditions\n");
  } else {
    log.printf ("  without periodic boundary conditions\n");
  }
  if (settings.pairs) {
    log.printf ("  with PAIR option\n");
  }
  PLMD::SwitchingFunction sf;

  int nn_ = 6;
  int mm_ = 0;
  double d0 = 0.0;
  double r0_ = 0.0;
  std::string dmaxs = "-1.0";
  parse ("D_MAX", dmaxs);
  if (dmaxs==D_MAXdefault) {

    parse ("R_0", r0_);
    if (r0_ <= 0.0) {
      error ("R_0 should be explicitly specified and positive");
    }

    parse ("NN", nn_);
    parse ("MM", mm_);
    if (mm_ == 0) {
      mm_ = 2 * nn_;
    }
    // sf.set below does not check them
    if (nn_ <= 0 || mm_ <= 0) {
      error ("NN and MM should be positive");
    }
    if (nn_ == mm_) {
      error ("NN and MM should be different");
    }
    parse ("D_0", d0);
    sf.set(nn_,mm_,r0_,d0);
  } else {
    std::string R_0s="";
    parse ("R_0", R_0s);
    if (R_0s=="") {
      error ("R_0 should be explicitly specified and positive");
    }
    std::string switchs="RATIONAL R_0="+R_0s+" D_MAX="+dmaxs;
#define defParse(pn) std::string pn ## s=pn ## default;\
      parse(#pn,pn ## s); \
      if (pn ## s!=pn ## default) {\
        switchs+=" " #pn "="+pn ## s;\
      }
    defParse(NN);
    defParse(MM);
    defParse(D_0);
    std::string errmsg;
    sf.set(switchs,errmsg);
    if (errmsg!="") {
      error(errmsg);
    }
    r0_ = sf.get_r0();
    d0=sf.get_d0();
    // already checked by sf.set
    Tools::convert (NNs,nn_);
    Tools::convert (MMs,mm_);
    if (mm_ == 0) {
      mm_ = 2 * nn_;
    }
  }
  const double dmax = sf.get_dmax();
  // the same function as COORDINATION, with the stretch, in the precision of this action
  switchContainers::RationalSwitch<double> rational;
  const bool isRational = sf.getRational (rational);
  plumed_assert (isRational);
  pair.switchingFunction = rational.template convert<calculateFloat>();
  // the same margin as in COORDINATION
  settings.cutoff2 = sf.get_dmax2() * (1.0 + 1e-12);

  if (r0_ <= 0.0) {
    error ("R_0 should be explicitly specified and positive");
  }
  if (nn_ <= 0 || mm_ <= 0) {
    error ("NN and MM should be positive");
  }
  if (nn_ == mm_) {
    error ("NN and MM should be different");
  }

  plumed_assert (!(d0<0.0)) << "d0 should be >=0, d0="<<d0;
  double nlCutoff = -1.0;
  parse("NL_CUTOFF",nlCutoff);
  parse("NL_STRIDE",nlStride);
  if(nlStride == 0) {
    error("NL_STRIDE must be positive (or negative to let the lists be updated automatically)");
  }
  if(nlCutoff < dmax) {
    log << "  (Forcing the cutoff of the neighbor list to be equal to DMAX)\n";
    nlCutoff = dmax;
  }
  if(!(nlCutoff > dmax) && nlStride > 1) {
    // without a skin a list is valid only at the step it was built
    error("You must setup manually the cutoff of the neigbor list to be higher than DMAX if you want to setup manually the stride");
  }
  settings.skin = nlCutoff - dmax;
  if (settings.skin > 0.0) {
    //with a skin the lists are exact as long as no atom moves more than skin/2
    //since the last update (less if the box changed, see NeighborListSkin):
    //we check that, so that the lists are always valid
    if (nlStride < 0) {
      nlStride = std::numeric_limits<int>::max();
      log << "  (the neighbor list will be updated only when an atom moves more than half the skin, "
          << 0.5 * settings.skin << ")\n";
    } else {
      log << "  (the neighbor list will be updated every " << nlStride
          << " steps or when an atom moves more than half the skin, " << 0.5 * settings.skin << ")\n";
    }
  } else if(nlStride < 0) {
    log << "  (Forcing the neighbor list to be calculated at each step)\n";
    nlStride=1;
  }

  checkRead();

  // the GPU is chosen only now, after the whole input has been read, so that
  // input errors are reported (and can be tested) also on a machine without GPUs
  onGPUProcess ([&] {
    const int gpu = CUDAHELPERS::chooseGPU (*this);
    if (gpu < 0) {
      error ("no GPU available");
    }
    CUDAHELPERS::deviceGuard guard (gpu);
    pairSum = std::make_unique<GPU::PairSum<calculateFloat>> (gpu, comm, settings);
    pairSum->template prepareKernels<CoordinationPair<calculateFloat>>();
    log << "  using at most " << pairSum->getThreads() << " threads per block\n";
  });

  log << "  contacts are counted with cutoff (dmax)="
      << dmax
      << ", with a rational switch with parameters: "
      "d0="<< d0
      <<", r0="<< r0_
      << ", N=" << nn_
      << ", M=" << mm_
      << ".\n";

  if (!settings.pairs) {
    log << "Neighbor list info:\n"
        << "\tcutoff: "<< nlCutoff << "\n"
        << "\tstride: "<< ((nlStride == std::numeric_limits<int>::max())?
                           std::string("automatic (displacement based)"):
                           std::to_string(nlStride)) << "\n";
    if (nlStride == 1) {
      log << "\t(the neighbor list is rebuilt on the CPU at every step: consider setting"
          " NL_CUTOFF larger than D_MAX for better performance)\n";
    }
  }
}

} // namespace colvar
} // namespace PLMD
