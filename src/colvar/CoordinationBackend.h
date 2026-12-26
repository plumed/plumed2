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
#ifndef __PLUMED_colvar_CoordinationBackend_h
#define __PLUMED_colvar_CoordinationBackend_h

// PLUMED_HEADER_ONLY

#include "CoordinationPairs.h"
#include "core/GpuBackend.h"
#include "tools/SwitchingFunction.h"
#include "tools/Tensor.h"
#include "tools/Vector.h"

#include <vector>

namespace PLMD {

class Pbc;

namespace colvar {

/// COORDINATION with a switching function that is not rational, on a GPU
struct AccelerableSwitchPair {
  SwitchingFunctionAccelerable switchingFunction;
  double compute(const double d2,unsigned /*first*/,unsigned /*second*/,double& dfunc) const {
    return switchingFunction.calculateSqr(d2,dfunc);
  }
  template<class F>
  void forEachArray(std::size_t /*natoms*/,F&& /*f*/) {}
};

/// The atoms and the pairs of an action derived from CoordinationBase
struct CoordinationInput {
/// The positions of the atoms of the first group, followed by those of the second
  const std::vector<Vector>& positions;
/// The number of atoms of the two groups: with an empty second group the pairs are those of the first group
  std::size_t natomsA;
  std::size_t natomsB;
/// PAIR: the i-th atom of the first group with the i-th of the second
  bool pairs;
/// The absolute index of each atom, to skip the pairs made of the same atom twice: empty if there are none
  const std::vector<unsigned>& absoluteIndexes;
/// A null pointer without periodic boundary conditions
  const Pbc* pbc;
/// The square of the distance beyond which the pairs are skipped (it can be infinite)
  double cutoff2;
};

struct CoordinationResult {
  double value=0.0;
  Tensor virial;
/// For each atom
  std::vector<Vector> derivatives;
};

/// Interface of the GPU implementations of the sum over the pairs of the actions derived from CoordinationBase
/// (see core/GpuBackend.h): the same sum as CoordinationBaseLoops.h, with the same interactions
class CoordinationBackend :
  public GpuBackend {
public:
  static constexpr const char* actions="COORDINATION, DHENERGY, LENNARD_JONES and GHBFIX";
  static constexpr const char* backends="OPENACC CUDA";
/// Called before the first calculation with PRECISION=FLOAT: returns false if the backend can only use double precision
  virtual bool setSinglePrecision() {
    return false;
  }
/// The backend does not implement AccelerableSwitchPair: COORDINATION stops with an error when it is created
  virtual bool onlyRational() const {
    return false;
  }
/// The functions calculate only queue the work: the results are given by finish(). The action then starts the work as soon
/// as its atoms are available, and waits for it later (see Action::launch())
  virtual bool asynchronous() const {
    return false;
  }
/// Only if asynchronous: wait for the work queued by the last call to calculate, and set the results.
  virtual void finish(CoordinationResult&) {}
/// Only if asynchronous: discard the work queued by the last call to calculate, if any. It returns when that work
/// no longer uses the data of the backend. It does not fail: a problem that remains is an error of the next calculate
  virtual void cancel() {}
/// Compute the sum. The input and the arrays of the interaction are not used after these functions return
  virtual void calculate(const CoordinationInput&,const CoordinationPair<double>&,CoordinationResult&) = 0;
  virtual void calculate(const CoordinationInput&,const AccelerableSwitchPair&,CoordinationResult&) = 0;
  virtual void calculate(const CoordinationInput&,const DHEnergyPair<double>&,CoordinationResult&) = 0;
  virtual void calculate(const CoordinationInput&,const LennardJonesPair<double>&,CoordinationResult&) = 0;
  virtual void calculate(const CoordinationInput&,const GHBFIXPair<double>&,CoordinationResult&) = 0;
};

}
}

#endif
