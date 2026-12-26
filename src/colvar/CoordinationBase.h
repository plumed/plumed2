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
#ifndef __PLUMED_colvar_CoordinationBase_h
#define __PLUMED_colvar_CoordinationBase_h
#include "Colvar.h"
#include <exception>
#include <memory>
#include <vector>
#include "tools/Tensor.h"

namespace PLMD {

class NeighborList;

namespace colvar {

class CoordinationBackend;
struct CoordinationInput;
struct CoordinationResult;

class CoordinationBase : public Colvar {
  bool pbc;
  bool serial;
/// The neighbor list, only with NLIST, NLISTCELLS or PAIR (otherwise the pairs come from the groups)
  std::unique_ptr<NeighborList> nl;
  bool invalidateList;
  bool firsttime;
/// Without NL_STRIDE the list is rebuilt when an atom moved more than half the skin, NL_CUTOFF minus the cutoff of the interactions:
/// the skin is set when the neighbor-list cutoff is checked at the first step
  bool useSkin=false;
  bool neighborCutoffChecked=false;
/// Without a neighbor list: the pairs are the rows times the columns
/// (all the pairs i<j in GROUPA when GROUPB is empty).
/// The rows are the larger group, split in blocks of rowsPerBlock rows.
  unsigned nrows=0;
  unsigned ncols=0;
/// Index in the list of atoms of the first row and of the first column
  unsigned rowBase=0;
  unsigned colBase=0;
/// The atom of the row is the first of the pair (the one in GROUPA)
  bool rowFirst=true;
/// The pairs are i<j in a single group
  bool singleGroup=false;
  unsigned rowsPerBlock=1;
/// A pair can be made of the same atom twice (the groups share some atoms)
  bool samePairsPossible=false;
/// Contributions of each block to the derivatives of the columns, and the value and the virial of each block
  std::vector<Vector> blockColumns;
  std::vector<double> blockValue;
  std::vector<Tensor> blockVirial;
/// Buffers of the threads for the neighbor list
  std::vector<std::vector<Vector>> threadDeriv;
  std::vector<double> threadValue;
  std::vector<Tensor> threadVirial;
  std::vector<char> threadUsed;
/// Derivatives summed over the MPI processes
  std::vector<Vector> mpiDeriv;
/// With USEGPU: the implementation on the GPU (only on the first process), the options that it needs,
/// the absolute indexes of the atoms (only if samePairsPossible) and its results
  bool useGpu=false;
  bool gpuOnlyRational=false;
  bool pairOption=false;
  std::unique_ptr<CoordinationBackend> backend;
  std::vector<unsigned> absoluteIndexes;
  std::unique_ptr<CoordinationResult> gpuResult;
/// calculate() has been called by launch(): calculateOnGpu only queues the work
  bool launching=false;
/// An error in launch(), raised by calculate()
  std::exception_ptr launchFailure;

  template<bool usePbc,class Pair>
  void calculateBlocks(const Pair&);
  template<bool usePbc,class Pair>
  void calculateList(const Pair&);
  template<class Pair>
  void calculateOnCpu(const Pair&);
  CoordinationInput gpuInput() const;
/// Send the results of the GPU to the other processes, and set the value and the derivatives.
/// If the calculation failed on the first process this is an error on all of them
  void setGpuResult(const std::exception_ptr& failure);
/// Add d to the derivatives of atom i: to the value, or to mpiDeriv when the processes have to sum them
  void addAtomDerivatives(bool toBuffer,unsigned i,const Vector& d) {
    if(toBuffer) {
      mpiDeriv[i]+=d;
    } else {
      setAtomsDerivatives(i,d);
    }
  }
/// Sum the derivatives of mpiDeriv over the processes and add them to the value
  void sumAndSetDerivatives();

protected:
/// Compute the value and the derivatives with an interaction of CoordinationPairs.h: to be called by calculate(), which
/// should do nothing else but preparing the interaction (with a GPU it can be called twice, see launch()).
/// The source file of the action should include CoordinationBaseLoops.h
  template<class Pair>
  void calculatePairs(const Pair&);
/// The same on the GPU only (with USEGPU), for the interactions that are not used on the CPU
  template<class Pair>
  void calculateOnGpu(const Pair&);
/// The atoms of the action, and so their indexes, can change from a step to the next: this happens only with
/// NL_STRIDE, when between the updates of the list only the atoms in the list are requested (at most two per pair)
  bool requestedAtomsChange() const;
/// The pairs are computed on a GPU (USEGPU)
  bool usingGpu() const {
    return useGpu;
  }
/// With USEGPU: the switching functions that are not rational are not available
  bool isGpuOnlyRational() const {
    return gpuOnlyRational;
  }

public:
  explicit CoordinationBase(const ActionOptions&);
  ~CoordinationBase();
// active methods:
  void calculate() override;
/// Only with a GPU backend that is asynchronous: they queue the work of calculate(), and discard it
  void launch() override;
  void cancelLaunch() override;
  void prepare() override;
/// The value of a pair at a squared distance, with dfunc the derivative divided by the distance: used by calculate()
/// for the actions that do not call calculatePairs with their own interaction, which is faster
  virtual double pairing(double distance2,double&dfunc,unsigned i,unsigned j)const;
/// Square of the distance beyond which the interaction is exactly zero, with zero derivative:
/// the pairs farther than this are skipped. By default all the pairs are computed.
  virtual double pairCutoff2() const;
  static void registerKeywords( Keywords& keys );
};

}
}
#endif
