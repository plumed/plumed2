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
#ifndef __PLUMED_symfunc_NeighborSumsBackend_h
#define __PLUMED_symfunc_NeighborSumsBackend_h

// PLUMED_HEADER_ONLY

#include "NeighborSums.h"
#include "core/GpuBackend.h"

#include <cstddef>
#include <vector>

namespace PLMD {
namespace symfunc {

/// The work of a process at a step (see NeighborSums.h)
struct NeighborSumsInput {
/// The atoms and the cells, with pointers to the memory of the CPU
  const NeighborSumsGeometry& geometry;
/// The number of atoms of the action, and that of its rows
  std::size_t natoms=0;
  std::size_t nrows=0;
/// The rows of this process
  std::size_t first=0;
  std::size_t count=0;
/// The search around each row is split in slices parts (see neighborSumsVisit), of which this process
/// does those from firstSlice to endSlice-1: all of them, unless the processes share the columns
  unsigned slices=1;
  unsigned firstSlice=0;
  unsigned endSlice=1;
};

/// Interface of the GPU implementations of the sums over the neighbors of COORDINATIONNUMBER, COORDINATION_MOMENTS, Q1,...,Q6, FCCUBIC and LOCAL_Q1,...,LOCAL_Q6
/// (see core/GpuBackend.h): they run the functions of NeighborSums.h.
class NeighborSumsBackend :
  public GpuBackend {
public:
  static constexpr const char* actions="COORDINATIONNUMBER, COORDINATION_MOMENTS, Q1, Q3, Q4, Q6, FCCUBIC, LOCAL_Q1, LOCAL_Q3, LOCAL_Q4 and LOCAL_Q6";
  static constexpr const char* backends="OPENACC CUDA";
/// The sums of the rows of this process: count x ncomponents values
  virtual void calculate(const NeighborSumsInput&,const ContactPairs&,double* sums) = 0;
  virtual void calculate(const NeighborSumsInput&,const MomentPairs&,double* sums) = 0;
  virtual void calculate(const NeighborSumsInput&,const SphericalHarmonicPairs&,double* sums) = 0;
  virtual void calculate(const NeighborSumsInput&,const FccubicPairs&,double* sums) = 0;
/// With VectorPairs the pointers to the vectors are to the memory of the CPU. OPENACC does not have them: LOCAL_Q1,...,LOCAL_Q6 use
/// the contact matrix with it
  virtual void calculate(const NeighborSumsInput&,const VectorPairs&,double*) {
    plumed_merror("this GPU_BACKEND cannot compute the sums of the scalar products");
  }
/// If true and there are two groups, apply is called with the geometry of the search of the rows of this process around
/// the columns (see neighborForcesColumn)
  virtual bool gathersColumns() const {
    return false;
  }
/// The forces on the atoms, and then the derivative with respect to the box (3*natoms+9 values, zero before the call).
/// forcesOnSums are those of all the rows (nrows x ncomponents). It is called after calculate, at the same step and with
/// the same input. columns is a null pointer unless gathersColumns() is true and there are two groups
  virtual void apply(const NeighborSumsInput&,const ContactPairs&,const NeighborSumsGeometry* columns,
                     const std::vector<double>& forcesOnSums,std::vector<double>& forces) = 0;
  virtual void apply(const NeighborSumsInput&,const MomentPairs&,const NeighborSumsGeometry* columns,
                     const std::vector<double>& forcesOnSums,std::vector<double>& forces) = 0;
  virtual void apply(const NeighborSumsInput&,const SphericalHarmonicPairs&,const NeighborSumsGeometry* columns,
                     const std::vector<double>& forcesOnSums,std::vector<double>& forces) = 0;
  virtual void apply(const NeighborSumsInput&,const FccubicPairs&,const NeighborSumsGeometry* columns,
                     const std::vector<double>& forcesOnSums,std::vector<double>& forces) = 0;
/// With VectorPairs the forces on the vectors of all the rows, and then of all the columns if there are two groups, follow the others
  virtual void apply(const NeighborSumsInput&,const VectorPairs&,const NeighborSumsGeometry*,const std::vector<double>&,std::vector<double>&) {
    plumed_merror("this GPU_BACKEND cannot compute the sums of the scalar products");
  }
};

}
}

#endif
