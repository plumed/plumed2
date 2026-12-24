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
#ifndef __PLUMED_gpu_cuda_hip_PairSum_cuh
#define __PLUMED_gpu_cuda_hip_PairSum_cuh

/*
The sum of an interaction over the pairs of two groups of atoms (or of one), with its derivatives and the virial, on a GPU.

PairSum is used by CUDACOORDINATION (Coordination.cu) and by the CUDA backend of COORDINATION, DHENERGY, LENNARD_JONES and GHBFIX
(CoordinationBackend.cu). The interactions are those of the CPU (colvar/CoordinationPairs.h), in double or single precision.

The candidates of each atom are those in the cells around its own (LinkCells, on the CPU), or all the atoms of the other
group without a cutoff. Each pair is computed twice, once from each of its atoms, so that no atomic operations are
needed. In both cases the distance goes from the first atom of the pair to the second, and the interaction gets the atoms in this order,
as on the CPU: the two atoms get opposite forces also when two periodic images are at the same distance, or when the
parameters of the interaction are not symmetric.
*/

#include "cudaHelpers.cuh"

#include "tools/Communicator.h"
#include "tools/CubicLattice.h"
#include "tools/LinkCells.h"
#include "tools/NeighborListSkin.h"
#include "tools/OpenMP.h"
#include "tools/Pbc.h"

#include <algorithm>
#include <cmath>
#include <exception>
#include <limits>
#include <numeric>
#include <string>
#include <type_traits>
#include <vector>

namespace PLMD {
namespace GPU {

/// The number of scalars accumulated by the kernels: [0] the value, [1-9] the virial (row major)
constexpr unsigned nAccumulators = 10;

/// the candidates are loaded in shared memory in tiles of at most this size:
/// keeping it small lets more blocks be resident on each multiprocessor
constexpr unsigned maxTileSize = 512;
/// the number of threads per block used by the cell kernels (a warp per atom):
/// enough warps to load the tiles efficiently, small enough to spread the
/// atoms of a crowded cell over many blocks
constexpr unsigned cellKernelThreads = 256;
/// for the kernel of the option PAIR
constexpr unsigned pairsPerThread = 8;

/// The periodic box as seen by the kernels: a copy of what Pbc uses, so that the images are those of the CPU
///
/// The box vectors are the rows of `box` (the PLMD::Tensor convention, stored
/// row-major) and `invBox` is its inverse.
template <typename T>
struct pbcData {
  /// ortho: the vectors are along the cartesian axes, and only the diagonals are used.
  /// scaled: the minimum image is taken in scaled coordinates. It is exact for the
  /// distances up to half the smallest height of the box.
  /// search: exact for any distance, the images around the one of `scaled` are compared.
  /// For the last two the box is the reduced one
  enum class boxType {none, ortho, scaled, search};
  /// The lattices for which the image is found without a search, see CubicLattice.h
  enum class cubicType {none, fcc, bcc};
  boxType type = boxType::none;
  cubicType cubic = cubicType::none;
  T box[9] = {1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0};
  T invBox[9] = {1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0};
  T cubicHalf[9] = {};
  T toCubic[9] = {};
  /// The images to be compared, for each octant of the scaled coordinates, in the order of the CPU: with two images
  /// at the same distance the first one is taken
  unsigned nShifts[8] = {};
  T shifts[8][Pbc::maxshiftsize][3] = {};
  pbcData() = default;
  /// @param pbc a null pointer without periodic boundary conditions
  /// @param cutoff the distance beyond which the pairs are skipped
  pbcData (const Pbc *pbc, const double cutoff) {
    if (!pbc || !pbc->isSet()) {
      return;
    }
    auto copy = [] (const Tensor &from, T (&to)[9]) {
      for (unsigned i = 0; i < 9; ++i) {
        to[i] = from (i / 3, i % 3);
      }
    };
    if (pbc->isOrthorombic()) {
      type = boxType::ortho;
      copy (pbc->getBox(), box);
      copy (pbc->getInvBox(), invBox);
      return;
    }
    const auto images = pbc->getImageSearch();
    copy (images.reduced, box);
    copy (images.invReduced, invBox);
    cubic = images.isFcc ? cubicType::fcc : images.isBcc ? cubicType::bcc : cubicType::none;
    copy (images.cubicHalf, cubicHalf);
    copy (images.toCubic, toCubic);
    for (unsigned octant = 0; octant < 8; ++octant) {
      const unsigned i = octant / 4, j = octant / 2 % 2, k = octant % 2;
      nShifts[octant] = images.nShiftsPerOctant[i][j][k];
      for (unsigned l = 0; l < nShifts[octant]; ++l) {
        for (unsigned m = 0; m < 3; ++m) {
          shifts[octant][l][m] = images.shifts[i][j][k][l][m];
        }
      }
    }
    // the heights are the inverse of the norms of the reciprocal vectors
    double minHeight = std::numeric_limits<double>::max();
    for (unsigned i = 0; i < 3; ++i) {
      minHeight = std::min (minHeight, 1.0 / images.invReduced.getCol (i).modulo());
    }
    // No exception for a box that is orthogonal within a tolerance: also a very small angle can change which image is the closest
    type = 2.0 * cutoff <= minHeight ? boxType::scaled : boxType::search;
  }
};

/// a*b, in double precision never fused with a following sum (compilers do it by default for the GPUs). It is used for all that
/// decides the image and the distance of a pair: with other last digits a pair at the cutoff could be taken only on the CPU, or
/// only on the GPU. A CPU code compiled with fused operations (e.g. -march=native) can still decide in another way
template <typename T>
__device__ __forceinline__ T product (const T a, const T b) {
#ifdef __HIP__
#pragma clang fp contract(off)
  return a * b;
#else
  if constexpr (std::is_same_v<T, double>) {
    return __dmul_rn (a, b);
  } else {
    return a * b;
  }
#endif
}

template <typename T>
__device__ __forceinline__ T modulo2 (const T (&v)[3]) {
  return product (v[0], v[0]) + product (v[1], v[1]) + product (v[2], v[2]);
}

/// Brings x between -1/2 and 1/2. In double precision it is Tools::pbc without its conversions to integers, with the same
/// result, last digits included: a pair at the cutoff, or at half of the box, is treated as on the CPU
template <typename T>
__device__ __forceinline__ T pbcClamp (T x) {
  if constexpr (std::is_same_v<T, double>) {
    x += 100.0;
    return x - std::trunc (x + std::copysign (0.5, x));
  } else {
    // x+0.5 would be rounded to 1 for the largest number below 0.5. This difference is exact
    const T f = x - std::rint (x);
    // at half of the box the image is that of Tools::pbc in double precision
    return std::abs (f) == T (0.5) ? (x < T (-100.0) ? T (0.5) : T (-0.5)) : f;
  }
}

/// row vector times matrix
template <typename T>
__device__ __forceinline__ void matmul (const T (&v)[3], const T (&matrix)[9], T (&result)[3]) {
#pragma unroll
  for (unsigned i = 0; i < 3; ++i) {
    result[i] = product (v[0], matrix[i]) + product (v[1], matrix[3 + i]) + product (v[2], matrix[6 + i]);
  }
}

/// Applies the minimum image convention to the distance vector d (in place), as Pbc::distance does
template <typename T>
__device__ __forceinline__ void minimumImage (T (&d)[3], const pbcData<T> &pbc) {
  // pbc is a kernel argument: the branches on the types are uniform
  using boxType = typename pbcData<T>::boxType;
  using cubicType = typename pbcData<T>::cubicType;
  if (pbc.type == boxType::none) {
    return;
  }
  if (pbc.type == boxType::ortho) {
    d[0] = product (pbcClamp (product (d[0], pbc.invBox[0])), pbc.box[0]);
    d[1] = product (pbcClamp (product (d[1], pbc.invBox[4])), pbc.box[4]);
    d[2] = product (pbcClamp (product (d[2], pbc.invBox[8])), pbc.box[8]);
    return;
  }
  if (pbc.cubic != cubicType::none) {
    T u[3];
    matmul (d, pbc.toCubic, u);
    int n0 = 0;
    int n1 = 0;
    int n2 = 0;
    if (pbc.cubic == cubicType::fcc ? CubicLattice::fccLatticeVector<T> (u, n0, n1, n2)
        : CubicLattice::bccLatticeVector<T> (u, n0, n1, n2)) {
      // a vector that is already the minimum image is not changed
      if ((n0 | n1 | n2) != 0) {
        const T n[3] = {T (n0), T (n1), T (n2)};
        T image[3];
        matmul (n, pbc.cubicHalf, image);
        d[0] -= image[0];
        d[1] -= image[1];
        d[2] -= image[2];
      }
      return;
    }
  }
  T s[3];
  matmul (d, pbc.invBox, s);
  s[0] = pbcClamp (s[0]);
  s[1] = pbcClamp (s[1]);
  s[2] = pbcClamp (s[2]);
  matmul (s, pbc.box, d);
  if (pbc.type == boxType::search && std::abs (s[0]) + std::abs (s[1]) + std::abs (s[2]) > T (0.5)) {
    const unsigned octant = (s[0] > T (0.0) ? 4u : 0u) + (s[1] > T (0.0) ? 2u : 0u) + (s[2] > T (0.0) ? 1u : 0u);
    const T start[3] = {d[0], d[1], d[2]};
    T shortest = modulo2 (d);
    for (unsigned i = 0; i < pbc.nShifts[octant]; ++i) {
      const T trial[3] = {start[0] + pbc.shifts[octant][i][0], start[1] + pbc.shifts[octant][i][1], start[2] + pbc.shifts[octant][i][2]};
      const T length2 = modulo2 (trial);
      if (length2 < shortest) {
        shortest = length2;
        d[0] = trial[0];
        d[1] = trial[1];
        d[2] = trial[2];
      }
    }
  }
}

/// The first atom of a pair is that of the first group or, with a single group, the one that comes first in it
enum class pairOrder {targetFirst, partnerFirst, lowerFirst};

/// What the kernels need for the pairs, besides the interaction
template <typename T>
struct pairData {
  pbcData<T> pbc;
  /// the pairs at a larger (squared) distance are skipped
  T cutoff2 = 0.0;
  /// 3 for each of the atoms that are on the GPU
  const T *positions = nullptr;
  /// the index of each of them in the list of the action, that is the one used by the interaction
  const unsigned *atoms = nullptr;
  /// the absolute index of the atoms, in the list of the action. It is a null pointer if
  /// no pair can be made of the same atom twice
  const unsigned *absoluteIndexes = nullptr;
};

/// The sums of a thread
template <typename T>
struct threadSums {
  T derivative[3] = {0.0, 0.0, 0.0};
  /// the value and the virial
  T totals[nAccumulators] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
  /// Adds the pair of two atoms (indexes in the list of the action): the derivative is that of target.
  /// The value and the virial are added only when the target is the first atom, so once for each pair
  template <pairOrder order, class Pair>
  __device__ __forceinline__ void add (const Pair &pair, const pairData<T> &data,
                                       const unsigned target, const T (&targetPosition)[3],
                                       const unsigned partner, const T (&partnerPosition)[3]) {
    if (partner == target || (data.absoluteIndexes && data.absoluteIndexes[partner] == data.absoluteIndexes[target])) {
      return;
    }
    const bool targetFirst = order == pairOrder::targetFirst || (order == pairOrder::lowerFirst && target < partner);
    const T sign = targetFirst ? T (1.0) : T (-1.0);
    T d[3] = {sign *(partnerPosition[0] - targetPosition[0]),
              sign *(partnerPosition[1] - targetPosition[1]),
              sign *(partnerPosition[2] - targetPosition[2])
             };
    minimumImage (d, data.pbc);
    const T d2 = modulo2 (d);
    if (d2 > data.cutoff2) {
      return;
    }
    T dfunc = 0.0;
    const T value = pair.compute (d2, targetFirst ? target : partner, targetFirst ? partner : target, dfunc);
    const T t[3] = {-dfunc *d[0], -dfunc *d[1], -dfunc *d[2]};
    derivative[0] += sign * t[0];
    derivative[1] += sign * t[1];
    derivative[2] += sign * t[2];
    if (targetFirst) {
      totals[0] += value;
#pragma unroll
      for (unsigned i = 0; i < 3; ++i) {
#pragma unroll
        for (unsigned j = 0; j < 3; ++j) {
          totals[1 + 3 * i + j] += t[i] * d[j];
        }
      }
    }
  }
};

/// reduces the 3 components of a vector within the warp (the result is valid in lane 0)
template <typename T>
__device__ __forceinline__ void warpReduce3 (T (&v)[3]) {
#pragma unroll
  for (unsigned offset = 16; offset > 0; offset /= 2) {
    v[0] += __shfl_down_sync (CUDAHELPERS::warpMask(), v[0], offset, 32);
    v[1] += __shfl_down_sync (CUDAHELPERS::warpMask(), v[1], offset, 32);
    v[2] += __shfl_down_sync (CUDAHELPERS::warpMask(), v[2], offset, 32);
  }
}

/// the device view of a set of cell lists, in CSR format:
/// the atoms in the cell `c` are `cellAtoms[cellStart[c]:cellStart[c+1]]` and
/// the atoms in its neighbourhood (the 27 cells around it, itself included)
/// are `neighAtoms[neighStart[c]:neighStart[c+1]]`.
/// Only the non empty cells are stored.
struct cellListsDevice {
  /// number of (non empty) cells
  unsigned nCells = 0;
  /// number of atoms in the most populated cell
  unsigned maxAtomsInCell = 0;
  /// number of atoms in the most populated neighbourhood
  unsigned maxNeighbours = 0;
  const unsigned *cellStart = nullptr;
  const unsigned *cellAtoms = nullptr;
  const unsigned *neighStart = nullptr;
  const unsigned *neighAtoms = nullptr;
};

// Each block works on a chunk of (blockDim.x/32) atoms of a (non empty) cell:
// the blocks are numbered cell by cell, first the first chunk of each cell, then the second (a single dimension of the
// grid, as the others are limited to 65535 blocks). Each warp takes one atom of the
// chunk and its 32 lanes split the atoms in the neighbourhood of the cell, that
// are loaded in shared memory in tiles of `tileSize` atoms. In this way the
// work of a single atom is spread over the lanes and cells with many atoms are
// spread over many blocks: the whole GPU is used also with few, crowded cells.
// blockDim.x must be a multiple of 32
//
// With partnerFirst (the atoms of the second group) only the derivatives are computed. Otherwise each block writes its
// sums of the value and of the virial in `partials[k*nBlocks+block]` (k in [0,nAccumulators) ), to be
// reduced with CUDAHELPERS::reducePartials
template <pairOrder order, class Pair, typename T>
__global__ void sumCells (const unsigned tileSize,
                          // kernel arguments: references would point to host memory
                          // cppcheck-suppress passedByValue
                          const Pair pair,
                          // cppcheck-suppress passedByValue
                          const pairData<T> data,
                          // cppcheck-suppress passedByValue
                          const cellListsDevice lists,
                          T *const derivatives,
                          T *const partials) {
  const unsigned cellId = blockIdx.x % lists.nCells;
  const unsigned chunk = blockIdx.x / lists.nCells;
  const unsigned nWarps = blockDim.x / 32u;
  const unsigned warp = threadIdx.x / 32u;
  const unsigned lane = threadIdx.x % 32u;
  CUDAHELPERS::sharedArena arena;
  auto tilePositions = arena.get_shared_memory<T> (3 * tileSize);
  auto tileAtoms = arena.get_shared_memory<unsigned> (tileSize);

  const unsigned atomsStart = lists.cellStart[cellId];
  const unsigned nInCell = lists.cellStart[cellId + 1] - atomsStart;
  const unsigned neighStart = lists.neighStart[cellId];
  const unsigned nNeigh = lists.neighStart[cellId + 1] - neighStart;
  const unsigned *neighbours = lists.neighAtoms + neighStart;
  // the atoms of the cell processed by this block
  const unsigned base = chunk * nWarps;

  threadSums<T> sums;
  // uniform within the block (the __syncthreads() inside are safe)
  if (base < nInCell) {
    // uniform within the warp
    const bool activeWarp = base + warp < nInCell;
    const unsigned i = activeWarp ? lists.cellAtoms[atomsStart + base + warp] : 0;
    const unsigned atom = data.atoms[i];
    const T position[3] = {data.positions[3 * i], data.positions[3 * i + 1], data.positions[3 * i + 2]};
    for (unsigned tile = 0; tile < nNeigh; tile += tileSize) {
      // loading shared memory (all the threads of the block)
      const unsigned inTile = min (tileSize, nNeigh - tile);
      for (unsigned k = threadIdx.x; k < inTile; k += blockDim.x) {
        const unsigned j = neighbours[tile + k];
        tilePositions[3 * k] = data.positions[3 * j];
        tilePositions[3 * k + 1] = data.positions[3 * j + 1];
        tilePositions[3 * k + 2] = data.positions[3 * j + 2];
        tileAtoms[k] = data.atoms[j];
      }
      __syncthreads();
      if (activeWarp) {
        // the lanes of the warp split the candidates
        for (unsigned k = lane; k < inTile; k += 32u) {
          const T partnerPosition[3] = {tilePositions[3 * k], tilePositions[3 * k + 1], tilePositions[3 * k + 2]};
          sums.template add<order> (pair, data, atom, position, tileAtoms[k], partnerPosition);
        }
      }
      __syncthreads();
    }
    // the derivative of the atom is spread over the lanes
    warpReduce3 (sums.derivative);
    if (activeWarp && lane == 0) {
      // working in global memory ONLY at the end
      derivatives[3 * i] = sums.derivative[0];
      derivatives[3 * i + 1] = sums.derivative[1];
      derivatives[3 * i + 2] = sums.derivative[2];
    }
  }
  if constexpr (order != pairOrder::partnerFirst) {
    // the inactive threads contribute zeros. The shared memory used for the tiles is reused:
    // the last iteration of the tile loop ended with a __syncthreads()
    CUDAHELPERS::blockReduceToPartials (sums.totals, tilePositions, partials, blockIdx.x, gridDim.x);
  }
}

/// PAIR: the i-th atom with the (i+npairs)-th
template <class Pair, typename T>
__global__ void sumPairs (const unsigned npairs,
                          // cppcheck-suppress passedByValue
                          const Pair pair,
                          // cppcheck-suppress passedByValue
                          const pairData<T> data,
                          T *const derivatives,
                          T *const partials) {
  const unsigned start = pairsPerThread * (threadIdx.x + blockIdx.x * blockDim.x);
  T totals[nAccumulators] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
  // NB: no early return here: all the threads must take part to the final block reduction
  for (unsigned i = start; i < start + pairsPerThread && i < npairs; ++i) {
    const unsigned j = i + npairs;
    const T positionI[3] = {data.positions[3 * i], data.positions[3 * i + 1], data.positions[3 * i + 2]};
    const T positionJ[3] = {data.positions[3 * j], data.positions[3 * j + 1], data.positions[3 * j + 2]};
    threadSums<T> sums;
    sums.template add<pairOrder::targetFirst> (pair, data, i, positionI, j, positionJ);
#pragma unroll
    for (unsigned k = 0; k < 3; ++k) {
      derivatives[3 * i + k] = sums.derivative[k];
      derivatives[3 * j + k] = -sums.derivative[k];
    }
#pragma unroll
    for (unsigned k = 0; k < nAccumulators; ++k) {
      totals[k] += sums.totals[k];
    }
  }
  // the dynamic shared memory is used only by the reduction
  CUDAHELPERS::blockReduceToPartials (totals, CUDAHELPERS::dynamicSharedMemory<T>(), partials, blockIdx.x, gridDim.x);
}

//The cell lists of a group of atoms, in CSR format (see cellListsDevice).
//
//Only the cells that are non-empty AND have a non-empty neighbourhood are
//stored ("active cells"): the kernels are launched with one block per active
//cell. The data lives in a pinned host buffer and is uploaded on a persistent
//device buffer only when the neighbor list is updated.
//The lists are built with the indexes of the atoms in the action, that can
//then be remapped (see forEachAtomIndex) to the compact indexes of the
//"active atoms", the only ones that are moved to/from the GPU
class cellSetup {
  // layout of data:
  // [cellStart (nCells+1) | neighStart (nCells+1) | cellAtoms (nAtoms) | neighAtoms (nNeigh)]
  CUDAHELPERS::pinnedBuffer<unsigned> data{};
  CUDAHELPERS::deviceBuffer<unsigned> deviceData{};
  // scratch space, kept here to avoid reallocations
  std::vector<unsigned> activeCells{};
  std::vector<unsigned> nRequired{};
  std::vector<unsigned> requiredCells{};
  std::vector<unsigned> cells_required=std::vector<unsigned>(27);
  unsigned nCells=0;
  unsigned nAtoms=0;
  unsigned nNeigh=0;
  unsigned maxAtomsPerCell=0;
  unsigned maxNeighbours=0;
public:
  unsigned activeCellsCount()const {
    return nCells;
  }
  unsigned biggestCell()const {
    return maxAtomsPerCell;
  }
  unsigned maxExpected()const {
    return maxNeighbours;
  }
  ///builds the lists: for each non empty cell of listCell, the atoms in that
  ///cell and the atoms of listNeigh that are in the 27 cells around it
  void build(const PLMD::LinkCells& cells,
             const PLMD::LinkCells::CellCollection& listCell,
             const PLMD::LinkCells::CellCollection& listNeigh,
             const bool pbc) {
    activeCells.clear();
    nRequired.clear();
    requiredCells.clear();
    nAtoms=0;
    nNeigh=0;
    maxAtomsPerCell=0;
    maxNeighbours=0;
    //first pass: counting
    for(unsigned c =0; c < cells.getNumberOfCells() ; ++c) {
      const unsigned n=listCell.lcell_tots[c];
      if(n==0) {
        continue;
      }
      auto cell = cells.findMyCell(c);
      unsigned ncells_required=0;
      cells.addRequiredCells(cell,ncells_required, cells_required,pbc);
      unsigned nn=0;
      for (unsigned cb=0; cb <ncells_required ; ++cb) {
        nn+=listNeigh.lcell_tots[cells_required[cb]];
      }
      if(nn==0) {
        //nothing to compute for the atoms in this cell (their derivatives are zero)
        continue;
      }
      activeCells.push_back(c);
      nRequired.push_back(ncells_required);
      requiredCells.insert(requiredCells.end(),
                           cells_required.begin(),
                           cells_required.begin()+ncells_required);
      nAtoms+=n;
      nNeigh+=nn;
      maxAtomsPerCell=std::max(maxAtomsPerCell,n);
      maxNeighbours=std::max(maxNeighbours,nn);
    }
    nCells=activeCells.size();
    //second pass: filling
    //some slack avoids reallocating at each update of the lists
    data.resize(2*(nCells+1)+nAtoms+nNeigh,1.2);
    unsigned* cellStart=data.data();
    unsigned* neighStart=cellStart+nCells+1;
    unsigned* cellAtoms=neighStart+nCells+1;
    unsigned* neighAtoms=cellAtoms+nAtoms;
    unsigned atomsOffset=0;
    unsigned neighOffset=0;
    unsigned requiredOffset=0;
    for(unsigned k=0; k<nCells; ++k) {
      cellStart[k]=atomsOffset;
      neighStart[k]=neighOffset;
      auto atomsInC= listCell.getCellIndexes(activeCells[k]);
      std::copy(atomsInC.begin(),atomsInC.end(),cellAtoms+atomsOffset);
      atomsOffset+=atomsInC.size();
      for (unsigned cb=0; cb <nRequired[k] ; ++cb) {
        for (auto B : listNeigh.getCellIndexes(requiredCells[requiredOffset+cb])) {
          neighAtoms[neighOffset]=B;
          ++neighOffset;
        }
      }
      requiredOffset+=nRequired[k];
    }
    cellStart[nCells]=atomsOffset;
    neighStart[nCells]=neighOffset;
    //we test in production
    plumed_assert(atomsOffset==nAtoms && neighOffset==nNeigh)
        << "the cell lists are not built correctly";
  }
  ///applies f(unsigned&) to each atom index stored in the lists (the atoms
  ///of the cells first, then the neighbours), in order: it can be used to
  ///remap the indexes in place
  template <typename F>
  void forEachAtomIndex(F&& f) {
    unsigned* cellAtoms=data.data()+2*(nCells+1);
    for (unsigned k=0; k<nAtoms+nNeigh; ++k) {
      f(cellAtoms[k]);
    }
  }
  ///asynchronously copies the data on the GPU
  ///
  ///the host data must not be modified until the stream has been synchronized
  void upload(cudaStream_t stream) {
    deviceData.resize(data.size(),1.2);
    if (data.size()>0) {
      CUDAHELPERS::cudaCheck(cudaMemcpyAsync(deviceData.data(),
                                             data.data(),
                                             data.size()*sizeof(unsigned),
                                             cudaMemcpyHostToDevice,
                                             stream),
                             "uploading the cell lists");
    }
  }
  ///the pointers to the data on the GPU, valid after upload()
  cellListsDevice deviceView() const {
    cellListsDevice v;
    v.nCells=nCells;
    v.maxAtomsInCell=maxAtomsPerCell;
    v.maxNeighbours=maxNeighbours;
    v.cellStart=deviceData.data();
    v.neighStart=v.cellStart+nCells+1;
    v.cellAtoms=v.neighStart+nCells+1;
    v.neighAtoms=v.cellAtoms+nAtoms;
    return v;
  }
};

/// The number of blocks for the cells, each with the same number of chunks. All the indexes of the kernels (blocks and threads of the
/// grid, partial sums) are 32 bit integers: there is an error if they are not enough, before anything is launched
inline unsigned countBlocks (const std::size_t nCells, const std::size_t maxAtomsInCell, const std::size_t warps) {
  constexpr std::size_t maxIndex = std::numeric_limits<unsigned>::max();
  const std::size_t chunks = (maxAtomsInCell + warps - 1) / warps;
  if (nCells > maxIndex / chunks || nCells * chunks > maxIndex / std::max<std::size_t> (32 * warps, nAccumulators)) {
    plumed_merror ("the pairs cannot be split in blocks for the GPU: there are " + std::to_string (nCells) + " cells with atoms, and up to "
                   + std::to_string (maxAtomsInCell) + " atoms in one of them");
  }
  return nCells * chunks;
}

/// The number of threads per block for a kernel: at most maxThreads, less if the kernel needs many registers,
/// and a multiple of the warp size
template <class Kernel>
unsigned threadsPerBlock (Kernel *kernel, const unsigned maxThreads) {
  cudaFuncAttributes attr;
  CUDAHELPERS::cudaCheck (cudaFuncGetAttributes (&attr, kernel), "cudaFuncGetAttributes");
  const unsigned threads = std::min<unsigned> (attr.maxThreadsPerBlock, maxThreads);
  return std::max (32u, (threads / 32u) * 32u);
}

/// A copy on the GPU of an array of an action, in the precision T. It is uploaded only when the values change
template <typename T>
class arrayCopy {
  CUDAHELPERS::deviceBuffer<T> device;
  CUDAHELPERS::pinnedBuffer<T> host;
  bool valid = false;
public:
  /// The next update() uploads the array also if it is the same
  void invalidate() {
    valid = false;
  }
  /// The previous upload must have been completed: the stream has been synchronized
  template <typename U>
  const T *update (const U *values, const std::size_t n, cudaStream_t stream) {
    bool changed = !valid || n != host.size();
    host.resize (n);
    device.resize (n);
    for (std::size_t i = 0; i < n; ++i) {
      const T value = values[i];
      if (changed || host[i] != value) {
        host[i] = value;
        changed = true;
      }
    }
    if (changed && n > 0) {
      valid = false;
      CUDAHELPERS::cudaCheck (cudaMemcpyAsync (device.data(), host.data(), n * sizeof (T), cudaMemcpyHostToDevice, stream),
                              "copying the parameters to the GPU");
    }
    valid = true;
    return device.data();
  }
};

/// See the comment at the top of the file. It is used only on the process that has the GPU.
/// T is the precision (double or float)
template <typename T>
class PairSum {
public:
  using precision = T;
  struct Settings {
    /// The atoms of the first group come first. With an empty second group the pairs are those of the first one
    unsigned natomsA = 0;
    unsigned natomsB = 0;
    /// PAIR: the i-th atom of the first group with the i-th of the second
    bool pairs = false;
    /// The pairs at a larger squared distance are skipped (it can be infinite)
    double cutoff2 = 0.0;
    /// The cell lists are built with the cutoff plus the skin, and updated when an atom moves more than half the skin. With
    /// skin=0 they are built at every step
    double skin = 0.0;
    /// The absolute index of each atom, if the same atom can be twice in a pair
    std::vector<unsigned> absoluteIndexes;
    /// The upper limit of the number of threads per block
    unsigned maxThreads = 512;
  };
private:
  /// Declared first, so that it is destroyed last: the destructor enters it, so
  /// that all the GPU memory of the members is freed on its GPU, and the GPU of
  /// the caller is given back only after that
  CUDAHELPERS::deviceGuard destructorGuard;
  const int gpu;
  const Settings settings;
  const unsigned natoms;
  const double cutoff;
  /// Without a cutoff all the atoms are in a single cell, that never changes
  const bool useCells;
  /// The numbers of threads per block of the kernels: for the pairs (of the first group), and for the derivatives of the
  /// second group. They are 0 until prepareKernels() is called
  unsigned threads = 0;
  unsigned threadsB = 0;

  CUDAHELPERS::deviceStream stream;
  /// an auxiliary stream, used to overlap the two kernels with two groups
  CUDAHELPERS::deviceStream streamAux;
  CUDAHELPERS::deviceEvent inputReady;
  CUDAHELPERS::deviceEvent auxDone;

  /// Only the "active atoms", i.e. the ones that appear in the cell lists,
  /// are moved to/from the GPU: activeAtoms[k] is the index (in the action)
  /// of the k-th active atom, globalToActive its inverse (-1 if not active)
  unsigned nActive = 0;
  CUDAHELPERS::pinnedBuffer<unsigned> activeAtoms;
  CUDAHELPERS::deviceBuffer<unsigned> devActiveAtoms;
  std::vector<int> globalToActive;
  /// the coordinates of the active atoms, and their mirror in pinned host memory
  CUDAHELPERS::deviceBuffer<T> devPositions;
  CUDAHELPERS::pinnedBuffer<T> hostPositions;
  /// their derivatives followed by the nAccumulators sums, and the mirror
  CUDAHELPERS::deviceBuffer<T> devOutput;
  CUDAHELPERS::pinnedBuffer<T> hostOutput;
  /// the per-block partial sums of the value and of the virial
  CUDAHELPERS::deviceBuffer<T> devPartials;
  arrayCopy<unsigned> absoluteIndexes;
  /// the arrays of the interaction
  arrayCopy<unsigned> types;
  arrayCopy<T> parameters[3];

  LinkCells cells;
  LinkCells::CellCollection cellsA;
  LinkCells::CellCollection cellsB;
  std::vector<unsigned> indexesForCells;
  /// the atoms of the first group (or of the only one) with their candidates
  cellSetup lists;
  /// the atoms of the second group with theirs
  cellSetup listsB;
  bool listsReady = false;
  NeighborListSkin skinCheck;

  bool singleGroup() const {
    return settings.natomsB == 0;
  }
  /// The body of launch()
  template <class Pair>
  void queueStep (const std::vector<Vector> &positions, const Pbc *pbc, const Pair &pair);
  void updateLists (const std::vector<Vector> &positions, const Pbc *pbc);
  void uploadActiveAtoms();
  /// Runs a kernel on the cells
  template <pairOrder order, class Pair>
  unsigned launchCells (const cellSetup &setup, unsigned maxThreads, cudaStream_t kernelStream, const Pair &pair, const pairData<T> &data);
public:
  /// @param device the GPU to be used, that must be the current one (see deviceGuard)
  PairSum (int device, Communicator &comm, const Settings &settings);
  ~PairSum();
  PairSum (const PairSum &) = delete;
  PairSum &operator= (const PairSum &) = delete;
  /// Compiles the kernels for an interaction, if needed, and finds how many threads they can use
  template <class Pair>
  void prepareKernels();
  /// The numbers of threads per block
  unsigned getThreads() const {
    return settings.pairs ? threads : std::min (cellKernelThreads, threads);
  }
  /// The arrays of the interaction, on the GPU: to be called before launch()
  const unsigned *copyTypes (const unsigned *values, const std::size_t n) {
    return types.update (values, n, stream);
  }
  const T *copyParameters (const unsigned which, const double *values, const std::size_t n) {
    return parameters[which].update (values, n, stream);
  }
  /// The lists are built again at the next step (those that depend on the positions)
  void invalidateLists() {
    listsReady = listsReady && !useCells;
  }
  /// Queues all the work of a step, without waiting for it. If there is an error nothing is left in the queue
  /// @param pair the interaction, in the precision T and with its arrays on the GPU
  /// @param pbc a null pointer without periodic boundary conditions
  template <class Pair>
  void launch (const std::vector<Vector> &positions, const Pbc *pbc, const Pair &pair);
  /// Throws away the queued work, if there is any, also after an error of launch() that queued only a part of it. Everything will be
  /// computed again and copied again. The buffers cannot be used again if this fails
  void cancel();
  /// Waits for the work queued by launch(), and takes the results. It does not wait for the other work on the GPU (e.g. the kernels of GROMACS)
  void collect (double &value, Tensor &virial, std::vector<Vector> &derivatives);
};

template <typename T>
PairSum<T>::PairSum (const int device, Communicator &comm, const Settings &settings_)
  : gpu (device),
    settings (settings_),
    natoms (settings_.natomsA + settings_.natomsB),
    cutoff (std::sqrt (settings_.cutoff2)),
    useCells (!settings_.pairs && settings_.cutoff2 < 0.25 * std::numeric_limits<double>::max()),
    cells (comm) {
  devPositions.resize (3 * natoms);
  hostPositions.resize (3 * natoms);
  devOutput.resize (3 * natoms + nAccumulators);
  hostOutput.resize (3 * natoms + nAccumulators);
  activeAtoms.resize (natoms);
  devActiveAtoms.resize (natoms);
  indexesForCells.resize (natoms);
  std::iota (indexesForCells.begin(), indexesForCells.end(), 0);
  if (settings.pairs) {
    // all the atoms, in the order of the action
    nActive = natoms;
    std::iota (activeAtoms.begin(), activeAtoms.end(), 0);
  }
  skinCheck.setSkin (settings.skin, cutoff);
  // with infinity instead of a very large number there would be a NaN
  cells.setCutoff (useCells ? cutoff + settings.skin : std::sqrt (std::numeric_limits<double>::max()));
  // with few atoms in a large box most cells would be empty, and building and
  // visiting them would cost more than the search: at most max(64, 2*natoms)
  // cells (larger cells are still correct). The cells stay as large as the cutoff:
  // with cells of half the cutoff (LinkCells::setSubdivision(2)) there are fewer
  // candidates, but each tile of the neighbourhood is shared by fewer atoms and
  // the lists are longer, and the kernels were 2.5 to 5 times slower (A100)
  cells.setLimitCellsByAtoms (true);
}

template <typename T>
PairSum<T>::~PairSum() {
  // Keep the correct device current until the member buffers are freed.
  destructorGuard.enterNoThrow (gpu);
  // any pending work must end before its buffers are freed
  cudaStreamSynchronize (streamAux);
  cudaStreamSynchronize (stream);
}

template <typename T>
template <class Pair>
void PairSum<T>::prepareKernels() {
  if (settings.pairs) {
    threads = threadsPerBlock (&sumPairs<Pair, T>, settings.maxThreads);
  } else if (singleGroup()) {
    threads = threadsPerBlock (&sumCells<pairOrder::lowerFirst, Pair, T>, settings.maxThreads);
  } else {
    threads = threadsPerBlock (&sumCells<pairOrder::targetFirst, Pair, T>, settings.maxThreads);
    threadsB = threadsPerBlock (&sumCells<pairOrder::partnerFirst, Pair, T>, settings.maxThreads);
  }
}

template <typename T>
void PairSum<T>::uploadActiveAtoms() {
  if (nActive > 0) {
    CUDAHELPERS::cudaCheck (cudaMemcpyAsync (devActiveAtoms.data(),
                            activeAtoms.data(),
                            nActive * sizeof (unsigned),
                            cudaMemcpyHostToDevice,
                            stream),
                            "copying the atom indexes to the GPU");
  }
}

template <typename T>
void PairSum<T>::updateLists (const std::vector<Vector> &positions, const Pbc *pbc) {
  // The stream is idle here: the previous step ended with collect() or cancel(), so the buffers rewritten below are not in use
  const bool periodic = pbc && pbc->isSet();
  // LinkCells builds the cells locally (no MPI collectives)
  if (periodic && useCells) {
    // with the positions, so that the number of cells can be limited by the atoms
    cells.setupCells (positions, *pbc);
  } else {
    cells.setupCells (positions);
  }
  const unsigned na = settings.natomsA;
  const unsigned nb = settings.natomsB;
  cells.resetCollection (cellsA,
                         View{positions.data(), na},
                         View<const unsigned> {indexesForCells.data(), na});
  if (singleGroup()) {
    lists.build (cells, cellsA, cellsA, periodic);
  } else {
    cells.resetCollection (cellsB,
                           View{positions.data() + na, nb},
                           View<const unsigned> {indexesForCells.data() + na, nb});
    lists.build (cells, cellsA, cellsB, periodic);
    listsB.build (cells, cellsB, cellsA, periodic);
  }
  // compact indexes for the atoms in the lists. The atoms of the cells come first, so that the active atoms
  // are sorted by cell: this improves the locality of the loads in the kernels
  globalToActive.assign (natoms, -1);
  nActive = 0;
  auto assign = [this] (unsigned &g) {
    int &c = globalToActive[g];
    if (c < 0) {
      c = nActive;
      activeAtoms[nActive] = g;
      ++nActive;
    }
    g = c;
  };
  lists.forEachAtomIndex (assign);
  if (!singleGroup()) {
    listsB.forEachAtomIndex (assign);
  }
  // all on the main stream: they will be completed before the
  // inputReady event that the auxiliary stream waits for
  uploadActiveAtoms();
  lists.upload (stream);
  if (!singleGroup()) {
    listsB.upload (stream);
  }
  if (settings.skin > 0.0) {
    skinCheck.save (positions, pbc);
  }
}

template <typename T>
template <pairOrder order, class Pair>
unsigned PairSum<T>::launchCells (const cellSetup &setup, const unsigned maxThreads, cudaStream_t kernelStream,
                                  const Pair &pair, const pairData<T> &data) {
  const cellListsDevice view = setup.deviceView();
  if (view.nCells == 0) {
    return 0;
  }
  // a warp per atom: the atoms of a cell are spread over many blocks
  const unsigned warps = std::min (std::min (cellKernelThreads, maxThreads) / 32u, view.maxAtomsInCell);
  const unsigned nBlocks = countBlocks (view.nCells, view.maxAtomsInCell, warps);
  size_t memory = 0;
  if constexpr (order != pairOrder::partnerFirst) {
    devPartials.resize (nAccumulators * nBlocks, 1.2);
    // the shared memory is reused for the final block reduction
    memory = CUDAHELPERS::blockReduceMemory<nAccumulators, T> (32u * warps);
  }
  // how many candidates are loaded at a time in shared memory
  const unsigned tileSize = std::min (view.maxNeighbours, maxTileSize);
  memory = std::max (memory, tileSize * (3 * sizeof (T) + sizeof (unsigned)));
  sumCells<order, Pair, T>
  <<<nBlocks, 32u * warps, memory, kernelStream>>> (
    tileSize, pair, data, view, devOutput.data(), devPartials.data());
  return nBlocks;
}

template <typename T>
template <class Pair>
void PairSum<T>::launch (const std::vector<Vector> &positions, const Pbc *pbc, const Pair &pair) {
  // all the GPU work of the step is done on the GPU of the action
  CUDAHELPERS::deviceGuard guard (gpu);
  try {
    queueStep (positions, pbc, pair);
  } catch (...) {
    const std::exception_ptr failure = std::current_exception();
    try {
      cancel();
    } catch (...) {
      // the first error is the one to be reported
    }
    std::rethrow_exception (failure);
  }
}

template <typename T>
template <class Pair>
void PairSum<T>::queueStep (const std::vector<Vector> &positions, const Pbc *pbc, const Pair &pair) {
  if (threads == 0) {
    prepareKernels<Pair>();
  }
  // the lists built with cutoff+skin are exact as long as no atom moved more
  // than half the skin (less if the box changed), see NeighborListSkin
  if (!listsReady || (useCells && !(settings.skin > 0.0 && !skinCheck.exceeded (positions, pbc)))) {
    listsReady = false;
    if (settings.pairs) {
      uploadActiveAtoms();
    } else {
      updateLists (positions, pbc);
    }
    listsReady = true;
  }
  // only the active atoms (the ones in the cell lists) are needed on the GPU
  OpenMP::parallelFor (nActive, OpenMP::getGoodNumThreads (hostPositions.data(), 3 * nActive), [&] (const std::size_t k) {
    const Vector &position = positions[activeAtoms[k]];
    hostPositions[3 * k] = position[0];
    hostPositions[3 * k + 1] = position[1];
    hostPositions[3 * k + 2] = position[2];
  });
  if (nActive > 0) {
    CUDAHELPERS::cudaCheck (cudaMemcpyAsync (devPositions.data(),
                            hostPositions.data(),
                            3 * nActive * sizeof (T),
                            cudaMemcpyHostToDevice,
                            stream),
                            "copying the positions to the GPU");
  }

  // the conversion of a number that is too large for T would be undefined
  pairData<T> data{pbcData<T> (pbc, cutoff),
                   settings.cutoff2 < std::numeric_limits<T>::max() ? static_cast<T> (settings.cutoff2) : std::numeric_limits<T>::infinity(),
                   devPositions.data(), devActiveAtoms.data(), nullptr};
  if (!settings.absoluteIndexes.empty()) {
    data.absoluteIndexes = absoluteIndexes.update (settings.absoluteIndexes.data(), natoms, stream);
  }

  // number of partial results to be reduced
  unsigned nPartials = 0;
  if (settings.pairs) {
    const unsigned npairs = settings.natomsA;
    const unsigned pairsPerBlock = pairsPerThread * threads;
    nPartials = (npairs + pairsPerBlock - 1) / pairsPerBlock;
    if (nPartials > 0) {
      devPartials.resize (nAccumulators * nPartials, 1.2);
      sumPairs<Pair, T>
      <<<nPartials, threads, CUDAHELPERS::blockReduceMemory<nAccumulators, T> (threads), stream>>> (
        npairs, pair, data, devOutput.data(), devPartials.data());
    }
  } else if (singleGroup()) {
    nPartials = launchCells<pairOrder::lowerFirst> (lists, threads, stream, pair, data);
  } else {
    // the two kernels write on different parts of the derivatives (the two groups),
    // so they can run concurrently: the auxiliary stream waits for the inputs
    // (positions and lists) and then the main stream waits for it
    CUDAHELPERS::cudaCheck (cudaEventRecord (inputReady, stream), "cudaEventRecord");
    CUDAHELPERS::cudaCheck (cudaStreamWaitEvent (streamAux, inputReady, 0), "cudaStreamWaitEvent");
    launchCells<pairOrder::partnerFirst> (listsB, threadsB, streamAux, pair, data);
    CUDAHELPERS::cudaCheck (cudaEventRecord (auxDone, streamAux), "cudaEventRecord");
    nPartials = launchCells<pairOrder::targetFirst> (lists, threads, stream, pair, data);
    CUDAHELPERS::cudaCheck (cudaStreamWaitEvent (stream, auxDone, 0), "cudaStreamWaitEvent");
  }

  // one block per accumulated quantity, the results go right after the derivatives
  CUDAHELPERS::reducePartials<T, CUDAHELPERS::reducePartialsThreads>
  <<<nAccumulators, CUDAHELPERS::reducePartialsThreads, 0, stream>>> (
    devPartials.data(), nPartials, devOutput.data() + 3 * nActive);
  CUDAHELPERS::cudaCheck (cudaGetLastError(), "launching the kernels");
  // a single transfer for the derivatives, the value and the virial
  CUDAHELPERS::cudaCheck (cudaMemcpyAsync (hostOutput.data(),
                          devOutput.data(),
                          (3 * nActive + nAccumulators) * sizeof (T),
                          cudaMemcpyDeviceToHost,
                          stream),
                          "copying the results from the GPU");
}

template <typename T>
void PairSum<T>::cancel() {
  CUDAHELPERS::deviceGuard guard (gpu);
  // the positions may change, and after an error the arrays may not have been copied
  invalidateLists();
  absoluteIndexes.invalidate();
  types.invalidate();
  for (auto & p : parameters) {
    p.invalidate();
  }
  // both the streams, as the main one may not be waiting for the auxiliary one yet
  const cudaError_t errorAux = cudaStreamSynchronize (streamAux);
  const cudaError_t error = cudaStreamSynchronize (stream);
  CUDAHELPERS::cudaCheck (errorAux, "waiting for the kernels");
  CUDAHELPERS::cudaCheck (error, "waiting for the kernels");
}

template <typename T>
void PairSum<T>::collect (double &value, Tensor &virial, std::vector<Vector> &derivatives) {
  CUDAHELPERS::deviceGuard guard (gpu);
  const cudaError_t error = cudaStreamSynchronize (stream);
  if (error != cudaSuccess) {
    try {
      cancel();
    } catch (...) {
      // the first error is the one to be reported
    }
    CUDAHELPERS::cudaCheck (error, "running the kernels");
  }
  derivatives.resize (natoms);
  const unsigned nt = OpenMP::getGoodNumThreads (derivatives);
  if (nActive < natoms) {
    // those of the atoms that are not active
    OpenMP::parallelFor (natoms, nt, [&] (const std::size_t i) {
      derivatives[i].zero();
    });
  }
  OpenMP::parallelFor (nActive, nt, [&] (const std::size_t k) {
    derivatives[activeAtoms[k]] = Vector (hostOutput[3 * k], hostOutput[3 * k + 1], hostOutput[3 * k + 2]);
  });
  const T *results = hostOutput.data() + 3 * nActive;
  value = results[0];
  for (unsigned i = 0; i < 3; ++i) {
    for (unsigned j = 0; j < 3; ++j) {
      virial[i][j] = results[1 + 3 * i + j];
    }
  }
}

} // namespace GPU
} // namespace PLMD

#endif
