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
/*
The number of segments of ALPHARMSD, ANTIBETARMSD and PARABETARMSD with USEGPU GPU_BACKEND=CUDA
(secondarystructure/SecondaryStructureBackend.h), on NVIDIA and AMD GPUs.

The kernels run the functions of the CPU (secondarystructure/SecondaryStructureCount.h), in double precision:
- the radii of the strands and the list of the segments that are not certainly zero, a thread for each of them (only for the sheets);
- a thread for each segment of the list. The grid has the blocks for all the segments, and those beyond the end of the list do nothing:
  the length of the list is not needed on the CPU, and the whole calculation is queued without waiting;
- the sums of the value and of the virial.
The derivatives are added to those of the atoms with atomics: their order, and so the rounding, can change from run to run.
*/
#include "secondarystructure/SecondaryStructureBackend.h"
#include "secondarystructure/SecondaryStructureCount.h"
#include "core/Action.h"
#include "tools/Exception.h"
#include "tools/Pbc.h"

#include "DeviceObject.cuh"
#include "cudaHelpers.cuh"

#include <array>
#include <cstddef>
#include <memory>
#include <vector>

namespace PLMD {
namespace secondarystructure {

namespace {

/// Few segments are left by the cutoffs, and each takes long: with small blocks they are spread on more of the GPU
constexpr unsigned threadsPerBlock = 32;
/// The value and the virial
constexpr unsigned nsums = 10;

/// What the kernels need, with the addresses of the GPU
struct Segments {
  const double *positions;
  /// a null pointer with NOPBC
  const Pbc *pbc;
  /// the first atoms of the two strands of each segment
  const unsigned *pairs;
  std::size_t first;
  std::size_t stride;
  /// the number of segments of this process
  std::size_t size;
  const SecondaryStructureDRMSDInput<double> *drmsd;
  const SwitchingFunctionAccelerable *switchingFunction;
  unsigned nstructures;
  bool alignStrands;
  double cutoff;
  double skipDistance;
  /// the radius of the strand that starts at each atom, a null pointer if it is not used
  double *radii;
  /// the segments that are computed, and their number. Null pointers: all of them
  unsigned *list;
  unsigned *count;
};

/// strands[i]: the first atoms of the strands
__global__ void strandRadii (const double *positions, const Pbc *pbc, const unsigned *strands, const std::size_t n, double *radii) {
  const std::size_t t = CUDAHELPERS::globalThread();
  if (t < n) {
    radii[strands[t]] = sscount::strandRadius (positions, strands[t], pbc);
  }
}

// the arguments of a kernel are copied to the GPU
// cppcheck-suppress passedByValue
__global__ void listSegments (const Segments in) {
  const std::size_t t = CUDAHELPERS::globalThread();
  if (t < in.size) {
    const std::size_t p = in.first + t * in.stride;
    if (sscount::segmentActive (in.positions, in.pairs[2 * p], in.pairs[2 * p + 1], in.pbc, in.cutoff, in.radii, in.skipDistance)) {
      in.list[atomicAdd (in.count, 1U)] = static_cast<unsigned> (p);
    }
  }
}

/// derivatives[3*a+k], and the sums of each block (see blockReduceToPartials)
// cppcheck-suppress passedByValue
__global__ void computeSegments (const Segments in, double *derivatives, double *partials) {
  const std::size_t n = in.list ? *in.count : in.size;
  const std::size_t t = CUDAHELPERS::globalThread();
  double sums[nsums] = {};
  if (t < n) {
    const std::size_t p = in.list ? in.list[t] : in.first + t * in.stride;
    const unsigned s1 = in.pairs[2 * p];
    const unsigned s2 = in.pairs[2 * p + 1];
    std::array<Vector, maxAtomsInSegment> pos;
    std::array<double, 2 * sscount::segmentDerivatives> der;
    unsigned best = 0;
    double g = 0.0;
    sscount::segmentPositions (in.positions, s1, s2, in.pbc, in.alignStrands, pos);
    sums[0] = sscount::segmentSwitch (*in.drmsd, in.nstructures, *in.switchingFunction, pos, der, best, g);
    // with g zero the derivatives were not computed
    if (g != 0.0) {
      const double *d = der.data() + best * sscount::segmentDerivatives;
      for (unsigned k = 0; k < maxAtomsInSegment; ++k) {
        const std::size_t a = k < sscount::strandAtoms ? s1 + k : s2 + k - sscount::strandAtoms;
        for (unsigned j = 0; j < 3; ++j) {
          CUDAHELPERS::addAtomically (derivatives + 3 * a + j, g * d[3 * k + j]);
        }
      }
      for (unsigned j = 0; j < 9; ++j) {
        sums[1 + j] = g * d[3 * maxAtomsInSegment + j];
      }
    }
  }
  CUDAHELPERS::blockReduceToPartials<nsums> (sums, CUDAHELPERS::dynamicSharedMemory<double>(), partials, blockIdx.x, gridDim.x);
}

/// The memory of an action on its GPU, that is the current one in all the functions
class Workspace {
  /// the first member, so that it is destroyed after the buffers have been freed on their GPU
  CUDAHELPERS::deviceGuard destructorGuard;
  const int gpu;
  CUDAHELPERS::deviceStream stream;
  CUDAHELPERS::mirroredBuffer<double> positions;
  CUDAHELPERS::mirroredBuffer<Pbc> pbc;
  // copied once
  CUDAHELPERS::mirroredBuffer<unsigned> pairs;
  CUDAHELPERS::mirroredBuffer<unsigned> strands;
  gpu_cuda_hip::DeviceObject drmsd;
  CUDAHELPERS::mirroredBuffer<SwitchingFunctionAccelerable> switchingFunction;
  Segments segments{};
  // the results
  CUDAHELPERS::deviceBuffer<double> radii;
  CUDAHELPERS::deviceBuffer<unsigned> list;
  CUDAHELPERS::mirroredBuffer<unsigned> count;
  CUDAHELPERS::mirroredBuffer<double> derivatives;
  CUDAHELPERS::deviceBuffer<double> partials;
  CUDAHELPERS::mirroredBuffer<double> sums;
public:
  explicit Workspace (int device) : gpu (device) {}
  ~Workspace() {
    destructorGuard.enterNoThrow (gpu);
    // the queued work must end before its buffers are freed
    cudaStreamSynchronize (stream);
  }
  Workspace (const Workspace &) = delete;
  Workspace &operator= (const Workspace &) = delete;
  /// Not in the constructor: if it fails, the destructor must wait for the copies that are queued
  void copySegments (const SecondaryStructureSegments &in, std::size_t natoms);
  void start (const std::vector<Vector> &pos, const Pbc *box);
  void wait() {
    CUDAHELPERS::cudaCheck (cudaStreamSynchronize (stream), "cudaStreamSynchronize");
  }
  void finish (double &value, std::vector<double> &result);
};

void Workspace::copySegments (const SecondaryStructureSegments &in, const std::size_t natoms) {
  std::vector<unsigned> flat;
  for (const auto &p : in.pairs) {
    flat.push_back (p.first);
    flat.push_back (p.second);
  }
  segments.pairs = pairs.copy (flat.data(), flat.size(), stream);
  segments.first = in.first;
  segments.stride = in.stride;
  segments.size = in.size();
  segments.drmsd = drmsd.copy (in.drmsd, stream);
  segments.switchingFunction = switchingFunction.copy (&in.switchingFunction, 1, stream);
  segments.nstructures = in.nstructures;
  segments.alignStrands = in.alignStrands;
  segments.cutoff = in.cutoff;
  segments.skipDistance = in.skipDistance;
  if (in.skipDistance >= 0) {
    strands.copy (in.strands.data(), in.strands.size(), stream);
    radii.resize (natoms);
    segments.radii = radii.data();
  }
  if (in.cutoff > 0 || in.skipDistance >= 0) {
    list.resize (segments.size);
    segments.list = list.data();
    segments.count = count.resize (1);
  }
}

void Workspace::start (const std::vector<Vector> &pos, const Pbc *box) {
  segments.positions = positions.copy (&pos[0][0], 3 * pos.size(), stream);
  segments.pbc = box ? pbc.update (box, 1, stream) : nullptr;
  const unsigned blocks = CUDAHELPERS::blocksFor (segments.size, threadsPerBlock);
  if (segments.radii) {
    strandRadii<<<CUDAHELPERS::blocksFor (strands.size(), threadsPerBlock), threadsPerBlock, 0, stream>>> (
      segments.positions, segments.pbc, strands.devicePtr(), strands.size(), segments.radii);
    CUDAHELPERS::cudaCheck (cudaGetLastError(), "strandRadii");
  }
  if (segments.list) {
    count.zero (0, 1, stream);
    listSegments<<<blocks, threadsPerBlock, 0, stream>>> (segments);
    CUDAHELPERS::cudaCheck (cudaGetLastError(), "listSegments");
  }
  double *der = derivatives.resize (3 * pos.size());
  derivatives.zero (0, derivatives.size(), stream);
  partials.resize (std::size_t (nsums) * blocks);
  computeSegments<<<blocks, threadsPerBlock, CUDAHELPERS::blockReduceMemory<nsums, double> (threadsPerBlock), stream>>> (
    segments, der, partials.data());
  CUDAHELPERS::cudaCheck (cudaGetLastError(), "computeSegments");
  double *out = sums.resize (nsums);
  CUDAHELPERS::reducePartials<double><<<nsums, CUDAHELPERS::reducePartialsThreads, 0, stream>>> (partials.data(), blocks, out);
  CUDAHELPERS::cudaCheck (cudaGetLastError(), "reducePartials");
  derivatives.download (0, derivatives.size(), stream);
  sums.download (0, nsums, stream);
}

void Workspace::finish (double &value, std::vector<double> &result) {
  wait();
  value = sums.data()[0];
  result.resize (derivatives.size() + 9);
  derivatives.copyTo (result.data(), 0, derivatives.size());
  sums.copyTo (result.data() + derivatives.size(), 1, 9);
}

class CudaSecondaryStructure :
  public SecondaryStructureBackend {
  const int gpu;
/// Created by the first call to start
  std::unique_ptr<Workspace> workspace;
/// Calls f with the GPU of the action as the current one. After an error nothing is kept: the next call to start creates everything
/// again (the destructor waits for the queued work)
  template<class F>
  void run(F&& f) {
    CUDAHELPERS::deviceGuard guard;
    try {
      // if it fails the queued work must be waited for too
      guard.enter(gpu);
      f();
    } catch(...) {
      workspace.reset();
      throw;
    }
  }
public:
  explicit CudaSecondaryStructure(const Action& action):
    gpu(CUDAHELPERS::chooseGPU(action)) {
    if(gpu<0) {
      plumed_merror("no GPU available");
    }
  }
  void start(const SecondaryStructureSegments& segments,const std::vector<Vector>& positions,const Pbc* pbc) override {
    run([&]() {
      if(!workspace) {
        workspace=std::make_unique<Workspace>(gpu);
        workspace->copySegments(segments,positions.size());
      }
      workspace->start(positions,pbc);
    });
  }
  void finish(double& value,std::vector<double>& derivatives) override {
    plumed_assert(workspace);
    run([&]() {
      workspace->finish(value,derivatives);
    });
  }
  void cancel() override {
    run([&]() {
      workspace->wait();
    });
  }
};

GpuBackendRegistration<SecondaryStructureBackend,CudaSecondaryStructure> registration("CUDA");

}

}
}
