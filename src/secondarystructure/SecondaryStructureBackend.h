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
#ifndef __PLUMED_secondarystructure_SecondaryStructureBackend_h
#define __PLUMED_secondarystructure_SecondaryStructureBackend_h

// PLUMED_HEADER_ONLY

#include "SecondaryStructureDRMSD.h"
#include "core/GpuBackend.h"
#include "tools/SwitchingFunction.h"
#include "tools/Vector.h"

#include <cstddef>
#include <utility>
#include <vector>

namespace PLMD {

class Pbc;

namespace secondarystructure {

/// The segments of ALPHARMSD, ANTIBETARMSD or PARABETARMSD, and what is needed to compute them (see SecondaryStructureCount.h).
/// They do not change during the calculation
struct SecondaryStructureSegments {
/// The first atoms of the two strands of the segments
  std::vector<std::pair<unsigned,unsigned> > pairs;
/// The segments of this process: first, first+stride, ...
  unsigned first=0;
  unsigned stride=1;
/// The reference structures, and the switching function of the distance from the closest one
  SecondaryStructureDRMSDInput<double> drmsd;
  unsigned nstructures=0;
  SwitchingFunctionAccelerable switchingFunction;
/// The strands are made whole separately and then aligned (see sscount::segmentPositions)
  bool alignStrands=false;
/// The segments that are not computed (see sscount::segmentActive): cutoff is not positive and skipDistance is negative if they are not used
  double cutoff=-1.0;
  double skipDistance=-1.0;
/// The first atom of each strand, with skipDistance
  std::vector<unsigned> strands;

/// The number of segments of this process
  std::size_t size() const {
    return first<pairs.size() ? (pairs.size()-1-first)/stride+1 : 0;
  }
};

/// Interface of the GPU implementations of the number of segments computed by ALPHARMSD, ANTIBETARMSD and PARABETARMSD with TYPE=DRMSD
/// (see core/GpuBackend.h): they run the functions of SecondaryStructureCount.h.
/// It is used only by the processes that have segments. After an exception the next call is start()
class SecondaryStructureBackend :
  public GpuBackend {
public:
  static constexpr const char* actions="ALPHARMSD, ANTIBETARMSD and PARABETARMSD";
  static constexpr const char* backends="OPENACC CUDA";
/// Queues the calculation, without waiting for it (see Action::launch()). The segments are the same at all the calls.
/// pbc is a null pointer with NOPBC. The positions must not change until finish() or cancel()
  virtual void start(const SecondaryStructureSegments&,const std::vector<Vector>& positions,const Pbc* pbc) = 0;
/// Waits for the calculation queued by start(). It sets the sum over the segments of this process and its derivatives, with respect to
/// the positions and then to the box (3*natoms+9 elements)
  virtual void finish(double& value,std::vector<double>& derivatives) = 0;
/// Waits for the calculation queued by start(), whose results are not needed: also its errors are ignored
  virtual void cancel() = 0;
};

}
}

#endif
