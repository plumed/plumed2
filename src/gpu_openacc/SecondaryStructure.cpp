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
#include "secondarystructure/SecondaryStructureBackend.h"
#include "secondarystructure/SecondaryStructureCount.h"
#include "tools/OpenACC.h"
#include "ACCDevice.h"
#include "ACCParallelTaskManager.h"

#include <openacc.h>

#include <algorithm>
#include <array>
#include <memory>
#include <vector>

namespace PLMD {
namespace secondarystructure {

namespace {
/// For each segment, the value of the switching function and its contribution to the virial
constexpr std::size_t segmentColumns=10;

/// The number of segments of ALPHARMSD, ANTIBETARMSD and PARABETARMSD with USEGPU GPU_BACKEND=OPENACC. A step is done in these kernels:
/// - for the sheets, the list of the pairs of strands within STRANDS_CUTOFF and whose switching function is not zero for
///   certain (one thread per pair, see sscount::segmentActive; the radii of the strands are computed first);
/// - one thread per segment of that list (or per segment, for the helices): the segment is built
///   and its distance from the references and the switching function are computed with the same
///   functions as on the CPU (sscount::segmentPositions and sscount::segmentSwitch); the derivatives
///   are added to the atoms with atomics, the value and the virial are written for the next kernel;
/// - the sum of the values and of the virial.
/// The pairs, the reference distances and the switching function are copied to the GPU once.
/// The order of the sums is not fixed, so results are reproducible only up to rounding.
class SecondaryStructureACC :
  public SecondaryStructureBackend {
  const Action& action;
  ACC::Device device;
  /// the device memory, that must be freed on its GPU
  struct Buffers {
    /// a copy of the reference distances, present on the device
    std::unique_ptr<SecondaryStructureDRMSDInput<double> > drmsd;
    /// the first atom of the two strands of each pair
    OpenACC::memoryManager<unsigned> pairs;
    OpenACC::memoryManager<double> positions;
    AccCachedBuffer<Pbc> pbc;
    AccCachedBuffer<SwitchingFunctionAccelerable> switchingFunction;
    /// the first atom of each strand and the radii of the strands, if the pairs are skipped with skipDistance
    OpenACC::memoryManager<unsigned> strands;
    OpenACC::memoryManager<double> radius;
    /// the pairs that are computed (within STRANDS_CUTOFF and skipDistance), and their number
    OpenACC::memoryManager<unsigned> active;
    OpenACC::memoryManager<unsigned> count;
    /// segmentColumns values per segment: column c of segment e is at c*nactive+e
    OpenACC::memoryManager<double> segments;
    OpenACC::memoryManager<double> derivatives;
    OpenACC::memoryManager<double> sums;
  };
  std::unique_ptr<Buffers> buf_;
  std::vector<double> sums_;
  /// The state of the step, between the functions below: the number of atoms, that of the segments that are computed
  /// (read from the GPU in count_ with a list), the segments and the device pointers
  std::size_t natoms_=0;
  std::size_t nactive_=0;
  bool uselist_=false;
  unsigned count_=0;
  const SecondaryStructureSegments* segments_=nullptr;
  const Pbc* dpbc_=nullptr;
  const SwitchingFunctionAccelerable* dsw_=nullptr;
  /// The copies that are done once
  void copySegments( const SecondaryStructureSegments& in );
  /// Queues the kernel of the segments and the sums (the results are downloaded in finish():
  /// a download into pageable host memory returns only when it is done, so in start() it
  /// would wait for the GPU)
  void enqueueSegments();
public:
  explicit SecondaryStructureACC( Action& a ):
    action(a),
    buf_(std::make_unique<Buffers>()) {
  }
  ~SecondaryStructureACC() override {
    // the device memory is freed here, on its GPU
    ACC::DeviceScope scope(device.id());
    if( buf_->drmsd ) {
      buf_->drmsd->removeFromACCDevice();
    }
    buf_.reset();
  }
  SecondaryStructureACC( const SecondaryStructureACC& )=delete;
  SecondaryStructureACC& operator=( const SecondaryStructureACC& )=delete;
  void start( const SecondaryStructureSegments& in, const std::vector<Vector>& positions, const Pbc* pbc ) override;
  void finish( double& value, std::vector<double>& derivatives ) override;
  void cancel() override;
};

GpuBackendRegistration<SecondaryStructureBackend,SecondaryStructureACC> registration("OPENACC");

void SecondaryStructureACC::copySegments( const SecondaryStructureSegments& in ) {
  auto& b=*buf_;
  b.drmsd=std::make_unique<SecondaryStructureDRMSDInput<double> >( in.drmsd );
  b.drmsd->toACCDevice();
  std::vector<unsigned> flat;
  for(const auto& p : in.pairs) {
    flat.push_back( p.first );
    flat.push_back( p.second );
  }
  b.pairs.resize( flat.size() );
  b.pairs.copyToDevice( flat.data() );
  b.active.resize( in.size() );
  b.count.resize( 1 );
  b.sums.resize( segmentColumns );
  if( in.skipDistance>=0 ) {
    b.strands.resize( in.strands.size() );
    b.strands.copyToDevice( in.strands.data() );
    b.radius.resize( natoms_ );
  }
}

void SecondaryStructureACC::start( const SecondaryStructureSegments& in, const std::vector<Vector>& positions, const Pbc* pbc ) {
  segments_=&in;
  natoms_=positions.size();
  nactive_=0;
  const std::size_t natoms=natoms_;
  const std::size_t nmine=in.size();
  const std::size_t rank=in.first;
  const std::size_t stride=in.stride;
  ACC::DeviceScope scope(device.resolve(action));
  auto& b=*buf_;
  if( !b.drmsd ) {
    copySegments( in );
  }
  const unsigned* dpairs=b.pairs.devicePtr();
  b.positions.resize( 3*natoms );
  b.positions.copyToDeviceAsync( &positions[0][0], accQueue );
  const double* dx=b.positions.devicePtr();
  const Pbc* dpbc = dpbc_ = pbc ? b.pbc.update( pbc, 1 ) : nullptr;
  dsw_=b.switchingFunction.update( &in.switchingFunction, 1 );
  unsigned* dactive=b.active.devicePtr();

  // the radii of the strands, to skip the pairs whose switching function is zero
  const double* drad=nullptr;
  if( in.skipDistance>=0 ) {
    const unsigned* dstrands=b.strands.devicePtr();
    double* dradius=b.radius.devicePtr();
    const std::size_t nstrands=in.strands.size();
#pragma acc parallel loop gang vector async(accQueue) \
                   firstprivate(nstrands) \
                      deviceptr(dx, dpbc, dstrands, dradius) \
                        default(none)
    for(std::size_t i=0; i<nstrands; ++i) {
      dradius[dstrands[i]]=sscount::strandRadius( dx, dstrands[i], dpbc );
    }
    drad=dradius;
  }

  // the list of the pairs that are computed
  uselist_ = in.cutoff>0 || drad;
  if( uselist_ ) {
    unsigned* dcount=b.count.devicePtr();
    accZeroAsync( dcount, 1 );
    const double cutoff=in.cutoff;
    const double skip=in.skipDistance;
#pragma acc parallel loop gang vector async(accQueue) \
                   firstprivate(nmine, rank, stride, cutoff, skip) \
                      deviceptr(dx, dpairs, dpbc, drad, dactive, dcount) \
                        default(none)
    for(std::size_t k=0; k<nmine; ++k) {
      const std::size_t p=rank+k*stride;
      if( sscount::segmentActive( dx, dpairs[2*p], dpairs[2*p+1], dpbc, cutoff, drad, skip ) ) {
        unsigned slot;
#pragma acc atomic capture
        slot=(*dcount)++;
        dactive[slot]=p;
      }
    }
    // the number of pairs in the list is needed to go on: finish() reads it
  } else {
    nactive_=nmine;
    enqueueSegments();
  }
}

void SecondaryStructureACC::enqueueSegments() {
  const std::size_t nactive=nactive_;
  if( nactive==0 ) {
    return;
  }
  auto& b=*buf_;
  const std::size_t natoms=natoms_;
  const std::size_t rank=segments_->first;
  const std::size_t stride=segments_->stride;
  const bool uselist=uselist_;
  const SecondaryStructureDRMSDInput<double>* dd=b.drmsd.get();
  const unsigned* dpairs=b.pairs.devicePtr();
  const double* dx=b.positions.devicePtr();
  const Pbc* dpbc=dpbc_;
  const SwitchingFunctionAccelerable* dsw=dsw_;
  unsigned* dactive=b.active.devicePtr();
  const std::size_t ncols=segmentColumns;
  b.segments.resize( ncols*nactive );
  double* dseg=b.segments.devicePtr();
  b.derivatives.resize( 3*natoms );
  double* dder=b.derivatives.devicePtr();
  accZeroAsync( dder, 3*natoms );
  const unsigned nstr=segments_->nstructures;
  const bool alignStrands=segments_->alignStrands;
  const unsigned nsegatoms=maxAtomsInSegment;
  const unsigned nstrand=sscount::strandAtoms;
  const unsigned nder=sscount::segmentDerivatives;
  // one thread per segment, with all the inner loops sequential
#pragma acc parallel loop gang vector async(accQueue) present(dd[0:1]) \
                 firstprivate(nactive, uselist, rank, stride, alignStrands, \
                              nstr, nsegatoms, nstrand, nder) \
                    deviceptr(dx, dpairs, dpbc, dsw, dactive, dseg, dder) \
                      default(none)
  for(std::size_t e=0; e<nactive; ++e) {
    // the arrays are declared first in the body of the loop, before its inner loops:
    // otherwise, with default(none), nvc++ asks for a data clause for them
    std::array<Vector,maxAtomsInSegment> pos;
    std::array<double,2*sscount::segmentDerivatives> der;
    unsigned best=0;
    double g=0.0;
    const std::size_t p = uselist ? dactive[e] : rank+e*stride;
    const unsigned s1=dpairs[2*p], s2=dpairs[2*p+1];
    sscount::segmentPositions( dx, s1, s2, dpbc, alignStrands, pos );
    dseg[e]=sscount::segmentSwitch( *dd, nstr, *dsw, pos, der, best, g );
    // with g zero the derivatives were not computed
    const double* d=der.data()+best*nder;
#pragma acc loop seq
    for(unsigned j=0; j<9; ++j) {
      dseg[(j+1)*nactive+e] = (g!=0.0) ? g*d[3*nsegatoms+j] : 0.0;
    }
    if( g!=0.0 ) {
#pragma acc loop seq
      for(unsigned k=0; k<nsegatoms; ++k) {
        const unsigned a = (k<nstrand) ? s1+k : s2+k-nstrand;
#pragma acc loop seq
        for(unsigned j=0; j<3; ++j) {
          const double c=g*d[3*k+j];
#pragma acc atomic update
          dder[3*a+j] += c;
        }
      }
    }
  }

  // the sums of the values and of the virial: one gang per column
  double* dsums=b.sums.devicePtr();
#pragma acc parallel loop gang async(accQueue) \
                 firstprivate(ncols, nactive) \
                    deviceptr(dseg, dsums) \
                      default(none)
  for(std::size_t c=0; c<ncols; ++c) {
    double t=0.0;
#pragma acc loop vector reduction(+:t)
    for(std::size_t e=0; e<nactive; ++e) {
      t+=dseg[c*nactive+e];
    }
    dsums[c]=t;
  }
}

void SecondaryStructureACC::cancel() {
  // the queued work reads the positions
  ACC::DeviceScope scope(device.id());
  acc_wait( accQueue );
}

void SecondaryStructureACC::finish( double& value, std::vector<double>& derivatives ) {
  value=0.0;
  derivatives.assign( 3*natoms_+9, 0.0 );
  ACC::DeviceScope scope(device.id());
  auto& b=*buf_;
  if( uselist_ ) {
    b.count.copyFromDeviceAsync( &count_, accQueue );
    acc_wait( accQueue );
    nactive_=count_;
    enqueueSegments();
  }
  if( nactive_>0 ) {
    sums_.resize( segmentColumns );
    b.sums.copyFromDeviceAsync( sums_.data(), accQueue );
    b.derivatives.copyFromDeviceAsync( derivatives.data(), accQueue );
    acc_wait( accQueue );
    value=sums_[0];
    std::copy( sums_.begin()+1, sums_.end(), derivatives.begin()+3*natoms_ );
  }
}

}

}
}
