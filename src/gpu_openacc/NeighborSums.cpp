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
The sums over the neighbours of COORDINATIONNUMBER, Q1,...,Q6 and FCCUBIC with USEGPU GPU_BACKEND=OPENACC
(symfunc/NeighborSumsBackend.h). The coordination numbers of Q1,...,Q6, their denominators, are computed in the same
pass.

The kernels are the functions of the CPU (symfunc/NeighborSums.h): only the positions and the cells
go to the GPU, and only the sums and the forces on the atoms come back. One GPU thread per row; with
few rows (no cells) the columns are split in blocks between the GPU threads, and the results of the
blocks of a row are summed in order by a second kernel. The link cells are built on the CPU
(LinkCells) and searched on the GPU (LinkCellsView, forEachNeighbor). With GROUP the force on each
atom is gathered from its own neighbours (no atomics); with GROUPA/GROUPB the forces on the columns
are added with atomics.
*/
#include "symfunc/NeighborSumsBackend.h"
#include "tools/OpenACC.h"

#include "ACCDevice.h"
#include "ACCParallelTaskManager.h"

#include <algorithm>
#include <cstddef>
#include <memory>
#include <vector>

namespace PLMD {
namespace openacc {

namespace {

/// The device copies of the input and of the results, kept between steps
struct NeighborSumsWorkspace {
  OpenACC::memoryManager<double> positions;
  OpenACC::memoryManager<unsigned> cellStarts;
  OpenACC::memoryManager<unsigned> cellTots;
  OpenACC::memoryManager<unsigned> cellLists;
  OpenACC::memoryManager<double> cellPositions;
  AccCachedBuffer<Pbc> pbc;
  OpenACC::memoryManager<double> sums;
  OpenACC::memoryManager<double> forcesOnSums;
  OpenACC::memoryManager<double> forces;
  /// the forces on the atoms of the rows from each part of the search
  OpenACC::memoryManager<double> rowForces;
};

/// The forces on the columns (without GROUP), added with atomics
struct NeighborSumsAtomicColumns {
  double* forces;
  std::size_t colstart;
#pragma acc routine seq
  void add( const unsigned c, const double g0, const double g1, const double g2 ) {
    const std::size_t j=3*(colstart+c);
#pragma acc atomic update
    forces[j] += g0;
#pragma acc atomic update
    forces[j+1] += g1;
#pragma acc atomic update
    forces[j+2] += g2;
  }
};

class NeighborSumsACC :
  public symfunc::NeighborSumsBackend {
  // the pairs of LOCAL_Q1,...,LOCAL_Q6 are not here
  using symfunc::NeighborSumsBackend::calculate;
  using symfunc::NeighborSumsBackend::apply;
  const Action& action;
  ACC::Device device;
  std::unique_ptr<NeighborSumsWorkspace> ws;
  /// the geometry of this step on the device
  symfunc::NeighborSumsGeometry toDevice( const symfunc::NeighborSumsInput& in );
  template <class PF>
  void computeSums( const symfunc::NeighborSumsInput& in, const PF& pairs, double* sums );
  template <class PF>
  void computeForces( const symfunc::NeighborSumsInput& in, const PF& pairs, const std::vector<double>& forcesOnSums, std::vector<double>& outforces );
public:
  explicit NeighborSumsACC( Action& a ):
    action(a),
    ws(std::make_unique<NeighborSumsWorkspace>()) {
  }
  ~NeighborSumsACC() override {
    // the device memory is freed on its GPU
    ACC::DeviceScope scope(device.id());
    ws.reset();
  }
  NeighborSumsACC( const NeighborSumsACC& )=delete;
  NeighborSumsACC& operator=( const NeighborSumsACC& )=delete;
  void calculate( const symfunc::NeighborSumsInput& in, const symfunc::ContactPairs& pairs, double* sums ) override {
    computeSums( in, pairs, sums );
  }
  void calculate( const symfunc::NeighborSumsInput& in, const symfunc::MomentPairs& pairs, double* sums ) override {
    computeSums( in, pairs, sums );
  }
  void calculate( const symfunc::NeighborSumsInput& in, const symfunc::SphericalHarmonicPairs& pairs, double* sums ) override {
    computeSums( in, pairs, sums );
  }
  void calculate( const symfunc::NeighborSumsInput& in, const symfunc::FccubicPairs& pairs, double* sums ) override {
    computeSums( in, pairs, sums );
  }
  void apply( const symfunc::NeighborSumsInput& in, const symfunc::ContactPairs& pairs, const symfunc::NeighborSumsGeometry*,
              const std::vector<double>& forcesOnSums, std::vector<double>& forces ) override {
    computeForces( in, pairs, forcesOnSums, forces );
  }
  void apply( const symfunc::NeighborSumsInput& in, const symfunc::MomentPairs& pairs, const symfunc::NeighborSumsGeometry*,
              const std::vector<double>& forcesOnSums, std::vector<double>& forces ) override {
    computeForces( in, pairs, forcesOnSums, forces );
  }
  void apply( const symfunc::NeighborSumsInput& in, const symfunc::SphericalHarmonicPairs& pairs, const symfunc::NeighborSumsGeometry*,
              const std::vector<double>& forcesOnSums, std::vector<double>& forces ) override {
    computeForces( in, pairs, forcesOnSums, forces );
  }
  void apply( const symfunc::NeighborSumsInput& in, const symfunc::FccubicPairs& pairs, const symfunc::NeighborSumsGeometry*,
              const std::vector<double>& forcesOnSums, std::vector<double>& forces ) override {
    computeForces( in, pairs, forcesOnSums, forces );
  }
};

symfunc::NeighborSumsGeometry NeighborSumsACC::toDevice( const symfunc::NeighborSumsInput& in ) {
  NeighborSumsWorkspace& w=*ws;
  w.positions.resize( 3*in.natoms );
  w.positions.copyToDeviceAsync( in.geometry.positions, accQueue );
  symfunc::NeighborSumsGeometry g = in.geometry;
  g.positions = w.positions.devicePtr();
  g.pbc = w.pbc.update( in.geometry.pbc, 1 );
  if( g.usecells ) {
    const LinkCellsView& v = in.geometry.cells;
    w.cellStarts.resize( v.ncellstot );
    w.cellStarts.copyToDeviceAsync( v.starts, accQueue );
    w.cellTots.resize( v.ncellstot );
    w.cellTots.copyToDeviceAsync( v.tots, accQueue );
    w.cellLists.resize( v.natoms );
    w.cellLists.copyToDeviceAsync( v.lists, accQueue );
    w.cellPositions.resize( 3*v.natoms );
    w.cellPositions.copyToDeviceAsync( &v.positions[0][0], accQueue );
    g.cells.starts = w.cellStarts.devicePtr();
    g.cells.tots = w.cellTots.devicePtr();
    g.cells.lists = w.cellLists.devicePtr();
    g.cells.positions = reinterpret_cast<const Vector*>( w.cellPositions.devicePtr() );
  }
  return g;
}

template <class PF>
void NeighborSumsACC::computeSums( const symfunc::NeighborSumsInput& in, const PF& pairs, double* sums ) {
  ACC::DeviceScope scope( device.resolve(action) );
  const unsigned ncomp = pairs.ncomponents;
  NeighborSumsWorkspace& w=*ws;
  // the positions and the cells are also used by the backward pass of this step
  const symfunc::NeighborSumsGeometry g = toDevice( in );
  const std::size_t first=in.first, count=in.count;
  // one GPU thread for each row and part of its search (row-major: the threads of a row are
  // next to each other), then the sums of the parts of each row in order
  const unsigned S=in.slices, s0=in.firstSlice, ns=in.endSlice-in.firstSlice;
  const std::size_t ntasks=count*ns;
  w.sums.resize( ntasks*ncomp + count*ncomp );
  double* parts = w.sums.devicePtr();
  double* out = parts + ntasks*ncomp;
  // a local copy on the device for the kernel (as the task manager does with the action data)
  PF data = pairs;
  auto data_acc = OpenACC::fromToDataHelper( data );
#pragma acc parallel loop gang vector async(accQueue) present(data) \
                    firstprivate(g, ncomp, first, ntasks, ns, s0, S) deviceptr(parts) default(none)
  for(std::size_t t=0; t<ntasks; ++t) {
    symfunc::neighborSumsRow( data, g, first+t/ns, parts+t*ncomp, s0+t%ns, S );
  }
#pragma acc parallel loop gang vector async(accQueue) \
                    firstprivate(ncomp, count, ns) deviceptr(parts, out) default(none)
  for(std::size_t e=0; e<count*ncomp; ++e) {
    const std::size_t rr=e/ncomp, k=e%ncomp;
    double v=0.0;
    for(unsigned s=0; s<ns; ++s) {
      v += parts[(rr*ns+s)*ncomp+k];
    }
    out[e]=v;
  }
  acc_memcpy_from_device_async( sums, out, count*ncomp*sizeof(double), accQueue );
  acc_wait(accQueue);
}

template <class PF>
void NeighborSumsACC::computeForces( const symfunc::NeighborSumsInput& in, const PF& pairs, const std::vector<double>& forcesOnSums, std::vector<double>& outforces ) {
  ACC::DeviceScope scope( device.resolve(action) );
  const unsigned ncomp = pairs.ncomponents;
  const std::size_t natoms = in.natoms;
  NeighborSumsWorkspace& w=*ws;
  // the positions and the cells are those of the forward pass of this step
  symfunc::NeighborSumsGeometry g = in.geometry;
  g.positions = w.positions.devicePtr();
  g.pbc = w.pbc.update( in.geometry.pbc, 1 );
  if( g.usecells ) {
    g.cells.starts = w.cellStarts.devicePtr();
    g.cells.tots = w.cellTots.devicePtr();
    g.cells.lists = w.cellLists.devicePtr();
    g.cells.positions = reinterpret_cast<const Vector*>( w.cellPositions.devicePtr() );
  }
  // the forces on the sums of all the rows (with GROUP those of the neighbours are needed too)
  w.forcesOnSums.resize( in.nrows*ncomp );
  w.forcesOnSums.copyToDeviceAsync( forcesOnSums.data(), accQueue );
  w.forces.resize( 3*natoms );
  accZeroAsync( w.forces.devicePtr(), 3*natoms );
  const double* G = w.forcesOnSums.devicePtr();
  double* forces = w.forces.devicePtr();
  const std::size_t first=in.first, count=in.count, rowstart=in.geometry.rowstart;
  const unsigned S=in.slices, s0=in.firstSlice, ns=in.endSlice-in.firstSlice;
  const std::size_t ntasks=count*ns;
  w.rowForces.resize( 3*ntasks );
  double* rowForces = w.rowForces.devicePtr();
  NeighborSumsAtomicColumns cols{forces,in.geometry.colstart};
  double v0=0, v1=0, v2=0, v3=0, v4=0, v5=0, v6=0, v7=0, v8=0;
  PF data = pairs;
  auto data_acc = OpenACC::fromToDataHelper( data );
  // one GPU thread for each row and part of its search; the forces on the columns with atomics
#pragma acc parallel loop gang vector async(accQueue) present(data) \
                    firstprivate(g, cols, first, ntasks, ns, s0, S) deviceptr(G, rowForces) \
                    reduction(+:v0,v1,v2,v3,v4,v5,v6,v7,v8) default(none)
  for(std::size_t t=0; t<ntasks; ++t) {
    double vir[9]= {0,0,0,0,0,0,0,0,0};
    const Vector fr = symfunc::neighborForcesRow( data, g, G, first+t/ns, cols, vir, s0+t%ns, S );
    rowForces[3*t] = fr[0];
    rowForces[3*t+1] = fr[1];
    rowForces[3*t+2] = fr[2];
    v0 += vir[0];
    v1 += vir[1];
    v2 += vir[2];
    v3 += vir[3];
    v4 += vir[4];
    v5 += vir[5];
    v6 += vir[6];
    v7 += vir[7];
    v8 += vir[8];
  }
  // the forces on the atoms of the rows, summed over the parts in order (each row is a
  // different atom, and the columns are other atoms)
#pragma acc parallel loop gang vector async(accQueue) \
                    firstprivate(first, count, rowstart, ns) deviceptr(rowForces, forces) default(none)
  for(std::size_t e=0; e<3*count; ++e) {
    const std::size_t rr=e/3, k=e%3;
    double f=0.0;
    for(unsigned s=0; s<ns; ++s) {
      f += rowForces[3*(rr*ns+s)+k];
    }
    forces[3*(rowstart+first+rr)+k] += f;
  }
  w.forces.copyFromDeviceAsync( outforces.data(), accQueue );
  acc_wait(accQueue);
  const double vir[9]= {v0,v1,v2,v3,v4,v5,v6,v7,v8};
  std::copy( vir, vir+9, outforces.begin()+3*natoms );
}

GpuBackendRegistration<symfunc::NeighborSumsBackend,NeighborSumsACC> registration("OPENACC");

}

} // namespace openacc
} // namespace PLMD
