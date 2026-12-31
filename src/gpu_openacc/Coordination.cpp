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
The sum over the pairs of COORDINATION, DHENERGY, LENNARD_JONES and GHBFIX with USEGPU (colvar/CoordinationBackend.h).

The interactions are those of the CPU (colvar/CoordinationPairs.h). Each GPU thread takes an atom and visits its partners,
the atoms of the other group within the cutoff, and computes the value and the derivatives of that atom: no atomics are needed,
but each pair is computed twice, once from each of its atoms. With two groups the value and the virial are
those of the atoms of the first group; with a single group they are half of the sum over all the atoms.

The candidates are found as in NeighborSums.cpp: with link cells, built on the CPU and searched on the GPU, or they are all
the atoms of the other group if there is no cutoff, the box is too small for the cells or a group has few atoms. In the latter
case the candidates of an atom are split between more threads (slices), if there are not enough atoms for the GPU.

The distance of each pair is then computed as on the CPU: from the positions, and from the first atom of the pair to the second. So
the two atoms of a pair get opposite forces also when two periodic images are at the same distance (half of the box), and
the cutoff is applied to the same distance as on the CPU. The cells use a slightly larger cutoff, because
they wrap the positions of the atoms, which changes the last digits of the distances.
*/
#include "colvar/CoordinationBackend.h"
#include "tools/LinkCells.h"
#include "tools/LinkCellsView.h"
#include "tools/OpenACC.h"
#include "tools/Pbc.h"

#include "ACCDevice.h"
#include "ACCParallelTaskManager.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <memory>
#include <type_traits>
#include <vector>

namespace PLMD {
namespace colvar {

namespace {

/// The groups with at most this number of atoms are searched without cells: building the cells on the CPU and uploading
/// them costs more than all the distances (measured for NeighborSumsACC, see fewRows)
constexpr std::size_t fewAtoms=512;

/// The first atom of a pair is that of the first group or, with a single group, that with the lower index
enum class PairOrder {targetFirst,partnerFirst,lowerFirst};

/// Where the atoms and their candidates are, on the GPU
struct Geometry {
  /// 3 for each atom of the action
  const double* positions=nullptr;
  const Pbc* pbc=nullptr;
  double cutoff2=0.0;
  /// The absolute index of each atom, or a null pointer if the same atom cannot be in a pair twice
  const unsigned* absoluteIndexes=nullptr;
  /// The candidates are the atoms start..start+n-1
  std::size_t start=0;
  std::size_t n=0;
  /// They are in the cells, or they are all visited
  bool useCells=false;
  LinkCellsView cells;
  Vector position(const std::size_t i) const {
    return Vector(positions[3*i],positions[3*i+1],positions[3*i+2]);
  }
};

/// Adds the pairs of an atom (target) with its candidates
template<class Pair>
struct AddPairs {
  const Pair& pair;
  const Geometry& g;
  unsigned target;
  PairOrder order;
  double value=0.0;
  double derivative[3]= {0.0,0.0,0.0};
  /// xx, xy, xz, yy, yz, zz: the virial is symmetric
  double virial[6]= {0.0,0.0,0.0,0.0,0.0,0.0};
  AddPairs(const Pair& pair,const Geometry& g,const unsigned target,const PairOrder order):
    pair(pair),
    g(g),
    target(target),
    order(order) {
  }
  inline void add(const unsigned partner) {
    if(partner==target || (g.absoluteIndexes && g.absoluteIndexes[target]==g.absoluteIndexes[partner])) {
      return;
    }
    const bool targetFirst=order==PairOrder::targetFirst || (order==PairOrder::lowerFirst && target<partner);
    const unsigned first=targetFirst ? target : partner;
    const unsigned second=targetFirst ? partner : target;
    const Vector d=g.pbc->distance(g.position(first),g.position(second));
    const double d2=d.modulo2();
    if(d2>g.cutoff2) {
      return;
    }
    double dfunc=0.0;
    value+=pair.compute(d2,first,second,dfunc);
    const double dx=dfunc*d[0];
    const double dy=dfunc*d[1];
    const double dz=dfunc*d[2];
    const double sign=targetFirst ? -1.0 : 1.0;
    derivative[0]+=sign*dx;
    derivative[1]+=sign*dy;
    derivative[2]+=sign*dz;
    virial[0]-=dx*d[0];
    virial[1]-=dx*d[1];
    virial[2]-=dx*d[2];
    virial[3]-=dy*d[1];
    virial[4]-=dy*d[2];
    virial[5]-=dz*d[2];
  }
  /// For forEachNeighbor: c is the index in the cells, whose distances are used only for the search
  inline void operator()(const unsigned c,const Vector&,const double) {
    add(static_cast<unsigned>(g.start)+c);
  }
};

/// The value and the virial of the pairs visited by the threads of a kernel
struct Totals {
  double value=0.0;
  double virial[6]= {0.0,0.0,0.0,0.0,0.0,0.0};
};

/// A copy on the GPU of the cells of a group
struct CellBuffers {
  OpenACC::memoryManager<unsigned> starts;
  OpenACC::memoryManager<unsigned> tots;
  OpenACC::memoryManager<unsigned> lists;
  OpenACC::memoryManager<double> positions;
  LinkCellsView update(const LinkCellsView& host) {
    LinkCellsView v=host;
    starts.resize(v.ncellstot);
    starts.copyToDeviceAsync(v.starts,accQueue);
    tots.resize(v.ncellstot);
    tots.copyToDeviceAsync(v.tots,accQueue);
    lists.resize(v.natoms);
    lists.copyToDeviceAsync(v.lists,accQueue);
    positions.resize(3*v.natoms);
    positions.copyToDeviceAsync(&v.positions[0][0],accQueue);
    v.starts=starts.devicePtr();
    v.tots=tots.devicePtr();
    v.lists=lists.devicePtr();
    v.positions=reinterpret_cast<const Vector*>(positions.devicePtr());
    return v;
  }
};

/// The device memory, kept between steps
struct Workspace {
  OpenACC::memoryManager<double> positions;
  AccCachedBuffer<Pbc> pbc;
  AccCachedBuffer<unsigned> absoluteIndexes;
  CellBuffers cellsA;
  CellBuffers cellsB;
  /// the derivatives of each atom, and those of each slice
  OpenACC::memoryManager<double> derivatives;
  OpenACC::memoryManager<double> slices;
  /// the arrays of the interaction, uploaded only when they change
  std::vector<AccCachedBuffer<double>> doubles;
  std::vector<AccCachedBuffer<unsigned>> unsigneds;
};

/// The atoms targetStart..targetStart+ntargets-1 with their candidates
template<class Pair>
Totals addGroup(const Pair& interaction,const Geometry& geometry,const std::size_t targetStart,const std::size_t ntargets,const PairOrder order,
                const unsigned nslices,double* const slices,double* const derivatives) {
  double value=0.0,vxx=0.0,vxy=0.0,vxz=0.0,vyy=0.0,vyz=0.0,vzz=0.0;
  const std::size_t ntasks=ntargets*nslices;
  // copies for the kernel
  const Pair pair=interaction;
  const Geometry g=geometry;
  double* const out=nslices>1 ? slices : derivatives+3*targetStart;
#pragma acc parallel loop gang vector async(accQueue) deviceptr(out) \
  firstprivate(pair,g,targetStart,order,nslices,ntasks) reduction(+:value,vxx,vxy,vxz,vyy,vyz,vzz) default(none)
  for(std::size_t t=0; t<ntasks; ++t) {
    // the slices of an atom are next to each other
    const std::size_t i=targetStart+t/nslices;
    const unsigned slice=t%nslices;
    AddPairs<Pair> add(pair,g,static_cast<unsigned>(i),order);
    if(g.useCells) {
      forEachNeighbor(g.cells,g.position(i),std::numeric_limits<unsigned>::max(),add);
    } else {
      const std::size_t end=g.start+((slice+1)*g.n)/nslices;
#pragma acc loop seq
      for(std::size_t j=g.start+(slice*g.n)/nslices; j<end; ++j) {
        add.add(static_cast<unsigned>(j));
      }
    }
    out[3*t]=add.derivative[0];
    out[3*t+1]=add.derivative[1];
    out[3*t+2]=add.derivative[2];
    value+=add.value;
    vxx+=add.virial[0];
    vxy+=add.virial[1];
    vxz+=add.virial[2];
    vyy+=add.virial[3];
    vyz+=add.virial[4];
    vzz+=add.virial[5];
  }
  if(nslices>1) {
    double* const sum=derivatives+3*targetStart;
#pragma acc parallel loop gang vector async(accQueue) deviceptr(slices,sum) firstprivate(ntargets,nslices) default(none)
    for(std::size_t e=0; e<3*ntargets; ++e) {
      double s=0.0;
#pragma acc loop seq
      for(unsigned k=0; k<nslices; ++k) {
        s+=slices[3*((e/3)*nslices+k)+e%3];
      }
      sum[e]=s;
    }
  }
  // the reductions are available on the host only after the kernel
  acc_wait(accQueue);
  return Totals{value,{vxx,vxy,vxz,vyy,vyz,vzz}};
}

/// PAIR: a thread for each pair
template<class Pair>
Totals addPairList(const Pair& interaction,const Geometry& geometry,const std::size_t npairs,double* const derivatives) {
  double value=0.0,vxx=0.0,vxy=0.0,vxz=0.0,vyy=0.0,vyz=0.0,vzz=0.0;
  // copies for the kernel
  const Pair pair=interaction;
  const Geometry g=geometry;
#pragma acc parallel loop gang vector async(accQueue) deviceptr(derivatives) \
  firstprivate(pair,g,npairs) reduction(+:value,vxx,vxy,vxz,vyy,vyz,vzz) default(none)
  for(std::size_t i=0; i<npairs; ++i) {
    const std::size_t j=npairs+i;
    AddPairs<Pair> add(pair,g,static_cast<unsigned>(i),PairOrder::targetFirst);
    add.add(static_cast<unsigned>(j));
    for(unsigned k=0; k<3; ++k) {
      derivatives[3*i+k]=add.derivative[k];
      derivatives[3*j+k]=-add.derivative[k];
    }
    value+=add.value;
    vxx+=add.virial[0];
    vxy+=add.virial[1];
    vxz+=add.virial[2];
    vyy+=add.virial[3];
    vyz+=add.virial[4];
    vzz+=add.virial[5];
  }
  acc_wait(accQueue);
  return Totals{value,{vxx,vxy,vxz,vyy,vyz,vzz}};
}

/// The number of slices for ntargets atoms with npartners possible partners each, without cells:
/// blocks of at least 32 partners, for about 131k threads (as NeighborSumsACC)
unsigned numberOfSlices(const std::size_t ntargets,const std::size_t npartners) {
  constexpr std::size_t threads=std::size_t(1)<<17;
  return std::max<std::size_t>(1,std::min(threads/std::max<std::size_t>(1,ntargets),npartners/32));
}

class OpenACCCoordination :
  public CoordinationBackend {
  const Action& action;
  ACC::Device device;
  std::unique_ptr<Workspace> ws;
/// Without periodic boundary conditions
  const Pbc noPbc;
  LinkCells cells;
  double cellsCutoff2=-1.0;
  LinkCells::CellCollection collectionA;
  LinkCells::CellCollection collectionB;
  std::vector<unsigned> indexes;
  std::vector<Vector> groupPositions;
/// The cells of the atoms start..start+n-1, on the GPU
  LinkCellsView buildCells(const CoordinationInput& in,std::size_t start,std::size_t n,LinkCells::CellCollection& collection,CellBuffers& buffers);
  template<class Pair>
  void run(const CoordinationInput& in,Pair pair,CoordinationResult& result);
public:
  explicit OpenACCCoordination(Action& action):
    action(action),
    ws(std::make_unique<Workspace>()),
    cells(action.comm) {
    // as for the neighbor sums: two cells per cutoff, so that there are fewer candidates
    cells.setSubdivision(LinkCells::maxSubdivision);
    cells.setLimitCellsByAtoms(true);
  }
  ~OpenACCCoordination() override {
    // the device memory is freed on its GPU
    ACC::DeviceScope scope(device.id());
    ws.reset();
  }
  OpenACCCoordination(const OpenACCCoordination&)=delete;
  OpenACCCoordination& operator=(const OpenACCCoordination&)=delete;
  void calculate(const CoordinationInput& in,const CoordinationPair<double>& pair,CoordinationResult& result) override {
    run(in,pair,result);
  }
  void calculate(const CoordinationInput& in,const AccelerableSwitchPair& pair,CoordinationResult& result) override {
    run(in,pair,result);
  }
  void calculate(const CoordinationInput& in,const DHEnergyPair<double>& pair,CoordinationResult& result) override {
    run(in,pair,result);
  }
  void calculate(const CoordinationInput& in,const LennardJonesPair<double>& pair,CoordinationResult& result) override {
    run(in,pair,result);
  }
  void calculate(const CoordinationInput& in,const GHBFIXPair<double>& pair,CoordinationResult& result) override {
    run(in,pair,result);
  }
};

LinkCellsView OpenACCCoordination::buildCells(const CoordinationInput& in,const std::size_t start,const std::size_t n,
    LinkCells::CellCollection& collection,CellBuffers& buffers) {
  groupPositions.assign(in.positions.begin()+start,in.positions.begin()+start+n);
  for(std::size_t i=indexes.size(); i<n; ++i) {
    indexes.push_back(i);
  }
  cells.resetCollection(collection,make_const_view(groupPositions),View<const unsigned>(indexes.data(),n),true);
  return buffers.update(cells.getView(collection,in.pbc && in.pbc->isSet()));
}

template<class Pair>
void OpenACCCoordination::run(const CoordinationInput& in,Pair pair,CoordinationResult& result) {
  const std::size_t natoms=in.positions.size();
  const std::size_t na=in.natomsA;
  const std::size_t nb=in.natomsB;
  const bool singleGroup=nb==0;
  result.value=0.0;
  result.virial.zero();
  result.derivatives.assign(natoms,Vector(0.0,0.0,0.0));
  if(na==0) {
    return;
  }
  ACC::DeviceScope scope(device.resolve(action));
  auto & w=*ws;

  // the arrays of the interaction
  std::size_t ndoubles=0;
  std::size_t nunsigneds=0;
  auto toDevice=[](auto & buffers,std::size_t& used,auto*& pointer,const std::size_t n) {
    if(used==buffers.size()) {
      buffers.emplace_back();
    }
    pointer=buffers[used++].update(pointer,n);
  };
  w.doubles.reserve(4);
  w.unsigneds.reserve(4);
  pair.forEachArray(natoms,[&](auto*& pointer,const std::size_t n) {
    if constexpr (std::is_same_v<std::decay_t<decltype(*pointer)>,double>) {
      toDevice(w.doubles,ndoubles,pointer,n);
    } else {
      toDevice(w.unsigneds,nunsigneds,pointer,n);
    }
  });

  const Pbc& pbc=in.pbc ? *in.pbc : noPbc;
  Geometry g;
  w.positions.resize(3*natoms);
  w.positions.copyToDeviceAsync(&in.positions[0][0],accQueue);
  g.positions=w.positions.devicePtr();
  g.pbc=w.pbc.update(&pbc,1);
  g.cutoff2=in.cutoff2;
  if(!in.absoluteIndexes.empty()) {
    g.absoluteIndexes=w.absoluteIndexes.update(in.absoluteIndexes.data(),natoms);
  }
  w.derivatives.resize(3*natoms);
  double* const derivatives=w.derivatives.devicePtr();

  Totals totals;
  double weight=1.0;
  if(in.pairs) {
    totals=addPairList(pair,g,na,derivatives);
  } else {
    // the cells are used only if none of the groups is small
    // with a cutoff of zero (only the atoms at the same position) there would be infinite cells
    bool useCells=in.cutoff2>0.0 && in.cutoff2<0.25*std::numeric_limits<double>::max() && (singleGroup ? na : std::min(na,nb))>fewAtoms;
    if(useCells) {
      if(in.cutoff2!=cellsCutoff2) {
        // larger than the cutoff, see the comment at the top
        cells.setCutoff(std::sqrt(in.cutoff2)*(1.0+1e-6));
        cellsCutoff2=in.cutoff2;
      }
      // the box around all the atoms, without periodic boundary conditions
      cells.setupCells(in.positions,pbc);
      // otherwise the box is too small
      useCells=cells.cellsFixImages();
    }
    g.useCells=useCells;
    auto slicesFor=[&](const std::size_t ntargets,const std::size_t npartners) {
      const unsigned n=useCells ? 1 : numberOfSlices(ntargets,npartners);
      if(n>1) {
        w.slices.resize(3*ntargets*n);
      }
      return n;
    };
    if(singleGroup) {
      if(useCells) {
        g.cells=buildCells(in,0,na,collectionA,w.cellsA);
      }
      g.start=0;
      g.n=na;
      const unsigned n=slicesFor(na,na);
      totals=addGroup(pair,g,0,na,PairOrder::lowerFirst,n,w.slices.devicePtr(),derivatives);
      weight=0.5;
    } else {
      // the atoms of the first group, that give also the value and the virial
      if(useCells) {
        g.cells=buildCells(in,na,nb,collectionB,w.cellsB);
      }
      g.start=na;
      g.n=nb;
      const unsigned nA=slicesFor(na,nb);
      totals=addGroup(pair,g,0,na,PairOrder::targetFirst,nA,w.slices.devicePtr(),derivatives);
      // the derivatives of the atoms of the second group
      if(useCells) {
        g.cells=buildCells(in,0,na,collectionA,w.cellsA);
      }
      g.start=0;
      g.n=na;
      const unsigned nB=slicesFor(nb,na);
      addGroup(pair,g,na,nb,PairOrder::partnerFirst,nB,w.slices.devicePtr(),derivatives);
    }
  }
  w.derivatives.copyFromDeviceAsync(&result.derivatives[0][0],accQueue);
  acc_wait(accQueue);
  result.value=weight*totals.value;
  const double* const v=totals.virial;
  result.virial=weight*Tensor(v[0],v[1],v[2],v[1],v[3],v[4],v[2],v[4],v[5]);
}

GpuBackendRegistration<CoordinationBackend,OpenACCCoordination> registration("OPENACC");

}

}
}
