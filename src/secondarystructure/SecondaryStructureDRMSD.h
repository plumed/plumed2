/* +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
   Copyright (c) 2017-2026 The plumed team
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
#ifndef __PLUMED_secondarystructure_SecondaryStructureDRMSD_h
#define __PLUMED_secondarystructure_SecondaryStructureDRMSD_h
#include "SecondaryStructureBase.h"
#include "tools/DeviceArrays.h"
#include "tools/Matrix.h"
#include "tools/HostDevice.h"

#include <array>
#include <vector>

namespace PLMD {
namespace secondarystructure {

///This is a sort of compact std::vector<std::vector<T>>
template<typename T>
class flexibleMemory {
  ///Stores the data
  std::vector<T> data{};
  ///Stores the boundaries
  std::vector<size_t> sizes{};
  //helpers for openACC
  T* d;
  size_t* sz;
  void update() {
    d=data.data();
    sz=sizes.data();
  }
public:
  flexibleMemory() {
    update();
  };
  ~flexibleMemory() =default;
  flexibleMemory(const flexibleMemory& m) :
    data(m.data),
    sizes(m.sizes) {
    update();
  }
  flexibleMemory& operator=(const flexibleMemory& m) {
    if (this!=&m) {
      data=m.data;
      sizes=m.sizes;
      update();
    }
    return *this;
  }
  constexpr size_t size() const {
    return sizes.size();
  }
//Access the i-th view of the data, use this to access the elements
  PLUMED_HOST_DEVICE constexpr View< const T> get(size_t i) const {
    //use this  at the start of your function, to not calculate again and again the initial index
    size_t init=0;
    for(size_t j=0; j<i; j++) {
      init+=sz[j];
    }
    return View<const T>(d+init,sz[i]);
  }
  void extend(const std::vector<T>& v) {
    data.insert(data.end(),v.begin(),v.end());
    sizes.push_back(v.size());
    update();
  }
  /// See tools/DeviceArrays.h
  template <class V>
  void forEachArray( V&& visit ) const {
    visit( d, data.size() );
    visit( sz, sizes.size() );
  }
  void toACCDevice()const {
#pragma acc enter data copyin(this[0:1], d[0:data.size()], sz[0:sizes.size()])
  }
  void removeFromACCDevice() const {
#pragma acc exit data delete(sz[0:sizes.size()], d[0:data.size()], this[0:1])
  }
};

template <typename T>
class SecondaryStructureDRMSDInput {
private:
  struct pairDistance {
    T distance{};
    unsigned i{0};
    unsigned j{0};
  };
/// The list of reference configurations
  flexibleMemory<pairDistance> drmsd_targets{};
/// The general input for the secondary structure variable
public:
  static void registerKeywords( Keywords& keys ) {
    keys.setDisplayName("SECONDARY_STRUCTURE_DRMSD");
  }
  static constexpr bool needsBondLength=true;
  typedef T precision;
  size_t natoms{0};
  size_t nstructures{0};
  size_t nindices_per_task{0};
/// Are we operating without periodic boundary conditions
  bool nopbc{false};
/// Variables for strands cutoff
  bool align_strands{false};
/// The atoms involved in each of the secondary structure segments
  Matrix<unsigned> colvar_atoms{};
  PLUMED_HOST_DEVICE
  static void calculateDistance( const unsigned n,
                                 const bool noderiv,
                                 const SecondaryStructureDRMSDInput& actiondata,
                                 View<VectorT<precision>> pos,
                                 ColvarOutput<precision>& output ) {
    const auto target = actiondata.drmsd_targets.get(n);
    const auto targetSize=target.size();
    const double inpairs = 1./static_cast<double>(targetSize);
    double drmsd = 0.0;

    if( noderiv ) {
      for (unsigned i=0; i<targetSize; ++i) {
        // no structured bindings here: CodeQL reports their hidden variable as unused
        const auto& t = target[i];
        const double diff = delta( pos[t.i], pos[t.j] ).modulo() - t.distance;
        drmsd += diff*diff;
      }
      output.values[n] = sqrt(inpairs*drmsd);
      return;
    }

    // The derivatives are accumulated in a local buffer (natoms<=maxAtomsInSegment is checked
    // in the constructor), so that the output is written only once for each atom
    std::array<VectorT<precision>,maxAtomsInSegment> deriv;
    for(unsigned i=0; i<actiondata.natoms; ++i) {
      deriv[i].zero();
    }
    for (unsigned i=0; i<targetSize; ++i) {
      const auto& t = target[i];
      const VectorT<precision> distance=delta( pos[t.i], pos[t.j] );
      const double len = distance.modulo();
      const double diff = len - t.distance;
      drmsd += diff*diff;
      const VectorT<precision> dd=distance*(diff / len);
      deriv[t.i] -= dd;
      deriv[t.j] += dd;
    }
    output.values[n] = sqrt(inpairs*drmsd);

    // The derivative of the square root is not defined when the structure is exactly the reference.
    // Using zero here avoids that 0*inf=nan is passed to the forces
    const double scalef = output.values[n]>0.0 ? inpairs / output.values[n] : 0.0;
    // The virial is -sum_i x_i (x) dDRMSD/dx_i. It is the same as summing -dd (x) distance over the
    // pairs, because the derivatives of each pair are equal and opposite, but it costs a loop
    // over the atoms instead of a loop over the pairs
    TensorT<precision> virial;
    virial.zero();
    for(unsigned i=0; i<actiondata.natoms; ++i) {
      deriv[i] *= scalef;
      output.derivs[n][i] = deriv[i];
      virial -= TensorT<precision>( pos[i], deriv[i] );
    }
    output.virial.set( n, virial );
  }

  void setReferenceStructure( const std::string& /*type*/, double bondlength, std::vector<Vector>& structure ) {
    std::vector<pairDistance> targets;
    //targets.reserve( (structure.size()*(structure.size()-1))/2 );?
    for(unsigned i=0; i+1<structure.size(); ++i) {
      for(unsigned j=i+1; j<structure.size(); ++j) {
        double distance = delta( structure[i], structure[j] ).modulo();
        if(distance > bondlength) {
          targets.emplace_back(pairDistance{distance,i,j});
        }
      }
    }
    if( targets.empty() ) {
      plumed_merror("all the distances in the reference structure are shorter than BONDLENGTH so there is nothing to compare");
    }
    drmsd_targets.extend( targets );
    nstructures = drmsd_targets.size();
    if (natoms==0) {
      natoms = structure.size();
    } else if (natoms!=structure.size()) {
      plumed_merror("input structures have a different number of atoms");
    }

  }
  /// The arrays used by calculateDistance, see tools/DeviceArrays.h
  template <class V>
  void forEachArray( V&& visit ) const {
    PLMD::forEachArray( drmsd_targets, visit );
  }
  void toACCDevice()const {
#pragma acc enter data copyin(this[0:1], natoms,nstructures,nindices_per_task,nopbc,align_strands)
    drmsd_targets.toACCDevice();
    colvar_atoms.toACCDevice();
  }
  void removeFromACCDevice() const {
    colvar_atoms.removeFromACCDevice();
    drmsd_targets.removeFromACCDevice();
#pragma acc exit data delete(align_strands,nopbc,nindices_per_task,nstructures,natoms,this[0:1])

  }
};
}
}
#endif //__PLUMED_secondarystructure_SecondaryStructureDRMSD_h
