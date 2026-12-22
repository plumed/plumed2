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
#ifndef __PLUMED_colvar_CoordinationPairs_h
#define __PLUMED_colvar_CoordinationPairs_h

// PLUMED_HEADER_ONLY

#include "tools/HostDevice.h"
#include "tools/RationalSwitch.h"
#include <cmath>
#include <cstddef>

namespace PLMD {
namespace colvar {

/*
The interactions of the actions derived from CoordinationBase, for the loops on the CPU and on the GPU.

Each struct is a view: numbers, and pointers to arrays that belong to the action (or to their copies on a GPU).
compute(d2,first,second,dfunc) returns the value of a pair at the squared distance d2, and sets dfunc to the
derivative with respect to the distance divided by the distance. first and second are the indexes of the atoms in the
arrays with an element per atom, that have the order of the atoms in the loop. The first atom is the one in GROUPA
(or that with the lower index in GROUPA, if there is a single group): the parameters of GHBFIX can be asymmetric.
The loops skip the pairs beyond the cutoff (CoordinationBase::pairCutoff2) and those made of the same atom twice.

forEachArray(natoms,f) calls f(pointer,size) for each array of a struct for natoms atoms: f can replace the pointer, in a
copy of the struct, with that of a copy of the array on a GPU.
*/

/// COORDINATION with a rational switching function
template<typename T>
struct CoordinationPair {
  switchContainers::RationalSwitch<T> switchingFunction;
  PLUMED_HOST_DEVICE T compute(const T d2,unsigned /*first*/,unsigned /*second*/,T& dfunc) const {
    return switchingFunction.calculateSqr(d2,dfunc);
  }
  template<class F>
  void forEachArray(std::size_t /*natoms*/,F&& /*f*/) {}
};

/// DHENERGY
template<typename T>
struct DHEnergyPair {
/// Inverse Debye screening length
  T k=0.0;
/// The energy of two unit charges at unit distance, without screening
  T prefactor=0.0;
/// Subtracted from each pair (times prefactor and the charges)
  T shift=0.0;
/// The charge of each atom
  const T* charges=nullptr;
  PLUMED_HOST_DEVICE T compute(const T d2,const unsigned first,const unsigned second,T& dfunc) const {
    const T distance=std::sqrt(d2);
    const T invdistance=T(1.0)/distance;
    const T qq=prefactor*charges[first]*charges[second];
    const T tmp=std::exp(-k*distance)*invdistance*qq;
    dfunc=-(k+invdistance)*tmp*invdistance;
    return tmp-shift*qq;
  }
  template<class F>
  void forEachArray(const std::size_t natoms,F&& f) {
    f(charges,natoms);
  }
};

/// LENNARD_JONES
template<typename T>
struct LennardJonesPair {
/// The number of atom types: with a single type, types is not used
  unsigned ntypes=1;
/// The type of each atom
  const unsigned* types=nullptr;
/// C6, C12 and the energy that is subtracted, for each pair of types (ntypes*ntypes)
  const T* c6=nullptr;
  const T* c12=nullptr;
  const T* shift=nullptr;
  PLUMED_HOST_DEVICE T compute(const T d2,const unsigned first,const unsigned second,T& dfunc) const {
    const unsigned t=ntypes>1 ? types[first]*ntypes+types[second] : 0;
    const T inv2=T(1.0)/d2;
    const T inv6=inv2*inv2*inv2;
    const T repulsion=c12[t]*inv6*inv6;
    const T attraction=c6[t]*inv6;
    dfunc=(T(6.0)*attraction-T(12.0)*repulsion)*inv2;
    return repulsion-attraction-shift[t];
  }
  template<class F>
  void forEachArray(const std::size_t natoms,F&& f) {
    const std::size_t n2=std::size_t(ntypes)*ntypes;
    if(ntypes>1) {
      f(types,natoms);
    }
    f(c6,n2);
    f(c12,n2);
    f(shift,n2);
  }
};

/// GHBFIX: a scaled well, -1 up to d0, that goes to zero with two parabolas
template<typename T>
struct GHBFIXPair {
  T d0=0.0;
/// Where the second parabola starts (from d0)
  T middle=0.0;
/// The coefficients of the parabolas: D*x^2 and A+B*x+C*x^2
  T A=0.0;
  T B=0.0;
  T C=0.0;
  T D=0.0;
/// The number of atom types, and the type of each atom
  unsigned ntypes=1;
  const unsigned* types=nullptr;
/// The scale of each pair of types (ntypes*ntypes, it can be asymmetric)
  const T* etas=nullptr;
  PLUMED_HOST_DEVICE T compute(const T d2,const unsigned first,const unsigned second,T& dfunc) const {
    const T scale=etas[ntypes*types[first]+types[second]];
    const T distance=std::sqrt(d2);
    const T x=distance-d0;
    T result=T(-1.0);
    dfunc=T(0.0);
    if(x>T(0.0)) {
      if(x>middle) {
        result+=(A+B*x+C*x*x);
        dfunc=B+2*C*x;
      } else {
        result+=D*(x*x);
        dfunc=2*D*x;
      }
      dfunc/=distance;
    }
    dfunc*=scale;
    return result*scale;
  }
  template<class F>
  void forEachArray(const std::size_t natoms,F&& f) {
    f(types,natoms);
    f(etas,std::size_t(ntypes)*ntypes);
  }
};

}
}

#endif
