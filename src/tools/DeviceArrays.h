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
#ifndef __PLUMED_tools_DeviceArrays_h
#define __PLUMED_tools_DeviceArrays_h
// PLUMED_HEADER_ONLY

#include <cstddef>
#include <type_traits>
#include <utility>

namespace PLMD {

/// Calls visit(p,n) for each array of data: p is the member with its address (or that of a member, and so on), and n the number
/// of its elements.
///
/// The objects used by the kernels of the module gpu_cuda_hip are copied to the GPU byte by byte, and then the members visited
/// here are replaced with the addresses of the copies of the arrays. Therefore visit takes a reference to the member itself.
/// An object with arrays must have a function
/// \code
/// template <class V> void forEachArray( V&& visit ) const { visit( array, size ); PLMD::forEachArray( member, visit ); }
/// \endcode
/// The kernels can only use the arrays visited by it: not, for example, a std::vector.
template <class D, class V, class=void>
struct HasDeviceArrays : std::false_type {};
template <class D, class V>
struct HasDeviceArrays<D,V,std::void_t<decltype(std::declval<const D&>().forEachArray(std::declval<V&>()))>> : std::true_type {};

template <class D, class V>
void forEachArray( const D& data, V&& visit ) {
  if constexpr( HasDeviceArrays<D,std::remove_reference_t<V>>::value ) {
    data.forEachArray( visit );
  } else {
    static_assert( std::is_trivially_copyable_v<D>, "an object that owns memory needs a function forEachArray to be copied to the GPU" );
  }
}

}

#endif
