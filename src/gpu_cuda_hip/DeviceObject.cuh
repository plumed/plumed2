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
#ifndef __PLUMED_gpu_cuda_hip_DeviceObject_cuh
#define __PLUMED_gpu_cuda_hip_DeviceObject_cuh

#include "tools/DeviceArrays.h"
#include "tools/Exception.h"

#include "cudaHelpers.cuh"

#include <cstddef>
#include <cstring>
#include <memory>
#include <type_traits>
#include <vector>

namespace PLMD {

namespace gpu_cuda_hip {

/// The copy on the GPU of an object and of its arrays
class DeviceObject {
  using Bytes = CUDAHELPERS::mirroredBuffer<unsigned char>;
  Bytes object;
  /// the arrays, in the order of forEachArray
  std::vector<std::unique_ptr<Bytes>> arrays;
public:
  /// The bytes of the object, with the addresses on the GPU of its arrays, that are copied if they changed since the last call
  template <class D>
  std::vector<unsigned char> image (const D &data, cudaStream_t stream) {
    static_assert (!std::is_polymorphic<D>::value, "the GPU cannot use the virtual functions of an object of the CPU");
    std::vector<unsigned char> bytes (sizeof (D));
    std::memcpy (bytes.data(), &data, sizeof (D));
    std::size_t narrays = 0;
    PLMD::forEachArray (data, [&] (auto *const &array, const std::size_t n) {
      if (narrays == arrays.size()) {
        arrays.push_back (std::make_unique<Bytes>());
      }
      const unsigned char *copy = arrays[narrays]->update (reinterpret_cast<const unsigned char *> (array), n * sizeof (*array), stream);
      ++narrays;
      // the place of the member in the object
      const auto offset = reinterpret_cast<const unsigned char *> (&array) - reinterpret_cast<const unsigned char *> (&data);
      plumed_assert (offset >= 0 && offset + sizeof (copy) <= sizeof (D));
      std::memcpy (bytes.data() + offset, &copy, sizeof (copy));
    });
    return bytes;
  }
  template <class D>
  const D *copy (const D &data, cudaStream_t stream) {
    const auto bytes = image (data, stream);
    return reinterpret_cast<const D *> (object.update (bytes.data(), bytes.size(), stream));
  }
};

}

}

#endif
