/* +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
   Copyright (c) 2011-2023 The plumed team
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
// PLUMED_FILE_COPYRIGHT
// PLUMED_HEADER_ONLY
#ifndef __PLUMED_thread_mpi_pthreads_lifetime_h
#define __PLUMED_thread_mpi_pthreads_lifetime_h

#include <cstdlib>
#include <memory>
#include <mutex>
#include <vector>
#include <utility>
#include <pthread.h>

namespace PLMD {
namespace thread_mpi {

/// Local ownership adaptation for the imported POSIX thread wrapper.
/// Rank identities are still freed by join. Host identities must not leave a
/// PLUMED callback in the threading runtime: the host can outlive the library.
class HostThreadIds {
  pthread_key_t& key;
  const int& initialized;
  std::mutex mutex;
  std::vector<std::unique_ptr<void,decltype(&std::free)>> identities;
public:
  HostThreadIds(pthread_key_t& key,const int& initialized):
    key(key),initialized(initialized) {}
  ~HostThreadIds() {
    if(initialized) {
      pthread_key_delete(key);
    }
    // The identities are freed by their owners after the key is removed.
  }
  /// Takes ownership even when growing the owner list fails.
  bool adopt(void* identity) noexcept {
    std::unique_ptr<void,decltype(&std::free)> owned(identity,&std::free);
    try {
      std::lock_guard<std::mutex> lock(mutex);
      identities.push_back(std::move(owned));
      return true;
    } catch(...) {
      return false;
    }
  }
};

}
}
#endif
