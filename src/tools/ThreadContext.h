/* +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
   Copyright (c) 2011-2026 The plumed team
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
// PLUMED_HEADER_ONLY
#ifndef __PLUMED_tools_ThreadContext_h
#define __PLUMED_tools_ThreadContext_h

#include <map>
#include <mutex>
#include <thread>

namespace PLMD {

/// Borrow an explicitly owned context for the current thread and lexical scope.
/// Entries are removed when the outermost scope ends. There is no native TLS,
/// thread-exit callback, or ownership of calculation buffers in this registry.
/// Tag must be private to the native image, e.g. an anonymous-namespace type.
/// Otherwise template symbol merging/interposition can share storage across images.
/// Lookups lock a mutex shared by this registry: use only on infrequent paths,
/// such as loading, initialization and run completion, not calculation hot paths.
template<typename T,typename Tag>
class ThreadContext {
  struct Storage {
    std::mutex mutex;
    std::map<std::thread::id,T*> contexts;
  };
  static Storage& storage() {
    static Storage value;
    return value;
  }
public:
  static T* get() {
    auto& value=storage();
    std::lock_guard<std::mutex> lock(value.mutex);
    const auto entry=value.contexts.find(std::this_thread::get_id());
    return entry==value.contexts.end() ? nullptr : entry->second;
  }
  static void set(T* context) {
    auto& value=storage();
    std::lock_guard<std::mutex> lock(value.mutex);
    const auto thread=std::this_thread::get_id();
    if(context) {
      value.contexts[thread]=context;
    } else {
      value.contexts.erase(thread);
    }
  }
  class Scope {
    T* previous;
  public:
    explicit Scope(T* context):previous(get()) {
      set(context);
    }
    ~Scope() {
      set(previous);
    }
    Scope(const Scope&)=delete;
    Scope& operator=(const Scope&)=delete;
  };
};

}
#endif
