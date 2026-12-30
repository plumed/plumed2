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
#ifndef __PLUMED_core_GpuBackend_h
#define __PLUMED_core_GpuBackend_h

#include "RegisterBase.h"

#include <memory>
#include <string>

namespace PLMD {

class Action;

/// Base of the interfaces of the GPU implementations (backends) of a part of an action.
///
/// The backends are selected with the keywords USEGPU [GPU_BACKEND=name] [PRECISION=DOUBLE|FLOAT] of the actions, and are in other modules
/// (see src/gpu_openacc and src/gpu_cuda_hip). An interface derives from this class, is defined next to the actions that use it,
/// and has two members: `static constexpr const char* actions`, with the names of these actions, for the messages and to
/// identify the interface, and `static constexpr const char* backends`, with the names of the
/// backends in the modules of PLUMED (separated by spaces), to load their modules on demand:
/// see isdb/SAXSDebyeBackend.h and colvar/CoordinationBackend.h
class GpuBackend {
public:
  virtual ~GpuBackend() = default;
/// Called by createGpuBackend with PRECISION=FLOAT, before any calculation: returns false if the backend can only use double precision
  virtual bool setSinglePrecision() {
    return false;
  }
};

/// Content of the register of the backends
struct GpuBackendPointers {
  /// creates a backend for an action, from which it can take e.g. the GPU assigned to PLUMED by the MD code,
  /// the log and the label
  typedef std::unique_ptr<GpuBackend>(*creator_pointer)(Action& action);
  creator_pointer create;
};

/// Register of the backends of all the interfaces
class GpuBackendRegister :
  public RegisterBase<GpuBackendPointers> {
public:
  /// The key of a backend of an interface
  static std::string key(const std::string& actions,const std::string& name) {
    return actions+"="+name;
  }
  /// See selectGpuBackend
  std::string select(Action& action,const std::string& actions,const std::string& backends,const std::string& name) const;
  /// See createGpuBackend
  std::unique_ptr<GpuBackend> create(Action& action,const std::string& actions,const std::string& backends,const std::string& name,const std::string& precision,bool needed) const;
};

GpuBackendRegister& gpuBackendRegister();

/// Creates the backend of an action. name is the value of GPU_BACKEND: if it is empty, the only available backend is used.
/// precision is the value of PRECISION: DOUBLE (also if it is empty) or FLOAT.
/// If the backend is not available, its module is loaded if it is installed and modules are loaded on demand.
/// It should be called by all the processes, and returns a null pointer to those that do not need a backend: a failure of
/// a process is an error of the input on all of them.
template<class Interface>
std::unique_ptr<Interface> createGpuBackend(Action& action,const std::string& name,const std::string& precision,const bool needed) {
  return std::unique_ptr<Interface>(static_cast<Interface*>(gpuBackendRegister().create(action,Interface::actions,Interface::backends,name,precision,needed).release()));
}

/// The name of the backend that createGpuBackend would use, for the shortcuts that need to know it: the module of the backend is
/// loaded if necessary, and it is an error of the input if there is none, or more than one without a name.
/// It should be called by all the processes
template<class Interface>
std::string selectGpuBackend(Action& action,const std::string& name) {
  return gpuBackendRegister().select(action,Interface::actions,Interface::backends,name);
}

/// Registers a backend while it is in scope: to be used in a plugin as
/// `static GpuBackendRegistration<Interface,MyBackend> reg("NAME");`
/// where MyBackend derives from Interface and has a constructor taking the action (Action&) that uses it,
/// which outlives the backend.
template<class Interface,class Backend>
class GpuBackendRegistration {
  GpuBackendRegister::ID id;
  static std::unique_ptr<GpuBackend> create(Action& action) {
    std::unique_ptr<Interface> backend=std::make_unique<Backend>(action);
    return backend;
  }
public:
  explicit GpuBackendRegistration(const std::string& name):
    // this object is in the library that registers the backend (see ActionRegistration)
    id(gpuBackendRegister().add(GpuBackendRegister::key(Interface::actions,name),GpuBackendPointers{create},this)) {}
  ~GpuBackendRegistration() {
    gpuBackendRegister().remove(id);
  }
  GpuBackendRegistration(const GpuBackendRegistration&) = delete;
  GpuBackendRegistration& operator=(const GpuBackendRegistration&) = delete;
};

}

#endif
