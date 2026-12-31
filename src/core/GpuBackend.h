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

#include "Action.h"
#include "RegisterBase.h"
#include "tools/Communicator.h"
#include "tools/Exception.h"

#include <exception>
#include <memory>
#include <string>

namespace PLMD {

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

/// The GPU versions of the actions of the task manager (core/GpuTaskManager.h) are other actions, registered by the modules with the
/// GPUs, whose names are those of the actions of the CPU followed by the suffix of their backend: ACC for OPENACC and CUDA for CUDA.
/// The shortcuts create them with USEGPU [GPU_BACKEND=name], read by this class
class GpuActionChoice {
  Action& action;
  std::string suffix;
  std::string backends;
  std::string cpu;
  bool gpu=false;
  std::string backend;
public:
/// Adds the keywords for the GPU versions of the actions whose names are that of the shortcut followed by suffix. backends are the names
/// of those that have it, separated by spaces, as in GpuBackend. The version of the CPU can have a suffix of its own after that, cpu
  static void registerKeywords(Keywords& keys,const std::string& suffix,const std::string& backends);
/// Reads the keywords
  GpuActionChoice(Action& action,const std::string& suffix,const std::string& backends,const std::string& cpu="");
/// True with USEGPU
  bool useGpu() const {
    return gpu;
  }
/// The name of the action to be created. With USEGPU the module of the backend is loaded if necessary, and it is an error of
/// the input if there is none, or more than one without GPU_BACKEND. It should be called by all the processes
  std::string getName() const;
};

/// The name of an action without the suffix of the GPU versions, see GpuActionChoice
std::string cpuActionName(const std::string& name);

/// Runs f, that uses the GPU, on the processes where it is needed. It must be called by all the processes: if it fails on one of
/// them the others stop too, in place of waiting for its results
template<class F>
void runOnGpu(Action& action,const bool needed,F&& f) {
  std::exception_ptr failure;
  if(needed) {
    try {
      f();
    } catch(...) {
      failure=std::current_exception();
    }
  }
  int failed=failure ? 1 : 0;
  action.comm.Sum(failed);
  if(failure) {
    std::rethrow_exception(failure);
  }
  if(failed>0) {
    plumed_merror("the calculation of " + action.getLabel() + " on the GPU failed on another process");
  }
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
