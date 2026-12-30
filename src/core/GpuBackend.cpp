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
#include "GpuBackend.h"
#include "Action.h"
#include "ModuleLoader.h"
#include "PlumedMain.h"
#include "tools/Communicator.h"
#include "tools/Tools.h"

#include <algorithm>
#include <iterator>
#include <string>
#include <vector>

namespace PLMD {

GpuBackendRegister& gpuBackendRegister() {
  static GpuBackendRegister ans;
  return ans;
}

namespace {
// The register must exist before a plugin is loaded: a register created while
// a library is being registered (during LOAD) would deadlock on the registration lock.
[[maybe_unused]] const GpuBackendRegister& registerAtLoad=gpuBackendRegister();

/// A backend that is in a module of PLUMED
struct BackendModule {
  std::string name;
  std::string module;
/// What is needed to build the module
  std::string toolkit;
};

/// Those of an interface (see GpuBackend)
std::vector<BackendModule> backendModules(const std::string& backends) {
  static const std::vector<BackendModule> all{
    {"OPENACC","gpu_openacc","the NVIDIA HPC SDK"},
    {"CUDA","gpu_cuda_hip","CUDA or ROCm"}
  };
  const auto names=Tools::getWords(backends);
  std::vector<BackendModule> modules;
  std::copy_if(all.begin(),all.end(),std::back_inserter(modules),[&](const BackendModule& m) {
    return std::find(names.begin(),names.end(),m.name)!=names.end();
  });
  return modules;
}

/// The names of the available backends of an interface
std::vector<std::string> availableBackends(const GpuBackendRegister& reg,const std::vector<void*>& images,const std::string& actions) {
  std::vector<std::string> names;
  for(const auto & k : reg.getKeys()) {
    // the backends registered by a plugin are stored as "<image>:<key>"
    const auto pos=k.rfind(':');
    const auto key=pos==std::string::npos ? k : k.substr(pos+1);
    const auto prefix=GpuBackendRegister::key(actions,"");
    if(key.compare(0,prefix.size(),prefix)!=0 || !reg.check(images,key)) {
      continue;
    }
    const auto name=key.substr(prefix.size());
    if(std::find(names.begin(),names.end(),name)==names.end()) {
      names.push_back(name);
    }
  }
  return names;
}

/// An error if there is more than one backend, sorted so that the message is always the same
void requireOne(const std::string& actions,std::vector<std::string> names) {
  if(names.size()>1) {
    std::sort(names.begin(),names.end());
    std::string list;
    for(const auto & n : names) {
      list+=" "+n;
    }
    throw ExceptionRegisterError()<<"more than one GPU backend for "<<actions<<" is available, select one with GPU_BACKEND:"<<list;
  }
}

std::string selectOnThisProcess(const GpuBackendRegister& reg,Action& action,const std::string& actions,const std::string& backends,const std::string& name) {
  const auto & images=action.plumed.getLoadedLibraryHandles();
  const auto modules=backendModules(backends);
  if(action.plumed.isOnDemandLoadingEnabled()) {
    const auto installed=ModuleLoader::installedModules();
    // without a name both the backends that are available and the installed ones count, so that the choice does not depend
    // on the modules that were loaded by the actions before this one
    auto choices=availableBackends(reg,images,actions);
    for(const auto & m : modules) {
      if(std::binary_search(installed.begin(),installed.end(),m.module) && std::find(choices.begin(),choices.end(),m.name)==choices.end()) {
        choices.push_back(m.name);
      }
    }
    if(name.empty()) {
      requireOne(actions,choices);
    }
    const auto selected=name.empty() && !choices.empty() ? choices[0] : name;
    const auto m=std::find_if(modules.begin(),modules.end(),[&](const BackendModule& b) {
      return b.name==selected;
    });
    if(m!=modules.end() && std::find(choices.begin(),choices.end(),selected)!=choices.end() && !reg.check(images,GpuBackendRegister::key(actions,selected))) {
      action.plumed.loadModule(m->module);
    }
  }
  const auto names=availableBackends(reg,images,actions);
  std::string list;
  for(const auto & n : names) {
    list+=" "+n;
  }
  std::string selected=name;
  if(selected.empty()) {
    if(names.empty()) {
      std::string where;
      for(const auto & m : modules) {
        where+=(where.empty() ? " it is provided by the " : ", or (GPU_BACKEND="+m.name+") by the ")+m.module+" module, which is built separately with "+m.toolkit;
      }
      throw ExceptionRegisterError()<<"no GPU backend for "<<actions<<" is available:"<<where<<", against an installed PLUMED (see the documentation of the module): load it with LOAD MODULE="<<modules.at(0).module<<" before this action";
    }
    requireOne(actions,names);
    selected=names[0];
  }
  const auto key=GpuBackendRegister::key(actions,selected);
  if(!reg.check(images,key)) {
    throw ExceptionRegisterError()<<"GPU backend for "<<actions<<" \""<<selected<<"\" is not available, the available ones are:"<<(list.empty()?std::string(" none"):list);
  }
  return selected;
}

/// Runs f if it is needed: a process that fails must not leave the others waiting
template<class F>
void runAndShareFailure(Action& action,const bool needed,F&& f) {
  std::string failure;
  if(needed) {
    try {
      f();
    } catch(const std::exception & e) {
      failure=e.what();
      if(failure.empty()) {
        failure="unknown error";
      }
    } catch(...) {
      failure="unknown error";
    }
  }
  int failed=failure.empty() ? 0 : 1;
  action.comm.Sum(failed);
  if(failed>0) {
    action.error("cannot use the GPU" + (failure.empty() ? std::string(" (failure on another rank)") : ": " + failure));
  }
}
}

std::string GpuBackendRegister::select(Action& action,const std::string& actions,const std::string& backends,const std::string& name) const {
  std::string selected;
  runAndShareFailure(action,true,[&]() {
    selected=selectOnThisProcess(*this,action,actions,backends,name);
  });
  return selected;
}

std::unique_ptr<GpuBackend> GpuBackendRegister::create(Action& action,const std::string& actions,const std::string& backends,const std::string& name,const std::string& precision,const bool needed) const {
  if(!precision.empty() && precision!="DOUBLE" && precision!="FLOAT") {
    action.error("PRECISION should be DOUBLE or FLOAT");
  }
  std::unique_ptr<GpuBackend> backend;
  runAndShareFailure(action,needed,[&]() {
    const auto selected=selectOnThisProcess(*this,action,actions,backends,name);
    backend=get(action.plumed.getLoadedLibraryHandles(),key(actions,selected)).create(action);
    if(precision=="FLOAT" && !backend->setSinglePrecision()) {
      throw ExceptionRegisterError()<<"PRECISION=FLOAT is not available with this GPU backend, use GPU_BACKEND=CUDA";
    }
  });
  return backend;
}

}
