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

#include <algorithm>
#include <map>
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

/// The module of each backend
const std::map<std::string,std::string>& backendModules() {
  static const std::map<std::string,std::string> modules{{"OPENACC","gpu_openacc"}};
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

std::unique_ptr<GpuBackend> createOnThisProcess(const GpuBackendRegister& reg,Action& action,const std::string& actions,const std::string& name) {
  const auto & images=action.plumed.getLoadedLibraryHandles();
  if(action.plumed.isOnDemandLoadingEnabled()) {
    const auto & modules=backendModules();
    const auto candidate=name.empty() && modules.size()==1 && availableBackends(reg,images,actions).empty()
                         ? modules.begin() : modules.find(name);
    if(candidate!=modules.end() && !reg.check(images,GpuBackendRegister::key(actions,candidate->first))) {
      const auto installed=ModuleLoader::installedModules();
      if(std::binary_search(installed.begin(),installed.end(),candidate->second)) {
        action.plumed.loadModule(candidate->second);
      }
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
      throw ExceptionRegisterError()<<"no GPU backend for "<<actions<<" is available: it is provided by the gpu_openacc module, which is built separately with the NVIDIA HPC SDK, against an installed PLUMED (see the documentation of the module): load it with LOAD MODULE=gpu_openacc before this action";
    }
    if(names.size()>1) {
      throw ExceptionRegisterError()<<"more than one GPU backend for "<<actions<<" is available, select one with GPU_BACKEND:"<<list;
    }
    selected=names[0];
  }
  const auto key=GpuBackendRegister::key(actions,selected);
  if(!reg.check(images,key)) {
    throw ExceptionRegisterError()<<"GPU backend for "<<actions<<" \""<<selected<<"\" is not available, the available ones are:"<<(list.empty()?std::string(" none"):list);
  }
  return reg.get(images,key).create(action);
}
}

std::unique_ptr<GpuBackend> GpuBackendRegister::create(Action& action,const std::string& actions,const std::string& name,const bool needed) const {
  std::unique_ptr<GpuBackend> backend;
  // a process that fails must not leave the others waiting
  std::string failure;
  if(needed) {
    try {
      backend=createOnThisProcess(*this,action,actions,name);
    } catch(const std::exception & e) {
      failure=e.what();
      if(failure.empty()) {
        failure="unknown error";
      }
    }
  }
  int failed=failure.empty() ? 0 : 1;
  action.comm.Sum(failed);
  if(failed>0) {
    action.error("cannot use the GPU" + (failure.empty() ? std::string(" (failure on another rank)") : ": " + failure));
  }
  return backend;
}

}
