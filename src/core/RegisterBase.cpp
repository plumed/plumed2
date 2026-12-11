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
#include "RegisterBase.h"
#include "tools/ThreadContext.h"

#include <mutex>
#if defined(__PLUMED_HAS_DLADDR) && defined(__PLUMED_HAS_DLOPEN)
#include <dlfcn.h>
#endif
#include "tools/Tools.h"

namespace PLMD {

namespace {
// Context owns the snapshot, so thread storage only borrows its address.
struct RegistryContextTag;
using RegistryContext=ThreadContext<const std::vector<void*>,RegistryContextTag>;
const std::vector<void*>* currentImages() {
  return RegistryContext::get();
}
class Singleton {
public:
  /// Serialize native loads while allowing their initializers to create
  /// registries on the loading thread.
  std::recursive_mutex registeringMutex;

  /// Count simultaneous registrations
  /// This is here if in the future we want to expand to recursive registrations
  unsigned registeringCounter=0;

  /// Take care of all exisiting registers
  std::vector<Register*> registers;

  std::vector<void*> automaticImages;
  std::mutex imagesMutex;

  /// Full path of the registering library
  std::string fullPath;
};

Singleton & getSingleton() {
  static Singleton singleton;
  return singleton;
}

}

Register::RegistrationLock::RegistrationLock(const std::string & fullPath):
  active(true) {
  pushDLRegistration(fullPath);
}

Register::RegistrationLock::~RegistrationLock() noexcept {
  if(active) {
    popDLRegistration();
  }
}

Register::RegistrationLock::RegistrationLock(RegistrationLock&& other) noexcept:
  active(other.active) {
  other.active=false;
}

Register::RegistrationLock Register::registrationLock(const std::string & fullPath) {
  return RegistrationLock(fullPath);
}

void Register::pushDLRegistration(const std::string & fullPath) {
  auto & singleton=getSingleton();
  singleton.registeringMutex.lock();
  singleton.fullPath=fullPath;
  if(singleton.registeringCounter>0) {
    singleton.registeringMutex.unlock();
    plumed_error()<<"recursive registrations are technically possible but disabled at this stage "<<singleton.registeringCounter;
  }
  singleton.registeringCounter++;
}

void Register::popDLRegistration() noexcept {
  auto & singleton=getSingleton();
  for(auto & reg : singleton.registers) {
    reg->clearStaged();
  }
  singleton.registeringCounter--;
  singleton.registeringMutex.unlock();
}

void Register::completeAllRegistrations(void* image) {
  auto & singleton=getSingleton();
  for(auto & reg : singleton.registers) {
    reg->completeRegistration(image);
  }
}

std::vector<void*> Register::automaticImages() {
  std::lock_guard<std::mutex> lock(getSingleton().imagesMutex);
  auto result=getSingleton().automaticImages;
  if(const auto* images=currentImages()) {
    result.insert(result.end(),images->begin(),images->end());
  }
  return result;
}

void Register::setContextImages(const std::vector<void*>* images) {
  RegistryContext::set(images);
}

void Register::setAutomaticImages(const std::vector<void*>& images) {
  std::lock_guard<std::mutex> lock(getSingleton().imagesMutex);
  getSingleton().automaticImages=images;
}

void* Register::registrationImage(const void* anchor, void* fallback, std::string& path) {
#if defined(__PLUMED_HAS_DLADDR) && defined(__PLUMED_HAS_DLOPEN)
  Dl_info info;
  if(anchor && dladdr(anchor,&info) && info.dli_fname) {
    // The root dlopen already retains this image through its native dependencies.
    // Obtain its own handle without retaining an extra reference.
    void* owner=dlopen(info.dli_fname,RTLD_NOW|RTLD_LOCAL);
    if(owner) {
      path=info.dli_fname;
      dlclose(owner);
      return owner;
    }
  }
#endif
  return fallback;
}

std::string Register::imageToString(void* image) {
  std::stringstream ss;
  ss << image;
  return ss.str();
}

bool Register::isDLRegistering() noexcept {
  auto & singleton=getSingleton();
  return singleton.registeringCounter>0;
}

const std::string Register::getRegisteringFullPath() noexcept {
  auto & singleton=getSingleton();
  return singleton.fullPath;
}

Register::Register() {
  auto & singleton=getSingleton();
  // this is to protect insertion
  std::unique_lock lock(singleton.registeringMutex);
  singleton.registers.push_back(this);
}

Register::~Register() noexcept {
  auto & singleton=getSingleton();
  // this is to protect removal
  std::unique_lock lock(singleton.registeringMutex);
  auto it=std::find(singleton.registers.begin(),singleton.registers.end(),this);
  if(it!=singleton.registers.end()) {
    singleton.registers.erase(it);
  }
}

std::vector<std::string> Register::getKeysWithDLHandle(void* image) const {
  std::vector<std::string> res;
  const auto prefix=imageToString(image)+":";
  for(auto & k : getKeys()) {
    if(Tools::startWith(k,prefix)) {
      if(!std::getenv("PLUMED_LOAD_ACTION_DEBUG")) {
        k=k.substr(prefix.length());
      }
      res.push_back(k);
    }
  }
  return res;
}

std::ostream & operator<<(std::ostream &log,const Register &reg) {
  std::vector<std::string> s(reg.getKeys());
  for(unsigned i=0; i<s.size(); i++) {
    log<<"  "<<s[i]<<"\n";
  }
  return log;
}


}
