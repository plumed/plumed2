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
#define __PLUMED_WRAPPER_SHARED_DLOPEN 1
#define __PLUMED_WRAPPER_CXX 0
#define __PLUMED_WRAPPER_IMPLEMENTATION 1
#define __PLUMED_WRAPPER_FORTRAN 1
#include "Plumed.h"

#include <cstring>
#include <new>

#if defined(__linux__) && defined(__PLUMED_HAS_DLADDR)
#include <climits>
#include <cstdlib>
#ifdef __PLUMED_SHARED_KERNEL_SEARCH
#include <cerrno>
#include <unistd.h>
#endif
#endif

namespace {
#if defined(__linux__) && defined(__PLUMED_HAS_DLADDR)
bool siblingKernelPath(const char* name,char (&path)[PATH_MAX]) {
  static const int wrapperLocation=0;
  Dl_info info;
  if(std::strchr(name,'/') || !dladdr(&wrapperLocation,&info) || !info.dli_fname ||
      !realpath(info.dli_fname,path)) {
    return false;
  }
  char* filename=std::strrchr(path,'/')+1;
  const auto size=std::strlen(name)+1;
  if(size>sizeof(path)-static_cast<std::size_t>(filename-path)) {
    return false;
  }
  std::memcpy(filename,name,size);
#ifdef __PLUMED_SHARED_KERNEL_SEARCH
  // Builds without an encoded runpath can still find a separately installed kernel.
  if(access(path,F_OK)!=0 && (errno==ENOENT || errno==ENOTDIR)) {
    return false;
  }
#endif
  return true;
}
#endif

struct Kernel {
  void* handle=nullptr;
  plumed_symbol_table_type* table=nullptr;
  const char* error=nullptr;
  const char* path=__PLUMED_SHARED_KERNEL_PATH;

  Kernel() {
    const int scope=plumed_load_global() ? RTLD_GLOBAL : RTLD_LOCAL;
#if defined(__linux__) && defined(__PLUMED_HAS_DLADDR)
    // A concrete filename prevents glibc from reusing a matching SONAME first.
    if(siblingKernelPath(path,sibling)) {
      path=sibling;
    }
#endif
    if(__PLUMED_GETENV("PLUMED_LOAD_DEBUG")) {
      __PLUMED_FPRINTF(stderr,"+++ Loading PLUMED kernel \"%s\" with RTLD_NOW|%s +++\n",
                       path,scope==RTLD_GLOBAL ? "RTLD_GLOBAL" : "RTLD_LOCAL");
    }
    handle=dlopen(path,RTLD_NOW|scope);
    if(!handle) {
      saveError("Cannot load " __PLUMED_SHARED_KERNEL_PATH);
      return;
    }
    // Older kernels can still require explicit symbol table initialization.
    if(auto* init=dlsym(handle,"plumed_symbol_table_init")) {
      reinterpret_cast<void (*)()>(init)();
    }
    dlerror();
    auto* symbols=static_cast<plumed_symbol_table_type*>(dlsym(handle,"plumed_symbol_table"));
    if(!symbols) {
      saveError("Cannot find the PLUMED symbol table in " __PLUMED_SHARED_KERNEL_PATH);
    } else if(!symbols->functions.create || !symbols->functions.cmd || !symbols->functions.finalize) {
      error="Incomplete PLUMED symbol table in " __PLUMED_SHARED_KERNEL_PATH;
    } else {
      table=symbols;
    }
  }

  ~Kernel() {
    if(handle) {
      dlclose(handle);
    }
    delete[] savedError;
  }

private:
#if defined(__linux__) && defined(__PLUMED_HAS_DLADDR)
  char sibling[PATH_MAX];
#endif
  char* savedError=nullptr;

  void saveError(const char* fallback) {
    error=fallback;
    if(const char* message=dlerror()) {
      const auto size=std::strlen(message)+1;
      // The C++ allocation keeps the C++ runtime as a direct wrapper dependency.
      // The loader then initializes that runtime before this constructor opens the kernel.
      savedError=new(std::nothrow) char[size];
      if(savedError) {
        std::memcpy(savedError,message,size);
        error=savedError;
      }
    }
  }
};

Kernel kernel;
}

static plumed_symbol_table_type* plumed_shared_symbol_table(void** handle) {
  if(handle) {
    *handle=nullptr;
    if(kernel.table) {
      // Clients can outlive the wrapper's static destructor during process shutdown.
      // Take a reference to the same image until plumed_finalize releases it.
      int mode=RTLD_NOW|RTLD_LOCAL;
#ifdef RTLD_NOLOAD
      mode|=RTLD_NOLOAD;
#endif
      dlerror();
      void* clientHandle=dlopen(kernel.path,mode);
      if(clientHandle!=kernel.handle) {
        if(clientHandle) {
          dlclose(clientHandle);
        }
        return nullptr;
      }
      *handle=clientHandle;
    }
  }
  return kernel.table;
}

plumed_symbol_table_type* plumed_symbol_table_reexport(void) {
  return plumed_shared_symbol_table(nullptr);
}

static const char* plumed_shared_load_error(void) {
  if(kernel.error) {
    return kernel.error;
  }
  if(const char* message=dlerror()) {
    return message;
  }
  return "Cannot retain the PLUMED kernel loaded by the shared wrapper";
}
