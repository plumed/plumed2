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

#include "plumed/wrapper/Plumed.h"
#include <cstdlib>
#include <fstream>
#include <stdexcept>
#include <thread>
#if defined(__PLUMED_HAS_DLOPEN) && !defined(_WIN32)
#include <dlfcn.h>
#endif

namespace {

void require(bool condition,const char* message) {
  if(!condition) {
    throw std::runtime_error(message);
  }
}

#ifdef RTLD_NOLOAD
bool resident(const char* path) {
  void* handle=dlopen(path,RTLD_NOW|RTLD_NOLOAD);
  if(handle) {
    dlclose(handle);
  }
  return handle!=nullptr;
}
#endif

bool loaded(PLMD::Plumed& p) {
  int result=-1;
  p.cmd("checkModule hdf5",&result);
  return result==1;
}

void setup(PLMD::Plumed& p) {
  p.cmd("setLogFile","plumed.log");
  p.cmd("setNatoms",0);
  p.cmd("init");
  p.cmd("readInputLine","c: CONSTANT VALUE=2");
}

void exercise(const char* path) {
  PLMD::Plumed p;
  setup(p);
  p.cmd("readInputLine","PRINT ARG=c FILE=plain.txt");
  require(loaded(p)==!path,"Text I/O changed HDF5 module availability");
#ifdef RTLD_NOLOAD
  require(!path || !resident(path),"Text I/O loaded the HDF5 extension");
#endif
  p.cmd("readInputLine","PRINT ARG=c FILE=first.hpa");
  p.cmd("readInputLine","PRINT ARG=c FILE=second.hpa");
  require(loaded(p),"Automatic HDF5 load is missing from checkModule");
#ifdef RTLD_NOLOAD
  require(!path || resident(path),"The live client has no loaded HDF5 extension");
#endif
  // Write through deferred writers. clear destroys the actions and their files.
  int step=0;
  p.cmd("setStep",&step);
  p.cmd("calc");
  p.cmd("clear");
  require(std::ifstream("first.hpa",std::ios::binary).peek()!=std::char_traits<char>::eof(),
          "The deferred HDF5 writer produced no archive");
  require(loaded(p),"Closing HDF5 files discarded the module");
#ifdef RTLD_NOLOAD
  require(!path || resident(path),"HDF5 was unloaded while the client was alive");
#endif
}

}

int main() {
  const char* path=std::getenv("PLUMED_TEST_HDF5_LIBRARY");
  for(int cycle=0; cycle<2; ++cycle) {
    // The last client dies on the worker, before the HDF5 thread-exit callbacks.
    // Joining also checks for crashes during thread cleanup.
    std::thread worker(exercise,path);
    worker.join();
#ifdef RTLD_NOLOAD
    require(!path || !resident(path),"The HDF5 extension remained loaded after client destruction");
#endif
  }
  std::ofstream("result")<<"OK\n";
}
