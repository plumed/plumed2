#include "plumed/wrapper/Plumed.h"
#include <atomic>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <dlfcn.h>
#include <fstream>
#include <memory>
#include <stdexcept>
#include <thread>
#include <vector>

namespace {
void require(bool value,const char* message) {
  if(!value) {
    throw std::runtime_error(message);
  }
}
void* kernelSymbol(const char* path) {
  void* handle=dlopen(path,RTLD_NOW|RTLD_LOCAL);
  require(handle,"Cannot inspect the kernel");
  void* symbol=dlsym(handle,"plumed_plumedmain_create");
  require(symbol,"Missing kernel entry point");
  dlclose(handle);
  return symbol;
}
bool mapped(void* symbol) {
  Dl_info info{};
  return dladdr(symbol,&info)!=0;
}
void calculate(PLMD::Plumed& p) {
  const int atoms=12;
  double dt=0.001;
  p.cmd("setLogFile","/dev/null");
  p.cmd("setNatoms",&atoms);
  p.cmd("setTimestep",&dt);
  p.cmd("init");
  p.cmd("readInputLine","r: RMSD REFERENCE=reference.pdb TYPE=SIMPLE NOPBC");
  p.cmd("readInputLine","s: SECONDARY_STRUCTURE_RMSD ATOMS=1-12 TYPE=SIMPLE NOPBC STRUCTURE1=0,0,0,3,0,0,0,3,0,0,0,3 SEGMENT1=0,1,2,3 SEGMENT2=4,5,6,7 SEGMENT3=8,9,10,11");
  p.cmd("readInputLine","o: SECONDARY_STRUCTURE_RMSD ATOMS=1-12 TYPE=OPTIMAL NOPBC STRUCTURE1=0,0,0,3,0,0,0,3,0,0,0,3 SEGMENT1=0,1,2,3 SEGMENT2=4,5,6,7 SEGMENT3=8,9,10,11");
  p.cmd("readInputLine","rs: SUM ARG=s PERIODIC=NO");
  p.cmd("readInputLine","ro: SUM ARG=o PERIODIC=NO");
  p.cmd("readInputLine","RESTRAINT ARG=r,rs,ro AT=0.1,0.2,0.3 KAPPA=1,2,3");
  std::vector<std::array<double,3>> positions(atoms),forces(atoms);
  std::vector<double> masses(atoms,1.0);
  double box[3][3]= {{5,0,0},{0,5,0},{0,0,5}},virial[3][3]= {};
  for(unsigned i=0; i<positions.size(); ++i) {
    for(unsigned j=0; j<3; ++j) {
      const unsigned k=3*i+j;
      positions[i][j]=0.17*std::sin(0.23*k)+0.07*k;
    }
  }
  for(int step=0; step<5; ++step) {
    std::fill(forces.begin(),forces.end(),std::array<double,3> {});
    p.cmd("setStep",&step);
    p.cmd("setPositions",positions.data());
    p.cmd("setForces",forces.data());
    p.cmd("setMasses",masses.data());
    p.cmd("setBox",box);
    p.cmd("setVirial",virial);
    p.cmd("calc");
    double bias=-1;
    p.cmd("getBias",&bias);
    require(std::isfinite(bias) && bias>0,"Invalid bias after calculation");
    for(const auto& force:forces) {
      for(double component:force) {
        require(std::isfinite(component),"Invalid force after calculation");
      }
    }
  }
}
}
int main() {
  const char* path=std::getenv("PLUMED_KERNEL");
  require(path,"PLUMED_KERNEL is required");
  FILE* reference=std::fopen("reference.pdb","w");
  require(reference,"Cannot create the RMSD reference");
  for(int atom=1; atom<=12; ++atom) {
    std::fprintf(reference,"ATOM  %5d  CA  ALA A%4d    %8.3f%8.3f%8.3f%6.2f%6.2f\n",
                 atom,atom,0.3*atom,0.1*(atom%3),0.2*(atom%4),1.0,1.0);
  }
  std::fputs("END\n",reference);
  std::fclose(reference);
  void* symbol=nullptr;
  {
    auto p=PLMD::Plumed::dlopen(path);
    require(p.valid(),"Cannot load the baseline kernel");
    symbol=kernelSymbol(path);
  }
  bool canUnload=!mapped(symbol);
#ifdef __APPLE__
  require(canUnload,"The macOS baseline kernel did not unload");
#endif
  // Both the main thread and surviving host workers must be safe after close.
  for(int cycle=0; cycle<5; ++cycle) {
    {
      auto p=PLMD::Plumed::dlopen(path);
      symbol=kernelSymbol(path);
      calculate(p);
    }
    require(!canUnload || !mapped(symbol),"Main-thread calculations retained the kernel");
  }
  for(int cycle=0; cycle<12; ++cycle) {
    const int clients=cycle%2 ? 4 : 1;
    std::atomic<int> ready{0},finished{0},errors{0};
    std::atomic<bool> release{false},exit{false};
    std::vector<std::thread> workers;
    for(int client=0; client<clients; ++client) {
      workers.emplace_back([&] {
        std::unique_ptr<PLMD::Plumed> p;
        try {
          p=std::make_unique<PLMD::Plumed>(PLMD::Plumed::dlopen(path));
          calculate(*p);
        } catch(const std::exception& error) {
          std::fprintf(stderr,"%s\n",error.what());
          ++errors;
        }
        ++ready;
        while(!release.load()) {
          std::this_thread::yield();
        }
        p.reset();
        ++finished;
        // The thread exits only after the main thread verifies kernel unmapping.
        while(!exit.load()) {
          std::this_thread::yield();
        }
      });
    }
    while(ready.load()!=clients) {
      std::this_thread::yield();
    }
    // A reloaded image can have a different address. Inspect this lifetime's
    // entry point while its clients still own the library.
    symbol=kernelSymbol(path);
    require(mapped(symbol),"Kernel unloaded while a client was alive");
    release=true;
    while(finished.load()!=clients) {
      std::this_thread::yield();
    }
    const bool retained=mapped(symbol);
    exit=true;
    for(auto& worker:workers) {
      worker.join();
    }
    require(!errors,"A worker calculation failed");
    require(!canUnload || !retained,"Worker calculations retained the kernel");
  }
#if defined(__PLUMED_HAS_THREAD_MPI) && !defined(__PLUMED_HAS_MPI)
  for(int cycle=0; cycle<6; ++cycle) {
    std::atomic<bool> ready{false},exit{false};
    int result=-1;
    std::thread caller([&] {
      {
        auto p=PLMD::Plumed::dlopen(path);
        symbol=kernelSymbol(path);
        const int ranks=1<<(cycle%3);
        const std::string command="plumed --tmpi-threads "+std::to_string(ranks)+" config has thread_mpi";
        p.cmd("CLTool setArgvLine",command.c_str());
        p.cmd("CLTool run",&result);
      }
      ready=true;
      while(!exit.load()) {
        std::this_thread::yield();
      }
    });
    while(!ready.load()) {
      std::this_thread::yield();
    }
    const bool retained=mapped(symbol);
    exit=true;
    caller.join();
    require(result==0,"Internal thread-MPI launch failed");
    require(!canUnload || !retained,"Internal thread-MPI retained the kernel");
  }
#endif
  std::ofstream("output")<<"Kernel calculations, overlapping clients and surviving host threads passed\n";
}
