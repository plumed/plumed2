#include "plumed/wrapper/Plumed.h"
#include <mpi.h>
#include <cmath>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

static void run(MPI_Comm comm, bool migrate, const std::string& file) {
  int rank=0;
  MPI_Comm_rank(comm,&rank);
  PLMD::Plumed p;
  const int n=2;
  double dt=0.002;
  p.cmd("setMPIComm",&comm);
  p.cmd("setNatoms",&n);
  p.cmd("setTimestep",&dt);
  p.cmd("init");
  p.cmd("readInputLine","d: DISTANCE ATOMS=1,2");
  p.cmd("readInputLine","b: RESTRAINT ARG=d AT=0.5 KAPPA=10 STRIDE=2");
  p.cmd("readInputLine",("EFFECTIVE_ENERGY_DRIFT PRINT_STRIDE=2 FMT=%24.16e FILE="+file).c_str());

  // Reorder on rank zero while rank one stays empty. Then split the
  // atoms, move both to rank one and bring them back to rank zero.
  const int owners[][2]= {{0,0},{0,0},{0,1},{1,1},{1,0},{0,0},{0,0}};
  for(int step=0; step<7; ++step) {
    int local=0,indices[2]= {};
    double x[6]= {},f[6]= {},mass[2]= {1,1},charge[2]= {};
    double box[9]= {4,0,0,0,4,0,0,0,4},virial[9]= {};
    for(int j=0; j<2; ++j) {
      const int i=migrate && step==1 ? 1-j : j;
      if(!migrate || rank==owners[step][i]) {
        indices[local]=i;
        x[3*local]=i ? 0.75+step*step/256.0 : step/128.0;
        ++local;
      }
    }
    p.cmd("setStep",&step);
    p.cmd("setAtomsNlocal",&local);
    p.cmd("setAtomsGatindex",indices);
    p.cmd("setPositions",x, {2,3});
    p.cmd("setForces",f, {2,3});
    p.cmd("setMasses",mass);
    p.cmd("setCharges",charge);
    p.cmd("setBox",box, {3,3});
    p.cmd("setVirial",virial, {3,3});
    p.cmd("calc");
  }
}

static std::vector<double> drift(const char* file) {
  std::vector<double> result;
  std::ifstream in(file);
  std::string line;
  while(std::getline(in,line)) {
    if(line.empty() || line[0]=='#') {
      continue;
    }
    std::istringstream row(line);
    double time,value;
    if(row>>time>>value) {
      result.push_back(value);
    }
  }
  return result;
}

int main(int argc,char** argv) {
  MPI_Init(&argc,&argv);
  int rank=0;
  MPI_Comm_rank(MPI_COMM_WORLD,&rank);
  if(rank==0) {
    run(MPI_COMM_SELF,false,"serial");
  }
  run(MPI_COMM_WORLD,true,"parallel");
  if(rank==0) {
    const auto a=drift("serial");
    const auto b=drift("parallel");
    bool ok=a.size()==4 && a.size()==b.size();
    for(unsigned i=0; ok && i<a.size(); ++i) {
      ok=std::abs(a[i]-b[i])<1.e-12;
    }
    std::ofstream("output")<<(ok ? "PASS" : "FAIL")<<" drift after reordering and migration\n";
  }
  MPI_Finalize();
}
