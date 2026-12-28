#include "plumed/wrapper/Plumed.h"
#include <mpi.h>
#include <array>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <utility>

// Two atoms may belong to either rank or be shared between the ranks.
// Keep dummy MD storage on the empty rank; PLUMED must handle empty messages.
int run(MPI_Comm communicator, int rank, const char* asynchronous, int owner,
        std::ofstream& output) {
  if(setenv("PLUMED_ASYNC_SHARE",asynchronous,1)!=0) {
    MPI_Abort(communicator,2);
  }
  PLMD::Plumed p;
  int precision=sizeof(double), natoms=2;
  const int nlocal=owner==2 ? 1 : (owner==rank ? 2 : 0);
  int indices[2]= {owner==2 ? rank : 0,1};
  double timestep=0.001;
  p.cmd("setMPIComm",&communicator);
  p.cmd("setRealPrecision",&precision);
  p.cmd("setNatoms",&natoms);
  p.cmd("setTimestep",&timestep);
  p.cmd("setLogFile","/dev/null");
  p.cmd("init");
  p.cmd("readInputLine","d: DISTANCE ATOMS=1,2 NOPBC");
  p.cmd("readInputLine","b: RESTRAINT ARG=d AT=1 KAPPA=1");
  p.cmd("setAtomsNlocal",&nlocal);
  p.cmd("setAtomsGatindex",indices);
  int failures=0;
  for(int step=0; step<2; ++step) {
    double positions[2][3]= {{2.0*indices[0],0,0},{2,0,0}};
    double forces[2][3]= {};
    double masses[2]= {1,1}, charges[2]= {0,0};
    double box[3][3]= {{10,0,0},{0,10,0},{0,0,10}}, virial[3][3]= {};
    double bias=0;
    p.cmd("setStep",&step);
    p.cmd("setPositions",&positions[0][0], {2,3});
    p.cmd("setForces",&forces[0][0], {2,3});
    p.cmd("setMasses",masses);
    p.cmd("setCharges",charges);
    p.cmd("setBox",&box[0][0], {3,3});
    p.cmd("setVirial",&virial[0][0], {3,3});
    p.cmd("calc");
    p.cmd("getBias",&bias);
    bool passed=std::isfinite(bias) && std::abs(bias-0.5)<1e-12;
    double globalForces[2][3]= {};
    for(int atom=0; atom<nlocal; ++atom) {
      for(int axis=0; axis<3; ++axis) {
        globalForces[indices[atom]][axis]=forces[atom][axis];
      }
    }
    MPI_Allreduce(MPI_IN_PLACE,globalForces,6,MPI_DOUBLE,MPI_SUM,communicator);
    for(int atom=0; atom<2; ++atom) {
      for(int axis=0; axis<3; ++axis) {
        const double expected=axis==0 ? (atom==0 ? 1.0 : -1.0) : 0.0;
        passed=passed && std::isfinite(globalForces[atom][axis]) &&
               std::abs(globalForces[atom][axis]-expected)<1e-12;
      }
    }
    int local=passed ? 1 : 0, global=0;
    MPI_Allreduce(&local,&global,1,MPI_INT,MPI_MIN,communicator);
    if(rank==0) {
      output << (global ? "PASS" : "FAIL") << " empty-rank async=" << asynchronous
             << " owner=" << owner << " step=" << step << '\n';
      output.flush();
    }
    if(!global) {
      ++failures;
      std::cerr << "rank=" << rank << " async=" << asynchronous << " owner=" << owner
                << " step=" << step << " bias=" << bias
                << " forces=" << globalForces[0][0] << ',' << globalForces[1][0] << '\n';
    }
  }
  return failures;
}

// A one-rank communicator still uses domain decomposition. Reverse the MD
// layout and reorder it between evaluations, including across the first step
// where fixed masses are assigned. Compare force scatter and box derivatives.
std::array<double,38> singleDomain(bool reordered) {
  MPI_Comm self=MPI_COMM_SELF;
  PLMD::Plumed p;
  p.cmd("setMPIComm",&self);
  p.cmd("setNatoms",3);
  p.cmd("setTimestep",0.001);
  p.cmd("setLogFile","/dev/null");
  p.cmd("init");
  p.cmd("readInputLine","c: COM ATOMS=1,2 NOPBC");
  p.cmd("readInputLine","d: DISTANCE ATOMS=c,3 NOPBC");
  p.cmd("readInputLine","b: RESTRAINT ARG=d AT=1.5 KAPPA=2");
  std::array<double,38> result{};
  for(int step=0; step<2; ++step) {
    int indices[3]= {0,1,2};
    if(reordered && step==0) {
      std::swap(indices[0],indices[2]);
    }
    double positions[3][3]= {}, forces[3][3]= {}, masses[3]= {};
    double box[3][3]= {{12,0,0},{0,12,0},{0,0,12}}, virial[3][3]= {};
    p.cmd("setStep",step);
    p.cmd("setAtomsNlocal",3);
    p.cmd("setAtomsGatindex",indices);
    for(int i=0; i<3; ++i) {
      positions[i][0]=2.0*indices[i];
      masses[i]=indices[i]==1 ? 3.0 : 1.0;
    }
    p.cmd("setPositions",&positions[0][0], {3,3});
    p.cmd("setForces",&forces[0][0], {3,3});
    p.cmd("setMasses",masses, {3});
    p.cmd("setBox",&box[0][0], {3,3});
    p.cmd("setVirial",&virial[0][0], {3,3});
    p.cmd("calc");
    const int start=19*step;
    p.cmd("getBias",&result[start]);
    for(int i=0; i<3; ++i) {
      for(int j=0; j<3; ++j) {
        result[start+1+3*indices[i]+j]=forces[i][j];
        result[start+10+3*i+j]=virial[i][j];
      }
    }
  }
  return result;
}

int main(int argc,char** argv) {
  MPI_Init(&argc,&argv);
  int rank=0,size=0;
  MPI_Comm_rank(MPI_COMM_WORLD,&rank);
  MPI_Comm_size(MPI_COMM_WORLD,&size);
  if(size!=2) {
    MPI_Finalize();
    return 2;
  }
  std::ofstream output;
  if(rank==0) {
    output.open("output");
    if(!output) {
      MPI_Abort(MPI_COMM_WORLD,2);
    }
  }
  int failures=0;
  try {
    for(const char* asynchronous : {
          "no","yes"
        }) {
      for(int owner=0; owner<3; ++owner) {
        failures+=run(MPI_COMM_WORLD,rank,asynchronous,owner,output);
      }
      const auto ordered=singleDomain(false);
      const auto shuffled=singleDomain(true);
      const bool passed=ordered==shuffled && ordered[0]==1.0 && ordered[7]==-2.0;
      failures+=!passed;
      if(rank==0) {
        output << (passed ? "PASS" : "FAIL") << " single-domain async=" << asynchronous << '\n';
      }
    }
  } catch(const std::exception& error) {
    std::cerr << "rank=" << rank << " " << error.what() << '\n';
    MPI_Abort(MPI_COMM_WORLD,3);
  }
  MPI_Finalize();
  return failures ? 1 : 0;
}
