#include "plumed/wrapper/Plumed.h"
#include <mpi.h>
#include <array>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <limits>
#include <string>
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

// Keep the mass-3 atom moving in the MD layout. Only three of four atoms
// are requested after the initial shareAll().
std::array<double,44> singleDomain(bool reordered) {
  MPI_Comm self=MPI_COMM_SELF;
  PLMD::Plumed p;
  p.cmd("setMPIComm",&self);
  p.cmd("setNatoms",4);
  p.cmd("setTimestep",0.001);
  p.cmd("setLogFile","/dev/null");
  p.cmd("init");
  p.cmd("readInputLine","c: COM ATOMS=1,2 NOPBC");
  p.cmd("readInputLine","d: DISTANCE ATOMS=c,3 NOPBC");
  p.cmd("readInputLine","b: RESTRAINT ARG=d AT=1.5 KAPPA=2");
  std::array<double,44> result{};
  for(int step=0; step<2; ++step) {
    int indices[4]= {0,1,2,3};
    if(reordered) {
      std::swap(indices[1],indices[step==0 ? 0 : 3]);
    }
    double positions[4][3]= {}, forces[4][3]= {}, masses[4]= {};
    double box[3][3]= {{12,0,0},{0,12,0},{0,0,12}}, virial[3][3]= {};
    p.cmd("setStep",step);
    p.cmd("setAtomsNlocal",4);
    p.cmd("setAtomsGatindex",indices);
    for(int i=0; i<4; ++i) {
      positions[i][0]=(2.0+step)*indices[i];
      masses[i]=indices[i]==1 ? 3.0 : 1.0;
    }
    p.cmd("setPositions",&positions[0][0], {4,3});
    p.cmd("setForces",&forces[0][0], {4,3});
    p.cmd("setMasses",masses, {4});
    p.cmd("setBox",&box[0][0], {3,3});
    p.cmd("setVirial",&virial[0][0], {3,3});
    p.cmd("calc");
    const int start=22*step;
    p.cmd("getBias",&result[start]);
    for(int i=0; i<4; ++i) {
      for(int j=0; j<3; ++j) {
        result[start+1+3*indices[i]+j]=forces[i][j];
      }
    }
    for(int i=0; i<3; ++i) {
      for(int j=0; j<3; ++j) {
        result[start+13+3*i+j]=virial[i][j];
      }
    }
  }
  return result;
}

// A shuffled asynchronous receive used to call Value::set even on one rank.
bool checkLocalInput(bool trace) {
  MPI_Comm self=MPI_COMM_SELF;
  PLMD::Plumed p;
  p.cmd("setMPIComm",&self);
  p.cmd("setTimestep",0.001);
  p.cmd("setLogFile","/dev/null");
  if(trace) {
    p.cmd("setNatoms",2);
  }
  p.cmd("init");
  if(!trace) {
    p.cmd("readInputLine","dd: DOMAIN_DECOMPOSITION NATOMS=2 VALUE1=v UNIT1=number PERIODIC1=0,1 CONSTANT1=False ROLE1=v");
  }
  long rank=0;
  double input[2]= {trace ? std::numeric_limits<double>::quiet_NaN() : 1.25,0.5};
  double output[2]= {};
  int indices[2]= {1,0};
  p.cmd(trace ? "getDataRank posx" : "getDataRank v",&rank);
  p.cmd(trace ? "setMemoryForData posx" : "setMemoryForData v",output, {2});
  p.cmd("setStep",0);
  p.cmd("setAtomsNlocal",2);
  p.cmd("setAtomsGatindex",indices);
  p.cmd(trace ? "setPositionsX" : "setValue v",input, {2});
  try {
    p.cmd("calc");
  } catch(const PLMD::Plumed::Exception& error) {
    const std::string message=error.what();
    return trace && message.find("phase=forward after_action=posx ")!=std::string::npos &&
           message.find("field=value element=1 ")!=std::string::npos;
  }
  return !trace && std::abs(output[0]-0.5)<1e-12 && std::abs(output[1]-0.25)<1e-12;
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
      bool passed=ordered==shuffled && std::abs(ordered[0]-1.0)<1e-12 &&
                  std::abs(ordered[7]+2.0)<1e-12 && std::abs(ordered[22]-5.0625)<1e-12;
      if(std::string(asynchronous)=="yes") {
        const bool periodic=checkLocalInput(false);
        const bool traced=checkLocalInput(true);
        if(!periodic || !traced) {
          std::cerr << "local periodic=" << periodic << " nonfinite trace=" << traced << '\n';
          passed=false;
        }
      }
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
