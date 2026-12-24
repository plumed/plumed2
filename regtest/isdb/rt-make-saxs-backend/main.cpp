#include "mpi-test.h"
#include "plumed/core/Action.h"
#include "plumed/core/PlumedMain.h"
#include "plumed/isdb/SAXSDebyeBackend.h"
#include "plumed/tools/Communicator.h"
#include "plumed/tools/Exception.h"
#include <algorithm>
#include <cmath>
#include <exception>
#include <fstream>
#include <string>
#include <vector>

// USEGPU of SAXS and SANS with a backend that runs on the CPU: this tests the part of SAXS that
// uses the backends of the GPU modules (isdb/SAXSDebyeBackend.h), with 2 processes.
// - The results are those of the CPU, with the work on both processes or (SERIAL) on the first.
// - When the backend fails on one process both of them stop with an error, and none waits for the other.
//   After that, the next step is calculated as usual.

namespace PLMD {
namespace saxs_backend_regtest {

// the function that fails on each process, and at which call of start()
struct Failure {
  std::string function;
  int step=0;
};
static Failure failures[2];

class TestBackend :
  public isdb::SAXSDebyeBackend {
  const int rank;
  int step=-1;
  std::vector<double> intensity;
  // for each particle and q value
  std::vector<Vector> gradient;
  void fail(const std::string & function) const {
    if(failures[rank].function==function && failures[rank].step==step) {
      plumed_merror("the backend fails in "+function);
    }
  }
public:
  explicit TestBackend(const Action & action):
    rank(action.comm.Get_rank()) {}
  void start(const std::vector<Vector> & pos,const std::vector<double> & ff,const std::vector<double> & q,unsigned first,unsigned stride,bool) override {
    ++step;
    const std::size_t n=pos.size();
    const std::size_t numq=q.size();
    intensity.assign(numq,0.0);
    gradient.assign(n*numq,Vector(0.0,0.0,0.0));
    fail("start");
    for(std::size_t i=first; i<n; i+=stride) {
      for(std::size_t j=0; j<n; ++j) {
        if(j==i) {
          continue;
        }
        const Vector d=delta(pos[i],pos[j]);
        const double r=d.modulo();
        for(std::size_t k=0; k<numq; ++k) {
          const double w=ff[i*numq+k]*ff[j*numq+k];
          const double sinc=std::sin(q[k]*r)/(q[k]*r);
          intensity[k]+=w*sinc;
          gradient[i*numq+k]+=2.0*w*(sinc-std::cos(q[k]*r))/(r*r)*d;
        }
      }
    }
  }
  void finish(std::vector<double> & sum,std::vector<Vector>* deriv) override {
    fail("finish");
    const std::size_t numq=sum.size();
    const std::size_t n=gradient.size()/numq;
    for(std::size_t k=0; k<numq; ++k) {
      sum[k]+=intensity[k];
      for(std::size_t i=0; deriv && i<n; ++i) {
        (*deriv)[k*n+i]+=gradient[i*numq+k];
      }
    }
  }
  void contract(const std::vector<double> & w,std::vector<Vector> & forces) override {
    fail("contract");
    for(std::size_t i=0; i<forces.size(); ++i) {
      for(std::size_t k=0; k<w.size(); ++k) {
        forces[i]+=w[k]*gradient[i*w.size()+k];
      }
    }
  }
};

static GpuBackendRegistration<isdb::SAXSDebyeBackend,TestBackend> registration("TEST");

const std::string score=" DOSCORE NOISETYPE=GAUSS SIGMA0=0.05 DSIGMA=0 SIGMA_MEAN0=0.0001 TEMP=300 EXPINT1=1.0 EXPINT2=0.8 EXPINT3=0.3";

// a plumed with one SAXS or SANS and a bias on it
class Simulation {
  static constexpr int natoms=10;
  PlumedMain plumed;
  int step=0;
  std::vector<double> positions,masses;
public:
  double bias=0.0;
  std::vector<double> forces,virial;
  Simulation(MPI_Comm comm,const std::string & action,const std::string & options,const bool doscore):
    positions(3*natoms),
    masses(natoms,1.0),
    forces(3*natoms),
    virial(9) {
    int n=natoms;
    plumed.cmd("setMPIComm",&comm);
    plumed.cmd("setNatoms",&n);
    plumed.cmd("setNoVirial");
    plumed.cmd("setLogFile","test.log");
    plumed.cmd("init");
    std::string common=" NOPBC ATOMS=1-10 QVALUE1=0.5 QVALUE2=1.0 QVALUE3=1.7";
    for(int i=0; i<natoms; ++i) {
      // the scattering centers are different, and one of them is negative
      common+=" PARAMETERS"+std::to_string(i+1)+"="+std::to_string(i==3 ? -0.7 : 1.0+0.1*i)+(action=="SAXS" ? ",0.1,-0.2" : "");
    }
    plumed.readInputLine("s: "+action+common+(doscore ? score : "")+options);
    if(doscore) {
      plumed.readInputLine("BIASVALUE ARG=s.score");
    } else {
      plumed.readInputLine("c: CUSTOM ARG=s.q-0,s.q-1,s.q-2 FUNC=100*(x+2*y+3*z) PERIODIC=NO");
      plumed.readInputLine("BIASVALUE ARG=c");
    }
  }
  void calculate() {
    for(int i=0; i<natoms; ++i) {
      positions[3*i+0]=0.5*std::cos(1.7*i+0.1*step);
      positions[3*i+1]=0.5*std::sin(1.7*i);
      positions[3*i+2]=0.2*i;
    }
    std::fill(forces.begin(),forces.end(),0.0);
    const int now=step++;
    plumed.cmd("setStep",now);
    plumed.cmd("setPositions",positions.data(),positions.size());
    plumed.cmd("setMasses",masses.data(),masses.size());
    plumed.cmd("setForces",forces.data(),forces.size());
    plumed.cmd("calc");
    plumed.cmd("getBias",&bias);
  }
};

// the messages of an exception and of those nested in it
std::string messages(const std::exception & e) {
  std::string all(e.what());
  try {
    std::rethrow_if_nested(e);
  } catch(const std::exception & nested) {
    all+=messages(nested);
  }
  return all;
}

int runRank(MPI_Comm world,int,char**) {
  int rank;
  MPI_Comm_rank(world,&rank);
  std::ofstream out("output"+std::to_string(rank));
  const std::string gpu=" USEGPU GPU_BACKEND=TEST";

  for(const std::string action : {
        "SAXS","SANS"
      }) {
    for(const bool doscore : {
          false,true
        }) {
      for(const std::string options : {
            "",
            " SERIAL"
          }) {
        Simulation reference(world,action,"",doscore);
        Simulation simulation(world,action,gpu+options,doscore);
        out<<action<<(doscore ? " DOSCORE" : "")<<options<<":";
        for(int step=0; step<3; ++step) {
          reference.calculate();
          simulation.calculate();
          double error=std::abs(simulation.bias-reference.bias);
          double largest=0.0;
          for(std::size_t i=0; i<reference.forces.size(); ++i) {
            error=std::max(error,std::abs(simulation.forces[i]-reference.forces[i]));
            largest=std::max(largest,std::abs(reference.forces[i]));
          }
          out<<(largest>0.1 && error<1e-9*largest ? " ok" : " WRONG");
        }
        out<<"\n";
      }
    }
  }

  for(const std::string function : {
        "start","finish","contract"
      }) {
    for(int failing=0; failing<2; ++failing) {
      out<<function<<" fails on process "<<failing<<":\n";
      failures[rank]=Failure();
      if(rank==failing) {
        failures[rank].function=function;
        failures[rank].step=1;
      }
      Simulation simulation(world,"SAXS",gpu,true);
      for(int step=0; step<3; ++step) {
        try {
          simulation.calculate();
          out<<"  step "<<step<<": ok\n";
        } catch(const Exception & e) {
          const std::string message(messages(e));
          const bool here=message.find("the backend fails in "+function)!=std::string::npos;
          const bool elsewhere=message.find("the calculation of s on the GPU failed on another process")!=std::string::npos;
          out<<"  step "<<step<<": "<<(here ? "error of the backend" : elsewhere ? "error on another process" : message)<<"\n";
        }
      }
      failures[rank]=Failure();
    }
  }

  // this backend has only double precision
  try {
    Simulation simulation(world,"SAXS",gpu+" PRECISION=FLOAT",false);
    out<<"PRECISION=FLOAT: no error\n";
  } catch(const Exception & e) {
    const bool found=messages(e).find("PRECISION=FLOAT is not available with this GPU backend")!=std::string::npos;
    out<<"PRECISION=FLOAT: "<<(found ? "not available" : messages(e))<<"\n";
  }
  return 0;
}

} // namespace saxs_backend_regtest
} // namespace PLMD

int main(int argc,char** argv) {
  return PLMD::mpi_test::run(argc,argv,2,PLMD::saxs_backend_regtest::runRank);
}
