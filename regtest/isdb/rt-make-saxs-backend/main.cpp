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
#include <unistd.h>

// USEGPU of SAXS and SANS with a backend that runs on the CPU: this tests the part of SAXS that
// uses the backends of the GPU modules (isdb/SAXSDebyeBackend.h). There are 2 replicas with 2 processes each,
// or a single simulation with 2 processes.
// - The results are those of the CPU, with the work on both processes or (SERIAL) on the first.
// - When the backend fails on one process the others stop with an error too, and none waits for it, also in the
//   other replica if the replicas communicate. After that, the next step is calculated as usual.

namespace PLMD {
namespace saxs_backend_regtest {

// the function that fails on each process (two for each replica), and at which call of start() (-1: the constructor)
struct Failure {
  std::string function;
  int step=0;
};
static Failure failures[4];

class TestBackend :
  public isdb::SAXSDebyeBackend {
  const int process;
  int step=-1;
  std::vector<double> intensity;
  // for each particle and q value
  std::vector<Vector> gradient;
  void fail(const std::string & function) const {
    if(failures[process].function==function && failures[process].step==step) {
      plumed_merror("the backend fails in "+function);
    }
  }
public:
  explicit TestBackend(const Action & action):
    process(2*action.getReplicaIndex()+action.comm.Get_rank()) {
    fail("create");
    if(failures[process].function=="create, with an exception that is an integer") {
      throw 1;
    }
  }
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

const std::string expint=" EXPINT1=1.0 EXPINT2=0.8 EXPINT3=0.3";
const std::string doscoreOnly=" DOSCORE NOISETYPE=GAUSS SIGMA0=0.05 DSIGMA=0 SIGMA_MEAN0=0.0001 TEMP=300";
const std::string score=expint+doscoreOnly;
const std::string chi2=expint+" EXPERR1=0.1 EXPERR2=0.1 EXPERR3=0.1 CHI2 CHI2ENSEMBLE";

// the processes of a replica, and the first ones of all the replicas (used only if there is more than one)
struct Processes {
  MPI_Comm intra;
  MPI_Comm inter=MPI_COMM_NULL;
  int replica=0;
  int rank=0;
  bool multi=false;
};

// a plumed with one SAXS or SANS and a bias on it
class Simulation {
  static constexpr int natoms=10;
  PlumedMain plumed;
  int step=0;
  std::vector<double> positions,masses;
public:
  double bias=0.0;
  std::vector<double> forces,virial;
  // biased is the component with the bias
  // and before is an action that comes first in the input
  Simulation(Processes p,const std::string & action,const std::string & options,const std::string & biased,const std::string & before=""):
    positions(3*natoms),
    masses(natoms,1.0),
    forces(3*natoms),
    virial(9) {
    int n=natoms;
    if(p.multi) {
      if(p.rank==0) {
        plumed.cmd("GREX setMPIIntercomm",&p.inter);
      }
      plumed.cmd("GREX setMPIIntracomm",&p.intra);
      plumed.cmd("GREX init");
    }
    plumed.cmd("setMPIComm",&p.intra);
    plumed.cmd("setNatoms",&n);
    plumed.cmd("setNoVirial");
    plumed.cmd("setLogFile",("test"+std::to_string(p.replica)+".log").c_str());
    plumed.cmd("init");
    std::string common=" NOPBC ATOMS=1-10 QVALUE1=0.5 QVALUE2=1.0 QVALUE3=1.7";
    for(int i=0; i<natoms; ++i) {
      // the scattering centers are different, and one of them is negative
      common+=" PARAMETERS"+std::to_string(i+1)+"="+std::to_string(i==3 ? -0.7 : 1.0+0.1*i)+(action=="SAXS" ? ",0.1,-0.2" : "");
    }
    if(!before.empty()) {
      plumed.readInputLine(before);
    }
    plumed.readInputLine("s: "+action+common+options);
    if(!biased.empty()) {
      plumed.readInputLine("BIASVALUE ARG=s."+biased);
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
    // only WHOLEMOLECULES uses the periodic images: some of the distances between consecutive atoms are larger than half of the box
    const double box[9]= {1.3,0.0,0.0,0.0,1.3,0.0,0.0,0.0,1.3};
    plumed.cmd("setBox",box,9);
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

std::string reason(const std::exception & e,const std::string & function) {
  const std::string message(messages(e));
  if(message.find("the backend fails in "+function)!=std::string::npos || message.find("cannot use the GPU: unknown error")!=std::string::npos) {
    return "error of the backend";
  }
  // the second one is that of the processes of the same replica when the backend is created
  if(message.find("the calculation of s on the GPU failed on another process")!=std::string::npos ||
      message.find("cannot use the GPU (failure on another rank)")!=std::string::npos) {
    return "error on another process";
  }
  return message;
}

// three steps, the second one with the failure
void steps(std::ostream & out,Simulation & simulation,const std::string & function) {
  for(int step=0; step<3; ++step) {
    try {
      simulation.calculate();
      out<<" ok";
    } catch(const Exception & e) {
      out<<" ["<<reason(e,function)<<"]";
    }
  }
  out<<"\n";
}

int runRank(MPI_Comm world,int,char**) {
  // a process that waits for another one forever is a failure
  alarm(200);
  int worldRank;
  MPI_Comm_rank(world,&worldRank);
  std::ofstream out("output"+std::to_string(worldRank));
  Processes p;
  p.replica=worldRank/2;
  p.rank=worldRank%2;
  MPI_Comm_split(world,p.replica,p.rank,&p.intra);
  MPI_Comm_split(world,p.rank,p.replica,&p.inter);
  const std::string gpu=" USEGPU GPU_BACKEND=TEST";

  // a single simulation, on the first two processes
  if(p.replica==0) {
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
          const std::string base=doscore ? score : "";
          const std::string biased=doscore ? "score" : "";
          Simulation reference(p,action,base,biased);
          Simulation simulation(p,action,base+gpu+options,biased);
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
        out<<function<<" fails on process "<<failing<<":";
        if(p.rank==failing) {
          failures[p.rank].function=function;
          failures[p.rank].step=1;
        }
        Simulation simulation(p,"SAXS",score+gpu,"score");
        steps(out,simulation,function);
        failures[p.rank]=Failure();
      }
    }
    // WHOLEMOLECULES moves the atoms: at the first step PLUMED does not know it yet, the backend has already started, and its work
    // is thrown away. An error of that work does not matter
    for(const std::string function : {
          "nothing","start","finish"
        }) {
      const std::string whole="WHOLEMOLECULES ENTITY0=1-10";
      failures[p.rank].function=function;
      failures[p.rank].step=0;
      Simulation reference(p,"SAXS",score,"score",whole);
      Simulation simulation(p,"SAXS",score+gpu,"score",whole);
      out<<"work thrown away, "<<function<<" fails:";
      for(int step=0; step<3; ++step) {
        reference.calculate();
        try {
          simulation.calculate();
          out<<(std::abs(simulation.bias-reference.bias)<1e-9*std::abs(reference.bias) ? " ok" : " WRONG");
        } catch(const Exception & e) {
          out<<" ["<<reason(e,function)<<"]";
        }
      }
      out<<"\n";
      failures[p.rank]=Failure();
    }
    // this backend has only double precision
    try {
      Simulation simulation(p,"SAXS",gpu+" PRECISION=FLOAT","");
      out<<"PRECISION=FLOAT: no error\n";
    } catch(const Exception & e) {
      const bool found=messages(e).find("PRECISION=FLOAT is not available with this GPU backend")!=std::string::npos;
      out<<"PRECISION=FLOAT: "<<(found ? "not available" : messages(e))<<"\n";
    }
  }

  // two replicas, that can have different inputs: the second process of the first one fails.
  // With NOENSEMBLE they are independent
  p.multi=true;
  const std::string independent=" NOENSEMBLE";
  struct Input {
    std::string options,biased;
  };
  struct {
    std::string name;
    Input replica[2];
  } const cases[]= {
    {"DOSCORE",{{score+gpu,"score"},{score+gpu,"score"}}},
    {"DOSCORE, replica 1 on the CPU",{{score+gpu,"score"},{score,"score"}}},
    {"DOSCORE NOENSEMBLE",{{score+independent+gpu,"score"},{score+independent+gpu,"score"}}},
    {"CHI2ENSEMBLE",{{chi2+gpu,"chi2"},{chi2+gpu,"chi2"}}},
    {"CHI2ENSEMBLE, replica 1 on the CPU",{{chi2+gpu,"chi2"},{chi2,"chi2"}}},
    {"CHI2ENSEMBLE, DOSCORE NOENSEMBLE only in replica 0",{{chi2+doscoreOnly+independent+gpu,"score"},{chi2,"chi2"}}}
  };
  for(const auto & c : cases) {
    const auto & input=c.replica[p.replica];
    for(const std::string function : {
          "nothing","create","create, with an exception that is an integer","start","finish","contract"
        }) {
      if(function=="contract" && c.replica[0].biased!="score") {
        continue;
      }
      if(worldRank==1) {
        failures[worldRank].function=function;
        failures[worldRank].step=function=="create" ? -1 : 1;
      }
      out<<"2 replicas, "<<c.name<<", "<<function<<" fails in replica 0:";
      try {
        Simulation simulation(p,"SAXS",input.options,input.biased);
        steps(out,simulation,function);
      } catch(const Exception & e) {
        out<<" not created ["<<reason(e,function)<<"]\n";
      }
      failures[worldRank]=Failure();
    }
  }
  MPI_Comm_free(&p.inter);
  MPI_Comm_free(&p.intra);
  return 0;
}

} // namespace saxs_backend_regtest
} // namespace PLMD

int main(int argc,char** argv) {
  return PLMD::mpi_test::run(argc,argv,4,PLMD::saxs_backend_regtest::runRank);
}
