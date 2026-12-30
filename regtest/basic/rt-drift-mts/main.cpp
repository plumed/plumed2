#include "plumed/wrapper/Plumed.h"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

struct Result {
  std::vector<double> drift, expected, forces;
};

static Result run(int stride, bool dense, bool reorder=false) {
  Result result;
  const std::string tag=std::to_string(stride)+(dense?"-dense":"-sparse")+(reorder?"-reorder":"");
  {
    PLMD::Plumed p;
    int n=2;
    double dt=0.002;
    p.cmd("setNatoms",n);
    p.cmd("setMDEngine","test");
    p.cmd("setTimestep",dt);
    p.cmd("setLogFile",("log-"+tag).c_str());
    p.cmd("init");
    std::string input="d: DISTANCE ATOMS=1,2\n";
    input+="b: RESTRAINT ARG=d AT=0.5 KAPPA=10 STRIDE="+std::to_string(stride)+"\n";
    if(dense) {
      input+="PRINT ARG=d STRIDE=1 FILE=cv-"+tag+"\n";
    }
    input+="EFFECTIVE_ENERGY_DRIFT PRINT_STRIDE="+std::to_string(stride)+" FILE=eff-"+tag+" FMT=%24.16e\n";
    p.cmd("readInputLines",input.c_str());
    double work=0.0, previousForce=0.0, previousX=0.0, initialBias=0.0;
    for(int step=0; step<=64; ++step) {
      p.cmd("setStep",step);
      // Keep positions and displacements exact under the periodic image
      // arithmetic in these releases. The restraint stays within one image.
      const double raw=0.65+0.001*step+0.01*std::sin(0.3*step);
      const double x=std::ldexp(std::round(std::ldexp(raw,20)),-20);
      const bool swapped=reorder && step%2;
      int indices[2]= {swapped?1:0,swapped?0:1};
      double positions[6]= {}, forces[6]= {}, masses[2]= {1,1}, charges[2]= {0,0};
      positions[swapped?0:3]=x;
      double box[9]= {4,0,0,0,4,0,0,0,4},virial[9]= {};
      p.cmd("setAtomsNlocal",n);
      p.cmd("setAtomsGatindex",indices, {2});
      p.cmd("setPositions",positions, {2,3});
      p.cmd("setForces",forces, {2,3});
      p.cmd("setMasses",masses, {2});
      p.cmd("setCharges",charges, {2});
      p.cmd("setBox",box, {3,3});
      p.cmd("setVirial",virial, {3,3});
      p.cmd("calc");
      const double force=forces[swapped?0:3];
      const double analyticalForce=(step%stride==0 ? -stride*10*(x-0.5) : 0.0);
      result.forces.push_back(force-analyticalForce);
      result.forces.push_back(forces[swapped?3:0]+analyticalForce);
      const double bias=5*(x-0.5)*(x-0.5);
      if(step==0) {
        initialBias=bias;
      } else {
        work+=0.5*(x-previousX)*(analyticalForce+previousForce);
      }
      if(step%stride==0) {
        result.expected.push_back(work+bias-initialBias);
      }
      previousX=x;
      previousForce=analyticalForce;
    }
  }
  std::ifstream in("eff-"+tag);
  std::string line;
  while(std::getline(in,line)) {
    if(line.empty() || line[0]=='#') {
      continue;
    }
    std::istringstream row(line);
    double time,value;
    if(!(row>>time>>value) || !std::isfinite(value)) {
      result.drift.clear();
      break;
    }
    result.drift.push_back(value);
  }
  return result;
}

static double difference(const std::vector<double>& a,const std::vector<double>& b) {
  if(a.size()!=b.size() || a.empty()) {
    return 1e10;
  }
  double error=0;
  for(unsigned i=0; i<a.size(); ++i) {
    const double diff=std::fabs(a[i]-b[i]);
    if(!std::isfinite(diff)) {
      return 1e10;
    }
    error=std::max(error,diff);
  }
  return error;
}

int main() {
  std::ofstream out("output");
  bool all=true;
  for(const int stride : {
        1,2,4,8,16,32
      }) {
    const auto sparse=run(stride,false);
    const auto dense=run(stride,true);
    const auto shuffled=run(stride,false,true);
    const std::vector<double> zeros(sparse.forces.size(),0.0);
    const bool forces=difference(sparse.forces,zeros)<1e-12
                      && difference(dense.forces,zeros)<1e-12
                      && difference(shuffled.forces,zeros)<1e-12;
    const bool work=difference(sparse.drift,sparse.expected)<1e-12
                    && difference(dense.drift,dense.expected)<1e-12
                    && difference(shuffled.drift,shuffled.expected)<1e-12;
    const bool monitor=difference(sparse.drift,dense.drift)<1e-12
                       && difference(sparse.drift,shuffled.drift)<1e-12;
    out<<"stride "<<stride<<" forces "<<(forces?"PASS":"FAIL")
       <<" independent-work "<<(work?"PASS":"FAIL")
       <<" monitor-invariance "<<(monitor?"PASS":"FAIL")<<"\n";
    all=all && forces && work && monitor;
  }
  out<<(all?"PASS":"FAIL")<<"\n";
}
