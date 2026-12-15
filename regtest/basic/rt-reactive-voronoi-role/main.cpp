#include "plumed/wrapper/Plumed.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>

struct System {
  PLMD::Plumed p;
  std::vector<double> x{1,1,1, 3.5,1.2,1, 2.1,3.3,1.4, 1.1,2.2,3.4,
        2.2,1.1,1.05, .9,1.7,1.2, 3.1,1.9,1.1, 3.9,.8,1.3,
        2,3,2.2, 1.6,3.8,1.2, 1.3,2.3,2.6, .8,2.8,3.7,
        1.7,1.9,1.8, 3.2,2.1,2.4};
  std::vector<double> f=std::vector<double>(42), mass=std::vector<double>(14,1);
  std::array<double,9> box{{9,0,0,0,10,0,0,0,11}}, virial{};
  std::array<double,5> v{};
  double energy=0;
  System(std::string cfg, bool independent, bool nopbc, unsigned id,
         bool permuted=false, std::string anchors="13,14", std::string backend="CPU",
         bool roleFirst=false, bool mixed=false) {
    int precision=8,n=14;
    double dt=.00025;
    p.cmd("setRealPrecision",&precision);
    p.cmd("setNatoms",&n);
    p.cmd("setTimestep",&dt);
    p.cmd("setLogFile",("role-"+std::to_string(id)+".log").c_str());
    p.cmd("init");
    auto read=[&](std::string s) {
      p.cmd("readInputLine",s.c_str());
    };
    if(backend=="CUDA") {
      read("LOAD MODULE=gpu_voronoi");
    }
    std::string common=" CENTERS="+std::string(permuted?"4,3,2,1":"1,2,3,4")+
                       " ASSIGNED="+(permuted?"12,11,10,9,8,7,6,5":"5,6,7,8,9,10,11,12")+
                       " REFERENCE=0 BACKEND="+backend+cfg+(nopbc?" NOPBC":"")+(independent?" NO_SHARE":"");
    const std::string small="{RATIONAL R_0=2 NN=6 MM=12}", large="{RATIONAL R_0=2.5 NN=6 MM=12}";
    const bool reverse=anchors=="14,13";
    const std::string switches=mixed ? " SWITCH1="+(reverse?large:small)+" SWITCH2="+(reverse?small:large)
                               : " SWITCH="+small;
    const std::string role=common+" ANCHORS="+anchors+switches;
    const std::string coordination="a: VORONOI_COORDINATION"+common+" POWER=2";
    const std::string population="c: VORONOI_ROLE"+role+" POWER=1";
    // Either the action with external anchors or the shorter request may own the list.
    read(roleFirst ? population : coordination);
    read("b: VORONOI_ROLE"+role+" POWER=0");
    read(roleFirst ? coordination : population);
    read("d: VORONOI_ROLE"+role+" POWER=2 COMPLEMENT="+(reverse?"1,0":"0,1"));
    // Different requested atom lists must still share only the assignment prefix.
    read("e: VORONOI_ROLE"+common+" ANCHORS=14 SWITCH={RATIONAL R_0=2 NN=6 MM=12} POWER=1");
    read("bias: RESTRAINT ARG=a,b,c,d,e AT=1,.4,.8,.6,.5 KAPPA=.1,.4,.5,.2,.3");
    for(unsigned k=0; k<v.size(); ++k) {
      std::string name(1,'a'+k);
      long rank=-1;
      p.cmd("getDataRank "+name,&rank);
      p.cmd("setMemoryForData "+name,&v[k]);
    }
  }
  void eval(int step=7) {
    std::fill(f.begin(),f.end(),0);
    virial.fill(0);
    p.cmd("setStep",&step);
    p.cmd("setPositions",x.data());
    p.cmd("setMasses",mass.data());
    p.cmd("setBox",box.data());
    p.cmd("setForces",f.data());
    p.cmd("setVirial",virial.data());
    p.cmd("prepareCalc");
    p.cmd("performCalcNoUpdate");
    p.cmd("getBias",&energy);
    // A NaN in the second operand of std::max would silently pass a tolerance check.
    const auto finite=[](double value) {
      return std::isfinite(value);
    };
    if(!finite(energy) || !std::all_of(f.begin(),f.end(),finite) ||
        !std::all_of(v.begin(),v.end(),finite) || !std::all_of(virial.begin(),virial.end(),finite)) {
      throw std::runtime_error("non-finite role result");
    }
  }
};

double difference(const System& a,const System& b) {
  double d=std::abs(a.energy-b.energy);
  for(unsigned i=0; i<a.f.size(); ++i) {
    d=std::max(d,std::abs(a.f[i]-b.f[i]));
  }
  for(unsigned i=0; i<a.v.size(); ++i) {
    d=std::max(d,std::abs(a.v[i]-b.v[i]));
  }
  for(unsigned i=0; i<9; ++i) {
    d=std::max(d,std::abs(a.virial[i]-b.virial[i]));
  }
  return d;
}

const std::string buffered=" KAPPA=2 NLIST NL_CUTOFF=2.25 NL_SKIN=.4 NL_STRIDE=5";

// The H atom that doubles as an anchor must receive both contributions.
// Compare a role-owned Verlet list with independent, freshly rebuilt lists.
double neighborHistory(unsigned& id, const std::string& backend) {
  System shared(buffered,false,true,id++,false,"5,13",backend,true);
  System rebuilt(" KAPPA=2 NLIST NL_CUTOFF=2.25 NL_STRIDE=1",true,true,id++,false,"5,13");
  const auto initial=shared.x;
  // At +1.15 in z, center 4 enters the cutoff from outside the original skin.
  const std::array<double,6> shifts{{0.,0.,.05,1.15,.5,0.}};
  double error=0;
  std::array<double,5> before{};
  for(unsigned i=0; i<shifts.size(); ++i) {
    shared.x=initial;
    shared.x[14]+=shifts[i];
    if(i==1) {
      shared.x[36]+=.4;
    }
    rebuilt.x=shared.x;
    shared.eval(6+i);
    rebuilt.eval(6+i);
    error=std::max(error,difference(shared,rebuilt));
    if(i==0) {
      before=shared.v;
    } else if(i==1) {
      if(std::abs(before[2]-shared.v[2])<1.e-5) {
        throw std::runtime_error("role did not respond to its external anchor");
      }
      // Neither the assignment nor the role on anchor 14 uses atom 13.
      error=std::max({error,std::abs(before[0]-shared.v[0]),std::abs(before[4]-shared.v[4])});
    }
  }
  return error;
}

// Partition of unity, nontrivial references, selection ordering, negative
// coefficients, anchor permutation, and their biased Cartesian/box derivatives.
struct Contract : System {
  double result=0;
  Contract(std::string cfg, unsigned id, int power, int mode, bool reorder=false,
           std::string backend="CPU") : System(" KAPPA=2"+cfg,false,false,id,false,"13,14",backend) {
    auto read=[&](const std::string& line) {
      p.cmd("readInputLine",line.c_str());
    };
    std::string common=" CENTERS=1-4 ASSIGNED=5-12 REFERENCE=.2,.4,.7,1.3 KAPPA=2 BACKEND="+backend+cfg+
                       (reorder?" SELECT=2,4 COEFFICIENTS=-.5,2":" SELECT=4,2 COEFFICIENTS=2,-.5")+
                       " POWER="+std::to_string(power);
    if(mode==0) {
      if(power==0) {
        read("contract: CUSTOM ARG=a FUNC=1.5+0*x PERIODIC=NO");
      } else {
        read("contract: VORONOI_COORDINATION"+common);
      }
    } else {
      std::string anchors=reorder?"14,13":"13,14";
      for(unsigned k=0; k<4; ++k) {
        unsigned a=k/2,b=k%2;
        if(reorder) {
          std::swap(a,b);
        }
        read("part"+std::to_string(k)+": VORONOI_ROLE"+common+" ANCHORS="+anchors+
             " SWITCH={RATIONAL R_0=2 NN=6 MM=12} COMPLEMENT="+std::to_string(a)+","+std::to_string(b));
      }
      read("contract: COMBINE ARG=part0,part1,part2,part3 PERIODIC=NO");
    }
    read("contract_bias: RESTRAINT ARG=contract AT=.3 KAPPA=.7");
    long rank=-1;
    p.cmd("getDataRank contract",&rank);
    p.cmd("setMemoryForData contract",&result);
  }
};

// A shared proton gives an exactly neutral site with a nonzero linear slope.
// Compare the additional bias forces against the same system without the probe.
void checkNeutralSite(unsigned& id, const std::string& backend) {
  System base(" KAPPA=2",false,true,id++,false,"13,14",backend);
  base.x[3]=3;
  base.x[4]=base.x[5]=1;
  base.x[12]=2;
  base.x[13]=base.x[14]=1;
  base.eval();
  for(int power=1; power<=2; ++power) {
    System probe(" KAPPA=2",false,true,id++,false,"13,14",backend);
    probe.x=base.x;
    const std::string input="site: VORONOI_ROLE CENTERS=1,2 ASSIGNED=5 SELECT=1 REFERENCE=0.5"
                            " KAPPA=2 NOPBC ANCHORS=13 SWITCH={RATIONAL R_0=2} BACKEND="+backend+
                            " POWER="+std::to_string(power);
    probe.p.cmd("readInputLine",input.c_str());
    probe.p.cmd("readInputLine","extra: BIASVALUE ARG=site");
    probe.eval();
    if(std::abs(probe.energy-base.energy)>1.e-12 ||
        (power==1 ? std::abs(probe.f[12]-base.f[12])<1.e-4 : difference(base,probe)>1.e-12)) {
      throw std::runtime_error("incorrect derivative at zero role defect");
    }
  }
}

bool rejects(const std::string& suffix, const std::string& diagnostic, unsigned id) {
  try {
    PLMD::Plumed p;
    p.cmd("setNatoms",14);
    p.cmd("setTimestep",.001);
    p.cmd("setLogFile",("invalid-"+std::to_string(id)+".log").c_str());
    p.cmd("init");
    p.cmd("readInputLine",("r: VORONOI_ROLE CENTERS=1-4 ASSIGNED=5-12 KAPPA=2 REFERENCE=0 "+suffix).c_str());
  } catch(const std::exception& error) {
    if(std::string(error.what()).find(diagnostic)==std::string::npos) {
      throw;
    }
    return true;
  }
  return false;
}

int main() {
  unsigned id=0;
  double fd=0,vd=0,parity=0,expected=0,anchorResponse=1,partition=0;
  const char* gpuSetting=std::getenv("RV_TEST_CUDA");
  const bool gpu=gpuSetting && *gpuSetting;
  checkNeutralSite(id,"CPU");
  if(gpu) {
    checkNeutralSite(id,"CUDA");
  }
  double history=neighborHistory(id,"CPU");
  if(gpu) {
    history=std::max(history,neighborHistory(id,"CUDA"));
  }
  const std::string certified=" ASSIGNMENT=ENTMAX15 CERTIFIED CERTIFICATE_SKIN=.08"
                              " CERTIFICATE_RADIUS=3 CERTIFICATE_BLOCK_LENGTH=3 CERTIFICATE_EVENTS";
  const std::array<std::string,5> methods{{
      " KAPPA=2", buffered, " KAPPA=2 ASSIGNMENT=ENTMAX15", " KSV KAPPA=2", " KAPPA=2"+certified
    }};
  const bool cases[][2]= {{false,false},{false,true},{true,false},{true,true}};
  for(const auto& cfg: methods) {
    const bool orthorhombic=cfg.find("CERTIFIED")!=std::string::npos || cfg.find("KSV")!=std::string::npos;
    for(const auto& test: cases) {
      const bool nopbc=test[0], mixed=test[1];
      System a(cfg,false,nopbc,id++,false,"13,14","CPU",false,mixed);
      System b(cfg,true,nopbc,id++,false,"13,14","CPU",false,mixed);
      System c(cfg,false,nopbc,id++,true,"14,13","CPU",false,mixed);
      a.eval();
      b.eval();
      c.eval();
      parity=std::max({parity,difference(a,b),difference(a,c)});
      double count=0;
      for(unsigned i=0; i<4; ++i) {
        double product=1;
        for(unsigned j=12; j<14; ++j) {
          double r2=0;
          for(unsigned k=0; k<3; ++k) {
            r2+=std::pow(a.x[3*i+k]-a.x[3*j+k],2);
          }
          product/=1+std::pow(r2/(mixed && j==13 ? 6.25 : 4.),3);
        }
        count+=product;
      }
      // PLUMED's rational switch includes a small finite-cutoff stretching.
      expected=std::max(expected,std::abs(count-a.v[1]));
      const auto x=a.x;
      const auto force=a.f;
      const auto box=a.box;
      const auto virial=a.virial;
      const double h=1e-6;
      for(unsigned i=0; i<x.size(); ++i) {
        a.x=x;
        a.x[i]+=h;
        a.eval();
        double plus=a.energy;
        a.x[i]-=2*h;
        a.eval();
        fd=std::max(fd,std::abs(force[i]+(plus-a.energy)/(2*h)));
      }
      for(unsigned i=0; i<3; ++i)
        for(unsigned j=0; j<3; ++j) {
          if(i!=j && !nopbc && orthorhombic) {
            continue;
          }
          double e[2];
          for(unsigned side=0; side<2; ++side) {
            double strain=side==0?h:-h;
            a.x=x;
            a.box=box;
            for(unsigned atom=0; atom<14; ++atom) {
              a.x[3*atom+j]+=strain*x[3*atom+i];
            }
            for(unsigned row=0; row<3; ++row) {
              a.box[3*row+j]+=strain*box[3*row+i];
            }
            a.eval();
            e[side]=a.energy;
          }
          vd=std::max(vd,std::abs(virial[3*i+j]-(e[0]-e[1])/(2*h)));
        }
      a.x=x;
      a.box=box;
      a.eval();
      double before=a.v[2],occupation=a.v[0];
      a.x[36]+=.15;
      a.eval();
      b.x=a.x;
      b.eval();
      anchorResponse=std::min(anchorResponse,std::abs(before-a.v[2]));
      parity=std::max({parity,std::abs(occupation-a.v[0]),difference(a,b)});
      if(!nopbc) {
        a.x=x;
        a.eval();
        b.x=x;
        for(unsigned i=0; i<14; ++i) {
          b.x[3*i]+=box[0]*(int(i%3)-1);
        }
        b.eval();
        parity=std::max(parity,difference(a,b));
      }
      if(gpu) {
        System g(cfg,false,nopbc,id++,false,"13,14","CUDA",false,mixed);
        a.x=x;
        a.box=box;
        a.eval();
        g.eval();
        parity=std::max(parity,difference(a,g));
        g.x[36]+=.15;
        a.x=g.x;
        g.eval();
        a.eval();
        parity=std::max(parity,difference(a,g));
      }
    }
  }
  if(gpu) {
    // More rows than a single batch, with different sensitivities. Compare
    // the combined force and virial with independent single-row actions.
    System shared(" KAPPA=2",false,false,id++,false,"13,14","CUDA");
    System separate(" KAPPA=2",true,false,id++,false,"13,14","CUDA");
    System* systems[]= {&shared,&separate};
    for(auto* sys: systems) {
      const std::string options=sys==&shared ? "" : " NO_SHARE";
      for(int i=0; i<7; ++i) {
        const auto label="extra"+std::to_string(i);
        const auto line=label+": VORONOI_ROLE CENTERS=1-4 ASSIGNED=5-12 REFERENCE=0 KAPPA=2 "
                        "BACKEND=CUDA ANCHORS=13 SWITCH={RATIONAL R_0="+std::to_string(1.1+0.1*i)+"}"+options;
        sys->p.cmd("readInputLine",line.c_str());
        sys->p.cmd("readInputLine",("RESTRAINT ARG="+label+" AT=0 KAPPA=0.1").c_str());
      }
      sys->eval();
    }
    parity=std::max(parity,difference(shared,separate));
    for(auto* sys: systems) {
      sys->x[36]+=.25;
      sys->box[0]+=.5;
      sys->eval();
    }
    parity=std::max(parity,difference(shared,separate));
  }
  const std::array<std::string,2> partitions{{"",certified}};
  for(const auto& cfg: partitions) {
    for(int power=0; power<=2; ++power) {
      Contract a(cfg,id++,power,0),b(cfg,id++,power,1),c(cfg,id++,power,1,true);
      a.eval();
      b.eval();
      c.eval();
      if(!std::isfinite(a.result) || !std::isfinite(b.result) || !std::isfinite(c.result)) {
        throw std::runtime_error("non-finite role partition");
      }
      partition=std::max({partition,difference(a,b),difference(a,c),
                          std::abs(a.result-b.result),std::abs(a.result-c.result)});
      if(gpu) {
        Contract d(cfg,id++,power,1,true,"CUDA");
        d.eval();
        if(!std::isfinite(d.result)) {
          throw std::runtime_error("non-finite CUDA role partition");
        }
        partition=std::max({partition,difference(a,d),std::abs(a.result-d.result)});
      }
    }
  }
  bool rejected=true;
  const std::string contact=" SWITCH={RATIONAL R_0=2}";
  const std::string base="ANCHORS=13"+contact;
  const auto checkInvalid=[&](const std::string& option, const std::string& expectedError) {
    rejected=rejects(option,expectedError,id++) && rejected;
  };
  checkInvalid(contact,"ANCHORS must contain");
  checkInvalid("ANCHORS=13","SWITCH is required");
  checkInvalid(base+" SWITCH1={RATIONAL R_0=2}","do not combine SWITCH");
  checkInvalid("ANCHORS=13,14 SWITCH1={RATIONAL R_0=2}","missing SWITCH2");
  checkInvalid("ANCHORS=13,14 SWITCH2={RATIONAL R_0=2}","missing SWITCH1");
  checkInvalid("ANCHORS=13,13"+contact,"ANCHORS contains duplicate");
  checkInvalid(base+" COMPLEMENT=2","COMPLEMENT values");
  checkInvalid(base+" POWER=3","POWER must be");
  checkInvalid(base+" SELECT=14","SELECT must also be present");
  checkInvalid("ANCHORS=13,14"+contact+" COMPLEMENT=0,0,1","COMPLEMENT must contain");
  checkInvalid(base+" SELECT=1,2 COEFFICIENTS=1,2,3","COEFFICIENTS must contain");
  checkInvalid(base+" KSV NLIST NL_CUTOFF=2 NL_STRIDE=1","without NLIST");
  // Anchors already in the center pool must not duplicate requested atoms.
  System same(" KAPPA=2",false,false,id++,false,"1,3");
  same.eval();
  bool finite=std::isfinite(same.energy);
  for(double f:same.f) {
    finite=finite && std::isfinite(f);
  }
  std::ofstream detail("metrics.txt");
  detail<<"coordinate_fd "<<fd<<"\nstrain_fd "<<vd
        <<"\nneighbor_history "<<history<<"\nparity "<<parity
        <<"\nrole_count_reference "<<expected<<"\nanchor_response "<<anchorResponse
        <<"\npartition_force_virial "<<partition<<"\ninvalid_inputs_rejected "<<rejected<<"\n";
  const bool ok=finite && rejected && history<2e-9 && partition<2e-9 && fd<2e-5 && vd<2e-5 &&
                parity<2e-9 && expected<2e-4 && anchorResponse>1e-5;
  std::ofstream out("output");
  out<<(ok?"PASS":"FAIL")<<"\n";
  return ok?0:1;
}
