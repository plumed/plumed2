#include "plumed/wrapper/Plumed.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <exception>
#include <utility>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

struct System {
  PLMD::Plumed p;
  std::vector<double> x{1,1,1, 3.5,1.2,1, 2.1,3.3,1.4, 1.1,2.2,3.4,
        2.2,1.1,1.05, .9,1.7,1.2, 3.1,1.9,1.1, 3.9,.8,1.3,
        2,3,2.2, 1.6,3.8,1.2, 1.3,2.3,2.6, .8,2.8,3.7};
  std::vector<double> f=std::vector<double>(36), masses=std::vector<double>(12,1.0);
  std::array<double,9> box{{9,0,0,0,10,0,0,0,11}}, virial{};
  std::array<double,5> values{};
  double energy=0;
  System(std::string options, bool shared, bool nopbc, unsigned id, bool fourier=false, std::string fourierExtra="") {
    int precision=8, atoms=12;
    double dt=.00025;
    p.cmd("setRealPrecision",&precision);
    p.cmd("setNatoms",&atoms);
    p.cmd("setTimestep",&dt);
    p.cmd("setLogFile",("system-"+std::to_string(id)+".log").c_str());
    p.cmd("init");
    const std::string common=" CENTERS=1,2,3,4 ASSIGNED=5,6,7,8,9,10,11,12 REFERENCE=2 BACKEND=CPU";
    const std::string mode=std::string(shared ? "" : " NO_SHARE")+(nopbc ? " NOPBC" : "");
    const auto read=[&](const std::string& line) {
      p.cmd("readInputLine",line.c_str());
    };
    read("a: VORONOI_COORDINATION"+common+options+mode+" POWER=2");
    read("b: VORONOI_DISTANCE"+common+options+mode+" GROUP1=1,2,3,4 REDUCTION="+(shared && options.find("ENTMAX15")!=std::string::npos ? "SPARSE_PAIR" : "PAIR"));
    read("c: VORONOI_DISTANCE"+common+options+mode+" GROUP1=1,2,3,4 REDUCTION="+(fourier ? "FOURIER FOURIER_EPS="+(fourierExtra.empty() ? std::string("0.01") : fourierExtra) : "DIPOLE DIPOLE_EPS=0.001"));
    // Different normalization/score on the same atoms must not share assignment results.
    read("d: VORONOI_COORDINATION"+common+mode+" KAPPA=2 POWER=2");
    read("e: VORONOI_COORDINATION"+common+mode+" SCORE=GAUSSIAN SIGMA=0.55 POWER=2");
    read("bias: RESTRAINT ARG=a,b,c,d,e AT=0.2,0.3,0.4,0.2,0.1 KAPPA=1,0.2,0.1,0.3,0.2");
    for(unsigned i=0; i<values.size(); ++i) {
      std::string label(1,'a'+i);
      long rank=-1;
      p.cmd("getDataRank "+label,&rank);
      p.cmd("setMemoryForData "+label,&values[i]);
    }
  }
  void evaluate(int step=7) {
    std::fill(f.begin(),f.end(),0);
    virial.fill(0);
    p.cmd("setStep",&step);
    p.cmd("setPositions",x.data());
    p.cmd("setMasses",masses.data());
    p.cmd("setBox",box.data());
    p.cmd("setForces",f.data());
    p.cmd("setVirial",virial.data());
    p.cmd("prepareCalc");
    p.cmd("performCalcNoUpdate");
    p.cmd("getBias",&energy);
    // A NaN residual can be silently ignored by std::max.
    const auto finite=[](const auto& data) {
      return std::all_of(data.begin(),data.end(),[](double v) {
        return std::isfinite(v);
      });
    };
    if(!std::isfinite(energy) || !finite(values) || !finite(f) || !finite(virial)) {
      throw std::runtime_error("non-finite Voronoi regression result");
    }
  }
};

// Permute each reference with its center. Both neutral reductions must accept
// either ordering and must reject an actual change to the total reference.
static bool checkNeutrality(const std::string& reduction,bool interleaved,bool charged) {
  std::string centers,reference;
  for(unsigned j=0; j<1000; ++j) {
    const unsigned i=interleaved ? 500*(j%2)+j/2 : j;
    if(j!=0) {
      centers+=",";
      reference+=",";
    }
    centers+=std::to_string(i+1);
    reference+=(charged && i==0) ? "0.100001" : i<500 ? "0.1" : "0.9";
  }
  PLMD::Plumed p;
  p.cmd("setNatoms",1500);
  p.cmd("setTimestep",0.001);
  p.cmd("setLogFile","neutrality.log");
  p.cmd("init");
  const std::string input="d: VORONOI_DISTANCE CENTERS="+centers+" REFERENCE="+reference+
                          " ASSIGNED=1001-1500 GROUP1=1-1000 KAPPA=3 BACKEND=CPU REDUCTION="+reduction;
  try {
    p.cmd("readInputLine",input.c_str());
  } catch(const std::exception& e) {
    return charged && std::string(e.what()).find("requires a neutral pool")!=std::string::npos;
  }
  return !charged;
}

int main() {
  for(const std::string reduction : {
        "DIPOLE","FOURIER"
      }) {
    for(bool interleaved : {
          false,true
        }) {
      for(bool charged : {
            false,true
          }) {
        if(!checkNeutrality(reduction,interleaved,charged)) {
          std::cerr<<"Unexpected neutrality decision for "<<reduction
                   <<", interleaved="<<interleaved<<", charged="<<charged<<"\n";
          return 1;
        }
      }
    }
  }
  unsigned id=0;
  double fd=0,vd=0,sharing=0;
  for(const std::string cfg: {
        " KAPPA=2", " SCORE=GAUSSIAN SIGMA=0.5", " KAPPA=2 ASSIGNMENT=ENTMAX15", " SCORE=GAUSSIAN SIGMA=0.8 ASSIGNMENT=ENTMAX15", " KAPPA=2 ASSIGNMENT=ENTMAX15 CERTIFIED CERTIFICATE_SKIN=0.08", " KAPPA=2 ASSIGNMENT=ENTMAX15 CERTIFIED CERTIFICATE_SKIN=0.08 CERTIFICATE_RADIUS=3"
      }) {
    for(const bool nopbc: {
          false,true
        }) {
      System a(cfg,true,nopbc,id++), b(cfg,false,nopbc,id++);
      for(unsigned frame=0; frame<3; ++frame) {
        a.x[12]+=.011;
        b.x=a.x;
        a.evaluate();
        b.evaluate();
        for(unsigned i=0; i<36; ++i) {
          sharing=std::max(sharing,std::abs(a.f[i]-b.f[i]));
        }
        for(unsigned i=0; i<5; ++i) {
          sharing=std::max(sharing,std::abs(a.values[i]-b.values[i]));
        }
        for(unsigned i=0; i<9; ++i) {
          sharing=std::max(sharing,std::abs(a.virial[i]-b.virial[i]));
        }
      }
      const auto x=a.x, forces=a.f;
      const auto box=a.box, virial=a.virial;
      const double h=1e-6;
      for(unsigned i=0; i<x.size(); ++i) {
        a.x=x;
        a.x[i]+=h;
        a.evaluate();
        const double plus=a.energy;
        a.x[i]-=2*h;
        a.evaluate();
        const double minus=a.energy;
        fd=std::max(fd,std::abs(forces[i]+(plus-minus)/(2*h)));
      }
      for(unsigned first=0; first<3; ++first) {
        for(unsigned second=0; second<3; ++second) {
          if(!nopbc && first!=second) {
            continue;  // dipole rejects triclinic cells explicitly
          }
          double e[2];
          for(unsigned side=0; side<2; ++side) {
            const double strain=side==0 ? h : -h;
            a.x=x;
            a.box=box;
            for(unsigned atom=0; atom<12; ++atom) {
              a.x[3*atom+second]+=strain*x[3*atom+first];
            }
            for(unsigned row=0; row<3; ++row) {
              a.box[3*row+second]+=strain*box[3*row+first];
            }
            a.evaluate();
            e[side]=a.energy;
          }
          vd=std::max(vd,std::abs(virial[3*first+second]-(e[0]-e[1])/(2*h)));
        }
      }
    }
  }
  double certificateError=0.0;
  for(const bool nopbc: {
        false,true
      }) {
    for(const std::string sharpness: {
          "3","8"
        }) {
      std::vector<std::string> radii{"0","0.3","3","30"};
      if(nopbc) {
        // Force out-of-range bin indices first for a center, then only for
        // an assigned atom. Both searches must fall back to the full pool.
        radii.push_back("1e-9");
        radii.push_back("3.6e-9");
      }
      for(const auto& radius:radii) {
        const std::string options=" KAPPA="+sharpness+" ASSIGNMENT=ENTMAX15";
        System full(options,true,nopbc,id++);
        System certified(options+" CERTIFIED CERTIFICATE_SKIN=0.08 CERTIFICATE_RADIUS="+radius,true,nopbc,id++);
        const auto initial=full.x;
        for(unsigned frame=0; frame<80; ++frame) {
          full.x=initial;
          for(unsigned k=0; k<full.x.size(); ++k) {
            full.x[k]+=.04*std::sin(.2*frame+.7*k);
          }
          if(frame==20 || frame==40) {
            full.x[12]+=1.6; // move a proton to a competing center, then roll back
          }
          if(frame>=50 && !nopbc) {
            full.box[0]=9.1; // a box change must invalidate the epoch
          }
          if(frame>=60 && !nopbc) {
            for(unsigned atom=0; atom<12; ++atom) {
              full.x[3*atom]+=full.box[0]*(int(atom%3)-1);
            }
          }
          certified.x=full.x;
          certified.box=full.box;
          full.evaluate();
          certified.evaluate(); // repeated same-step coordinates must be rechecked
          for(unsigned k=0; k<full.f.size(); ++k) {
            certificateError=std::max(certificateError,std::abs(full.f[k]-certified.f[k]));
          }
          for(unsigned k=0; k<full.virial.size(); ++k) {
            certificateError=std::max(certificateError,std::abs(full.virial[k]-certified.virial[k]));
          }
          for(unsigned k=0; k<full.values.size(); ++k) {
            certificateError=std::max(certificateError,std::abs(full.values[k]-certified.values[k]));
          }
        }
      }
    }
  }
  double fourierFd=0, fourierStrain=0, fourierPeriodic=0;
  for(const std::string cfg: {
        " KAPPA=2", " KAPPA=2 ASSIGNMENT=ENTMAX15", " SCORE=GAUSSIAN SIGMA=0.8 ASSIGNMENT=ENTMAX15"
      }) {
    System system(cfg,true,false,id++,true);
    system.box= {{9,.7,.2,.3,10,.4,.1,.2,11}};
    system.evaluate();
    const auto original=system.x, force=system.f;
    const auto cell=system.box, stress=system.virial;
    const auto values=system.values;
    const double h=1e-6;
    for(unsigned k=0; k<original.size(); ++k) {
      system.x=original;
      system.x[k]+=h;
      system.evaluate();
      const double plus=system.energy;
      system.x[k]-=2*h;
      system.evaluate();
      fourierFd=std::max(fourierFd,std::abs(force[k]+(plus-system.energy)/(2*h)));
    }
    for(unsigned a=0; a<3; ++a) {
      for(unsigned b=0; b<3; ++b) {
        double energies[2];
        for(unsigned side=0; side<2; ++side) {
          const double strain=side==0 ? h : -h;
          system.x=original;
          system.box=cell;
          for(unsigned atom=0; atom<12; ++atom) {
            system.x[3*atom+b]+=strain*original[3*atom+a];
          }
          for(unsigned row=0; row<3; ++row) {
            system.box[3*row+b]+=strain*cell[3*row+a];
          }
          system.evaluate();
          energies[side]=system.energy;
        }
        fourierStrain=std::max(fourierStrain,std::abs(stress[3*a+b]-(energies[0]-energies[1])/(2*h)));
      }
    }
    system.x=original;
    system.box=cell;
    for(unsigned atom=0; atom<12; ++atom) {
      for(unsigned axis=0; axis<3; ++axis) {
        system.x[3*atom+axis]+=.37*(axis+1);
        for(unsigned row=0; row<3; ++row) {
          system.x[3*atom+axis]+=(int((atom+row)%3)-1)*cell[3*row+axis];
        }
      }
    }
    system.evaluate();
    for(unsigned k=0; k<force.size(); ++k) {
      fourierPeriodic=std::max(fourierPeriodic,std::abs(force[k]-system.f[k]));
    }
    for(unsigned k=0; k<values.size(); ++k) {
      fourierPeriodic=std::max(fourierPeriodic,std::abs(values[k]-system.values[k]));
    }
  }
  unsigned fourierRejected=0;
  for(unsigned test=0; test<2; ++test) {
    try {
      System invalid(" KAPPA=2",true,test==0,id++,true,test==1 ? "-1" : "");
    } catch(const std::exception& error) {
      const std::string message=error.what();
      if(message.find(test==0 ? "requires PBC" : "FOURIER_EPS must")!=std::string::npos) {
        ++fourierRejected;
      }
    }
  }
  std::cout<<"fourier_coordinate_fd "<<fourierFd<<" all_nine_strains_fd "<<fourierStrain<<" wrapping_translation "<<fourierPeriodic<<" rejected "<<fourierRejected<<"\n";
  unsigned rejected=0;
  for(const auto& item: std::vector<std::pair<std::string,std::string>> {
  {" KAPPA=2 CERTIFICATE_RADIUS=3", "CERTIFICATE_RADIUS requires"},
  {" KAPPA=2 ASSIGNMENT=ENTMAX15 CERTIFIED CERTIFICATE_SKIN=0.08 CERTIFICATE_RADIUS=-1", "CERTIFICATE_RADIUS must be"},
  {" KAPPA=2 CERTIFIED CERTIFICATE_SKIN=0.08", "CERTIFIED requires ASSIGNMENT"},
  {" KAPPA=2 ASSIGNMENT=ENTMAX15 CERTIFIED", "CERTIFICATE_SKIN must be"},
  {" KAPPA=2 CERTIFICATE_SKIN=0.08", "CERTIFICATE_SKIN requires"},
  {" KAPPA=2 ASSIGNMENT=INVALID", "ASSIGNMENT must be"},
  {" KAPPA=2 SCORE=INVALID", "SCORE must be"},
  {" SCORE=GAUSSIAN", "SIGMA must be"},
  {" KAPPA=2 SCORE=GAUSSIAN SIGMA=0.3", "KAPPA is not used"},
  {" KAPPA=2 ASSIGNMENT=ENTMAX15 NLIST NL_CUTOFF=3 NL_STRIDE=1", "requires full candidates"}
}) {
    try {
      System bad(item.first,true,false,id++);
    } catch(const std::exception& error) {
      if(std::string(error.what()).find(item.second)!=std::string::npos) {
        ++rejected;
      }
    }
  }
  std::cout<<"coordinate_fd "<<fd<<" strain_fd "<<vd<<" certificate_error "<<certificateError<<" sharing "<<sharing<<"\n";
  const bool pass=std::isfinite(fd)&&std::isfinite(vd)&&fd<2e-5&&vd<2e-5&&sharing<1e-10&&certificateError<1e-10&&rejected==10&&fourierFd<2e-5&&fourierStrain<2e-5&&fourierPeriodic<1e-10&&fourierRejected==2;
  std::ofstream out("output");
  out<<(pass ? "PASS" : "FAIL")<<" sparse definitions, mixed caches and derivatives\n";
  return pass ? 0 : 1;
}
