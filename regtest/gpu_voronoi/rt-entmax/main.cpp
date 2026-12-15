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
  System(std::string options, bool shared, bool nopbc, unsigned id, bool fourier=false, std::string fourierExtra="", bool gpu=true, std::string units="") {
    int precision=8, atoms=12;
    double dt=.00025;
    p.cmd("setRealPrecision",&precision);
    p.cmd("setNatoms",&atoms);
    p.cmd("setTimestep",&dt);
    p.cmd("setLogFile",("system-"+std::to_string(id)+".log").c_str());
    p.cmd("init");
    const std::string common=" CENTERS=1,2,3,4 ASSIGNED=5,6,7,8,9,10,11,12 REFERENCE=2";
    options+=gpu ? " BACKEND=CUDA" : " BACKEND=CPU";
    const std::string mode=std::string(shared ? "" : " NO_SHARE")+(nopbc ? " NOPBC" : "");
    const auto read=[&](const std::string& line) {
      p.cmd("readInputLine",line.c_str());
    };
    if(!units.empty()) {
      read("UNITS LENGTH="+units);
    }
    if(gpu) {
      read("LOAD MODULE=gpu_voronoi");
    }
    read("a: VORONOI_COORDINATION"+common+options+mode+" POWER=2");
    read("b: VORONOI_DISTANCE"+common+options+mode+" GROUP1=1,2,3,4"+(options.find("KSV")!=std::string::npos ? "" : " REDUCTION="+std::string(shared && options.find("ENTMAX15")!=std::string::npos ? "SPARSE_PAIR" : "PAIR")));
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

int main() {
  unsigned id=0;
  double fd=0,vd=0,sharing=0;
  const auto checkStrain=[&](System& probe, const auto& x, const auto& box, const auto& virial, bool diagonalOnly) {
    const double h=1e-6;
    for(unsigned first=0; first<3; ++first) {
      for(unsigned second=0; second<3; ++second) {
        if(diagonalOnly && first!=second) {
          continue;  // dipole rejects triclinic cells explicitly
        }
        double e[2];
        for(unsigned side=0; side<2; ++side) {
          const double strain=side==0 ? h : -h;
          probe.x=x;
          probe.box=box;
          for(unsigned atom=0; atom<12; ++atom) {
            probe.x[3*atom+second]+=strain*x[3*atom+first];
          }
          for(unsigned row=0; row<3; ++row) {
            probe.box[3*row+second]+=strain*box[3*row+first];
          }
          probe.evaluate();
          e[side]=probe.energy;
        }
        vd=std::max(vd,std::abs(virial[3*first+second]-(e[0]-e[1])/(2*h)));
      }
    }
  };
  // Physical defaults are invariant under input length units. Compare each
  // preset against its fully explicit expansion, including sparse reduction.
  for(const bool gpu: {
        false,true
      }) {
    for(const std::string unit: {
          "nm","A"
        }) {
      const std::string expansion=unit=="A" ?
                                  " KAPPA=3 ASSIGNMENT=ENTMAX15 CERTIFIED CERTIFICATE_EVENTS CERTIFICATE_SKIN="+std::string(gpu ? "0.35" : "0.2")+" CERTIFICATE_RADIUS="+(gpu ? "3.5" : "2.5")+" CERTIFICATE_BLOCK_LENGTH=3" :
                                  " KAPPA=30 ASSIGNMENT=ENTMAX15 CERTIFIED CERTIFICATE_EVENTS CERTIFICATE_SKIN="+std::string(gpu ? "0.035" : "0.02")+" CERTIFICATE_RADIUS="+(gpu ? "0.35" : "0.25")+" CERTIFICATE_BLOCK_LENGTH=0.3";
      System preset(" KSV",true,false,id++,false,"",gpu,unit);
      System explicitOptions(expansion,true,false,id++,false,"",gpu,unit);
      for(double& value:preset.x) {
        value*=0.1;
      }
      for(double& value:preset.box) {
        value*=0.1;
      }
      explicitOptions.x=preset.x;
      explicitOptions.box=preset.box;
      for(int frame=0; frame<4; ++frame) {
        preset.x[12]+=.003;
        if(frame==2) {
          preset.x[13]+=preset.box[4];
        }
        if(frame==3) {
          preset.box[0]*=1.001;
        }
        explicitOptions.x=preset.x;
        explicitOptions.box=preset.box;
        preset.evaluate(frame);
        explicitOptions.evaluate(frame);
        for(unsigned j=0; j<36; ++j) {
          sharing=std::max(sharing,std::abs(preset.f[j]-explicitOptions.f[j]));
        }
        for(unsigned j=0; j<5; ++j) {
          sharing=std::max(sharing,std::abs(preset.values[j]-explicitOptions.values[j]));
        }
        for(unsigned j=0; j<9; ++j) {
          sharing=std::max(sharing,std::abs(preset.virial[j]-explicitOptions.virial[j]));
        }
      }
    }
  }

  for(const std::string cfg: {
        " KAPPA=3 ASSIGNMENT=ENTMAX15 CERTIFIED CERTIFICATE_DEVICE CERTIFICATE_EVENTS CERTIFICATE_BLOCK_LENGTH=3 CERTIFICATE_SKIN=0.35 CERTIFICATE_RADIUS=3.5", " KAPPA=3 ASSIGNMENT=ENTMAX15 CERTIFIED CERTIFICATE_DEVICE CERTIFICATE_SKIN=0.2 CERTIFICATE_RADIUS=3", " KAPPA=3 ASSIGNMENT=ENTMAX15 CERTIFIED CERTIFICATE_EVENTS CERTIFICATE_BLOCK_LENGTH=3 CERTIFICATE_SKIN=0.35 CERTIFICATE_RADIUS=3.5", " KAPPA=3 ASSIGNMENT=ENTMAX15 CERTIFIED CERTIFICATE_SKIN=0.2 CERTIFICATE_RADIUS=6", " KAPPA=2 ASSIGNMENT=ENTMAX15", " KAPPA=2 ASSIGNMENT=ENTMAX15 CERTIFIED CERTIFICATE_BLOCK_LENGTH=3 CERTIFICATE_SKIN=0.08", " KAPPA=2 ASSIGNMENT=ENTMAX15 CERTIFIED CERTIFICATE_BLOCK_LENGTH=3 CERTIFICATE_SKIN=0.08 CERTIFICATE_RADIUS=3", " KAPPA=2 ASSIGNMENT=ENTMAX15 CERTIFIED CERTIFICATE_EVENTS CERTIFICATE_BLOCK_LENGTH=3 CERTIFICATE_SKIN=0.08 CERTIFICATE_RADIUS=3"
      }) {
    for(const bool nopbc: {
          false,true
        }) {
      System a(cfg,true,nopbc,id++), b(cfg,false,nopbc,id++,false,"",false);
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
      checkStrain(a,x,box,virial,!nopbc);
    }
  }
  double certificateError=0.0;
  const auto compare=[&](const System& full,const System& certified) {
    const auto check=[&](const auto& a,const auto& b) {
      for(unsigned k=0; k<a.size(); ++k) {
        const double e=std::abs(a[k]-b[k]);
        certificateError=std::isfinite(e) ? std::max(certificateError,e) : INFINITY;
      }
    };
    check(full.f,certified.f);
    check(full.virial,certified.virial);
    check(full.values,certified.values);
  };
  // Differentiate full CPU energies under all nine periodic strains. Only
  // the unperturbed orthorhombic cell is passed to the certified GPU path.
  // FOURIER, unlike periodic DIPOLE, is defined on the sheared cells.
  {
    const std::string options=" KAPPA=2 ASSIGNMENT=ENTMAX15";
    System full(options,false,false,id++,true,"",false);
    System certified(options+" CERTIFIED CERTIFICATE_SKIN=0.08 CERTIFICATE_RADIUS=3",true,false,id++,true);
    full.x[0]+=full.box[0];
    certified.x=full.x;
    full.evaluate();
    certified.evaluate();
    compare(full,certified);
    checkStrain(full,certified.x,certified.box,certified.virial,false);
  }
  // Move from singleton owners with nonzero direct distance forces to
  // shared supports and back. Exercise both sides of the combined skin
  // bound and opposite center/assigned motion on the same trial step.
  for(const bool device: {
        false,true
      }) {
    const std::string options=" KAPPA=3 ASSIGNMENT=ENTMAX15";
    System full(options,true,true,id++,false,"",false);
    System certified(options+" CERTIFIED CERTIFICATE_SKIN=0.5 CERTIFICATE_RADIUS=4"+
                     (device ? " CERTIFICATE_DEVICE CERTIFICATE_EVENTS" : ""),true,true,id++);
    // Center 2 is initially outside atom 5's candidate list.
    full.x[3]=3.95;
    const auto initial=full.x;
    const std::array<unsigned,8> owners{{0,0,0,1,2,2,3,3}};
    for(const double shift: {
          0.,0.7,0.89,0.91,1.4,0.,1.4,0.
        }) {
      full.x=initial;
      full.x[3]-=shift==0 ? 0 : 0.1;
      for(unsigned atom=4; atom<12; ++atom) {
        const unsigned center=owners[atom-4];
        for(unsigned k=0; k<3; ++k) {
          full.x[3*atom+k]=initial[3*center+k]+0.05;
        }
      }
      full.x[12]+=shift;
      certified.x=full.x;
      full.evaluate();
      certified.evaluate();
      compare(full,certified);
    }
  }
  // A 1 x 2 x 3 cell grid aliases both faces of two axes. Move a
  // competing center across the periodic seam and change the box while
  // keeping the assignment on the same MD step.
  for(const bool events: {
        false,true
      }) {
    const std::string options=" KAPPA=3 ASSIGNMENT=ENTMAX15";
    System full(options,true,false,id++,false,"",false);
    System certified(options+" CERTIFIED CERTIFICATE_SKIN=0.08 CERTIFICATE_RADIUS=3"
                     " CERTIFICATE_BLOCK_LENGTH=2"+(events ? " CERTIFICATE_EVENTS" : ""),true,false,id++);
    full.box[0]=5.5;
    full.box[4]=7.5;
    full.x[2]=full.x[14]=0.1;
    for(double z: {
          -0.1,10.9,9.01,9.0,8.99,-0.1
          }) {
      full.x[5]=z;
      full.box[8]=z==9.0 ? 10.5 : 11.;
      certified.box=full.box;
      certified.x=full.x;
      full.evaluate();
      certified.evaluate();
      compare(full,certified);
    }
  }
  for(const bool nopbc: {
        false,true
      }) {
    for(const std::string sharpness: {
          "3","8"
        }) {
      for(const std::string radius: {
            "0", "0.3", "3", "30"
          }) {
        const std::string options=" KAPPA="+sharpness+" ASSIGNMENT=ENTMAX15";
        System full(options,true,nopbc,id++,false,"",false);
        System certified(options+" CERTIFIED CERTIFICATE_EVENTS CERTIFICATE_BLOCK_LENGTH=3 CERTIFICATE_SKIN=0.08 CERTIFICATE_RADIUS="+radius,true,nopbc,id++);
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
          compare(full,certified);
        }
      }
    }
  }

  std::cout<<"coordinate_fd "<<fd<<" strain_fd "<<vd<<" certificate_error "<<certificateError<<" sharing "<<sharing<<"\n";
  const bool pass=std::isfinite(fd)&&std::isfinite(vd)&&fd<2e-5&&vd<2e-5&&sharing<1e-10&&certificateError<1e-10;
  std::ofstream out("output");
  out<<(pass ? "PASS" : "FAIL")<<" CUDA Entmax values, derivatives and certificate history\n";
  return pass ? 0 : 1;
}
