/* +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
   Copyright (c) 2012-2026 The plumed team
   (see the PEOPLE file at the root of the distribution for a list of names)

   See http://www.plumed.org for more information.

   This file is part of plumed, version 2.

   plumed is free software: you can redistribute it and/or modify
   it under the terms of the GNU Lesser General Public License as published by
   the Free Software Foundation, either version 3 of the License, or
   (at your option) any later version.

   plumed is distributed in the hope that it will be useful,
   but WITHOUT ANY WARRANTY; without even the implied warranty of
   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
   GNU Lesser General Public License for more details.

   You should have received a copy of the GNU Lesser General Public License
   along with plumed.  If not, see <http://www.gnu.org/licenses/>.
+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++ */
#include "CLTool.h"
#include "core/ActionPilot.h"
#include "core/ActionSet.h"
#include "core/ActionWithValue.h"
#include "core/CLToolRegister.h"
#include "core/PlumedMain.h"
#include "tools/Exception.h"
#include "tools/Tools.h"
#include "tools/Vector.h"
#include "tools/Random.h"
#include "tools/OpenMP.h"
#include <string>
#include <cstdio>
#include <cmath>
#include <vector>
#include <memory>
#include <algorithm>

namespace PLMD {
namespace cltools {

//+PLUMEDOC TOOLS simplemd
/*
simplemd allows one to do molecular dynamics on systems of Lennard-Jones atoms.

You can use simplemd to do a molecular dynamics simulation on a system of Lennard-Jones particles by using the following command

```plumed
plumed simplemd < in
```

The input to simplemd is specified in an input file that contains one directive per line like the one shown below.

```plumed
#TOOL=simplemd
inputfile input.xyz
outputfile output.xyz
temperature 0.722
tstep 0.005
friction 1
forcecutoff 2.5
listcutoff  3.0
nstep 50
nconfig 10 trajectory.xyz
nstat   10 energies.dat
```

This input instructs  simplemd to do 50 steps of MD at a temperature of 0.722 [Lennard Jones Units](https://en.wikipedia.org/wiki/Lennard-Jones_potential).
Notice that the atomic configurations are input and output in xyz format.

At every step, starting from step 0, simplemd calls PLUMED with the input file plumed.dat.
With the directive `plumed` you can give more PLUMED input files, separated by spaces:
each one is read by a different PLUMED object, and the objects are called one after the other.
Each object adds its forces to the Lennard-Jones ones, and sees as energy ([ENERGY](ENERGY.md))
the Lennard-Jones energy plus the biases of the objects before it.
With more than one object, the log of each object is written in a file named as its input, with the extension `.log`.
For instance, with `epsilon 0` simplemd does not compute the Lennard-Jones interactions,
that can be computed instead by the first PLUMED object with [LENNARD_JONES](LENNARD_JONES.md) and [BIASVALUE](BIASVALUE.md):

```plumed
#TOOL=simplemd
inputfile input.xyz
outputfile output.xyz
temperature 0.722
tstep 0.005
friction 1
epsilon 0
nstep 50
nconfig 10 trajectory.xyz
nstat   10 energies.dat
plumed lj.dat plumed.dat
```

The statistics file contains the step, the time, the temperature, the configurational energy (the Lennard-Jones energy plus the biases of all the PLUMED objects),
the total energy (the kinetic energy plus the configurational energy) and the conserved energy, that is
the total energy plus the energy taken by the thermostat, minus the work done by the PLUMED objects (as given by the `work` components of the biases).
When a later object adds [ENERGY](ENERGY.md) through [BIASVALUE](BIASVALUE.md), the work of earlier objects
is weighted by the resulting force multiplier. Smooth [CUSTOM](CUSTOM.md) functions of ENERGY alone used with BIASVALUE
(without `step`, `delta`, `nandelta`, `select`, `min`, `max`, `abs`, `floor` and `ceil`) are also supported when the upstream work comes from [MOVINGRESTRAINT](MOVINGRESTRAINT.md) at every step.
For other rescalings of forces from an object that reports work, simplemd warns and writes `nan` in the
last column of the statistics file from the affected step onward.

If you run the following command a description of all the directives that can be used in the input file will be output.

```plumed
plumed simplemd --help
```

*/
//+ENDPLUMEDOC

// simple static function to close a file
// defined once here since it's used in many places in this file
// in addition, this seems the only way to use it in the write_statistics_fp_deleter member
static void (*deleter)(FILE* f) = [](auto f) {
  if(f) {
    std::fclose(f);
  }
};

class SimpleMD:
  public PLMD::CLTool {
  std::string description()const override {
    return "run lj code";
  }

  bool write_positions_first;
  bool write_statistics_first;
  int write_statistics_last_time_reopened;
  FILE* write_statistics_fp;
  std::unique_ptr<FILE,decltype(deleter)> write_statistics_fp_deleter{nullptr,deleter};

  enum class EnergyBias {
    linear, nonlinear, unsupported
  };

  struct WorkState {
    bool hasWork=false;
    bool smoothWork=true;
    // If no bias on the energy is found, a rescaling of the forces is not one of those supported
    EnergyBias energyBias=EnergyBias::unsupported;
    double work=0.0;
    double forceScale=1.0;
    double previousWork=0.0;
    double previousDownstreamScale=1.0;
  };

  static WorkState classifyWork(const ActionSet& actions) {
    WorkState state;
    // All that is calculated from ENERGY, and the smooth functions of ENERGY alone.
    std::vector<const Action*> energyDependents,energyExpressions;
    const auto contains=[](const std::vector<const Action*>& list,const Action* dependency) {
      return std::find(list.begin(),list.end(),dependency)!=list.end();
    };
    const auto isEnergyDependent=[&](const Action* dependency) {
      return contains(energyDependents,dependency);
    };
    const auto isEnergyExpression=[&](const Action* dependency) {
      return contains(energyExpressions,dependency);
    };
    EnergyBias energyBias=EnergyBias::linear;
    bool biasesEnergy=false;
    const auto isDirectEnergy=[](const Action* dependency) {
      return dependency->getName()=="ENERGY";
    };
    for(const auto& action : actions) {
      const auto& name=action->getName();
      const auto& dependencies=action->getDependencies();
      const bool dependsOnlyOnEnergy=!dependencies.empty() &&
                                     std::all_of(dependencies.begin(),dependencies.end(),isEnergyExpression);
      const bool dependsOnEnergy=std::any_of(dependencies.begin(),dependencies.end(),isEnergyDependent);
      const auto* value=action->castToActionWithValue();
      if(name=="ENERGY" || dependsOnEnergy) {
        energyDependents.push_back(action.get());
      }
      if(name=="ENERGY" || (name=="CUSTOM_SCALAR" && dependsOnlyOnEnergy && value->getConstPntrToComponent(0)->isSmooth())) {
        energyExpressions.push_back(action.get());
      }

      const auto* pilot=dynamic_cast<const ActionPilot*>(action.get());
      if(value && value->exists(action->getLabel()+".work")) {
        state.hasWork=true;
        state.smoothWork=state.smoothWork && name=="MOVINGRESTRAINT" && pilot && pilot->getStride()==1;
      }
      // The other biases do not rescale the forces of the objects before this one.
      if(value && dependsOnEnergy && value->exists(action->getLabel()+".bias")) {
        biasesEnergy=true;
        if(name!="BIASVALUE" || !pilot || pilot->getStride()!=1 || !dependsOnlyOnEnergy) {
          energyBias=EnergyBias::unsupported;
        } else if(!std::all_of(dependencies.begin(),dependencies.end(),isDirectEnergy)) {
          energyBias=std::max(energyBias,EnergyBias::nonlinear);
        }
      }
    }
    if(biasesEnergy) {
      state.energyBias=energyBias;
    }
    return state;
  }

public:
  static void registerKeywords( Keywords& keys ) {
    CLTool::registerKeywords( keys );
    keys.add("compulsory","nstep","The number of steps of dynamics you want to run");
    keys.add("compulsory","temperature","NVE","the temperature at which you wish to run the simulation in LJ units. With NVE there is no thermostat and the atoms start at rest");
    keys.add("compulsory","friction","off","The friction (in LJ units) for the Langevin thermostat that is used to keep the temperature constant");
    keys.add("compulsory","tstep","0.005","the integration timestep in LJ units");
    keys.add("compulsory","epsilon","1.0","the depth of the Lennard-Jones potential well");
    keys.add("compulsory","sigma","1.0","the Lennard-Jones distance at which the potential is zero");
    keys.add("compulsory","inputfile","An xyz file containing the initial configuration of the system");
    keys.add("compulsory","forcecutoff","2.5","the cutoff for the Lennard-Jones interactions in LJ units (the potential is shifted to zero at the cutoff)");
    keys.add("compulsory","listcutoff","3.0","the cutoff for the neighbor list in LJ units, should be larger than forcecutoff");
    keys.add("compulsory","outputfile","An output xyz file containing the final configuration of the system");
    keys.add("compulsory","nconfig","10 trajectory.xyz","The frequency with which to write configurations to the trajectory file followed by the name of the trajectory file");
    keys.add("compulsory","nstat","1 energies.dat","The frequency with which to write the statistics to the statistics file followed by the name of the statistics file");
    keys.add("compulsory","idum","0","The random number seed");
    keys.add("compulsory","ndim","3","The dimensionality of the system (some interesting LJ clusters are two dimensional)");
    keys.add("compulsory","wrapatoms","false","If true, atomic coordinates are written wrapped in minimal cell");
    keys.add("compulsory","plumed","plumed.dat","The PLUMED input files, separated by spaces. Each one is read by a different PLUMED object, "
             "and the objects are called one after the other at every step: each object adds its forces, and sees as energy the Lennard-Jones energy "
             "plus the biases of the objects before it. With more than one object, the log of each object is written in a file named as its input, with the extension .log");
  }

  explicit SimpleMD( const CLToolOptions& co ) :
    CLTool(co),
    write_positions_first(true),
    write_statistics_first(true),
    write_statistics_last_time_reopened(0),
    write_statistics_fp(NULL) {
    inputdata=inputType::ifile;
  }

private:

  void
  read_input(double& temperature,
             double& tstep,
             double& friction,
             double& forcecutoff,
             double& listcutoff,
             int&    nstep,
             int&    nconfig,
             int&    nstat,
             bool&   wrapatoms,
             std::string& inputfile,
             std::string& outputfile,
             std::string& trajfile,
             std::string& statfile,
             int&    ndim,
             int&    idum,
             double& epsilon,
             double& sigma,
             std::vector<std::string>& plumedfiles) {

    // Read everything from input file
    char buffer1[256];
    std::string tempstr;
    parse("temperature",tempstr);
    std::string frictionstr;
    parse("friction",frictionstr);
    if( tempstr=="NVE" ) {
      // no thermostat, atoms start at rest
      temperature=0.0;
      friction=0.0;
    } else {
      if(!Tools::convertNoexcept(tempstr,temperature) || temperature<0.0) {
        error("temperature should be NVE or a non negative number");
      }
      if(frictionstr=="off") {
        error("Specify friction for thermostat");
      }
      if(!Tools::convertNoexcept(frictionstr,friction) || friction<0.0) {
        error("friction should be a non negative number");
      }
    }
    parse("tstep",tstep);
    parse("forcecutoff",forcecutoff);
    parse("listcutoff",listcutoff);
    parse("nstep",nstep);
    parse("idum",idum);
    parse("epsilon",epsilon);
    parse("sigma",sigma);

    // Read in stuff with sanity checks
    parse("inputfile",inputfile);
    if(inputfile.length()==0) {
      error("Specify input file");
    }
    if(sigma<=0.0) {
      error("sigma should be positive");
    }
    if(epsilon<0.0) {
      error("epsilon should not be negative");
    }
    if(listcutoff<forcecutoff) {
      error("listcutoff should not be smaller than forcecutoff");
    }
    parse("outputfile",outputfile);
    if(outputfile.length()==0) {
      error("Specify output file");
    }
    std::string nconfstr;
    parse("nconfig",nconfstr);
    buffer1[0]='\0';
    if(std::sscanf(nconfstr.c_str(),"%100d %255s",&nconfig,buffer1)!=2 || nconfig<=0) {
      error("nconfig should be followed by a positive stride and by the name of the trajectory file");
    }
    trajfile=buffer1;
    std::string nstatstr;
    parse("nstat",nstatstr);
    buffer1[0]='\0';
    if(std::sscanf(nstatstr.c_str(),"%100d %255s",&nstat,buffer1)!=2 || nstat<=0) {
      error("nstat should be followed by a positive stride and by the name of the statistics file");
    }
    statfile=buffer1;
    parse("ndim",ndim);
    if(ndim<1 || ndim>3) {
      error("ndim should be 1,2 or 3");
    }
    std::string w;
    parse("wrapatoms",w);
    wrapatoms=false;
    if(w.length()>0 && (w[0]=='T' || w[0]=='t')) {
      wrapatoms=true;
    }
    std::string plumedstr;
    parse("plumed",plumedstr);
    plumedfiles=Tools::getWords(plumedstr);
    if(plumedfiles.empty()) {
      error("plumed should be followed by the names of the PLUMED input files");
    }
  }

  void read_natoms(const std::string & inputfile,int & natoms) {
// read the number of atoms in file "input.xyz"
    FILE* fp=std::fopen(inputfile.c_str(),"r");
    if(!fp) {
      error(std::string("file ") + inputfile + std::string(" not found"));
    }

// call fclose when fp goes out of scope
    std::unique_ptr<FILE,decltype(deleter)> fp_deleter(fp,deleter);

    int ret=std::fscanf(fp,"%1000d",&natoms);
    if(ret!=1 || natoms<=0) {
      plumed_error() <<"Error reading number of atoms from file "<<inputfile;
    }
  }

  void read_positions(const std::string& inputfile,int natoms,std::vector<Vector>& positions,double cell[3]) {
// read positions and cell from a file called inputfile
// natoms (input variable) and number of atoms in the file should be consistent
    FILE* fp=std::fopen(inputfile.c_str(),"r");
    if(!fp) {
      error(std::string("file ") + inputfile + std::string(" not found"));
    }
// call fclose when fp goes out of scope
    std::unique_ptr<FILE,decltype(deleter)> fp_deleter(fp,deleter);

    char buffer[256];
    char atomname[256];
    char* cret=fgets(buffer,256,fp);
    if(cret==nullptr) {
      plumed_error() <<"Error reading buffer from file "<<inputfile;
    }
    int ret=std::fscanf(fp,"%1000lf %1000lf %1000lf",&cell[0],&cell[1],&cell[2]);
    if(ret!=3) {
      plumed_error() <<"Error reading cell line from file "<<inputfile;
    }
    for(int i=0; i<natoms; i++) {
      ret=std::fscanf(fp,"%255s %1000lf %1000lf %1000lf",atomname,&positions[i][0],&positions[i][1],&positions[i][2]);
// note: atomname is read but not used
      if(ret!=4) {
        plumed_error() <<"Error reading atom line from file "<<inputfile;
      }
    }
  }

  void randomize_velocities(const int natoms,const int ndim,const double temperature,const std::vector<double>&masses,std::vector<Vector>& velocities,Random&random) {
// randomize the velocities according to the temperature
    for(int iatom=0; iatom<natoms; iatom++)
      for(int i=0; i<ndim; i++) {
        velocities[iatom][i]=std::sqrt(temperature/masses[iatom])*random.Gaussian();
      }
  }

  void pbc(const double cell[3],const Vector & vin,Vector & vout) {
// apply periodic boundary condition to a vector
    for(int i=0; i<3; i++) {
      vout[i]=vin[i]-std::floor(vin[i]/cell[i]+0.5)*cell[i];
    }
  }

  void check_list(const int natoms,const std::vector<Vector>& positions,const std::vector<Vector>&positions0,const double listcutoff,
                  const double forcecutoff,bool & recompute) {
// check if the neighbour list have to be recomputed
    recompute=false;
    auto delta2=(0.5*(listcutoff-forcecutoff))*(0.5*(listcutoff-forcecutoff));
// if ANY atom moved more than half of the skin thickness, recompute is set to .true.
    for(int iatom=0; iatom<natoms; iatom++) {
      if(modulo2(positions[iatom]-positions0[iatom])>delta2) {
        recompute=true;
        break;
      }
    }
  }


  void compute_list(const int natoms,const std::vector<Vector>& positions,const double cell[3],const double listcutoff,
                    std::vector<std::vector<int> >& list) {
    double listcutoff2=listcutoff*listcutoff; // squared list cutoff
    list.assign(natoms,std::vector<int>());
// linked cells: they are used when there are at least 3 cells in every direction
// (so that the 27 neighboring cells are distinct). Cells are slightly larger
// than listcutoff so that rounding cannot miss a pair. The list of each atom is then
// sorted, so that the list (and thus the forces) are identical to the O(N^2) search
    int ncells[3];
    bool usecells=true;
    for(int k=0; k<3; k++) {
      const double nc=std::floor(cell[k]/(listcutoff*(1.0+1e-6)));
      ncells[k]=(nc<64?int(nc):64); // at most 64^3 cells, larger cells are still correct
      if(ncells[k]<3) {
        usecells=false;
      }
    }
    if(usecells) {
      const int ntot=ncells[0]*ncells[1]*ncells[2];
      std::vector<int> atomcell(natoms);
      std::vector<int> cellstart(ntot+1,0);
      std::vector<int> cellatoms(natoms);
      for(int iatom=0; iatom<natoms; iatom++) {
        int c[3];
        for(int k=0; k<3; k++) {
          double sc=positions[iatom][k]/cell[k];
          sc-=std::floor(sc);
          c[k]=int(sc*ncells[k]);
          if(c[k]>=ncells[k]) {
            c[k]=ncells[k]-1;
          }
          if(c[k]<0) {
            c[k]=0;
          }
        }
        atomcell[iatom]=(c[0]*ncells[1]+c[1])*ncells[2]+c[2];
        cellstart[atomcell[iatom]+1]++;
      }
      for(int ic=0; ic<ntot; ic++) {
        cellstart[ic+1]+=cellstart[ic];
      }
      {
        std::vector<int> fill(cellstart.begin(),cellstart.end()-1);
        for(int iatom=0; iatom<natoms; iatom++) {
          cellatoms[fill[atomcell[iatom]]++]=iatom;
        }
      }
      OpenMP::parallel(OpenMP::getNumThreads(),[&]() {
        #pragma omp for schedule(static,1)
        for(int iatom=0; iatom<natoms-1; iatom++) {
          const int ic=atomcell[iatom];
          const int c0=ic/(ncells[1]*ncells[2]);
          const int c1=(ic/ncells[2])%ncells[1];
          const int c2=ic%ncells[2];
          for(int d0=-1; d0<=1; d0++)
            for(int d1=-1; d1<=1; d1++)
              for(int d2=-1; d2<=1; d2++) {
                const int jc=(((c0+d0+ncells[0])%ncells[0])*ncells[1]+(c1+d1+ncells[1])%ncells[1])*ncells[2]+(c2+d2+ncells[2])%ncells[2];
                for(int jj=cellstart[jc]; jj<cellstart[jc+1]; jj++) {
                  const int jatom=cellatoms[jj];
                  if(jatom<=iatom) {
                    continue;
                  }
                  auto distance=positions[iatom]-positions[jatom];
                  Vector distance_pbc; // minimum-image distance of the two atoms
                  pbc(cell,distance,distance_pbc);
                  if(modulo2(distance_pbc)>listcutoff2) {
                    continue;
                  }
                  list[iatom].push_back(jatom);
                }
              }
          std::sort(list[iatom].begin(),list[iatom].end());
        }
      });
      return;
    }
    OpenMP::parallel(OpenMP::getNumThreads(),[&]() {
      #pragma omp for schedule(static,1)
      for(int iatom=0; iatom<natoms-1; iatom++) {
        for(int jatom=iatom+1; jatom<natoms; jatom++) {
          auto distance=positions[iatom]-positions[jatom];
          Vector distance_pbc; // minimum-image distance of the two atoms
          pbc(cell,distance,distance_pbc);
// if the interparticle distance is larger than the cutoff, skip
          if(modulo2(distance_pbc)>listcutoff2) {
            continue;
          }
          list[iatom].push_back(jatom);
        }
      }
    });
  }

  void compute_forces(const int natoms,double epsilon, double sigma,const std::vector<Vector>& positions,const double cell[3],
                      double forcecutoff,const std::vector<std::vector<int> >& list,std::vector<Vector>& forces,double & engconf) {
    double forcecutoff2=forcecutoff*forcecutoff; // squared force cutoff
    double engcorrection=4.0*epsilon*(1.0/std::pow(forcecutoff2/(sigma*sigma),6.0)-1.0/std::pow(forcecutoff2/(sigma*sigma),3)); // energy necessary shift the potential avoiding discontinuities
// one buffer (forces and energy) per thread: they are summed in thread order after the loop,
// so that the result does not depend on the order in which the threads finish
    const unsigned nt=OpenMP::getNumThreads();
    std::vector<std::vector<Vector>> omp_forces_all(nt);
    std::vector<double> omp_engconf_all(nt,0.0);
    OpenMP::parallel(nt,[&]() {
      const unsigned tid=OpenMP::getThreadNum();
      std::vector<Vector>& omp_forces(omp_forces_all[tid]);
      omp_forces.assign(forces.size(),Vector(0.0,0.0,0.0));
      double omp_engconf=0.0;
      #pragma omp for schedule(static,1)
      for(int iatom=0; iatom<natoms-1; iatom++) {
        for(unsigned jlist=0; jlist<list[iatom].size(); jlist++) {
          const int jatom=list[iatom][jlist];
          auto distance=positions[iatom]-positions[jatom];
          Vector distance_pbc;    // minimum-image distance of the two atoms
          pbc(cell,distance,distance_pbc);
          auto distance_pbc2=modulo2(distance_pbc);   // squared minimum-image distance
// if the interparticle distance is larger than the cutoff, skip
          if(distance_pbc2>forcecutoff2) {
            continue;
          }
          auto distance_pbcm2=sigma*sigma/distance_pbc2;
          auto distance_pbcm6=distance_pbcm2*distance_pbcm2*distance_pbcm2;
          auto distance_pbcm8=distance_pbcm6*distance_pbcm2;
          auto distance_pbcm12=distance_pbcm6*distance_pbcm6;
          auto distance_pbcm14=distance_pbcm12*distance_pbcm2;
          omp_engconf+=4.0*epsilon*(distance_pbcm12 - distance_pbcm6) - engcorrection;
// F = 24 epsilon (2 sigma^12/r^14 - sigma^6/r^8) r = 24 epsilon (2 m14 - m8) r / sigma^2, with m=sigma^2/r^2
          auto f=24.0*distance_pbc*(2.0*distance_pbcm14-distance_pbcm8)*epsilon/(sigma*sigma);
          omp_forces[iatom]+=f;
          omp_forces[jatom]-=f;
        }
      }
      omp_engconf_all[tid]=omp_engconf;
    });
    engconf=0.0;
    for(int i=0; i<natoms; i++) {
      forces[i].zero();
    }
    for(unsigned t=0; t<nt; t++) {
      if(omp_forces_all[t].empty()) {
        continue;  // this thread did not run
      }
      engconf+=omp_engconf_all[t];
      for(int i=0; i<natoms; i++) {
        forces[i]+=omp_forces_all[t][i];
      }
    }
  }

  void compute_engkin(const int natoms,const std::vector<double>& masses,const std::vector<Vector>& velocities,double & engkin) {
// calculate the kinetic energy from the velocities
    engkin=0.0;
    for(int iatom=0; iatom<natoms; iatom++) {
      engkin+=0.5*masses[iatom]*modulo2(velocities[iatom]);
    }
  }


  void thermostat(const int natoms,const int ndim,const std::vector<double>& masses,const double dt,const double friction,
                  const double temperature,std::vector<Vector>& velocities,double & engint,Random & random) {
// Langevin thermostat, implemented as described in Bussi and Parrinello, Phys. Rev. E (2007)
// it is a linear combination of old velocities and new, randomly chosen, velocity,
// with proper coefficients
    double c1=std::exp(-friction*dt);
    for(int iatom=0; iatom<natoms; iatom++) {
      double c2=std::sqrt((1.0-c1*c1)*temperature/masses[iatom]);
      for(int i=0; i<ndim; i++) {
        engint+=0.5*masses[iatom]*velocities[iatom][i]*velocities[iatom][i];
        velocities[iatom][i]=c1*velocities[iatom][i]+c2*random.Gaussian();
        engint-=0.5*masses[iatom]*velocities[iatom][i]*velocities[iatom][i];
      }
    }
  }

  void write_positions(const std::string& trajfile,int natoms,const std::vector<Vector>& positions,const double cell[3],const bool wrapatoms) {
// write positions on file trajfile
// positions are appended at the end of the file
    Vector pos;
    FILE*fp;
    if(write_positions_first) {
      fp=std::fopen(trajfile.c_str(),"w");
      write_positions_first=false;
    } else {
      fp=std::fopen(trajfile.c_str(),"a");
    }
    plumed_assert(fp)<<"cannot open file "<<trajfile;
// call fclose when fp goes out of scope
    std::unique_ptr<FILE,decltype(deleter)> fp_deleter(fp,deleter);
    std::fprintf(fp,"%d\n",natoms);
    std::fprintf(fp,"%f %f %f\n",cell[0],cell[1],cell[2]);
    for(int iatom=0; iatom<natoms; iatom++) {
// usually, it is better not to apply pbc here, so that diffusion
// is more easily calculated from a trajectory file:
      if(wrapatoms) {
        pbc(cell,positions[iatom],pos);
      } else {
        pos=positions[iatom];
      }
      std::fprintf(fp,"Ar %10.7f %10.7f %10.7f\n",pos[0],pos[1],pos[2]);
    }
  }

  void write_final_positions(const std::string& outputfile,int natoms,const std::vector<Vector>& positions,const double cell[3],const bool wrapatoms) {
// write positions on file outputfile
    Vector pos;
    FILE*fp;
    fp=std::fopen(outputfile.c_str(),"w");
    plumed_assert(fp)<<"cannot open file "<<outputfile;
// call fclose when fp goes out of scope
    std::unique_ptr<FILE,decltype(deleter)> fp_deleter(fp,deleter);
    std::fprintf(fp,"%d\n",natoms);
    std::fprintf(fp,"%f %f %f\n",cell[0],cell[1],cell[2]);
    for(int iatom=0; iatom<natoms; iatom++) {
// usually, it is better not to apply pbc here, so that diffusion
// is more easily calculated from a trajectory file:
      if(wrapatoms) {
        pbc(cell,positions[iatom],pos);
      } else {
        pos=positions[iatom];
      }
      std::fprintf(fp,"Ar %10.7f %10.7f %10.7f\n",pos[0],pos[1],pos[2]);
    }
  }


  void write_statistics(const std::string & statfile,const int istep,const double tstep,
                        const int natoms,const int ndim,const double engkin,const double engconf,const double engint,
                        const bool workUnavailable) {
// write statistics on file statfile
    if(write_statistics_first) {
// first time this routine is called, open the file
      write_statistics_fp=std::fopen(statfile.c_str(),"w");
      plumed_assert(write_statistics_fp)<<"cannot open file "<<statfile;
      write_statistics_fp_deleter.reset(write_statistics_fp);
      write_statistics_first=false;
    }
    if(istep-write_statistics_last_time_reopened>100) {
// every 100 steps, reopen the file to flush the buffer
      write_statistics_fp_deleter.reset(nullptr); // close file
      write_statistics_fp=std::fopen(statfile.c_str(),"a");
      plumed_assert(write_statistics_fp)<<"cannot open file "<<statfile;
      write_statistics_fp_deleter.reset(write_statistics_fp);
      write_statistics_last_time_reopened=istep;
    }
    std::fprintf(write_statistics_fp,"%d %f %f %f %f ",istep,istep*tstep,2.0*engkin/double(ndim*natoms),engconf,engkin+engconf);
    if(workUnavailable) {
      std::fputs("nan\n",write_statistics_fp);
    } else {
      std::fprintf(write_statistics_fp,"%f\n",engkin+engconf+engint);
    }
  }



  int main(FILE* in,FILE*out,PLMD::Communicator& pc) override {
    int            natoms;       // number of atoms
    std::vector<Vector> positions;    // atomic positions
    std::vector<Vector> velocities;   // velocities
    std::vector<double> masses;       // masses
    std::vector<Vector> forces;       // forces
    double         cell[3];      // cell size
    double         cell9[3][3];  // cell size

// neighbour list variables
// see Allen and Tildesey book for details
    std::vector< std::vector<int> >  list; // neighbour list
    std::vector<Vector> positions0;   // reference atomic positions, i.e. positions when the neighbour list

// input parameters
// all of them have a reasonable default value, set in read_input()
    double      tstep;             // simulation timestep
    double      temperature;       // temperature
    double      friction;          // friction for Langevin dynamics (for NVE, use 0)
    double      listcutoff;        // cutoff for neighbour list
    double      forcecutoff;       // cutoff for forces
    int         nstep;             // number of steps
    int         nconfig;           // stride for output of configurations
    int         nstat;             // stride for output of statistics
    int         ndim;              // dimensionality of the system (1, 2, or 3)
    int         idum;              // seed
    int         plumedWantsToStop; // stop flag
    bool        wrapatoms;         // if true, atomic coordinates are written wrapped in minimal cell
    std::string inputfile;         // name of file with starting configuration (xyz)
    std::string outputfile;        // name of file with final configuration (xyz)
    std::string trajfile;          // name of the trajectory file (xyz)
    std::string statfile;          // name of the file with statistics
    std::vector<std::string> plumedfiles; // names of the PLUMED input files, one per PLUMED object

    double      epsilon, sigma;    // LJ parameters

    double engkin;                 // kinetic energy
    double engconf;                // configurational energy (Lennard-Jones)
    double engint;                 // integral for conserved energy in Langevin dynamics
    double engbias=0.0;            // sum of the biases of the PLUMED objects
    double engwork=0.0;            // sum of the work done by the PLUMED objects since the start

    bool recompute_list;           // control if the neighbour list have to be recomputed

    Random random;                 // random numbers stream

// one PLUMED object per input file: they are called one after the other
    // PlumedMain::cmd() rebuilds errors before an instance unloads its libraries.
    // This supersedes the SimpleMD workaround in 6f1cb0414.
    // https://github.com/plumed/plumed2/pull/1749#issuecomment-7408375275
    // https://github.com/plumed/plumed2/pull/1751#issuecomment-7408965012
    std::vector<std::unique_ptr<PlumedMain>> plumeds;

    read_input(temperature,tstep,friction,forcecutoff,
               listcutoff,nstep,nconfig,nstat,
               wrapatoms,inputfile,outputfile,trajfile,statfile,
               ndim,idum,epsilon,sigma,plumedfiles);

    read_natoms(inputfile,natoms);

    // write the parameters in output so they can be checked
    std::fprintf(out,"%s %s\n","Starting configuration           :",inputfile.c_str());
    std::fprintf(out,"%s %s\n","Final configuration              :",outputfile.c_str());
    std::fprintf(out,"%s %d\n","Number of atoms                  :",natoms);
    std::fprintf(out,"%s %f\n","Temperature                      :",temperature);
    std::fprintf(out,"%s %f\n","Time step                        :",tstep);
    std::fprintf(out,"%s %f\n","Friction                         :",friction);
    std::fprintf(out,"%s %f\n","Cutoff for forces                :",forcecutoff);
    std::fprintf(out,"%s %f\n","Cutoff for neighbour list        :",listcutoff);
    std::fprintf(out,"%s %d\n","Number of steps                  :",nstep);
    std::fprintf(out,"%s %d\n","Stride for trajectory            :",nconfig);
    std::fprintf(out,"%s %s\n","Trajectory file                  :",trajfile.c_str());
    std::fprintf(out,"%s %d\n","Stride for statistics            :",nstat);
    std::fprintf(out,"%s %s\n","Statistics file                  :",statfile.c_str());
    std::fprintf(out,"%s %d\n","Dimensionality                   :",ndim);
    std::fprintf(out,"%s %d\n","Seed                             :",idum);
    std::fprintf(out,"%s %s\n","Are atoms wrapped on output?     :",(wrapatoms?"T":"F"));
    std::fprintf(out,"%s %f\n","Epsilon                          :",epsilon);
    std::fprintf(out,"%s %f\n","Sigma                            :",sigma);
    for(const auto & f : plumedfiles) {
      std::fprintf(out,"%s %s\n","PLUMED input                     :",f.c_str());
    }

    // Setting the seed
    random.setSeed(idum);

    // allocation of dynamical arrays
    positions.resize(natoms);
    positions0.resize(natoms);
    velocities.resize(natoms);
    forces.resize(natoms);
    masses.resize(natoms);
    list.resize(natoms);

    // masses are hard-coded to 1
    for(int i=0; i<natoms; ++i) {
      masses[i]=1.0;
    }

    // energy integral initialized to 0
    engint=0.0;

    // positions are read from file inputfile
    read_positions(inputfile,natoms,positions,cell);

    // the box, as passed to PLUMED
    for(int i=0; i<3; i++)
      for(int k=0; k<3; k++) {
        cell9[i][k]=0.0;
      }
    for(int i=0; i<3; i++) {
      cell9[i][i]=cell[i];
    }

    // velocities are randomized according to temperature
    randomize_velocities(natoms,ndim,temperature,masses,velocities,random);

    // with more than one PLUMED object, each one writes its log in its own file
    std::vector<std::string> logfiles;
    if(plumedfiles.size()>1) {
      for(const auto & f : plumedfiles) {
        const auto dot=f.find_last_of('.');
        const auto slash=f.find_last_of('/');
        std::string logfile=(dot!=std::string::npos && (slash==std::string::npos || dot>slash) ? f.substr(0,dot) : f) + ".log";
        if(logfile==f || std::find(logfiles.begin(),logfiles.end(),logfile)!=logfiles.end()) {
          error("the PLUMED input files should have different names, other than their extension .log: their logs are written in "+logfile);
        }
        logfiles.push_back(logfile);
      }
    }

    std::size_t firstWorkObject=plumedfiles.size();
    std::vector<WorkState> workStates(plumedfiles.size());
    for(std::size_t k=0; k<plumedfiles.size(); ++k) {
      auto plumed=Tools::make_unique<PLMD::PlumedMain>();
      plumed->cmd("setRealPrecision",int(sizeof(double)));
      plumed->cmd("setNatoms",natoms);
      plumed->cmd("setNoVirial");
      plumed->cmd("setMDEngine","simpleMD");
      plumed->cmd("setTimestep",tstep);
      plumed->cmd("setPlumedDat",plumedfiles[k].c_str());
      if(!logfiles.empty()) {
        plumed->cmd("setLogFile",logfiles[k].c_str());
      }
      int pversion=0;
      plumed->cmd("getApiVersion",&pversion);
      // setting kbT is only implemented with api>1
      // even if not necessary in principle in SimpleMD (which is part of plumed)
      // we leave the check here as a reference
      if(pversion>1 && temperature>0.0) {
        plumed->cmd("setKbT",temperature);
      }
      plumed->cmd("init");
      if(plumedfiles.size()>1) {
        workStates[k]=classifyWork(plumed->getActionSet());
        if(workStates[k].hasWork) {
          firstWorkObject=std::min(firstWorkObject,k);
        }
      }
      plumeds.push_back(std::move(plumed));
    }

    // the PLUMED objects are called one after the other: each one adds its forces,
    // and sees as energy the Lennard-Jones energy plus the biases of the objects before it
    bool workUnavailable=false;
    const bool composeWork=!plumeds.empty() && firstWorkObject<plumeds.size()-1;
    double workCorrection=0.0;
    auto callPlumed=[&](int step) {
      plumedWantsToStop=0;
      engbias=0.0;
      engwork=0.0;
      for(std::size_t k=0; k<plumeds.size(); ++k) {
        auto& plumed=plumeds[k];
        double energy=engconf+engbias;
        plumed->cmd("setStep",step);
        plumed->cmd("setMasses",&masses[0]);
        plumed->cmd("setForces",&forces[0][0]);
        plumed->cmd("setEnergy",&energy);
        plumed->cmd("setPositions",&positions[0][0]);
        plumed->cmd("setBox",&cell9[0][0]);
        plumed->cmd("setStopFlag",&plumedWantsToStop);
        plumed->cmd("calc");
        double bias=0.0;
        double work=0.0;
        plumed->cmd("getBias",&bias);
        plumed->cmd("getWork",&work);
        engbias+=bias;
        engwork+=work;
        if(composeWork && !workUnavailable && k>=firstWorkObject) {
          workStates[k].work=work;
          if(k>firstWorkObject) {
            workStates[k].forceScale=plumed->getMDForcesScale();
          }
        }
      }
      if(composeWork && !workUnavailable) {
        // Walk backwards so each object's work sees only the scales of later objects.
        double downstreamScale=1.0;
        EnergyBias downstreamBias=EnergyBias::linear;
        for(std::size_t k=plumeds.size(); k>firstWorkObject;) {
          auto& state=workStates[--k];
          if(state.hasWork) {
            if(downstreamBias==EnergyBias::unsupported ||
                (downstreamBias==EnergyBias::nonlinear && !state.smoothWork)) {
              std::fprintf(out,"WARNING: work from an earlier PLUMED input cannot be combined with a later ENERGY bias. "
                           "The conserved energy (last column of the statistics file) is written as nan from step %d.\n",step);
              workUnavailable=true;
              break;
            }
            if(step>0) {
              // Correct the increment already included in engwork using the two endpoint scales.
              const double scale=0.5*(state.previousDownstreamScale+downstreamScale);
              workCorrection+=(scale-1.0)*(state.work-state.previousWork);
            }
            state.previousWork=state.work;
            state.previousDownstreamScale=downstreamScale;
          }
          downstreamScale*=state.forceScale;
          if(state.forceScale!=1.0 || state.energyBias==EnergyBias::nonlinear) {
            downstreamBias=std::max(downstreamBias,state.energyBias);
          }
        }
        engwork+=workCorrection;
      }
      return plumedWantsToStop!=0;
    };

    // the Lennard-Jones forces: with epsilon=0 they are zero, and they are not computed
    auto computeLJ=[&]() {
      if(epsilon>0.0) {
        compute_forces(natoms,epsilon,sigma,positions,cell,forcecutoff,list,forces,engconf);
      } else {
        for(auto & f : forces) {
          f.zero();
        }
        engconf=0.0;
      }
    };

    if(epsilon>0.0) {
      // neighbour list are computed, and reference positions are saved
      compute_list(natoms,positions,cell,listcutoff,list);
      int list_size=0;
      for(const auto &element: list) {
        list_size+=element.size();
      }
      std::fprintf(out,"List size: %d\n",list_size);
      for(int iatom=0; iatom<natoms; ++iatom) {
        positions0[iatom]=positions[iatom];
      }
    }

    // forces are computed before starting md, PLUMED included
    computeLJ();
    if(callPlumed(0)) {
      nstep=0;
    }

    // remove forces if ndim<3
    if(ndim<3)
      for(int iatom=0; iatom<natoms; ++iatom)
        for(int k=ndim; k<3; ++k) {
          forces[iatom][k]=0.0;
        }

    // here is the main md loop
    // Langevin thermostat is applied before and after a velocity-Verlet integrator
    // the overall structure is:
    //   thermostat
    //   update velocities
    //   update positions
    //   (eventually recompute neighbour list)
    //   compute forces
    //   update velocities
    //   thermostat
    //   (eventually dump output information)
    for(int istep=0; istep<nstep; istep++) {
      thermostat(natoms,ndim,masses,0.5*tstep,friction,temperature,velocities,engint,random);

      for(int iatom=0; iatom<natoms; iatom++) {
        velocities[iatom]+=forces[iatom]*0.5*tstep/masses[iatom];
      }

      for(int iatom=0; iatom<natoms; iatom++) {
        positions[iatom]+=velocities[iatom]*tstep;
      }

      if(epsilon>0.0) {
        // a check is performed to decide whether to recalculate the neighbour list
        check_list(natoms,positions,positions0,listcutoff,forcecutoff,recompute_list);
        if(recompute_list) {
          compute_list(natoms,positions,cell,listcutoff,list);
          for(int iatom=0; iatom<natoms; ++iatom) {
            positions0[iatom]=positions[iatom];
          }
          int list_size=0;
          for(const auto &element: list) {
            list_size+=element.size();
          }
          std::fprintf(out,"List size: %d\n",list_size);
        }
      }

      computeLJ();

      if(callPlumed(istep+1)) {
        nstep=istep;
      }
      // remove forces if ndim<3
      if(ndim<3)
        for(int iatom=0; iatom<natoms; ++iatom)
          for(int k=ndim; k<3; ++k) {
            forces[iatom][k]=0.0;
          }

      for(int iatom=0; iatom<natoms; iatom++) {
        velocities[iatom]+=forces[iatom]*0.5*tstep/masses[iatom];
      }

      thermostat(natoms,ndim,masses,0.5*tstep,friction,temperature,velocities,engint,random);

      // kinetic energy is calculated
      compute_engkin(natoms,masses,velocities,engkin);

      // eventually, write positions and statistics
      if((istep+1)%nconfig==0) {
        write_positions(trajfile,natoms,positions,cell,wrapatoms);
      }
      if((istep+1)%nstat==0) {
        // the configurational energy includes the biases, and the conserved energy the work done by PLUMED
        write_statistics(statfile,istep+1,tstep,natoms,ndim,engkin,engconf+engbias,engint-engwork,workUnavailable);
      }

    }

    // call final plumed jobs
    for(auto & plumed : plumeds) {
      plumed->cmd("runFinalJobs");
    }

    // write final positions
    write_final_positions(outputfile,natoms,positions,cell,wrapatoms);

    return 0;
  }


};

PLUMED_REGISTER_CLTOOL(SimpleMD,"simplemd")

}
}




