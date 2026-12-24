/* +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
   Copyright (c) 2020-2021 of Michele Invernizzi.

   This file is part of the OPES plumed module.

   The OPES plumed module is free software: you can redistribute it and/or modify
   it under the terms of the GNU Lesser General Public License as published by
   the Free Software Foundation, either version 3 of the License, or
   (at your option) any later version.

   The OPES plumed module is distributed in the hope that it will be useful,
   but WITHOUT ANY WARRANTY; without even the implied warranty of
   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
   GNU Lesser General Public License for more details.

   You should have received a copy of the GNU Lesser General Public License
   along with plumed.  If not, see <http://www.gnu.org/licenses/>.
+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++ */
#include "LinearExpansion.h"
#include "core/ActionRegister.h"

namespace PLMD {
namespace opes {

//+PLUMEDOC OPES_EXPANSION_CV ECV_MULTITHERMAL_MULTIBARIC
/*
Expand a simulation to sample multiple temperatures and pressures.

The potential [ENERGY](ENERGY.md), $E$, and the [VOLUME](VOLUME.md), $V$, of the system should be used as ARG.

$$
  \Delta u_{\beta',p'}=(\beta'-\beta) E + (\beta' p' -\beta p) V\, ,
$$

where $\beta', p'$ are the temperatures and pressures to be sampled, while $\beta, p$ is the temperature and pressure at which the simulation is conducted.

If instead you wish to sample multiple temperatures and a single pressure, you should use [ECV_MULTITHERMAL](ECV_MULTITHERMAL.md) with as ARG the internal energy $U=E+pV$.

The TEMP_STEPS and PRESSURE_STEPS are automatically guessed from the initial unbiased steps (see OBSERVATION_STEPS in [OPES_EXPANDED](OPES_EXPANDED.md)), unless explicitly set.
The algorithm for this guess is described in the paper cited below should provide a rough estimate useful for most applications.
The pressures are uniformely spaced, while the temperatures steps are geometrically spaced.
Use instead the keyword NO_GEOM_SPACING for a linear spacing in inverse temperature (beta).
For more detailed control you can use instead TEMP_SET_ALL and/or PRESSURE_SET_ALL to explicitly set all of them.
The temperatures and pressures are then combined in a 2D grid.

You can use CUT_CORNER to avoid a high-temperature/low-pressure region.
This can be useful e.g. to increase the temperature for greater ergodicity, while avoiding water to vaporize, as in the paper cited below.

You can reweight the resulting simulation at any temperature and pressure in chosen target, using e.g. [REWEIGHT_TEMP_PRESS](REWEIGHT_TEMP_PRESS.md).
A similar target distribution can be sampled using TD_MULTITHERMAL_MULTIBARIC](TD_MULTITHERMAL_MULTIBARIC.md).

## Examples

```plumed
ene: ENERGY
vol: VOLUME
ecv: ECV_MULTITHERMAL_MULTIBARIC ...
  ARG=ene,vol
  TEMP=500
  TEMP_MIN=270
  TEMP_MAX=800
  PRESSURE=0.06022140857*2000 #2 kbar
  PRESSURE_MIN=0.06022140857  #1 bar
  PRESSURE_MAX=0.06022140857*4000 #4 kbar
  CUT_CORNER=500,0.06022140857,800,0.06022140857*1000
...
opes: OPES_EXPANDED ARG=ecv.* FILE=DeltaF.data PACE=500 WALKERS_MPI
```

Notice that $p=0.06022140857$ corresponds to 1 bar only when using the default PLUMED units.
If you modify them via the [UNITS](UNITS.md) command, then the pressure has to be rescaled accordingly.

*/
//+ENDPLUMEDOC

class ECVmultiThermalBaric :
  public LinearExpansion {
private:
  bool todoAutomatic_beta_;
  bool todoAutomatic_pres_;
  bool geom_spacing_;
  double pres0_;
//the temperatures and pressures to be combined in a grid
  std::vector<double> derECVs_beta_; //(beta_k-beta0) or (temp0/temp_k-1)/kbt
  std::vector<double> pres_;
//each state is a temperature-pressure pair: the slopes are (beta_k-beta0) and (beta_k*pres_k-beta0*pres0)
  bool custom_grid_; //SET_ALL_TEMP_PRESSURE
  std::vector<std::string> lambdas_;
  std::vector<std::string> old_lambdas_; //see getLambdas()
  void setStatesFromGrid();
  void initECVs();

//CUT_CORNER stuff
  double coeff_;
  double pres_low_;
  double kB_temp_low_;

public:
  explicit ECVmultiThermalBaric(const ActionOptions&);
  static void registerKeywords(Keywords& keys);
  std::vector<std::string> getLambdas(const bool old_labels) const override;
  void initECVs_observ(const std::vector<double>&,const unsigned,const unsigned) override;
  void initECVs_restart(const std::vector<std::string>&) override;
};

PLUMED_REGISTER_ACTION(ECVmultiThermalBaric,"ECV_MULTITHERMAL_MULTIBARIC")

void ECVmultiThermalBaric::registerKeywords(Keywords& keys) {
  LinearExpansion::registerKeywords(keys);
  keys.addInputKeyword("compulsory","ARG","scalar","the labels of the potential energy and of the volume of the system. You can calculate them with ENERGY and VOLUME respectively");
//temperature
  keys.add("optional","TEMP_MIN","the minimum of the temperature range");
  keys.add("optional","TEMP_MAX","the maximum of the temperature range");
  keys.add("optional","TEMP_STEPS","the number of steps in temperature");
  keys.add("optional","TEMP_SET_ALL","manually set all the temperatures");
  keys.addFlag("NO_GEOM_SPACING",false,"do not use geometrical spacing in temperature, but instead linear spacing in inverse temperature");
//pressure
  keys.add("compulsory","PRESSURE","pressure. Use the proper units");
  keys.add("optional","PRESSURE_MIN","the minimum of the pressure range");
  keys.add("optional","PRESSURE_MAX","the maximum of the pressure range");
  keys.add("optional","PRESSURE_STEPS","the number of steps in pressure");
  keys.add("optional","PRESSURE_SET_ALL","manually set all the pressures");
//other
  keys.add("optional","SET_ALL_TEMP_PRESSURE","manually set all the target temperature_pressure pairs. An underscore separates temperature and pressure, while different points are comma-separated, e.g.: temp1_pres1,temp1_pres2,...");
  keys.add("optional","CUT_CORNER","avoid region of high temperature and low pressure. Exclude all points below a line in the temperature-pressure plane, defined by two points: $T_{\\text{low}},P_{\\text{low}},T_{\\text{high}},P_{\\text{high}}$");
  keys.addDOI("10.1103/PhysRevX.10.041034");
}

ECVmultiThermalBaric::ECVmultiThermalBaric(const ActionOptions&ao)
  : Action(ao)
  , LinearExpansion(ao)
  , todoAutomatic_beta_(false)
  , todoAutomatic_pres_(false)
  , custom_grid_(false)
  , coeff_(0)
  , pres_low_(0)
  , kB_temp_low_(0) {
  plumed_massert(getNumberOfArguments()==2,"ENERGY and VOLUME should be given as ARG");

//set temp0
  const double kB=getKBoltzmann();
  const double temp0=kbt_/kB;

//parse temp range
  double temp_min=-1;
  double temp_max=-1;
  parse("TEMP_MIN",temp_min);
  parse("TEMP_MAX",temp_max);
  unsigned temp_steps=0;
  parse("TEMP_STEPS",temp_steps);
  std::vector<double> temps;
  parseVector("TEMP_SET_ALL",temps);
  parseFlag("NO_GEOM_SPACING",geom_spacing_);
  geom_spacing_=!geom_spacing_;
//parse pressures
  parse("PRESSURE",pres0_);
  const double myNone=std::numeric_limits<double>::lowest(); //quiet_NaN is not supported by some intel compiler
  double pres_min=myNone; //-1 might be a meaningful pressure
  double pres_max=myNone;
  parse("PRESSURE_MIN",pres_min);
  parse("PRESSURE_MAX",pres_max);
  unsigned pres_steps=0;
  parse("PRESSURE_STEPS",pres_steps);
  parseVector("PRESSURE_SET_ALL",pres_);
//other
  std::vector<double> cut_corner;
  parseVector("CUT_CORNER",cut_corner);
  std::vector<std::string> custom_lambdas;
  parseVector("SET_ALL_TEMP_PRESSURE",custom_lambdas);
  custom_grid_=(custom_lambdas.size()>0);

  checkRead();

  if(custom_grid_) {
    //make sure no incompatible options are used
    plumed_massert(temps.size()==0,"cannot set both SET_ALL_TEMP_PRESSURE and TEMP_SET_ALL");
    plumed_massert(pres_.size()==0,"cannot set both SET_ALL_TEMP_PRESSURE and PRESSURE_SET_ALL");
    plumed_massert(temp_steps==0,"cannot set both SET_ALL_TEMP_PRESSURE and TEMP_STEPS");
    plumed_massert(pres_steps==0,"cannot set both SET_ALL_TEMP_PRESSURE and PRESSURE_STEPS");
    plumed_massert(temp_min==-1 && temp_max==-1,"cannot set both SET_ALL_TEMP_PRESSURE and TEMP_MIN/MAX");
    plumed_massert(pres_min==myNone && pres_max==myNone,"cannot set both SET_ALL_TEMP_PRESSURE and PRESSURE_MIN/MAX");
    plumed_massert(cut_corner.size()==0,"cannot set both SET_ALL_TEMP_PRESSURE and CUT_CORNER");
//setup the target temperature-pressure grid
    states_.size=custom_lambdas.size();
    states_.par.resize(2*custom_lambdas.size());
    const std::string error_msg="SET_ALL_TEMP_PRESSURE: two underscore-separated values are expected for each comma-separated point, cannot understand: ";
    for(unsigned i=0; i<custom_lambdas.size(); i++) {
      try {
        std::size_t pos1;
        const double temp_i=std::stod(custom_lambdas[i],&pos1);
        plumed_massert(temp_i>0,error_msg+custom_lambdas[i]);
        plumed_massert(pos1+1<custom_lambdas[i].size(),error_msg+custom_lambdas[i]);
        plumed_massert(custom_lambdas[i][pos1]=='_',error_msg+custom_lambdas[i]);
        std::size_t pos2;
        const double pres_i=std::stod(custom_lambdas[i].substr(pos1+1),&pos2);
        plumed_massert(pos1+1+pos2==custom_lambdas[i].size(),error_msg+custom_lambdas[i]);

        states_.par[i]=(temp0/temp_i-1.)/kbt_;
        states_.par[states_.size+i]=(temp0/temp_i*pres_i-pres0_)/kbt_;
      } catch (std::exception &ex) {
        plumed_merror(error_msg+custom_lambdas[i]);
      }
    }
    lambdas_=uniqueLabels(custom_lambdas);
    old_lambdas_=custom_lambdas;
  } else {
    //set the intermediate temperatures
    if(temps.size()>0) {
      plumed_massert(temp_steps==0,"cannot set both TEMP_STEPS and TEMP_SET_ALL");
      plumed_massert(temp_min==-1 && temp_max==-1,"cannot set both TEMP_SET_ALL and TEMP_MIN/MAX");
      plumed_massert(temps.size()>=2,"set at least 2 temperatures");
      plumed_massert(temps[0]>0,"temperatures must be greater than zero");
      temp_min=temps[0];
      temp_max=temps[temps.size()-1];
      derECVs_beta_.resize(temps.size());
      for(unsigned k=0; k<derECVs_beta_.size(); k++) {
        derECVs_beta_[k]=(temp0/temps[k]-1.)/kbt_;
        if(k<derECVs_beta_.size()-1) {
          plumed_massert(temps[k]<=temps[k+1],"TEMP_SET_ALL must be properly ordered");
        }
      }
    } else {
      //get TEMP_MIN and TEMP_MAX
      if(temp_min==-1) {
        temp_min=temp0;
        log.printf("  no TEMP_MIN provided, using TEMP_MIN=TEMP\n");
      }
      if(temp_max==-1) {
        temp_max=temp0;
        log.printf("  no TEMP_MAX provided, using TEMP_MAX=TEMP\n");
      }
      plumed_massert(temp_min>0,"TEMP_MIN must be greater than zero");
      plumed_massert(temp_max>=temp_min,"TEMP_MAX should be bigger than TEMP_MIN");
      derECVs_beta_.resize(2);
      derECVs_beta_[0]=(temp0/temp_min-1.)/kbt_;
      derECVs_beta_[1]=(temp0/temp_max-1.)/kbt_;
      if(temp_min==temp_max && temp_steps==0) {
        temp_steps=1;
      }
      if(temp_steps>0) {
        derECVs_beta_=getSteps(derECVs_beta_[0],derECVs_beta_[1],temp_steps,"TEMP",geom_spacing_,1./kbt_);
      } else {
        todoAutomatic_beta_=true;
      }
    }
    const double tol=1e-3; //if temp is taken from MD engine it might be numerically slightly different
    if(temp0<(1-tol)*temp_min || temp0>(1+tol)*temp_max) {
      log.printf(" +++ WARNING +++ running at TEMP=%g which is outside the chosen temperature range\n",temp0);
    }

    //set the intermediate pressures
    if(pres_.size()>0) {
      plumed_massert(pres_steps==0,"cannot set both PRESSURE_STEPS and PRESSURE_SET_ALL");
      plumed_massert(pres_min==myNone && pres_max==myNone,"cannot set both PRESSURE_SET_ALL and PRESSURE_MIN/MAX");
      plumed_massert(pres_.size()>=2,"set at least 2 pressures");
      for(unsigned kk=0; kk<pres_.size()-1; kk++) {
        plumed_massert(pres_[kk]<=pres_[kk+1],"PRESSURE_SET_ALL must be properly ordered");
      }
      pres_min=pres_[0];
      pres_max=pres_[pres_.size()-1];
    } else {
      //get PRESSURE_MIN and PRESSURE_MAX
      if(pres_min==myNone) {
        pres_min=pres0_;
        log.printf("  no PRESSURE_MIN provided, using PRESSURE_MIN=PRESSURE\n");
      }
      if(pres_max==myNone) {
        pres_max=pres0_;
        log.printf("  no PRESSURE_MAX provided, using PRESSURE_MAX=PRESSURE\n");
      }
      plumed_massert(pres_max>=pres_min,"PRESSURE_MAX should be bigger than PRESSURE_MIN");
      if(pres_min==pres_max && pres_steps==0) {
        pres_steps=1;
      }
      if(pres_steps>0) {
        pres_=getSteps(pres_min,pres_max,pres_steps,"PRESSURE",false,0);
      } else {
        pres_.resize(2);
        pres_[0]=pres_min;
        pres_[1]=pres_max;
        todoAutomatic_pres_=true;
      }
    }
    if(pres0_<pres_min || pres0_>pres_max) {
      log.printf(" +++ WARNING +++ running at PRESSURE=%g which is outside the chosen pressure range\n",pres0_);
    }

    //set CUT_CORNER
    std::string cc_usage("CUT_CORNER=temp_low,pres_low,temp_high,pres_high");
    if(cut_corner.size()==4) {
      const double temp_low=cut_corner[0];
      const double pres_low=cut_corner[1];
      const double temp_high=cut_corner[2];
      const double pres_high=cut_corner[3];
      plumed_massert(temp_low<temp_high,"temp_low="+std::to_string(temp_low)+" should be smaller than temp_high="+std::to_string(temp_high)+", "+cc_usage);
      plumed_massert(temp_low>=temp_min && temp_low<=temp_max,"temp_low="+std::to_string(temp_low)+" is out of temperature range. "+cc_usage);
      plumed_massert(temp_high>=temp_min && temp_high<=temp_max,"temp_high="+std::to_string(temp_high)+" is out of temperature range. "+cc_usage);
      plumed_massert(pres_low<pres_high,"pres_low="+std::to_string(pres_low)+" should be smaller than pres_high="+std::to_string(pres_high)+", "+cc_usage);
      plumed_massert(pres_low>=pres_min && pres_low<=pres_max,"pres_low="+std::to_string(pres_low)+" is out of pressure range. "+cc_usage);
      plumed_massert(pres_high>=pres_min && pres_high<=pres_max,"pres_high="+std::to_string(pres_high)+" is out of pressure range. "+cc_usage);
      kB_temp_low_=kB*temp_low;
      coeff_=(pres_high-pres_low)/(temp_high-temp_low)/kB;
      plumed_massert(coeff_!=0,"this should not be possible");
      const double small_value=(pres_high-pres_low)/1e4;
      pres_low_=pres_low-small_value; //make sure pres_max is included
      plumed_massert(pres_max>=coeff_*(kB*temp_max-kB_temp_low_)+pres_low_,"please chose a pres_high slightly smaller than PRESSURE_MAX in "+cc_usage);
    } else {
      plumed_massert(cut_corner.size()==0,"expected 4 values: "+cc_usage);
    }
  }

//print some info
  log.printf("  running at TEMP=%g and PRESSURE=%g\n",temp0,pres0_);
  if(custom_grid_) {
    log.printf(" -- SET_ALL_TEMP_PRESSURE: targeting %u temperature-pressure points\n",states_.size);
    return;
  }
  log.printf("  targeting a temperature range from TEMP_MIN=%g to TEMP_MAX=%g\n",temp_min,temp_max);
  if(temp_min==temp_max) {
    log.printf(" +++ WARNING +++ if you only need a multibaric simulation it is more efficient to set it up with ECV_LINEAR\n");
  }
  log.printf("   and a pressure range from PRESSURE_MIN=%g to PRESSURE_MAX=%g\n",pres_min,pres_max);
  if(pres_min==pres_max) {
    log.printf(" +++ WARNING +++ if you only need a multithermal simulation it is more efficient to set it up with ECV_MULTITHERMAL\n");
  }
  if(!geom_spacing_) {
    log.printf(" -- NO_GEOM_SPACING: inverse temperatures will be linearly spaced\n");
  }
  if(coeff_!=0) {
    log.printf(" -- CUT_CORNER: ignoring some high temperature and low pressure values\n");
  }
  if(!todoAutomatic_beta_ && !todoAutomatic_pres_) {
    setStatesFromGrid();
  }
}

void ECVmultiThermalBaric::setStatesFromGrid() {
  const double kB=getKBoltzmann();
  std::vector<double> slopes_ene;
  std::vector<double> slopes_vol;
  std::vector<double> temps;
  std::vector<double> press;
  for(unsigned k=0; k<derECVs_beta_.size(); k++) {
    const double kB_temp_k=kbt_/(derECVs_beta_[k]*kbt_+1);
    const double line_k=coeff_*(kB_temp_k-kB_temp_low_)+pres_low_;
    for(unsigned kk=0; kk<pres_.size(); kk++) {
      if(coeff_==0 || pres_[kk]>=line_k) { //important to be inclusive, thus >=, not just >
        slopes_ene.push_back(derECVs_beta_[k]);
        slopes_vol.push_back(pres_[kk]/kB_temp_k-pres0_/kbt_);
        temps.push_back(kB_temp_k/kB);
        press.push_back(pres_[kk]);
      }
    }
  }
  states_.size=slopes_ene.size();
  states_.par=slopes_ene;
  states_.par.insert(states_.par.end(),slopes_vol.begin(),slopes_vol.end());
  lambdas_=makeLabels({temps,press},false);
  old_lambdas_=makeLabels({temps,press},true);
}

std::vector<std::string> ECVmultiThermalBaric::getLambdas(const bool old_labels) const {
  plumed_massert(lambdas_.size()>0,"cannot access lambdas before initializing them");
  return old_labels?old_lambdas_:lambdas_;
}

void ECVmultiThermalBaric::initECVs() {
  plumed_massert(!todoAutomatic_beta_ && !todoAutomatic_pres_,"this should not happen");
  setReady();
  if(!custom_grid_) {
    log.printf("  *%4lu temperatures for %s\n",derECVs_beta_.size(),getName().c_str());
    log.printf("  *%4lu pressures for %s\n",pres_.size(),getName().c_str());
    if(coeff_!=0) {
      log.printf("    -- CUT_CORNER: %lu temp-pres points were excluded, thus total is %u\n",derECVs_beta_.size()*pres_.size()-states_.size,states_.size);
    }
  } else {
    log.printf("  *%4u temperature-pressure points for %s\n",states_.size,getName().c_str());
  }
}

void ECVmultiThermalBaric::initECVs_observ(const std::vector<double>& all_obs_cvs,const unsigned ncv,const unsigned index_j) {
  if(todoAutomatic_beta_) { //estimate the steps in beta from observations
    plumed_massert(all_obs_cvs.size()%ncv==0 && index_j<ncv,"initECVs_observ parameters are inconsistent");
    std::vector<double> obs_ene(all_obs_cvs.size()/ncv); //copy only useful observations
    for(unsigned t=0; t<obs_ene.size(); t++) {
      obs_ene[t]=all_obs_cvs[t*ncv+index_j]+pres0_*all_obs_cvs[t*ncv+index_j+1];  //U=E+pV
    }
    const unsigned temp_steps=estimateNumSteps(derECVs_beta_[0],derECVs_beta_[1],obs_ene,"TEMP");
    log.printf("    (spacing is on beta, not on temperature)\n");
    derECVs_beta_=getSteps(derECVs_beta_[0],derECVs_beta_[1],temp_steps,"TEMP",geom_spacing_,1./kbt_);
    todoAutomatic_beta_=false;
  }
  if(todoAutomatic_pres_) { //estimate the steps in pres from observations
    plumed_massert(all_obs_cvs.size()%ncv==0 && index_j+1<ncv,"initECVs_observ parameters are inconsistent");
    std::vector<double> obs_vol(all_obs_cvs.size()/ncv); //copy only useful observations
    for(unsigned t=0; t<obs_vol.size(); t++) {
      obs_vol[t]=all_obs_cvs[t*ncv+index_j+1];
    }
    const unsigned pres_steps=estimateNumSteps((pres_[0]-pres0_)/kbt_,(pres_[1]-pres0_)/kbt_,obs_vol,"PRESSURE");
    log.printf("    (spacing is in beta0 units)\n");
    pres_=getSteps(pres_[0],pres_[1],pres_steps,"PRESSURE",false,0);
    todoAutomatic_pres_=false;
  }
  if(!custom_grid_) {
    setStatesFromGrid();
  }
  initECVs();
}

void ECVmultiThermalBaric::initECVs_restart(const std::vector<std::string>& lambdas) {
  auto getTemp=[&lambdas](const unsigned i) {
    return lambdas[i].substr(0,lambdas[i].find("_"));
  };
  if(todoAutomatic_beta_) { //temp is first, and even if CUT_CORNER the max pressure is present for each temp
    unsigned temp_steps=1;
    for(unsigned i=1; i<lambdas.size(); i++) {
      if(getTemp(i)!=getTemp(i-1)) {
        temp_steps++;
      }
    }
    derECVs_beta_=getSteps(derECVs_beta_[0],derECVs_beta_[1],temp_steps,"TEMP",geom_spacing_,1./kbt_);
    todoAutomatic_beta_=false;
  }
  if(todoAutomatic_pres_) {
    unsigned pres_steps=1; //the first temp is the one with more pressures
    while(pres_steps<lambdas.size() && getTemp(pres_steps)==getTemp(0)) {
      pres_steps++;
    }
    pres_steps=std::max(2u,pres_steps); //automatic steps are at least 2
    //CUT_CORNER might exclude the lowest pressures also from the first temp, so try with more steps until the states are those in the file.
    //The number of states grows with the steps, apart from pressures that are exactly on the edge of the corner
    const double pres_min=pres_[0];
    const double pres_max=pres_[1];
    do {
      pres_=getSteps(pres_min,pres_max,pres_steps,"PRESSURE",false,0);
      setStatesFromGrid();
      pres_steps++;
    } while(lambdas_!=lambdas && old_lambdas_!=lambdas && states_.size<=lambdas.size()+derECVs_beta_.size());
    todoAutomatic_pres_=false;
  }
  if(!custom_grid_) {
    setStatesFromGrid();
    plumed_assert(lambdas_.size()==lambdas.size())<<"RESTART - mismatch in number of "<<getName()<<".\nFrom "<<lambdas.size()<<" labels "<<derECVs_beta_.size()<<" temperatures and "<<pres_.size()<<" pressures were found, for a total of "<<lambdas_.size()<<" estimated steps.\nCheck if the CUT_CORNER or the SET_ALL_TEMP_PRESSURE options are consistent\n";
  }
  checkLambdas(lambdas);
  initECVs();
}

}
}
