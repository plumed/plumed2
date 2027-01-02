/* +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
   Copyright (c) 2016-2021 The VES code team
   (see the PEOPLE-VES file at the root of this folder for a list of names)

   See http://www.ves-code.org for more information.

   This file is part of VES code module.

   The VES code module is free software: you can redistribute it and/or modify
   it under the terms of the GNU Lesser General Public License as published by
   the Free Software Foundation, either version 3 of the License, or
   (at your option) any later version.

   The VES code module is distributed in the hope that it will be useful,
   but WITHOUT ANY WARRANTY; without even the implied warranty of
   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
   GNU Lesser General Public License for more details.

   You should have received a copy of the GNU Lesser General Public License
   along with the VES code module.  If not, see <http://www.gnu.org/licenses/>.
+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++ */

#include "tools/LogWeights.h"
#include "bias/Bias.h"
#include "core/Checkpointing.h"
#include "core/PlumedMain.h"
#include "core/ActionRegister.h"
#include "tools/Communicator.h"
#include "tools/Grid.h"
#include "tools/File.h"

namespace PLMD {
namespace ves {

//+PLUMEDOC VES_BIAS VES_DELTA_F
/*
Implementation of VES Delta F method

Implementation of VES$\Delta F$ method discussed in the paper cited below (step two only).

!!! warning ""

    Notice that this is a stand-alone bias Action, it does not need any of the other VES module components

First you should create some estimate of the local free energy basins of your system,
using e.g. multiple [METAD](METAD.md) short runs, and combining them with the [sum_hills](sum_hills.md) utility.
Once you have them, you can use this bias Action to perform the VES optimization part of the method.

These $N+1$ local basins are used to model the global free energy.
In particular, given the conditional probabilities $P(\mathbf{s}|i)\propto e^{-\beta F_i(\mathbf{s})}$
and the probabilities of being in a given basin $P_i$, we can write:

$$
  e^{-\beta F(\mathbf{s})}\propto P(\mathbf{s})=\sum_{i=0}^N P(\mathbf{s}|i)P_i \, .
$$

We use this free energy model and the chosen bias factor $\gamma$ to build the bias potential:
$V(\mathbf{s})=-(1-1/\gamma)F(\mathbf{s})$.
Or, more explicitly:
$$
  V(\mathbf{s})=(1-1/\gamma)\frac{1}{\beta}\log\left[e^{-\beta F_0(\mathbf{s})}
  +\sum_{i=1}^{N} e^{-\beta F_i(\mathbf{s})} e^{-\beta \alpha_i}\right] \, ,
$$
where the parameters $\boldsymbol{\alpha}$ are the $N$ free energy differences (see below) from the $F_0$ basin.

By default the $F_i(\mathbf{s})$ are shifted so that $\min[F_i(\mathbf{s})]=0$ for all $i=\{0,...,N\}$.
In this case the optimization parameters $\alpha_i$ are the difference in height between the minima of the basins.
Using the keyword `NORMALIZE`, you can also decide to normalize the local free energies so that
$\int d\mathbf{s}\, e^{-\beta F_i(\mathbf{s})}=1$.
In this case the parameters will represent not the difference in height (which depends on the chosen CVs),
but the actual free energy difference, $\alpha_i=\Delta F_i$.

However, as discussed in the paper cited below, a better estimate of $\Delta F_i$ should be obtained through the reweighting procedure.

## Examples

The following performs the optimization of the free energy difference between two metastable basins:

```plumed
#SETTINGS INPUTFILES=regtest/ves/rt-VesDeltaF/fesA.data,regtest/ves/rt-VesDeltaF/fesB.data

cv: TORSION ATOMS=7,9,15,17

ves: VES_DELTA_F ...
  ARG=cv
  TEMP=300
  FILE_F0=regtest/ves/rt-VesDeltaF/fesA.data
  FILE_F1=regtest/ves/rt-VesDeltaF/fesB.data
  BIASFACTOR=10.0
  M_STEP=0.1
  AV_STRIDE=500
  PRINT_STRIDE=100
...
PRINT FMT=%g STRIDE=500 FILE=Colvar.data ARG=cv,ves.bias,ves.rct
```

The local FES files can be obtained as described in Sec. 4.2 of the paper cited below, i.e. for example:
- run 4 independent metad runs, all starting from basin A, and kill them as soon as they make the first transition (see e.g. [COMMITTOR](COMMITTOR.md))
- `cat HILLS* > all_HILLS`
- `plumed sum_hills --hills all_HILLS --outfile all_fesA.dat --mintozero --min 0 --max 1 --bin 100`
- `awk -v n_rep=4 '{if($1!="#!" && $1!="") {for(i=1+(NF-1)/2; i<=NF; i++) $i/=n_rep;} print $0}' all_fesA.dat > fesA.data`

*/
//+ENDPLUMEDOC

class VesDeltaF : public bias::Bias {

private:
  double beta_;
  unsigned NumParallel_;
  unsigned rank_;
  unsigned NumWalkers_;
  bool isFirstStep_;
  bool afterCalculate_;

//prob
  double tot_prob_;
  double log_tot_prob_;
  std::vector<double> weighted_prob_;
  std::vector<double> prob_;
  std::vector<double> prob_scale_;
  std::vector< std::vector<double> > der_prob_;
  std::vector< std::vector<double> > der_prob_scale_;

//local basins
  std::vector< std::unique_ptr<Grid> > grid_p_; //pointers because of GridBase::create
  std::vector<double> log_norm_;
  std::vector<double> log_grid_scale_;
  std::vector<std::vector<double>> node_log_prob_; // only needed for grids with wide energy ranges

//optimizer-related stuff
  long long unsigned mean_counter_;
  unsigned mean_weight_tau_;
  unsigned alpha_size_;
  unsigned sym_alpha_size_;
  std::vector<double> mean_alpha_;
  std::vector<double> inst_alpha_;
  std::vector<double> past_increment2_;
  double minimization_step_;
  bool damping_off_;
//'tg' -> 'target distribution'
  double inv_gamma_;
  unsigned tg_counter_;
  unsigned tg_stride_;
  std::vector<double> tg_dV_dAlpha_;
  std::vector<double> tg_d2V_dAlpha2_;
//'av' -> 'ensemble average'
  unsigned av_counter_;
  unsigned av_stride_;
  std::vector<double> av_dV_dAlpha_;
  std::vector<double> av_dV_dAlpha_prod_;
  std::vector<double> av_d2V_dAlpha2_;
//printing
  unsigned print_stride_;
  OFile alphaOfile_;
//other
  std::vector<double> log_alpha_;
  std::vector<double> prev_log_alpha_;
  double work_;

//functions
  void update_alpha();
  void update_tg_and_rct();
  void interpolateWideGrid(unsigned n,const std::vector<double>& cv);
  double mixtureWeights(const std::vector<double>& probability,const std::vector<double>& scales,
                        const std::vector<double>& logAlpha,
                        std::vector<double>& weighted,double& shift) const;
  inline unsigned get_index(const unsigned, const unsigned) const;

public:
  explicit VesDeltaF(const ActionOptions&);
  void calculate() override;
  void update() override;
  static void registerKeywords(Keywords& keys);
};

PLUMED_REGISTER_ACTION(VesDeltaF,"VES_DELTA_F")

void VesDeltaF::registerKeywords(Keywords& keys) {
  Bias::registerKeywords(keys);
  keys.add("optional","TEMP","temperature is compulsory, but it can be sometimes fetched from the MD engine");
//local free energies
  keys.add("numbered","FILE_F","names of files containing local free energies and derivatives. "
           "The first one, FILE_F0, is used as reference for all the free energy differences.");
  keys.reset_style("FILE_F","compulsory");
  keys.addFlag("NORMALIZE",false,"normalize all local free energies so that alpha will be (approx) Delta F");
  keys.addFlag("NO_MINTOZERO",false,"leave local free energies as provided, without shifting them to zero min");
//target distribution
  keys.add("compulsory","BIASFACTOR","0","the gamma bias factor used for well-tempered target p(s)."
           " Set to 0 for non-tempered flat target");
  keys.add("optional","TG_STRIDE","( default=1 ) number of AV_STRIDE between updates"
           " of target p(s) and reweighing factor c(t)");
//optimization
  keys.add("compulsory","M_STEP","1.0","the mu step used for the Omega functional minimization");
  keys.add("compulsory","AV_STRIDE","500","number of simulation steps between alpha updates");
  keys.add("optional","TAU_MEAN","exponentially decaying average for alpha (rescaled using AV_STRIDE)."
           " Should be used only in very specific cases");
  keys.add("optional","INITIAL_ALPHA","( default=0 ) an initial guess for the bias potential parameter alpha");
  keys.addFlag("DAMPING_OFF",false,"do not use an AdaGrad-like term to rescale M_STEP");
//output parameters file
  keys.add("compulsory","ALPHA_FILE","ALPHA","file name for output minimization parameters");
  keys.add("optional","PRINT_STRIDE","( default=10 ) stride for printing to ALPHA_FILE");
  keys.add("optional","FMT","specify format for ALPHA_FILE");
//debug flags
  keys.addFlag("SERIAL",false,"perform the calculation in serial even if multiple tasks are available");
  keys.addFlag("MULTIPLE_WALKERS",false,"use multiple walkers connected via MPI for the optimization");
  keys.use("RESTART");

//output components
  keys.addOutputComponent("rct","default","scalar","the reweighting factor c(t)");
  keys.addOutputComponent("avwork","default","scalar","the work done by the bias in one AV_STRIDE (it was called work before PLUMED 2.11). "
                          "This is not the work done on the system by the changes of the bias, which is not computed");
  keys.addDOI("10.1021/acs.jctc.9b00032");
}

VesDeltaF::VesDeltaF(const ActionOptions&ao)
  : PLUMED_BIAS_INIT(ao)
  , isFirstStep_(true)
  , afterCalculate_(false)
  , mean_counter_(0)
  , av_counter_(0)
  , work_(0) {
//set beta
  const double Kb=getKBoltzmann();
  double KbT=getkBT();
  plumed_massert(KbT>0,"your MD engine does not pass the temperature to plumed, you must specify it using TEMP");
  beta_=1.0/KbT;

//initialize probability grids using local free energies
  bool spline=true;
  bool sparsegrid=false;
  std::string funcl="file.free"; //typical name given by sum_hills

  std::vector<std::string> fes_names;
  for(unsigned n=0;; n++) { //NB: here we start from FILE_F0 not from FILE_F1
    std::string filename;
    if(!parseNumbered("FILE_F",n,filename)) {
      break;
    }
    fes_names.push_back(filename);
    IFile gridfile;
    gridfile.open(filename);
    auto g=GridBase::create(funcl,getArguments(),gridfile,sparsegrid,spline,true);
// we assume this cannot be sparse. in case we want it to be sparse, some of the methods
// that are available only in Grid should be ported to GridBase
    auto gg=dynamic_cast<Grid*>(g.get());
// if this throws, g is deleted
    plumed_assert(gg);
// release ownership in order to transfer it to emplaced pointer
// cppcheck-suppress ignoredReturnValue
    g.release();
    grid_p_.emplace_back(gg);
  }
  plumed_massert(grid_p_.size()>0,"FILE_F0 is missing: the free energy surfaces of the basins are given with FILE_F0, FILE_F1, ...");
  plumed_massert(grid_p_.size()>1,"at least 2 basins must be defined, starting from FILE_F0");
  alpha_size_=grid_p_.size()-1;
  sym_alpha_size_=alpha_size_*(alpha_size_+1)/2; //useful for symmetric matrix [alpha_size_]x[alpha_size_]
  //check for consistency with first local free energy
  for(unsigned n=1; n<grid_p_.size(); n++) {
    std::string error_tag="FILE_F"+std::to_string(n)+" '"+fes_names[n]+"' not compatible with reference one, FILE_F0";
    plumed_massert(grid_p_[n]->getSize()==grid_p_[0]->getSize(),error_tag);
    plumed_massert(grid_p_[n]->getMin()==grid_p_[0]->getMin(),error_tag);
    plumed_massert(grid_p_[n]->getMax()==grid_p_[0]->getMax(),error_tag);
    plumed_massert(grid_p_[n]->getBinVolume()==grid_p_[0]->getBinVolume(),error_tag);
  }

  bool no_mintozero=false;
  parseFlag("NO_MINTOZERO",no_mintozero);
  if(!no_mintozero) {
    for(unsigned n=0; n<grid_p_.size(); n++) {
      grid_p_[n]->setMinToZero();
    }
  }
  bool normalize=false;
  parseFlag("NORMALIZE",normalize);
  log_norm_.resize(grid_p_.size());
  log_grid_scale_.resize(grid_p_.size());
  node_log_prob_.resize(grid_p_.size());
  std::vector<double> c_norm(grid_p_.size());
  //convert the FESs to probability distributions
  //NB: the spline interpolation will be done on the probability distributions, not on the given FESs
  const unsigned ncv=getNumberOfArguments(); //just for ease
  for(unsigned n=0; n<grid_p_.size(); n++) {
    const double minimum=grid_p_[n]->getMinValue();
    if(!std::isfinite(minimum)) {
      error("a local free energy grid must have a finite minimum");
    }
    double sum=0.0;
    bool wideGrid=false;
    for(Grid::index_t t=0; t<grid_p_[n]->getSize(); t++) {
      const double energy=grid_p_[n]->getValue(t);
      const double shifted=-beta_*(energy-minimum);
      wideGrid=wideGrid || (std::isfinite(energy) && shifted<-700.0);
      sum+=std::exp(shifted);
    }
    if(!(sum>0.0) || !std::isfinite(sum)) {
      error("a local free energy grid must have a finite positive normalization");
    }
    log_grid_scale_[n]=-beta_*minimum;
    const double logSum=std::log(sum);
    log_norm_[n]=log_grid_scale_[n]+logSum;
    c_norm[n]=log_norm_[n]/beta_;
    // Keep the original energies and their derivatives when a single grid
    // scale would erase finite tails. The spline then uses a local log sum.
    if(wideGrid) {
      auto& nodeLog=node_log_prob_[n];
      nodeLog.resize(grid_p_[n]->getSize());
      for(Grid::index_t t=0; t<nodeLog.size(); ++t) {
        const double energy=grid_p_[n]->getValue(t);
        nodeLog[t]=normalize ? -beta_*(energy-minimum)-logSum : -beta_*energy;
      }
    } else {
      std::vector<double> der(ncv);
      for(Grid::index_t t=0; t<grid_p_[n]->getSize(); t++) {
        const double val=std::exp(-beta_*(grid_p_[n]->getValueAndDerivatives(t,der)-minimum));
        for(unsigned s=0; s<ncv; s++) {
          der[s]*=-beta_*val;
        }
        grid_p_[n]->setValueAndDerivatives(t,val,der);
      }
      if(normalize) {
        grid_p_[n]->scaleAllValuesAndDerivatives(1.0/sum);
      }
    }
    if(normalize) {
      log_grid_scale_[n]=0.0;
      log_norm_[n]=0.0;
    }
  }

//get target
  double biasfactor=0;
  parse("BIASFACTOR",biasfactor);
  plumed_massert(biasfactor==0 || biasfactor>1,"BIASFACTOR must be zero (for uniform target) or greater than one");
  if(biasfactor==0) {
    inv_gamma_=0;
  } else {
    inv_gamma_=1./biasfactor;
  }
  tg_counter_=0;
  tg_stride_=1;
  parse("TG_STRIDE",tg_stride_);
  tg_dV_dAlpha_.resize(alpha_size_,0);
  tg_d2V_dAlpha2_.resize(sym_alpha_size_,0);

//setup optimization stuff
  minimization_step_=1;
  parse("M_STEP",minimization_step_);

  av_stride_=500;
  parse("AV_STRIDE",av_stride_);
  av_dV_dAlpha_.resize(alpha_size_,0);
  av_dV_dAlpha_prod_.resize(sym_alpha_size_,0);
  av_d2V_dAlpha2_.resize(sym_alpha_size_,0);

  mean_weight_tau_=0;
  parse("TAU_MEAN",mean_weight_tau_);
  if(mean_weight_tau_!=1) { //set it to 1 for basic SGD
    plumed_massert((mean_weight_tau_==0 || mean_weight_tau_>av_stride_),"TAU_MEAN is rescaled with AV_STRIDE, so it has to be greater");
    mean_weight_tau_/=av_stride_; //this way you can look at the number of simulation steps to choose TAU_MEAN
  }

  parseVector("INITIAL_ALPHA",mean_alpha_);
  if(mean_alpha_.size()>0) {
    plumed_massert(mean_alpha_.size()==alpha_size_,"provide one INITIAL_ALPHA for each basin beyond the first one");
  } else {
    mean_alpha_.resize(alpha_size_,0);
  }
  inst_alpha_=mean_alpha_;
  log_alpha_.resize(alpha_size_);
  for(unsigned i=0; i<alpha_size_; i++) {
    log_alpha_[i]=-beta_*mean_alpha_[i];
  }
  prev_log_alpha_=log_alpha_;

  damping_off_=false;
  parseFlag("DAMPING_OFF",damping_off_);
  if(damping_off_) {
    past_increment2_.resize(alpha_size_,1);
  } else {
    past_increment2_.resize(alpha_size_,0);
  }

//file printing options
  std::string alphaFileName("ALPHA");
  parse("ALPHA_FILE",alphaFileName);
  print_stride_=10;
  parse("PRINT_STRIDE",print_stride_);
  std::string fmt;
  parse("FMT",fmt);

//other flags, mainly for debugging
  NumParallel_=comm.Get_size();
  rank_=comm.Get_rank();
  bool serial=false;
  parseFlag("SERIAL",serial);
  if(serial) {
    log.printf(" -- SERIAL: running without loop parallelization\n");
    NumParallel_=1;
    rank_=0;
  }

  bool multiple_walkers=false;
  parseFlag("MULTIPLE_WALKERS",multiple_walkers);
  if(!multiple_walkers) {
    NumWalkers_=1;
  } else {
    NumWalkers_=getNumberOfReplicas();
  }

  checkRead();

//restart if needed
  if(getRestart()) {
    // at a restart from a step given by the MD engine the lines from that step on are removed first (see RESTART)
    if(plumed.checkpointing.trimsAtRestart() && !getNoTrim()) {
      if(comm.Get_rank()==0 && (NumWalkers_==1 || multi_sim_comm.Get_rank()==0)) {
        plumed.checkpointing.trimAtRestart(NumWalkers_>1 ? alphaFileName : FileBase::appendSuffix(alphaFileName,plumed.getSuffix()));
      }
      comm.Barrier();
      if(NumWalkers_>1) {
        if(comm.Get_rank()==0) {
          multi_sim_comm.Barrier();
        }
        comm.Barrier();
      }
    }
    IFile ifile;
    ifile.link(*this);
    if(NumWalkers_>1) {
      ifile.enforceSuffix("");
    }
    if(ifile.FileExist(alphaFileName)) {
      log.printf("  Restarting from: %s\n",alphaFileName.c_str());
      log.printf("    all options (also PRINT_STRIDE) must be consistent!\n");
      log.printf("    any INITIAL_ALPHA will be overwritten\n");
      ifile.open(alphaFileName);
      double time;
      std::vector<double> damping(alpha_size_);
      while(ifile.scanField("time",time)) { //room for improvements: only last line is important
        for(unsigned i=0; i<alpha_size_; i++) {
          const std::string index(std::to_string(i+1));
          prev_log_alpha_[i]=-beta_*mean_alpha_[i];
          ifile.scanField("alpha_"+index,mean_alpha_[i]);
          ifile.scanField("auxiliary_"+index,inst_alpha_[i]);
          ifile.scanField("damping_"+index,damping[i]);
        }
        ifile.scanField();
        mean_counter_+=print_stride_;
      }
      for(unsigned i=0; i<alpha_size_; i++) {
        log_alpha_[i]=-beta_*mean_alpha_[i];
        past_increment2_[i]=damping[i]*damping[i];
      }
      //sync all walkers and treads. Not sure is mandatory but is no harm
      comm.Barrier();
      if(comm.Get_rank()==0) {
        multi_sim_comm.Barrier();
      }
    } else {
      log.printf("  -- WARNING: restart requested, but no '%s' file found!\n",alphaFileName.c_str());
    }
  }

//setup output file with Alpha values
  alphaOfile_.link(*this);
  if(NumWalkers_>1) {
    // getReplicaIndex() is valid on every process, multi_sim_comm only on the first of each walker
    if(getReplicaIndex()>0) {
      alphaFileName="/dev/null";  //only first walker writes on file
    }
    alphaOfile_.enforceSuffix("");
  }
  alphaOfile_.open(alphaFileName);
  if(fmt.length()>0) {
    alphaOfile_.fmtField(" "+fmt);
  }

//add other output components
  addComponent("rct");
  componentIsNotPeriodic("rct");
  addComponent("avwork");
  componentIsNotPeriodic("avwork");
  // the work done on the system by the changes of the bias is not computed
  plumed.workNotComputedBy(*this);

//print some info
  log.printf("  Temperature T: %g\n",1./(Kb*beta_));
  log.printf("  Beta (1/Kb*T): %g\n",beta_);
  log.printf("  Local free energy basins files and normalization constants:\n");
  for(unsigned n=0; n<grid_p_.size(); n++) {
    log.printf("    F_%d filename: %s  c_%d=%g\n",n,fes_names[n].c_str(),n,c_norm[n]);
  }
  if(no_mintozero) {
    log.printf(" -- NO_MINTOZERO: local free energies are not shifted to be zero at minimum\n");
  }
  if(normalize) {
    log.printf(" -- NORMALIZE: F_n+=c_n, alpha=DeltaF\n");
  }
  log.printf("  Using target distribution with 1/gamma = %g\n",inv_gamma_);
  log.printf("    and updated with stride %d\n",tg_stride_);
  log.printf("  Step for the minimization algorithm: %g\n",minimization_step_);
  log.printf("  Stride for the ensemble average: %d\n",av_stride_);
  if(mean_weight_tau_>1) {
    log.printf("  Exponentially decaying average with weight=tau/av_stride=%d\n",mean_weight_tau_);
  }
  if(mean_weight_tau_==1) {
    log.printf(" +++ WARNING +++ setting TAU_MEAN=1 is equivalent to use simple SGD, without mean alpha nor hessian contribution\n");
  }
  log.printf("  Initial guess for alpha:\n");
  for(unsigned i=0; i<alpha_size_; i++) {
    log.printf("    alpha_%d = %g\n",i+1,mean_alpha_[i]);
  }
  if(damping_off_) {
    log.printf(" -- DAMPING_OFF: the minimization step will NOT become smaller as the simulation goes on\n");
  }
  log.printf("  Printing on file %s with stride %d\n",alphaFileName.c_str(),print_stride_);
  if(serial) {
    log.printf(" -- SERIAL: running without loop parallelization\n");
  }
  if(NumParallel_>1) {
    log.printf("  Using multiple threads per simulation: %d\n",NumParallel_);
  }
  if(multiple_walkers) {
    log.printf(" -- MULTIPLE_WALKERS: multiple simulations will combine statistics for the optimization\n");
    if(NumWalkers_>1) {
      log.printf("    number of walkers: %d\n",NumWalkers_);
      log.printf("    walker rank: %d\n",getReplicaIndex());
    } else {
      log.printf(" +++ WARNING +++ only one replica found: are you sure you are running MPI-connected simulations?\n");
    }
  }
  log.printf(" Bibliography ");
  log<<plumed.cite("Invernizzi and Parrinello, J. Chem. Theory Comput. 15, 2187-2194 (2019)");
  log<<plumed.cite("Valsson and Parrinello, Phys. Rev. Lett. 113, 090601 (2014)");
  if(inv_gamma_>0) {
    log<<plumed.cite("Valsson and Parrinello, J. Chem. Theory Comput. 11, 1996-2002 (2015)");
  }

//last initializations
  prob_.resize(grid_p_.size());
  prob_scale_.resize(grid_p_.size());
  der_prob_.resize(grid_p_.size(),std::vector<double>(getNumberOfArguments()));
  der_prob_scale_=der_prob_;
  update_tg_and_rct();
}

namespace {
double scaledValue(double value,double logScale) {
  return value==0.0 ? 0.0 : std::copysign(std::exp(std::log(std::abs(value))+logScale),value);
}

struct SignedLogSum {
  double positive=logZeroWeight();
  double negative=logZeroWeight();

  void add(double logWeight,double factor) {
    if(factor!=0.0) {
      double& sum=factor>0.0 ? positive : negative;
      sum=logAddExp(sum,logWeight+std::log(std::abs(factor)));
    }
  }

  double value(double& scale) const {
    scale=std::max(positive,negative);
    const double smaller=std::min(positive,negative);
    if(!(smaller<scale)) {
      scale=logZeroWeight();
      return 0.0;
    }
    scale+=std::log(-std::expm1(smaller-scale));
    return positive>negative ? 1.0 : -1.0;
  }
};
}

void VesDeltaF::interpolateWideGrid(unsigned n,const std::vector<double>& cv) {
  const Grid& grid=*grid_p_[n];
  const auto bins=grid.getNbin();
  const auto periodic=grid.getIsPeriodic();
  const auto spacing=grid.getDx();
  const unsigned dim=cv.size();
  plumed_massert(dim<std::numeric_limits<std::size_t>::digits,"too many dimensions for spline interpolation");
  const auto origin=grid.getPoint(std::vector<unsigned>(dim,0));
  auto x=cv;
  for(unsigned j=0; j<dim; ++j) {
    if(periodic[j]) {
      const double width=bins[j]*spacing[j];
      const double offset=std::fmod(cv[j]-origin[j],width);
      x[j]=origin[j]+(offset<0.0 ? offset+width : offset);
      if(x[j]>=origin[j]+width) {
        x[j]=origin[j];
      }
    }
  }
  const auto lower=grid.getIndices(x);
  const auto floor=grid.getPoint(lower);
  auto node=lower;
  std::vector<double> energyDerivatives(dim), factors(dim), derivatives(dim);
  SignedLogSum probability;
  std::vector<SignedLogSum> gradient(dim);
  // Use the same separable cubic Hermite basis as the probability grid,
  // accumulating the signed corner contributions on their logarithmic scales.
  for(std::size_t corner=0; corner<(std::size_t(1)<<dim); ++corner) {
    bool inside=true;
    for(unsigned j=0; j<dim; ++j) {
      const bool upper=(corner>>j)&1;
      if(upper && bins[j]==1) {
        inside=false;
        break;
      }
      node[j]=lower[j]+upper;
      if(node[j]==bins[j]) {
        if(!periodic[j]) {
          inside=false;
          break;
        }
        node[j]=0;
      }
    }
    if(!inside) {
      continue;
    }
    const auto index=grid.getIndex(node);
    const double logWeight=node_log_prob_[n][index];
    if(std::isinf(logWeight) && logWeight<0.0) {
      continue;
    }
    grid.getValueAndDerivatives(index,energyDerivatives);
    double product=1.0;
    for(unsigned j=0; j<dim; ++j) {
      const bool upper=node[j]!=lower[j];
      const double direction=upper ? -1.0 : 1.0;
      const double distance=std::abs((x[j]-floor[j])/spacing[j]-(upper ? 1.0 : 0.0));
      const double remaining=1.0-distance;
      const double slope=direction*beta_*energyDerivatives[j];
      factors[j]=remaining*remaining*(1.0+2.0*distance-slope*distance*spacing[j]);
      derivatives[j]=direction*(-6.0*distance*remaining/spacing[j]-slope*remaining*(1.0-3.0*distance));
      product*=factors[j];
    }
    probability.add(logWeight,product);
    for(unsigned j=0; j<dim; ++j) {
      double derivative=derivatives[j];
      for(unsigned k=0; k<dim; ++k) {
        if(k!=j) {
          derivative*=factors[k];
        }
      }
      gradient[j].add(logWeight,derivative);
    }
  }
  prob_[n]=probability.value(prob_scale_[n]);
  for(unsigned j=0; j<dim; ++j) {
    der_prob_[n][j]=gradient[j].value(der_prob_scale_[n][j]);
  }
}

double VesDeltaF::mixtureWeights(const std::vector<double>& probability,const std::vector<double>& scales,
                                 const std::vector<double>& logAlpha,
                                 std::vector<double>& weighted,double& shift) const {
  shift=logZeroWeight();
  for(unsigned n=0; n<probability.size(); ++n) {
    if(probability[n]!=0.0) {
      const double coefficient=scales[n]+(n==0 ? 0.0 : logAlpha[n-1]);
      shift=std::max(shift,coefficient+std::log(std::abs(probability[n])));
    }
  }
  weighted.resize(probability.size());
  double sum=0.0;
  for(unsigned n=0; n<probability.size(); ++n) {
    const double coefficient=scales[n]+(n==0 ? 0.0 : logAlpha[n-1]);
    weighted[n]=probability[n]==0.0 ? 0.0 : scaledValue(probability[n],coefficient-shift);
    sum+=weighted[n];
  }
  return sum;
}

void VesDeltaF::calculate() {
//get CVs
  const unsigned ncv=getNumberOfArguments(); //just for ease
  std::vector<double> cv(ncv);
  for(unsigned s=0; s<ncv; s++) {
    cv[s]=getArgument(s);
  }
//get probabilities for each basin, and total one
  for(unsigned n=0; n<grid_p_.size(); n++) {
    if(!node_log_prob_[n].empty()) {
      interpolateWideGrid(n,cv);
    } else {
      prob_[n]=grid_p_[n]->getValueAndDerivatives(cv,der_prob_[n]);
      prob_scale_[n]=log_grid_scale_[n];
      std::fill(der_prob_scale_[n].begin(),der_prob_scale_[n].end(),log_grid_scale_[n]);
    }
  }
  double shift;
  tot_prob_=mixtureWeights(prob_,prob_scale_,log_alpha_,weighted_prob_,shift);
  if(!(tot_prob_>0.0)) {
    error("the VES_DELTA_F mixture is nonpositive at the current coordinates");
  }
  log_tot_prob_=shift+std::log(tot_prob_);

//update bias and forces: V=-(1-inv_gamma_)*fes
  setBias((1-inv_gamma_)/beta_*log_tot_prob_);
  for(unsigned s=0; s<ncv; s++) {
    double dProb_dCV_s=0.0;
    for(unsigned n=0; n<grid_p_.size(); ++n) {
      const double coefficient=der_prob_scale_[n][s]+(n==0 ? 0.0 : log_alpha_[n-1]);
      dProb_dCV_s+=scaledValue(der_prob_[n][s],coefficient-shift);
    }
    setOutputForce(s,-(1-inv_gamma_)/beta_/tot_prob_*dProb_dCV_s);
  }
  afterCalculate_=true;
}

void VesDeltaF::update() {
//skip first step to sync getTime() and av_counter_, as in METAD
  if(isFirstStep_) {
    isFirstStep_=false;
    return;
  }
  plumed_massert(afterCalculate_,"VesDeltaF::update() must be called after VesDeltaF::calculate() to work properly");
  afterCalculate_=false;

//calculate derivatives for ensemble averages
  std::vector<double> dV_dAlpha(alpha_size_);
  std::vector<double> d2V_dAlpha2(sym_alpha_size_);
  for(unsigned i=0; i<alpha_size_; i++) {
    dV_dAlpha[i]=-(1-inv_gamma_)/tot_prob_*weighted_prob_[i+1];
  }
  for(unsigned i=0; i<alpha_size_; i++) {
    d2V_dAlpha2[get_index(i,i)]=-beta_*dV_dAlpha[i];
    for(unsigned j=i; j<alpha_size_; j++) {
      d2V_dAlpha2[get_index(i,j)]-=beta_/(1-inv_gamma_)*dV_dAlpha[i]*dV_dAlpha[j];
    }
  }
//update ensemble averages
  av_counter_++;
  for(unsigned i=0; i<alpha_size_; i++) {
    av_dV_dAlpha_[i]+=(dV_dAlpha[i]-av_dV_dAlpha_[i])/av_counter_;
    for(unsigned j=i; j<alpha_size_; j++) {
      const unsigned ij=get_index(i,j);
      av_dV_dAlpha_prod_[ij]+=(dV_dAlpha[i]*dV_dAlpha[j]-av_dV_dAlpha_prod_[ij])/av_counter_;
      av_d2V_dAlpha2_[ij]+=(d2V_dAlpha2[ij]-av_d2V_dAlpha2_[ij])/av_counter_;
    }
  }
//update work
  double prevShift;
  std::vector<double> prevWeighted;
  const double prevTotal=mixtureWeights(prob_,prob_scale_,prev_log_alpha_,prevWeighted,prevShift);
  if(!(prevTotal>0.0)) {
    error("the previous VES_DELTA_F mixture is nonpositive at the current coordinates");
  }
  work_+=(1-inv_gamma_)/beta_*(log_tot_prob_-(prevShift+std::log(prevTotal)));

//update coefficients
  if(av_counter_==av_stride_) {
    update_alpha();
    tg_counter_++;
    if(tg_counter_==tg_stride_) {
      update_tg_and_rct();
      tg_counter_=0;
    }
    //reset the ensemble averages
    av_counter_=0;
    std::fill(av_dV_dAlpha_.begin(),av_dV_dAlpha_.end(),0);
    std::fill(av_dV_dAlpha_prod_.begin(),av_dV_dAlpha_prod_.end(),0);
    std::fill(av_d2V_dAlpha2_.begin(),av_d2V_dAlpha2_.end(),0);
  }
}

void VesDeltaF::update_tg_and_rct() {
//calculate target averages
  double logZ0=log_norm_[0];
  for(unsigned i=0; i<alpha_size_; i++) {
    logZ0=logAddExp(logZ0,log_norm_[i+1]+log_alpha_[i]);
  }
  double Z_tg=0.0;
  double targetScale=logZeroWeight();
  std::vector<double> prob(grid_p_.size()), scales(grid_p_.size()), weighted;
  std::fill(tg_dV_dAlpha_.begin(),tg_dV_dAlpha_.end(),0);
  std::fill(tg_d2V_dAlpha2_.begin(),tg_d2V_dAlpha2_.end(),0);
  for(Grid::index_t t=rank_; t<grid_p_[0]->getSize(); t+=NumParallel_) {
    //TODO can we recycle some code?
    for(unsigned n=0; n<grid_p_.size(); n++) {
      if(node_log_prob_[n].empty()) {
        prob[n]=grid_p_[n]->getValue(t);
        scales[n]=log_grid_scale_[n];
      } else {
        scales[n]=node_log_prob_[n][t];
        prob[n]=std::isinf(scales[n]) && scales[n]<0.0 ? 0.0 : 1.0;
      }
    }
    double shift;
    const double tot_prob=mixtureWeights(prob,scales,log_alpha_,weighted,shift);
    if(tot_prob==0.0) {
      continue;
    }
    std::vector<double> dV_dAlpha(alpha_size_);
    std::vector<double> d2V_dAlpha2(sym_alpha_size_);
    for(unsigned i=0; i<alpha_size_; i++) {
      dV_dAlpha[i]=-(1-inv_gamma_)/tot_prob*weighted[i+1];
    }
    for(unsigned i=0; i<alpha_size_; i++) {
      d2V_dAlpha2[get_index(i,i)]=-beta_*dV_dAlpha[i];
      for(unsigned j=i; j<alpha_size_; j++) {
        d2V_dAlpha2[get_index(i,j)]-=beta_/(1-inv_gamma_)*dV_dAlpha[i]*dV_dAlpha[j];
      }
    }
    const double logTarget=inv_gamma_==0.0 ? 0.0 : inv_gamma_*(shift+std::log(tot_prob));
    if(logTarget>targetScale) {
      const double rescale=logWeightRescaleFactor(targetScale,logTarget);
      Z_tg*=rescale;
      for(double& value : tg_dV_dAlpha_) {
        value*=rescale;
      }
      for(double& value : tg_d2V_dAlpha2_) {
        value*=rescale;
      }
      targetScale=logTarget;
    }
    const double unnorm_tg_p=std::exp(logTarget-targetScale);
    Z_tg+=unnorm_tg_p;
    for(unsigned i=0; i<alpha_size_; i++) {
      tg_dV_dAlpha_[i]+=unnorm_tg_p*dV_dAlpha[i];
    }
    for(unsigned ij=0; ij<sym_alpha_size_; ij++) {
      tg_d2V_dAlpha2_[ij]+=unnorm_tg_p*d2V_dAlpha2[ij];
    }
  }
  if(NumParallel_>1) {
    double globalScale=targetScale;
    comm.Max(globalScale);
    const double rescale=Z_tg==0.0 ? 0.0 : logWeightRescaleFactor(targetScale,globalScale);
    Z_tg*=rescale;
    for(double& value : tg_dV_dAlpha_) {
      value*=rescale;
    }
    for(double& value : tg_d2V_dAlpha2_) {
      value*=rescale;
    }
    targetScale=globalScale;
    comm.Sum(Z_tg);
    comm.Sum(tg_dV_dAlpha_);
    comm.Sum(tg_d2V_dAlpha2_);
  }
  if(!(Z_tg>0.0)) {
    error("the VES_DELTA_F basin grids have no target support");
  }
  for(unsigned i=0; i<alpha_size_; i++) {
    tg_dV_dAlpha_[i]/=Z_tg;
  }
  for(unsigned ij=0; ij<sym_alpha_size_; ij++) {
    tg_d2V_dAlpha2_[ij]/=Z_tg;
  }
  getPntrToComponent("rct")->set((logZ0-targetScale-std::log(Z_tg))/beta_);
}

void VesDeltaF::update_alpha() {
//combining the averages of multiple walkers
  if(NumWalkers_>1) {
    if(comm.Get_rank()==0) { //sum only once: in the first rank of each walker
      multi_sim_comm.Sum(av_dV_dAlpha_);
      multi_sim_comm.Sum(av_dV_dAlpha_prod_);
      multi_sim_comm.Sum(av_d2V_dAlpha2_);
      for(unsigned i=0; i<alpha_size_; i++) {
        av_dV_dAlpha_[i]/=NumWalkers_;
      }
      for(unsigned ij=0; ij<sym_alpha_size_; ij++) {
        av_dV_dAlpha_prod_[ij]/=NumWalkers_;
        av_d2V_dAlpha2_[ij]/=NumWalkers_;
      }
    }
    if(comm.Get_size()>1) { //if there are more ranks for each walker, everybody has to know
      comm.Bcast(av_dV_dAlpha_,0);
      comm.Bcast(av_dV_dAlpha_prod_,0);
      comm.Bcast(av_d2V_dAlpha2_,0);
    }
  }
  //set work and reset it
  getPntrToComponent("avwork")->set(work_);
  work_=0;

//build the gradient and the Hessian of the functional
  std::vector<double> grad_omega(alpha_size_);
  std::vector<double> hess_omega(sym_alpha_size_);
  for(unsigned i=0; i<alpha_size_; i++) {
    grad_omega[i]=tg_dV_dAlpha_[i]-av_dV_dAlpha_[i];
    for(unsigned j=i; j<alpha_size_; j++) {
      const unsigned ij=get_index(i,j);
      hess_omega[ij]=beta_*(av_dV_dAlpha_prod_[ij]-av_dV_dAlpha_[i]*av_dV_dAlpha_[j])+tg_d2V_dAlpha2_[ij]-av_d2V_dAlpha2_[ij];
    }
  }
//calculate the increment and update alpha
  mean_counter_++;
  long long unsigned mean_weight=mean_counter_;
  if(mean_weight_tau_>0 && mean_weight_tau_<mean_counter_) {
    mean_weight=mean_weight_tau_;
  }
  std::vector<double> damping(alpha_size_);
  for(unsigned i=0; i<alpha_size_; i++) {
    double increment_i=grad_omega[i];
    for(unsigned j=0; j<alpha_size_; j++) {
      increment_i+=hess_omega[get_index(i,j)]*(inst_alpha_[j]-mean_alpha_[j]);
    }
    if(!damping_off_) {
      past_increment2_[i]+=increment_i*increment_i;
    }
    damping[i]=std::sqrt(past_increment2_[i]);
    prev_log_alpha_[i]=-beta_*mean_alpha_[i];
    if(damping[i]>0.0) {
      inst_alpha_[i]-=minimization_step_*(increment_i/damping[i]);
    }
    mean_alpha_[i]+=(inst_alpha_[i]-mean_alpha_[i])/mean_weight;
    log_alpha_[i]=-beta_*mean_alpha_[i];
  }

//update the Alpha file
  if(mean_counter_%print_stride_==0) {
    alphaOfile_.printField("time",getTime());
    for(unsigned i=0; i<alpha_size_; i++) {
      const std::string index(std::to_string(i+1));
      alphaOfile_.printField("alpha_"+index,mean_alpha_[i]);
      alphaOfile_.printField("auxiliary_"+index,inst_alpha_[i]);
      alphaOfile_.printField("damping_"+index,damping[i]);
    }
    alphaOfile_.printField();
  }
}

//mapping of a [alpha_size_]x[alpha_size_] symmetric matrix into a vector of size sym_alpha_size_, useful for the communicator
inline unsigned VesDeltaF::get_index(const unsigned i, const unsigned j) const {
  if(i<=j) {
    return j+i*(alpha_size_-1)-i*(i-1)/2;
  } else {
    return get_index(j,i);
  }
}

}
}
