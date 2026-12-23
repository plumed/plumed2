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
#include "bias/Bias.h"
#include "core/PlumedMain.h"
#include "core/Checkpointing.h"
#include "core/ActionRegister.h"
#include "core/ActionSet.h"
#include "tools/Communicator.h"
#include "tools/File.h"
#include "tools/OpenMP.h"

#include "ExpansionCVs.h"

#include <set>

namespace PLMD {
namespace opes {

//+PLUMEDOC BIAS OPES_EXPANDED
/*
On-the-fly probability enhanced sampling with expanded ensembles for the target distribution.

This method is similar to the [OPES method](module_opes.md) with expanded ensembles target distribution (replica-exchange-like) that is discussed in the paper cited below.

An expanded ensemble is obtained by summing a set of ensembles at slightly different termodynamic conditions, or with slightly different Hamiltonians.
Such ensembles can be sampled via methods like replica exchange, or this [OPES_EXPANDED](OPES_EXPANDED.md) bias action.
A typical example is a multicanonical simulation, in which a whole range of temperatures is sampled instead of a single one.

In oreder to define an expanded target ensemble we use the EXPANSION_CV (ECVs) that are discussed on the [module page](module_opes.md), $\Delta u_\lambda(\mathbf{x})$.
The bias at step $n$ is

$$
  V_n(\mathbf{x})=-\frac{1}{\beta}\log \left(\frac{1}{N_{\{\lambda\}}}\sum_\lambda e^{-\Delta u_\lambda(\mathbf{x})+\beta\Delta F_n(\lambda)}\right)\, .
$$

See the paper cited below for more details on the method.

Notice that the estimates in the DELTAFS file are expressed in energy units, and should be multiplied by $\beta$ to be dimensionless as in the paper cited below.
The DELTAFS file also contains an estimate of $c(t)=\frac{1}{\beta} \log \langle e^{\beta V}\rangle$.
Similarly to [OPES_METAD](OPES_METAD.md), it is printed only for reference, since $c(t)$ reaches a fixed value as the bias converges, and should NOT be used for reweighting.
Its value is also needed for restarting a simulation.

You can store the instantaneous $\Delta F_n(\lambda)$ estimates also in a more readable format using STATE_WFILE and STATE_WSTRIDE.
Restart can be done either from a DELTAFS file or from a STATE_RFILE, it is equivalent.
To continue a simulation with a static bias, for example once the $\Delta F(\lambda)$ estimates have converged, restart and add UPDATE_UNTIL=0.
The $\Delta F(\lambda)$ estimates are then no longer updated, and the bias remains the one read at restart.

Contrary to [OPES_METAD](OPES_METAD.md), OPES_EXPANDED does not use kernel density estimation.

## Examples

```plumed
# simulate multiple temperatures, as in parallel tempering
ene: ENERGY
ecv: ECV_MULTITHERMAL ARG=ene TEMP_MAX=1000
opes: OPES_EXPANDED ARG=ecv.* PACE=500
PRINT FILE=COLVAR STRIDE=500 ARG=ene,opes.bias
```

You can easily combine multiple ECVs.
The OPES_EXPANDED bias will create a multidimensional target grid to sample all the combinations.

```plumed
# simulate multiple temperatures while biasing a CV
ene: ENERGY
dst: DISTANCE ATOMS=1,2

ecv1: ECV_MULTITHERMAL ARG=ene TEMP_SET_ALL=200,300,500,1000
ecv2: ECV_UMBRELLAS_LINE ARG=dst CV_MIN=1.2 CV_MAX=4.3 SIGMA=0.5
opes: OPES_EXPANDED ARG=ecv1.*,ecv2.* PACE=500 OBSERVATION_STEPS=1

PRINT FILE=COLVAR STRIDE=500 ARG=ene,dst,opes.bias
```

If an ECV is based on more than one CV you must provide all the output component, in the proper order.
You can use the regular expressions discussed [here](specifying_arguments.md) for that, like in the following example.

```plumed
# simulate multiple temperatures and pressures while biasing a two-CVs linear path
ene: ENERGY
vol: VOLUME
ecv_mtp: ECV_MULTITHERMAL_MULTIBARIC ...
  ARG=ene,vol
  TEMP=300
  TEMP_MIN=200
  TEMP_MAX=800
  PRESSURE=0.06022140857*1000 #1 kbar
  PRESSURE_MIN=0
  PRESSURE_MAX=0.06022140857*2000 #2 kbar
...

cv1: DISTANCE ATOMS=1,2
cv2: DISTANCE ATOMS=3,4
ecv_umb: ECV_UMBRELLAS_LINE ARG=cv1,cv2 TEMP=300 CV_MIN=0.1,0.1 CV_MAX=1.5,1.5 SIGMA=0.2 BARRIER=70

opes: OPES_EXPANDED ARG=(ecv_.*) PACE=500 WALKERS_MPI PRINT_STRIDE=1000

PRINT FILE=COLVAR STRIDE=500 ARG=ene,vol,cv1,cv2,opes.bias
```

*/
//+ENDPLUMEDOC

class OPESexpanded : public bias::Bias {

private:
  bool isFirstStep_;
  unsigned NumOMP_;
  unsigned NumParallel_;
  unsigned rank_;
  unsigned NumWalkers_;
  unsigned walker_rank_;
  unsigned long long counter_;
  std::size_t ncv_;

  std::vector<const double *> ECVs_;
  std::vector<const double *> derECVs_;
  std::vector<opes::ExpansionCVs*> pntrToECVsClass_;
  std::vector< std::vector<unsigned> > index_k_;
// A note on indexes usage:
//  j -> underlying CVs
//  i -> DeltaFs
//  k -> single ECVs, which might not be trivially numbered
//  l -> groups of ECVs, pntrToECVsClass
//  h -> subgroups of ECVs, arguments in ECVsClass
//  w -> walkers

  double kbt_;
  unsigned stride_;
  unsigned deltaF_size_; //different from deltaF_.size() if NumParallel_>1
  std::vector<double> deltaF_;
  std::vector<double> diff_;
  double rct_;

  std::vector<double> all_deltaF_;
  std::vector<int> all_size_;
  std::vector<int> disp_;

  unsigned obs_steps_;
  std::vector<double> obs_cvs_;

  bool calc_work_;
  double work_;

  unsigned print_stride_;
  OFile deltaFsOfile_;
  std::vector<std::string> deltaF_name_;

  OFile stateOfile_;
  int wStateStride_;
  bool storeOldStates_;

  void init_pntrToECVsClass();
  void init_linkECVs();
  void init_fromObs();

  void printDeltaF();
  void dumpStateToFile();
  void updateDeltaF(double);
  double getExpansion(const unsigned) const;

public:
  explicit OPESexpanded(const ActionOptions&);
  void calculate() override;
  void update() override;
  static void registerKeywords(Keywords& keys);
/// Internal state not stored in the checkpoint yet (see CHECKPOINT): the restart is file-based
  bool hasCheckpointState() const override {
    return true;
  }
};

PLUMED_REGISTER_ACTION(OPESexpanded,"OPES_EXPANDED")

void OPESexpanded::registerKeywords(Keywords& keys) {
  Bias::registerKeywords(keys);
  keys.addInputKeyword("compulsory","ARG","scalar","the label of the ECVs that define the expansion. You can use an * to make sure all the output components of the ECVs are used, as in the examples above");
  keys.add("compulsory","PACE","how often the bias is updated");
  keys.add("compulsory","OBSERVATION_STEPS","100","number of unbiased initial PACE steps to collect statistics for initialization");
//DeltaFs and state files
  keys.add("compulsory","FILE","DELTAFS","a file with the estimate of the relative Delta F for each component of the target and of the global c(t)");
  keys.add("compulsory","PRINT_STRIDE","100","stride for printing to DELTAFS file, in units of PACE");
  keys.add("optional","FMT","specify format for DELTAFS file");
  keys.add("optional","STATE_RFILE","read from this file the Delta F estimates and all the info needed to RESTART the simulation");
  keys.add("optional","STATE_WFILE","write to this file the Delta F estimates and all the info needed to RESTART the simulation");
  keys.add("optional","STATE_WSTRIDE","number of MD steps between writing the STATE_WFILE. Default is only on CPT events (but not all MD codes set them)");
  keys.addFlag("STORE_STATES",false,"append to STATE_WFILE instead of overwriting it each time");
//miscellaneous
  keys.addFlag("CALC_WORK",false,"calculate the total accumulated work done by the bias since last restart");
  keys.addFlag("WALKERS_MPI",false,"switch on MPI version of multiple walkers");
  keys.addFlag("SERIAL",false,"perform calculations in serial");
  keys.use("RESTART");
  keys.use("UPDATE_FROM");
  keys.use("UPDATE_UNTIL");

//output components
  keys.addOutputComponent("work","CALC_WORK","scalar","total accumulated work done by the bias");
  keys.addDOI("10.1103/PhysRevX.10.041034");
}

OPESexpanded::OPESexpanded(const ActionOptions&ao)
  : PLUMED_BIAS_INIT(ao)
  , isFirstStep_(true)
  , counter_(0)
  , ncv_(getNumberOfArguments())
  , deltaF_size_(0)
  , rct_(0)
  , work_(0) {
//set pace
  long long pace=0;
  parse("PACE",pace);
  plumed_massert(pace>0 && static_cast<unsigned long long>(pace)<=std::numeric_limits<unsigned>::max(),
                 "PACE must be greater than zero and no larger than "+std::to_string(std::numeric_limits<unsigned>::max()));
  stride_=static_cast<unsigned>(pace);
  parse("OBSERVATION_STEPS",obs_steps_);
  plumed_massert(obs_steps_!=0,"minimum is OBSERVATION_STEPS=1");
  obs_cvs_.resize(obs_steps_*ncv_);

//deltaFs file
  std::string deltaFsFileName;
  parse("FILE",deltaFsFileName);
  parse("PRINT_STRIDE",print_stride_);
  plumed_massert(print_stride_>0,"PRINT_STRIDE must be greater than zero");
  std::string fmt;
  parse("FMT",fmt);
//output checkpoint of current state
  std::string restartFileName;
  parse("STATE_RFILE",restartFileName);
  std::string stateFileName;
  parse("STATE_WFILE",stateFileName);
  wStateStride_=0;
  parse("STATE_WSTRIDE",wStateStride_);
  storeOldStates_=false;
  parseFlag("STORE_STATES",storeOldStates_);
  if(wStateStride_!=0 || storeOldStates_) {
    plumed_massert(stateFileName.length()>0,"filename for storing simulation status not specified, use STATE_WFILE");
  }
  if(wStateStride_>0) {
    plumed_massert(wStateStride_>=(int)stride_,"STATE_WSTRIDE is in units of MD steps, thus should be a multiple of PACE");
  }
  if(stateFileName.length()>0 && wStateStride_==0) {
    wStateStride_=-1;  //will print only on CPT events (checkpoints set by some MD engines, like gromacs)
  }

//work flag
  parseFlag("CALC_WORK",calc_work_);
  if(!calc_work_) {
    plumed.workNotComputedBy(*this,"use CALC_WORK");
  }

//multiple walkers //external MW for cp2k not supported, but anyway cp2k cannot put bias on energy!
  bool walkers_mpi=false;
  parseFlag("WALKERS_MPI",walkers_mpi);
  if(walkers_mpi) {
    //If this Action is not compiled with MPI the user is informed and we exit gracefully
    plumed_massert(Communicator::plumedHasMPI(),"Invalid walkers configuration: WALKERS_MPI flag requires MPI compilation");
    plumed_massert(Communicator::initialized(),"Invalid walkers configuration: WALKERS_MPI needs the communicator correctly initialized.");

    NumWalkers_=getNumberOfReplicas();
    walker_rank_=getReplicaIndex();
  } else {
    NumWalkers_=1;
    walker_rank_=0;
  }

//parallelization stuff
  NumOMP_=OpenMP::getNumThreads();
  NumParallel_=comm.Get_size();
  rank_=comm.Get_rank();
  bool serial=false;
  parseFlag("SERIAL",serial);
  if(serial) {
    NumOMP_=1;
    NumParallel_=1;
    rank_=0;
  }

  checkRead();

//check ECVs and link them
  init_pntrToECVsClass();
//set kbt_
  kbt_=pntrToECVsClass_[0]->getKbT();
  for(unsigned l=0; l<pntrToECVsClass_.size(); l++) {
    plumed_massert(std::abs(kbt_-pntrToECVsClass_[l]->getKbT())<1e-4,"must set same TEMP for each ECV");
  }

//restart if needed
  if(getRestart()) {
    bool stateRestart=true;
    if(restartFileName.length()==0) {
      stateRestart=false;
      restartFileName=deltaFsFileName;
    }
    // At a restart from a step given by the MD engine the DELTAFS file is trimmed at that step before
    // being read (see RESTART); the line of that step is kept with STATE_RFILE, since the STATE file
    // written at the checkpoint of the MD engine includes that step
    if(plumed.checkpointing.trimsAtRestart() && !getNoTrim()) {
      if(comm.Get_rank()==0 && (NumWalkers_==1 || getReplicaIndex()==0)) {
        plumed.checkpointing.trimAtRestart(NumWalkers_>1 ? deltaFsFileName : FileBase::appendSuffix(deltaFsFileName,plumed.getSuffix()),stateRestart);
      }
      comm.Barrier();
      if(walkers_mpi) {
        if(comm.Get_rank()==0) {
          multi_sim_comm.Barrier();
        }
        comm.Barrier();
      }
    }
    IFile ifile;
    ifile.link(*this);
    if(ifile.FileExist(restartFileName)) {
      log.printf("  RESTART - make sure all ECVs used are the same as before\n");
      log.printf("    restarting from: %s\n",restartFileName.c_str());
      ifile.open(restartFileName);
      if(stateRestart) { //get all info
        log.printf("    it should be a STATE file (not a DELTAFS file)\n");
        double time; //not used
        ifile.scanField("time",time);
        ifile.scanField("counter",counter_);
        ifile.scanField("rct",rct_);
        std::string tmp_lambda;
        while(ifile.scanField(getPntrToArgument(0)->getName(),tmp_lambda)) {
          std::string subs="DeltaF_"+tmp_lambda;
          for(unsigned jj=1; jj<ncv_; jj++) {
            tmp_lambda.clear();
            ifile.scanField(getPntrToArgument(jj)->getName(),tmp_lambda);
            subs+="_"+tmp_lambda;
          }
          deltaF_name_.push_back(subs);
          double tmp_deltaF;
          ifile.scanField("DeltaF",tmp_deltaF);
          deltaF_.push_back(tmp_deltaF);
          ifile.scanField();
          tmp_lambda.clear();
        }
        plumed_massert(deltaF_name_.size()>0,"RESTART - no DeltaF values found in '"+restartFileName+"'");
        log.printf("  successfully read %lu DeltaF values\n",deltaF_name_.size());
        if(NumParallel_>1) {
          all_deltaF_=deltaF_;
        }
      } else { //get just deltaFs names
        ifile.scanFieldList(deltaF_name_);
        plumed_massert(deltaF_name_.size()>=4,"RESTART - fewer than expected FIELDS found in '"+deltaFsFileName+"' file");
        plumed_massert(deltaF_name_[deltaF_name_.size()-1]=="print_stride","RESTART - could not find expected FIELDS in '"+deltaFsFileName+"' file");
        plumed_massert(deltaF_name_[0]=="time","RESTART - could not find expected FIELDS in '"+deltaFsFileName+"' file");
        plumed_massert(deltaF_name_[1]=="rct","RESTART - could not find expected FIELDS in '"+deltaFsFileName+"' file");
        deltaF_name_.pop_back();
        deltaF_name_.erase(deltaF_name_.begin(),deltaF_name_.begin()+2);
        std::size_t pos=5; //each name starts with "DeltaF"
        for(unsigned j=0; j<ncv_; j++) {
          pos=deltaF_name_[0].find("_",pos+1);  //checking only first one, hopefully is enough
        }
        plumed_massert(pos<deltaF_name_[0].length(),"RESTART - fewer '_' than expected in DeltaF fields: did you remove any CV?");
        pos=deltaF_name_[0].find("_",pos+1);
        plumed_massert(pos>deltaF_name_[0].length(),"RESTART - more '_' than expected in DeltaF fields: did you add new CV?");
        const std::set<std::string> unique_names(deltaF_name_.begin(),deltaF_name_.end());
        plumed_massert(unique_names.size()==deltaF_name_.size(),"RESTART - some DeltaF fields in '"+deltaFsFileName+"' have the same name, thus cannot be distinguished. Use STATE_RFILE instead");
      }
      //get lambdas, init ECVs and Link them
      deltaF_size_=deltaF_name_.size();
      auto getLambdaName=[](const std::string& name,const unsigned start,const unsigned dim) {
        std::size_t pos_start=5; //each name starts with "DeltaF"
        for(unsigned j=0; j<=start; j++) {
          pos_start=name.find("_",pos_start+1);
        }
        std::size_t pos_end=pos_start;
        for(unsigned j=0; j<dim; j++) {
          pos_end=name.find("_",pos_end+1);
        }
        pos_start++; //do not include heading "_"
        return name.substr(pos_start,pos_end-pos_start);
      };
      unsigned index_j=ncv_;
      unsigned sizeSkip=1;
      for(int l=pntrToECVsClass_.size()-1; l>=0; l--) {
        const unsigned dim_l=pntrToECVsClass_[l]->getNumberOfArguments();
        index_j-=dim_l;
        std::vector<std::string> lambdas_l(1);
        lambdas_l[0]=getLambdaName(deltaF_name_[0],index_j,dim_l);
        for(unsigned i=sizeSkip; i<deltaF_size_; i+=sizeSkip) {
          std::string tmp_lambda=getLambdaName(deltaF_name_[i],index_j,dim_l);
          if(tmp_lambda==lambdas_l[0]) {
            break;
          }
          lambdas_l.push_back(tmp_lambda);
        }
        pntrToECVsClass_[l]->initECVs_restart(lambdas_l);
        sizeSkip*=lambdas_l.size();
      }
      plumed_massert(sizeSkip==deltaF_size_,"RESTART - this should not happen");
      init_linkECVs(); //link ECVs and initializes index_k_
      log.printf(" ->%4u DeltaFs in total\n",deltaF_size_);
      obs_steps_=0; //avoid initializing again
      if(stateRestart) {
        if(NumParallel_>1) {
          const unsigned start=(deltaF_size_/NumParallel_)*rank_+std::min(rank_,deltaF_size_%NumParallel_);
          unsigned iter=0;
          for(unsigned i=start; i<start+deltaF_.size(); i++) {
            deltaF_[iter++]=all_deltaF_[i];
          }
        }
      } else { //read each step
        counter_=1;
        unsigned count_lines=0;
        ifile.allowIgnoredFields(); //this allows for multiple restart, but without checking for consistency between them!
        double time;
        while(ifile.scanField("time",time)) { //only number of lines and last line is important
          unsigned restart_stride;
          ifile.scanField("print_stride",restart_stride);
          ifile.scanField("rct",rct_);
          if(NumParallel_==1) {
            for(unsigned i=0; i<deltaF_size_; i++) {
              ifile.scanField(deltaF_name_[i],deltaF_[i]);
            }
          } else {
            const unsigned start=(deltaF_size_/NumParallel_)*rank_+std::min(rank_,deltaF_size_%NumParallel_);
            unsigned iter=0;
            for(unsigned i=start; i<start+deltaF_.size(); i++) {
              ifile.scanField(deltaF_name_[i],deltaF_[iter++]);
            }
          }
          ifile.scanField();
          if(count_lines>0) {
            counter_+=restart_stride;
          }
          count_lines++;
        }
        counter_*=NumWalkers_;
        log.printf("  successfully read %u lines, up to t=%g\n",count_lines,time);
      }
      ifile.reset(false);
      ifile.close();
    } else { //same behaviour as METAD
      plumed_merror("RESTART requested, but file '"+restartFileName+"' was not found!\n  Set RESTART=NO or provide a restart file");
    }
    if(NumWalkers_>1) { //make sure that all walkers are doing the same thing
      // Preserve the full counter on platforms with 32-bit unsigned long too.
      // The MPI provider need only support unsigned long, not unsigned long long.
      const std::vector<unsigned long> counter_words= {static_cast<unsigned long>(counter_&0xffffffffULL),
                                                       static_cast<unsigned long>(counter_>>32)
                                                      };
      std::vector<unsigned long> all_counter(2*NumWalkers_);
      if(comm.Get_rank()==0) {
        multi_sim_comm.Allgather(counter_words,all_counter);
      }
      comm.Bcast(all_counter,0);
      bool same_number_of_steps=true;
      for(unsigned w=1; w<NumWalkers_; w++)
        if(all_counter[0]!=all_counter[2*w] || all_counter[1]!=all_counter[2*w+1]) {
          same_number_of_steps=false;
        }
      plumed_massert(same_number_of_steps,"RESTART - not all walkers are reading the same file!");
    }
  } else if(restartFileName.length()>0) {
    log.printf(" +++ WARNING +++ the provided STATE_RFILE will be ignored, since RESTART was not requested\n");
  }

//sync all walkers to avoid opening files before reding is over (see also METAD)
  comm.Barrier();
  if(comm.Get_rank()==0 && walkers_mpi) {
    multi_sim_comm.Barrier();
  }

//setup DeltaFs file
  deltaFsOfile_.link(*this);
  if(NumWalkers_>1) {
    if(walker_rank_>0) {
      deltaFsFileName="/dev/null";  //only first walker writes on file
    }
    deltaFsOfile_.enforceSuffix("");
  }
  deltaFsOfile_.open(deltaFsFileName);
  if(fmt.length()>0) {
    deltaFsOfile_.fmtField(" "+fmt);
  }
  deltaFsOfile_.setHeavyFlush(); //do I need it?
  deltaFsOfile_.addConstantField("print_stride");
  deltaFsOfile_.printField("print_stride",print_stride_);

//open file for storing state
  if(wStateStride_!=0) {
    stateOfile_.link(*this);
    if(NumWalkers_>1) {
      if(walker_rank_>0) {
        stateFileName="/dev/null";  //only first walker writes on file
      }
      stateOfile_.enforceSuffix("");
    }
    stateOfile_.open(stateFileName);
    if(fmt.length()>0) {
      stateOfile_.fmtField(" "+fmt);
    }
  }

//add output components
  if(calc_work_) {
    addComponent("work");
    componentIsNotPeriodic("work");
  }

//printing some info
  log.printf("  updating the bias with PACE = %u\n",stride_);
  log.printf("  initial unbiased OBSERVATION_STEPS = %u (in units of PACE)\n",obs_steps_);
  if(wStateStride_>0) {
    log.printf("  state checkpoints are written on file %s every %d MD steps\n",stateFileName.c_str(),wStateStride_);
  }
  if(wStateStride_==-1) {
    log.printf("  state checkpoints are written on file '%s' only on CPT events (or never if MD code does define them!)\n",stateFileName.c_str());
  }
  if(walkers_mpi) {
    log.printf(" -- WALKERS_MPI: if multiple replicas are present, they will share the same bias via MPI\n");
  }
  if(NumWalkers_>1) {
    log.printf("  using multiple walkers\n");
    log.printf("    number of walkers: %u\n",NumWalkers_);
    log.printf("    walker rank: %u\n",walker_rank_);
  }
  int mw_warning=0;
  if(!walkers_mpi && comm.Get_rank()==0 && multi_sim_comm.Get_size()>(int)NumWalkers_) {
    mw_warning=1;
  }
  comm.Bcast(mw_warning,0);
  if(mw_warning) { //log.printf messes up with comm, so never use it without Bcast!
    log.printf(" +++ WARNING +++ multiple replicas will NOT communicate unless the flag WALKERS_MPI is used\n");
  }
  if(NumParallel_>1) {
    log.printf("  using multiple MPI processes per simulation: %u\n",NumParallel_);
  }
  if(NumOMP_>1) {
    log.printf("  using multiple OpenMP threads per simulation: %u\n",NumOMP_);
  }
  if(serial) {
    log.printf(" -- SERIAL: no loop parallelization, despite %d MPI processes and %u OpenMP threads available\n",comm.Get_size(),OpenMP::getNumThreads());
  }
  log.printf("  Bibliography: ");
  log<<plumed.cite("M. Invernizzi, P.M. Piaggi, and M. Parrinello, Phys. Rev. X 10, 041034 (2020)");
  log.printf("\n");
}

void OPESexpanded::calculate() {
  if(deltaF_size_==0) { //no bias before initialization
    return;
  }

//get diffMax, to avoid over/underflow
  double diffMax=-std::numeric_limits<double>::max();
  OpenMPLock maxDiffLock;
  OpenMP::parallel(NumOMP_,[&]() {
    double omp_diffMax=-std::numeric_limits<double>::max();
    #pragma omp for
    for(unsigned i=0; i<deltaF_.size(); i++) {
      diff_[i]=(-getExpansion(i)+deltaF_[i]/kbt_);
      if(diff_[i]>omp_diffMax) {
        omp_diffMax=diff_[i];
      }
    }
    {
      std::lock_guard<OpenMPLock> lock(maxDiffLock);
      diffMax=std::max(diffMax,omp_diffMax);
    }
  });
  if(NumParallel_>1) {
    comm.Max(diffMax);
  }

//calculate the bias and the forces
  double sum=0;
  std::vector<double> der_sum_cv(ncv_,0);
  if(NumOMP_==1) {
    for(unsigned i=0; i<deltaF_.size(); i++) {
      double add_i=std::exp(diff_[i]-diffMax);
      sum+=add_i;
      //set derivatives
      for(unsigned j=0; j<ncv_; j++) {
        der_sum_cv[j]-=derECVs_[j][index_k_[i][j]]*add_i;
      }
    }
  } else {
    //the threads are summed in thread order, so that the result does not change from run to run
    std::vector<double> thread_sum(NumOMP_,0);
    std::vector<std::vector<double>> thread_der_sum_cv(NumOMP_);
    #pragma omp parallel num_threads(NumOMP_)
    {
      std::vector<double>& omp_der_sum_cv=thread_der_sum_cv[OpenMP::getThreadNum()];
      omp_der_sum_cv.assign(ncv_,0);
      double omp_sum=0;
      #pragma omp for schedule(static) nowait
      for(unsigned i=0; i<deltaF_.size(); i++) {
        double add_i=std::exp(diff_[i]-diffMax);
        omp_sum+=add_i;
        //set derivatives
        for(unsigned j=0; j<ncv_; j++) {
          omp_der_sum_cv[j]-=derECVs_[j][index_k_[i][j]]*add_i;
        }
      }
      thread_sum[OpenMP::getThreadNum()]=omp_sum;
    }
    for(unsigned t=0; t<NumOMP_; t++) {
      sum+=thread_sum[t];
      for(unsigned j=0; j<thread_der_sum_cv[t].size(); j++) {
        der_sum_cv[j]+=thread_der_sum_cv[t][j];
      }
    }
  }
  if(NumParallel_>1) {
    //each MPI process has part of the full deltaF_ vector, so must Sum
    comm.Sum(sum);
    comm.Sum(der_sum_cv);
  }

//set bias and forces
  const double bias=-kbt_*(diffMax+std::log(sum/deltaF_size_));
  setBias(bias);
  for(unsigned j=0; j<ncv_; j++) {
    setOutputForce(j,kbt_*der_sum_cv[j]/sum);
  }
}

void OPESexpanded::update() {
  if(isFirstStep_) { //skip very first step, as in METAD
    isFirstStep_=false;
    if(obs_steps_!=1) { //if obs_steps_==1 go on with initialization
      return;
    }
  }
  if(getStep()%stride_==0) {
    if(obs_steps_>0) {
      for(unsigned j=0; j<ncv_; j++) {
        obs_cvs_[counter_*ncv_+j]=getArgument(j);
      }
      counter_++;
      if(counter_==obs_steps_) {
        log.printf("\nAction %s\n",getName().c_str());
        init_fromObs();
        log.printf("Finished initialization\n\n");
        counter_=NumWalkers_; //all preliminary observations count 1
        obs_steps_=0; //no more observation
      }
      return;
    }

    //update averages
    const double current_bias=getOutputQuantity(0); //the first value is always the bias
    if(NumWalkers_==1) {
      updateDeltaF(current_bias);
    } else {
      std::vector<double> cvs(ncv_);
      for(unsigned j=0; j<ncv_; j++) {
        cvs[j]=getArgument(j);
      }
      std::vector<double> all_bias(NumWalkers_);
      std::vector<double> all_cvs(NumWalkers_*ncv_);
      if(comm.Get_rank()==0) {
        multi_sim_comm.Allgather(current_bias,all_bias);
        multi_sim_comm.Allgather(cvs,all_cvs);
      }
      comm.Bcast(all_bias,0);
      comm.Bcast(all_cvs,0);
      for(unsigned w=0; w<NumWalkers_; w++) {
        //calculate ECVs
        unsigned index_wj=w*ncv_;
        for(unsigned k=0; k<pntrToECVsClass_.size(); k++) {
          pntrToECVsClass_[k]->calculateECVs(&all_cvs[index_wj]);
          index_wj+=pntrToECVsClass_[k]->getNumberOfArguments();
        }
        updateDeltaF(all_bias[w]);
      }
      if(calc_work_) { //the ECVs must be those of this walker
        unsigned index_j=0;
        for(unsigned k=0; k<pntrToECVsClass_.size(); k++) {
          pntrToECVsClass_[k]->calculateECVs(&cvs[index_j]);
          index_j+=pntrToECVsClass_[k]->getNumberOfArguments();
        }
      }
    }

    //write DeltaFs to file
    if((counter_/NumWalkers_-1)%print_stride_==0) {
      printDeltaF();
    }

    //calculate work if requested
    if(calc_work_) {
      //some copy and paste from calculate()
      //get diffMax, to avoid over/underflow
      double diffMax=-std::numeric_limits<double>::max();
      OpenMPLock maxDiffLock;
      OpenMP::parallel(NumOMP_,[&]() {
        double omp_diffMax=-std::numeric_limits<double>::max();
        #pragma omp for
        for(unsigned i=0; i<deltaF_.size(); i++) {
          diff_[i]=(-getExpansion(i)+deltaF_[i]/kbt_);
          if(diff_[i]>omp_diffMax) {
            omp_diffMax=diff_[i];
          }
        }
        {
          std::lock_guard<OpenMPLock> lock(maxDiffLock);
          diffMax=std::max(diffMax,omp_diffMax);
        }
      });
      if(NumParallel_>1) {
        comm.Max(diffMax);
      }
      //calculate the bias
      double sum=0;
      OpenMP::parallel(NumOMP_,[&]() {
        double omp_sum=0.0;
        #pragma omp for nowait
        for(unsigned i=0; i<deltaF_.size(); i++) {
          omp_sum+=std::exp(diff_[i]-diffMax);
        }
        #pragma omp atomic
        sum+=omp_sum;
      });
      if(NumParallel_>1) {
        comm.Sum(sum);
      }
      const double new_bias=-kbt_*(diffMax+std::log(sum/deltaF_size_));
      //accumulate work
      work_+=new_bias-current_bias;
      getPntrToComponent("work")->set(work_);
    }
  }

//dump state if requested, but not before initialization
  if(obs_steps_==0 && ((wStateStride_>0 && getStep()%wStateStride_==0) || (wStateStride_==-1 && getCPT()))) {
    dumpStateToFile();
  }
}

void OPESexpanded::init_pntrToECVsClass() {
  std::vector<opes::ExpansionCVs*> all_pntrToECVsClass=plumed.getActionSet().select<opes::ExpansionCVs*>();
  plumed_massert(all_pntrToECVsClass.size()>0,"no Expansion CVs found");
  for(unsigned j=0; j<ncv_; j++) {
    std::string error_notECV("all the ARGs of "+getName()+" must be Expansion Collective Variables (ECV)");
    const unsigned dot_pos=getPntrToArgument(j)->getName().find(".");
    plumed_massert(dot_pos<getPntrToArgument(j)->getName().size(),error_notECV+", thus contain a dot in the name");
    unsigned foundECV_l=all_pntrToECVsClass.size();
    for(unsigned l=0; l<all_pntrToECVsClass.size(); l++) {
      if(getPntrToArgument(j)->getName().substr(0,dot_pos)==all_pntrToECVsClass[l]->getLabel()) {
        foundECV_l=l;
        pntrToECVsClass_.push_back(all_pntrToECVsClass[l]);
        std::string missing_arg="some ECV component is missing from ARG";
        plumed_massert(j+all_pntrToECVsClass[l]->getNumberOfArguments()<=getNumberOfArguments(),missing_arg);
        for(unsigned h=0; h<all_pntrToECVsClass[l]->getNumberOfArguments(); h++) {
          std::string argName=getPntrToArgument(j+h)->getName();
          std::string expectedECVname=all_pntrToECVsClass[l]->getComponentsVector()[h];
          plumed_massert(argName==expectedECVname,missing_arg+", or is in wrong order: given ARG="+argName+" expected ARG="+expectedECVname);
        }
        j+=all_pntrToECVsClass[l]->getNumberOfArguments()-1;
        break;
      }
    }
    plumed_massert(foundECV_l<all_pntrToECVsClass.size(),error_notECV);
  }
  for(unsigned l=0; l<pntrToECVsClass_.size(); l++)
    for(unsigned ll=l+1; ll<pntrToECVsClass_.size(); ll++) {
      plumed_massert(pntrToECVsClass_[l]->getLabel()!=pntrToECVsClass_[ll]->getLabel(),"cannot use same ECV twice");
    }
}

void OPESexpanded::init_linkECVs() {
  //TODO It should be possible to make all of this more straightforward (and probably also faster):
  //     - get rid of index_k_, making it trivial for each ECV
  //     - store the ECVs_ and derECVs_ vectors here as a contiguous vector, and use pointers in the ECV classes
  //     Some caveats:
  //     - ECVmultiThermalBaric has a nontrivial index_k_ to avoid duplicates. use duplicates instead
  //     - can the ECVs be MPI parallel or it's too complicated?
  plumed_massert(deltaF_size_>0,"must set deltaF_size_ before calling init_linkECVs()");
  if(NumParallel_==1) {
    deltaF_.resize(deltaF_size_);
  } else {
    const unsigned extra=(rank_<(deltaF_size_%NumParallel_)?1:0);
    deltaF_.resize(deltaF_size_/NumParallel_+extra);
    //these are used when printing deltaF_ to file
    all_deltaF_.resize(deltaF_size_);
    all_size_.resize(NumParallel_,deltaF_size_/NumParallel_);
    disp_.resize(NumParallel_);
    for(unsigned r=0; r<NumParallel_-1; r++) {
      if(r<deltaF_size_%NumParallel_) {
        all_size_[r]++;
      }
      disp_[r+1]=disp_[r]+all_size_[r];
    }
  }
  diff_.resize(deltaF_.size());
  ECVs_.resize(ncv_);
  derECVs_.resize(ncv_);
  index_k_.resize(deltaF_.size(),std::vector<unsigned>(ncv_));
  unsigned index_j=0;
  unsigned sizeSkip=deltaF_size_;
  for(unsigned l=0; l<pntrToECVsClass_.size(); l++) {
    std::vector< std::vector<unsigned> > l_index_k(pntrToECVsClass_[l]->getIndex_k());
    plumed_massert(deltaF_size_%l_index_k.size()==0,"buggy ECV: mismatch between getTotNumECVs() and getIndex_k().size()");
    plumed_massert(l_index_k[0].size()==pntrToECVsClass_[l]->getNumberOfArguments(),"buggy ECV: mismatch between number of ARG and underlying CVs");
    sizeSkip/=l_index_k.size();
    for(unsigned h=0; h<pntrToECVsClass_[l]->getNumberOfArguments(); h++) {
      ECVs_[index_j+h]=pntrToECVsClass_[l]->getPntrToECVs(h);
      derECVs_[index_j+h]=pntrToECVsClass_[l]->getPntrToDerECVs(h);
      if(NumParallel_==1) {
        for(unsigned i=0; i<deltaF_size_; i++) {
          index_k_[i][index_j+h]=l_index_k[(i/sizeSkip)%l_index_k.size()][h];
        }
      } else {
        const unsigned start=(deltaF_size_/NumParallel_)*rank_+std::min(rank_,deltaF_size_%NumParallel_);
        unsigned iter=0;
        for(unsigned i=start; i<start+deltaF_.size(); i++) {
          index_k_[iter++][index_j+h]=l_index_k[(i/sizeSkip)%l_index_k.size()][h];
        }
      }
    }
    index_j+=pntrToECVsClass_[l]->getNumberOfArguments();
  }
  plumed_massert(sizeSkip==1,"this should not happen!");
}

void OPESexpanded::init_fromObs() { //This could probably be faster and/or require less memory...
//in case of multiple walkers gather all the statistics
  if(NumWalkers_>1) {
    std::vector<double> all_obs_cv(ncv_*obs_steps_*NumWalkers_);
    if(comm.Get_rank()==0) {
      multi_sim_comm.Allgather(obs_cvs_,all_obs_cv);
    }
    comm.Bcast(all_obs_cv,0);
    obs_cvs_=all_obs_cv; //could this lead to memory issues?
    obs_steps_*=NumWalkers_;
  }

//initialize ECVs from observations
  unsigned index_j=0;
  deltaF_size_=1;
  for(unsigned l=0; l<pntrToECVsClass_.size(); l++) {
    pntrToECVsClass_[l]->initECVs_observ(obs_cvs_,ncv_,index_j);
    deltaF_size_*=pntrToECVsClass_[l]->getTotNumECVs(); //ECVs from different exansions will be combined
    index_j+=pntrToECVsClass_[l]->getNumberOfArguments();
  }
  plumed_massert(index_j==getNumberOfArguments(),"mismatch between number of linked CVs and number of ARG");
//link ECVs and initialize index_k_, mapping each deltaF to a single ECVs set
  init_linkECVs();

//initialize deltaF_ from obs
//for the first point, t=0, the ECVs are calculated by initECVs_observ, setting also any initial guess
  for(unsigned i=0; i<deltaF_.size(); i++)
    for(unsigned j=0; j<ncv_; j++) {
      deltaF_[i]+=kbt_*ECVs_[j][index_k_[i][j]];
    }
  for(unsigned t=1; t<obs_steps_; t++) { //starts from t=1
    index_j=0;
    for(unsigned l=0; l<pntrToECVsClass_.size(); l++) {
      pntrToECVsClass_[l]->calculateECVs(&obs_cvs_[t*ncv_+index_j]);
      index_j+=pntrToECVsClass_[l]->getNumberOfArguments();
    }
    for(unsigned i=0; i<deltaF_.size(); i++) {
      const double diff_i=(-getExpansion(i)+deltaF_[i]/kbt_-std::log(t));
      if(diff_i>0) { //save exp from overflow
        deltaF_[i]-=kbt_*(diff_i+std::log1p(std::exp(-diff_i))+std::log1p(-1./(1.+t)));
      } else {
        deltaF_[i]-=kbt_*(std::log1p(std::exp(diff_i))+std::log1p(-1./(1.+t)));
      }
    }
  }
  obs_cvs_.clear();

//set deltaF_name_
  deltaF_name_.resize(deltaF_size_,"DeltaF");
  unsigned sizeSkip=deltaF_size_;
  for(unsigned l=0; l<pntrToECVsClass_.size(); l++) {
    std::vector<std::string> lambdas_l=pntrToECVsClass_[l]->getLambdas();
    plumed_massert(lambdas_l.size()==pntrToECVsClass_[l]->getTotNumECVs(),"buggy ECV: mismatch between getTotNumECVs() and getLambdas().size()");
    sizeSkip/=lambdas_l.size();
    for(unsigned i=0; i<deltaF_size_; i++) {
      deltaF_name_[i]+="_"+lambdas_l[(i/sizeSkip)%lambdas_l.size()];
    }
  }

//print initialization to file
  log.printf(" ->%4u DeltaFs in total\n",deltaF_size_);
  printDeltaF();
}

void OPESexpanded::printDeltaF() {
  deltaFsOfile_.printField("time",getTime());
  deltaFsOfile_.printField("rct",rct_);
  if(NumParallel_==1) {
    for(unsigned i=0; i<deltaF_.size(); i++) {
      deltaFsOfile_.printField(deltaF_name_[i],deltaF_[i]);
    }
  } else {
    comm.Allgatherv(deltaF_,all_deltaF_,&all_size_[0],&disp_[0]); //can we avoid using this big vector?
    for(unsigned i=0; i<deltaF_size_; i++) {
      deltaFsOfile_.printField(deltaF_name_[i],all_deltaF_[i]);
    }
  }
  deltaFsOfile_.printField();
}

void OPESexpanded::dumpStateToFile() {
//only the first walker writes the state, the others would write on /dev/null,
//and their fields would pile up since they never rewind
  if(walker_rank_>0) {
    return;
  }
//rewrite header or rewind file
  if(storeOldStates_) {
    stateOfile_.clearFields();
  } else {
    stateOfile_.rewind();
  }
//define fields
  stateOfile_.addConstantField("time");
  stateOfile_.addConstantField("counter");
  stateOfile_.addConstantField("rct");
//print
  stateOfile_.printField("time",getTime());
  stateOfile_.printField("counter",counter_);
  stateOfile_.printField("rct",rct_);
  if(NumParallel_>1) {
    comm.Allgatherv(deltaF_,all_deltaF_,&all_size_[0],&disp_[0]);  //can we avoid using this big vector?
  }
  for(unsigned i=0; i<deltaF_size_; i++) {
    std::size_t pos_start=7; //skip "DeltaF_"
    for(unsigned j=0; j<ncv_; j++) {
      plumed_dbg_massert(pos_start>6,"not enought _ in deltaF_name_"+std::to_string(i-1)+" string?");
      const std::size_t pos_end=deltaF_name_[i].find("_",pos_start);
      stateOfile_.printField(getPntrToArgument(j)->getName(),"  "+deltaF_name_[i].substr(pos_start,pos_end-pos_start));
      pos_start=pos_end+1;
    }
    if(NumParallel_==1) {
      stateOfile_.printField("DeltaF",deltaF_[i]);
    } else {
      stateOfile_.printField("DeltaF",all_deltaF_[i]);
    }
    stateOfile_.printField();
  }
//make sure file is written even if small
  if(!storeOldStates_) {
    stateOfile_.flush();
  }
}

void OPESexpanded::updateDeltaF(double bias) {
  plumed_dbg_massert(counter_>0,"deltaF_ must be initialized");
  counter_++;
  const double arg=(bias-rct_)/kbt_-std::log(counter_-1.);
  double increment;
  if(arg>0) { //save exp from overflow
    increment=kbt_*(arg+std::log1p(std::exp(-arg)));
  } else {
    increment=kbt_*(std::log1p(std::exp(arg)));
  }
  OpenMP::parallel(NumOMP_,[&]() {
    #pragma omp for
    for(unsigned i=0; i<deltaF_.size(); i++) {
      const double diff_i=(-getExpansion(i)+(bias-rct_+deltaF_[i])/kbt_-std::log(counter_-1.));
      if(diff_i>0) { //save exp from overflow
        deltaF_[i]+=increment-kbt_*(diff_i+std::log1p(std::exp(-diff_i)));
      } else {
        deltaF_[i]+=increment-kbt_*std::log1p(std::exp(diff_i));
      }
    }
  });
  rct_+=increment+kbt_*std::log1p(-1./counter_);
}

double OPESexpanded::getExpansion(unsigned i) const {
  double expansion=0;
  for(unsigned j=0; j<ncv_; j++) {
    expansion+=ECVs_[j][index_k_[i][j]];  //the index_k could be trivially guessed for most ECVs, but unfourtunately not all
  }
  return expansion;
}

}
}
