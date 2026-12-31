/* +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
Copyright (c) 2020 of Glen Hocky

The FISST module is free software: you can redistribute it and/or modify
it under the terms of the GNU Lesser General Public License as published by
the Free Software Foundation, either version 3 of the License, or
(at your option) any later version.

The FISST module is distributed in the hope that it will be useful,
but WITHOUT ANY WARRANTY; without even the implied warranty of
MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
GNU Lesser General Public License for more details.

You should have received a copy of the GNU Lesser General Public License
along with plumed.  If not, see <http://www.gnu.org/licenses/>.
+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++ */
#include "tools/LogWeights.h"
#include "bias/Bias.h"
#include "core/ActionRegister.h"
#include "tools/File.h"
#include "tools/Matrix.h"
#include "tools/Random.h"
#include "tools/Checkpoint.h"
#include "tools/Tools.h"
#include "core/PlumedMain.h"
#include "core/Checkpointing.h"
#include "legendre_rule_fast.h"

#include <iostream>
#include <limits>


using namespace PLMD;
using namespace bias;

//namespace is lowercase to match
//module names being all lowercase

namespace PLMD {
namespace fisst {

//+PLUMEDOC BIAS FISST
/*
Compute and apply the optimal linear force on an observable to enhance sampling of conformational distributions over a range of applied forces.

This method is described in the paper cited below

If the system's Hamiltonian is given by:

$$
    H(\vec{p},\vec{q}) = \sum_{j} \frac{p_j^2}{2m_j} + U(\vec{q}),
$$

This bias modifies the Hamiltonian to be:

$$
  H'(\vec{p},\vec{q}) = H(\vec{p},\vec{q}) - \bar{F} Q
$$

where for CV $Q$, a coupling constant ${\bar{F}}$ is determined
adaptively according to the FISST algorithm.

Specifically,

$$
\bar{F}(Q)=\frac{ \int_{F_{min}}^{F_{max}} e^{\beta F Q(\vec{q})} \omega(F) F dF}{\int_{F_{min}}^{F_{max}} e^{\beta F Q(\vec{q})} \omega(F) dF},
$$

where $\vec{q}$ are the molecular coordinates of the system, and $w(F)$ is a weighting function that is learned on the fly for each force by the FISST algorithm (starting from an initial weight distribution, uniform by default).

The target for $w(F)=1/Z_q(F)$, where

$$
    Z_q(F) \equiv \int d\vec{q} e^{-\beta U(\vec{q}) + \beta F Q(\vec{q})}.
$$

FISST also computes and writes Observable Weights $W_F(\vec{q}_t)$ for a molecular configuration at time $t$, so that averages of other quantities $A(\vec{q})$ can be reconstructed later at different force values (over a trajectory with $T$ samples):

$$
    \langle A \rangle_F = \frac{1}{T} \sum_t W_F(\vec{q}_t) A(\vec{q}_t).
$$

## Examples

In the following example, an adaptive restraint is learned to bias the distance between two atoms in a system, for a force range of 0-100 pN.

```plumed
UNITS LENGTH=A TIME=fs ENERGY=kcal/mol

b1: GROUP ATOMS=1
b2: GROUP ATOMS=12

dend: DISTANCE ATOMS=b1,b2

#The conversion factor is 69.4786 pN = 1 kcal/mol/Angstrom

#0 pN to 100 pN
f: FISST MIN_FORCE=0 MAX_FORCE=1.44 PERIOD=100 NINTERPOLATE=31 ARG=dend OUT_RESTART=pull.restart.txt OUT_OBSERVABLE=pull.observable.txt OBSERVABLE_FREQ=1000

PRINT ARG=dend,f.dend_fbar,f.bias,f.force2 FILE=pull.colvar.txt STRIDE=1000
```

## Restart

With [CHECKPOINT](CHECKPOINT.md) the force weights, the estimates of the partition function, the averaged forces and the number of samples are stored in the checkpoint and the output files are trimmed, so that the restart is exact. The restart checks `CENTER`, `NINTERPOLATE`, the temperature, `PERIOD`, `RESET_PERIOD` and the force range against the settings the action will use. This includes settings read from `IN_RESTART`, supplied as input keywords, or taken from the MD engine. Keep these settings the same when resuming the checkpoint. Older checkpoints can still be read, with checks limited to the information they contain.

*/
//+ENDPLUMEDOC


class FISST : public Bias {


private:
  /*We will get this and store it once, since on-the-fly changing number of CVs will be fatal*/
  const unsigned int ncvs_;
  std::vector<double> center_;
  std::vector<double> current_avg_force_;

  std::vector<double> forces_;
  std::vector<double> log_force_weight_;
  std::vector<double> gauss_weight_;
  std::vector<double> log_partition_estimate_;
  std::vector<double> observable_weight_;

  std::string in_restart_name_;
  std::string out_restart_name_;
  std::string out_observable_name_;
  std::string fmt_;
  std::string initial_weight_dist_;
  OFile out_restart_;
  OFile out_observable_;
  IFile in_restart_;
  bool b_freeze_;
  bool b_restart_;
  bool b_write_restart_;
  bool b_write_observable_;
  bool b_first_restart_sample_;
  int period_;
  int reset_period_;
  int observable_freq_;
  int n_interpolation_;
  int n_samples_;
  double kbt_;
  double beta_;
  //change min_force and max_force to vectors if going to do more than one cv
  double max_force_;
  double min_force_;
  double initial_weight_rate_;
  Random rand_;


  Value* value_force2_;
  void readInRestart();
  void NormalizeForceWeights();
  double logPartition(double coordinate) const;
  /*setup output restart*/
  void setupOutRestart();
  void setupOutObservable();
  /*write output restart*/
  void writeOutRestart();
  void writeOutObservable();
  void update_statistics();
  void update_bias();
  void apply_bias();
  void compute_observable_weight();

public:
  explicit FISST(const ActionOptions&);
  bool hasCheckpointState() const override {
    return true;
  }
  void writeCheckpoint(CheckpointWriter& w) override;
  void readCheckpoint(CheckpointReader& r) override;
  void calculate() override;
  void update() override;
  void turnOnDerivatives() override;
  static void registerKeywords(Keywords& keys);
  ~FISST();
};

PLUMED_REGISTER_ACTION(FISST,"FISST")

void FISST::registerKeywords(Keywords& keys) {
  Bias::registerKeywords(keys);
  keys.add("compulsory","PERIOD","Steps corresponding to the learning rate");
  keys.add("optional","RESET_PERIOD","Reset the learning statistics every time this number of steps comes around.");
  keys.add("compulsory","NINTERPOLATE","Number of grid points on which to do interpolation.");
  keys.add("compulsory","MIN_FORCE","Minimum force (per CV) to use for sampling. Units: [Energy]/[CV]  (can be negative).");
  keys.add("compulsory","MAX_FORCE","Maximum force (per CV) to use for sampling.");
  keys.add("compulsory","CENTER","0","The CV value at which the applied bias energy will be zero");
  keys.add("optional","KBT","The system temperature in units of KB*T. If not provided will be taken from MD code (if available)");

  keys.add("optional","INITIAL_WEIGHT_DIST","Starting distribution for the force weights (options: UNIFORM, EXP, GAUSS).");
  keys.add("optional","INITIAL_WEIGHT_RATE","Rate of decay for exponential and gaussian distributions. W(F)~exp(-r |F|^d).");

  keys.add("optional","RESTART_FMT","the format that should be used to output real numbers in FISST restarts.");
  keys.add("optional","OUT_RESTART","Output file for all information needed to continue FISST simulation."
           "If you have the RESTART directive set (global or for FISST), this file will be appended to."
           "Note that the header will be printed again if appending.");
  keys.add("optional","IN_RESTART","Read this file to continue an FISST simulation. "
           "If same as OUT_RESTART and you have not set the RESTART directive, the file will be backed-up and overwritten with new output."
           "If you do have the RESTART flag set and it is the same name as OUT_RESTART, this file will be appended.");
  keys.add("optional","OUT_OBSERVABLE","Output file putting weights needed to compute observables at different force values."
           "If you have the RESTART directive set (global or for FISST), this file will be appended to. "
           "Note that the header will be printed again if appending.");
  keys.add("optional","OBSERVABLE_FREQ","How often to write out observable weights (default=period).");
  keys.addFlag("FREEZE",false,"Fix bias weights at current level (only used for restarting).");
  keys.use("RESTART");
  keys.addOutputComponent("force2","default","scalar", "squared value of force from the bias.");
  keys.addOutputComponent("_fbar","default", "scalar", "For each named CV biased, there will be a corresponding output CV_fbar storing the current linear bias prefactor.");
  keys.addDOI("10.1063/5.0009280");
}

FISST::FISST(const ActionOptions&ao):
  PLUMED_BIAS_INIT(ao),
  ncvs_(getNumberOfArguments()),
  center_(ncvs_,0.0),
  current_avg_force_(ncvs_,0.0),
  in_restart_name_(""),
  out_restart_name_(""),
  out_observable_name_(""),
  fmt_("%e"),
  initial_weight_dist_("UNIFORM"),
  b_freeze_(false),
  b_restart_(false),
  b_write_restart_(false),
  b_write_observable_(false),
  b_first_restart_sample_(true),
  period_(0),
  reset_period_(0),
  observable_freq_(0),
  n_interpolation_(0),
  n_samples_(0),
  kbt_(0.0),
  //change min_force and max_force to vectors if going to do more than one cv
  max_force_(0.0),
  min_force_(0.0),
  initial_weight_rate_(0),
  value_force2_(NULL) {
  if(ncvs_==0) {
    error("Must specify at least one CV with ARG");
  }

  //temporary
  if(ncvs_>1) {
    error("FISST only supports using one CV right now");
  }

  addComponent("force2");
  componentIsNotPeriodic("force2");
  value_force2_ = getPntrToComponent("force2");

  for(unsigned int i = 0; i<ncvs_; i++) {
    std::string comp = getPntrToArgument(i)->getName() + "_fbar";
    addComponent(comp);
    componentIsNotPeriodic(comp);
  }

  parseVector("CENTER",center_);
  //change min_force and max_force to vectors if going to do more than one cv
  parse("MIN_FORCE",min_force_);
  parse("MAX_FORCE",max_force_);
  parse("PERIOD",period_);
  parse("RESET_PERIOD",reset_period_);
  parse("INITIAL_WEIGHT_DIST",initial_weight_dist_);
  parse("INITIAL_WEIGHT_RATE",initial_weight_rate_);
  parse("OBSERVABLE_FREQ",observable_freq_);
  parse("NINTERPOLATE",n_interpolation_);
  parseFlag("FREEZE",b_freeze_);
  parse("KBT",kbt_);
  parse("RESTART_FMT", fmt_);
  fmt_ = " " + fmt_;//add space since parse strips them
  parse("OUT_RESTART",out_restart_name_);
  parse("OUT_OBSERVABLE",out_observable_name_);
  parse("IN_RESTART",in_restart_name_);
  checkRead();

  if(center_.size() != ncvs_) {
    error("Must have same number of CENTER arguments as ARG arguments");
  }

  if(in_restart_name_ != "") {
    b_restart_ = true;
    log.printf("  reading simulation information from file: %s\n",in_restart_name_.c_str());
    if(getRestart() && plumed.checkpointing.isRestartingFromCheckpoint()) {
      // The checkpoint replaces the weights, partition estimate and sample count.
      log.printf("  restarting from the checkpoint: the weights of %s are replaced by the ones in the checkpoint\n",in_restart_name_.c_str());
    }
    readInRestart();
  } else {

    if(! (kbt_ > 0.0)) {
      kbt_=getkBT();
    }

    //in driver, this results in kbt of 0
    if(kbt_ == 0) {
      error("  Unable to determine valid kBT. "
            "Could be because you are running from driver or MD didn't give temperature.\n"
            "Consider setting temperature manually with the KBT keyword.");
    }

    if(period_ <= 0) {
      error("PERIOD must be a positive number of steps");
    }
    if(n_interpolation_ <= 0) {
      error("NINTERPOLATE must be positive");
    }

    log.printf("  kBT = %f\n",kbt_);
    log.printf("  Updating with a time scale of %i steps\n",period_);

    log.printf("  Using centers for CVs of:");
    for(unsigned int i = 0; i< ncvs_; i++) {
      log.printf(" %f ",center_[i]);
    }
    log.printf("\n");
    observable_weight_.resize(n_interpolation_);
    for(int i = 0; i<n_interpolation_; i++) {
      observable_weight_[i] = 1.0;
    }

    forces_.resize(n_interpolation_);
    log_force_weight_.resize(n_interpolation_);
    //using code from the MIST project
    gauss_weight_.resize(n_interpolation_);
    legendre_compute_glr(n_interpolation_, &forces_[0], &gauss_weight_[0]);
    rescale(min_force_, max_force_, n_interpolation_, &forces_[0], &gauss_weight_[0]);

    log.printf("Using weight distribution %s with rate %f\n",initial_weight_dist_.c_str(),initial_weight_rate_);
    if(initial_weight_dist_ == "UNIFORM" ) {
      std::fill(log_force_weight_.begin(),log_force_weight_.end(),0.0);
    } else if(initial_weight_dist_=="EXP" || initial_weight_dist_=="GAUSS") {
      const bool gaussian=initial_weight_dist_=="GAUSS";
      for(int i=0; i<n_interpolation_; ++i) {
        const double magnitude=gaussian ? forces_[i]*forces_[i] : std::abs(forces_[i]);
        log_force_weight_[i]=-magnitude*initial_weight_rate_;
      }
    } else {
      error("  Specified weight distribution is not from the allowed list.");

    }

    log_partition_estimate_.resize(n_interpolation_);
    NormalizeForceWeights();
    double sum = 0.0;
    for(int i = 0; i<n_interpolation_; i++) {
      //setting partition estimate as 1/w_i
      log_partition_estimate_[i] = -log_force_weight_[i];
      log.printf("force/gauss weight/force_weight: %i %f %f %f\n",i,forces_[i],gauss_weight_[i],std::exp(log_force_weight_[i]));
      sum+=gauss_weight_[i]*std::exp(log_force_weight_[i]);
    }
    log.printf("--Sum_i w_i g_i: %f\n",sum);

  }

  //set inverse temperature
  if(period_==0) {
    error("PERIOD cannot be zero");
  }

  beta_ = 1/kbt_;

  if(b_freeze_ && b_restart_) {
    log.printf("  freezing weights read in from the restart file\n");
  }

  if(out_restart_name_.length()>0) {
    log.printf("  writing restart information every %i steps to file %s with format %s\n",abs(period_),out_restart_name_.c_str(), fmt_.c_str());
    b_write_restart_ = true;
    setupOutRestart();
  }
  if(out_observable_name_.length()>0) {
    if(observable_freq_==0) {
      observable_freq_ = period_;
    }
    log.printf("  writing observable information every %i steps to file %s with format %s\n",observable_freq_,out_observable_name_.c_str(), fmt_.c_str());
    b_write_observable_ = true;
    setupOutObservable();
  }

  //add citation later:
  //log<<"  Bibliography "<<plumed.cite("")<<"\n";
}

// The weights of the forces and the estimate of the partition function are updated
// at every step: they are the state, with the number of samples and the flag of the
// first sample after a restart from a file. The grid of forces is stored too (it
// is read from the IN_RESTART file otherwise); the average force and the weights of the
// observable are recomputed at the step. Store the effective settings used with these
// weights so that they can be checked on restart. The components are written by Bias.
void FISST::writeCheckpoint(CheckpointWriter& w) {
  w.write("center",center_);
  w.write("kbt",kbt_);
  w.write("period",static_cast<long long>(period_));
  w.write("reset_period",static_cast<long long>(reset_period_));
  w.write("min_force",min_force_);
  w.write("max_force",max_force_);
  w.write("n_samples",(long long) n_samples_);
  w.write("b_first_restart_sample",(long long) b_first_restart_sample_);
  w.write("forces",forces_);
  w.write("gauss_weight",gauss_weight_);
  w.write("log_force_weight",log_force_weight_);
  w.write("log_partition_estimate",log_partition_estimate_);
  w.write("observable_weight",observable_weight_);
  w.write("current_avg_force",current_avg_force_);
  writeComponentValues(w);
}

void FISST::readCheckpoint(CheckpointReader& r) {
  const auto checkSetting=[&](const char* field,const char* keyword,auto expected) {
    decltype(expected) saved;
    r.read(field,saved);
    // exact on purpose: the checkpoint stores the doubles without rounding
    if(saved!=expected) {
      error(std::string("the checkpoint was written with a different ")+keyword);
    }
  };
  if(r.has("center")) {
    checkSetting("center","CENTER",center_);
  }
  // Early checkpoints carried the grid and weights but no scalar restart parameters.
  if(r.has("kbt")) {
    checkSetting("kbt","KBT",kbt_);
    checkSetting("period","PERIOD",static_cast<long long>(period_));
    checkSetting("reset_period","RESET_PERIOD",static_cast<long long>(reset_period_));
    checkSetting("min_force","MIN_FORCE",min_force_);
    checkSetting("max_force","MAX_FORCE",max_force_);
  }
  long long b;
  r.read("n_samples",b);
  n_samples_=static_cast<int>(b);
  r.read("b_first_restart_sample",b);
  b_first_restart_sample_=b!=0;
  std::vector<double> f,g,fw,pe,ow,af;
  r.read("forces",f);
  r.read("gauss_weight",g);
  if(r.has("log_force_weight")) {
    r.read("log_force_weight",fw);
    r.read("log_partition_estimate",pe);
  } else {
    r.read("force_weight",fw);
    r.read("partition_estimate",pe);
    for(double& weight : fw) {
      weight=std::log(weight);
    }
    for(double& estimate : pe) {
      estimate=std::log(estimate);
    }
  }
  r.read("observable_weight",ow);
  r.read("current_avg_force",af);
  const std::size_t n=n_interpolation_;
  if(f.size()!=n || g.size()!=n || fw.size()!=n || pe.size()!=n || ow.size()!=n || af.size()!=ncvs_) {
    error("the checkpoint was written with a different NINTERPOLATE or number of arguments");
  }
  forces_=f;
  gauss_weight_=g;
  log_force_weight_=fw;
  log_partition_estimate_=pe;
  observable_weight_=ow;
  current_avg_force_=af;
  readComponentValues(r);
}

void FISST::NormalizeForceWeights() {
  double logNorm=logZeroWeight();
  for(int j=0; j<n_interpolation_; ++j) {
    logNorm=logAddExp(logNorm,std::log(gauss_weight_[j])+log_force_weight_[j]);
  }
  for(double& weight : log_force_weight_) {
    weight-=logNorm;
  }
}

void FISST::readInRestart() {
  in_restart_.open(in_restart_name_);

  if(in_restart_.FieldExist("kbt")) {
    in_restart_.scanField("kbt",kbt_);
  } else {
    error("No field 'kbt' in restart file");
  }
  log.printf("  with kBT = %f\n",kbt_);

  if(in_restart_.FieldExist("period")) {
    in_restart_.scanField("period",period_);
  } else {
    error("No field 'period' in restart file");
  }
  log.printf("  Updating every %i steps\n",period_);

//this one can be optional
  if(in_restart_.FieldExist("reset_period")) {
    in_restart_.scanField("reset_period",reset_period_);
  }
  log.printf("  Resetting statistics every %i steps\n",reset_period_);

  if(in_restart_.FieldExist("n_interpolation")) {
    in_restart_.scanField("n_interpolation",n_interpolation_);
  } else {
    error("No field 'n_interpolation' in restart file");
  }

  if(in_restart_.FieldExist("min_force")) {
    in_restart_.scanField("min_force",min_force_);
  } else {
    error("No field 'min_force' in restart file");
  }
  if(in_restart_.FieldExist("max_force")) {
    in_restart_.scanField("max_force",max_force_);
  } else {
    error("No field 'max_force' in restart file");
  }
  log.printf("  with forces from min_force=%e to max_force=%e over %i bins\n",min_force_,max_force_,n_interpolation_);

  std::string cv_name;
  double tmp, time;

  const auto checkConstant = [this](const char* name, double expected) {
    if(in_restart_.FieldExist(name)) {
      auto value=expected;
      in_restart_.scanField(name,value);
      // Each header repeats the same serialized constant.
      if(!std::isfinite(value) || std::abs(value-expected)>0.0) {
        error(std::string("restart parameter changed between FISST records: ")+name);
      }
    }
  };
  const auto readLogValue = [this](const std::string& name) {
    std::string field;
    in_restart_.scanField(name,field);
    if(field=="-inf") {
      return logZeroWeight();
    }
    double value=0.0;
    Tools::convert(field,value);
    return value;
  };
  while(in_restart_.scanField("time",time)) {
    // OFile repeats the constants whenever the logarithmic columns change.
    checkConstant("kbt",kbt_);
    checkConstant("period",period_);
    checkConstant("reset_period",reset_period_);
    checkConstant("n_interpolation",n_interpolation_);
    checkConstant("min_force",min_force_);
    checkConstant("max_force",max_force_);
    in_restart_.scanField("nsamples",n_samples_);

    observable_weight_.resize(n_interpolation_);
    log_partition_estimate_.resize(n_interpolation_);
    log_force_weight_.resize(n_interpolation_);
    gauss_weight_.resize(n_interpolation_);
    forces_.resize(n_interpolation_);

    for(unsigned int i = 0; i<ncvs_; ++i) {
      cv_name = getPntrToArgument(i)->getName();
      in_restart_.scanField(cv_name,tmp);
      for(int j =0; j<n_interpolation_; ++j) {
        in_restart_.scanField(cv_name + "_f"+std::to_string(j),forces_[j]);
        in_restart_.scanField(cv_name + "_g"+std::to_string(j),gauss_weight_[j]);
        const std::string index=std::to_string(j);
        if(in_restart_.FieldExist(cv_name+"_log_w"+index)) {
          std::string ignored;
          in_restart_.scanField(cv_name+"_w"+index,ignored);
          in_restart_.scanField(cv_name+"_z"+index,ignored);
          log_force_weight_[j]=readLogValue(cv_name+"_log_w"+index);
          log_partition_estimate_[j]=readLogValue(cv_name+"_log_z"+index);
        } else {
          double weight, estimate;
          in_restart_.scanField(cv_name+"_w"+index,weight);
          in_restart_.scanField(cv_name+"_z"+index,estimate);
          log_force_weight_[j]=weight==0.0 ? logZeroWeight() : std::log(weight);
          log_partition_estimate_[j]=estimate==0.0 ? logZeroWeight() : std::log(estimate);
        }
      }
    }

    in_restart_.scanField();
  }

  double sum = 0.0;
  for(int j =0; j<n_interpolation_; ++j) {
    //clear observable weight, which will be set later
    observable_weight_[j] = 1.0;

    //setting partition estimate as 1/w_i
    log.printf("force/gauss weight/force_weight: %i %e %e %e\n",j,forces_[j],gauss_weight_[j],std::exp(log_force_weight_[j]));
    sum+=gauss_weight_[j]*std::exp(log_force_weight_[j]);
  }
  log.printf("--Sum_i w_i g_i: %f\n",sum);

  in_restart_.close();
}

void FISST::setupOutObservable() {
  out_observable_.link(*this);
  out_observable_.fmtField(fmt_);
  out_observable_.open(out_observable_name_);
  out_observable_.setHeavyFlush();

  out_observable_.addConstantField("kbt").printField("kbt",kbt_);
  out_observable_.addConstantField("n_interpolation").printField("n_interpolation",n_interpolation_);
  out_observable_.addConstantField("period").printField("period",period_);
  out_observable_.addConstantField("min_force").printField("min_force",min_force_);
  out_observable_.addConstantField("max_force").printField("max_force",max_force_);
}

void FISST::setupOutRestart() {
  out_restart_.link(*this);
  out_restart_.fmtField(fmt_);
  out_restart_.open(out_restart_name_);
  out_restart_.setHeavyFlush();

  out_restart_.addConstantField("kbt").printField("kbt",kbt_);
  out_restart_.addConstantField("n_interpolation").printField("n_interpolation",n_interpolation_);
  out_restart_.addConstantField("period").printField("period",period_);
  if(reset_period_>0) {
    out_restart_.addConstantField("reset_period").printField("reset_period",reset_period_);
  }
  out_restart_.addConstantField("min_force").printField("min_force",min_force_);
  out_restart_.addConstantField("max_force").printField("max_force",max_force_);
}

void FISST::writeOutRestart() {
  const double maxLogValue=std::log(std::numeric_limits<double>::max());
  const auto linearValue = [maxLogValue](double logValue) {
    // A zero placeholder selects the logarithmic fields without overflowing.
    return logValue>maxLogValue ? 0.0 : std::exp(logValue);
  };
  std::string cv_name;
  out_restart_.printField("time",getTimeStep()*getStep());
  out_restart_.printField("nsamples",n_samples_);

  for(unsigned int i = 0; i<ncvs_; ++i) {
    cv_name = getPntrToArgument(i)->getName();
    double Q_i = difference(i, center_[i], getArgument(i));
    out_restart_.printField(cv_name,Q_i);
    for(int j = 0; j < n_interpolation_; j++ ) {
//have to update this for multiple cvs
      out_restart_.printField(cv_name + "_f"+std::to_string(j),forces_[j]);
      out_restart_.printField(cv_name + "_g"+std::to_string(j),gauss_weight_[j]);
      const std::string index=std::to_string(j);
      const double weight=linearValue(log_force_weight_[j]);
      const double estimate=linearValue(log_partition_estimate_[j]);
      out_restart_.printField(cv_name+"_w"+index,weight);
      out_restart_.printField(cv_name+"_z"+index,estimate);
      if(!std::isnormal(weight) || !std::isnormal(estimate)) {
        out_restart_.printField(cv_name+"_log_w"+index,log_force_weight_[j]);
        out_restart_.printField(cv_name+"_log_z"+index,log_partition_estimate_[j]);
      }
    }
  }
  out_restart_.printField();
}

void FISST::writeOutObservable() {
  std::string cv_name;
  out_observable_.printField("time",getTimeStep()*getStep());
  out_observable_.printField("nsamples",n_samples_);

  for(unsigned int i = 0; i<ncvs_; ++i) {
    cv_name = getPntrToArgument(i)->getName();
    double Q_i = difference(i, center_[i], getArgument(i));
    out_observable_.printField(cv_name,Q_i);
    out_observable_.printField(cv_name + "_fbar",current_avg_force_[i]);
    for(int j = 0; j < n_interpolation_; j++ ) {
//have to update this for multiple cvs
      out_observable_.printField(cv_name + "_f"+std::to_string(j),forces_[j]);
      out_observable_.printField(cv_name + "_ow"+std::to_string(j),observable_weight_[j]);
    }
  }
  out_observable_.printField();
}


void FISST::calculate() {
  const bool trial=isCalculationOnly();
  if(getStep() == 0 && !trial) {
    if(b_write_restart_) {
      writeOutRestart();
    }
    if(b_write_observable_) {
      writeOutObservable();
    }
  }

  if(! b_freeze_ && !trial) {
    if(b_restart_ && b_first_restart_sample_) {
      //dont' update statistics if restarting and first sample
      b_first_restart_sample_ = false;
    } else {
      update_statistics();
    }
  }
  update_bias();
  apply_bias();

  //check about writing restart file
  if(!trial && b_write_restart_ && getStep()>0 && getStep()%period_==0) {
    writeOutRestart();
  }
  // observable_freq_ is zero (and the modulo is a division by zero) without OUT_OBSERVABLE
  if(!trial && b_write_observable_ && getStep()>0 && getStep()%observable_freq_==0) {
    compute_observable_weight();
    writeOutObservable();
  }
}


void FISST::apply_bias() {
  //Compute linear force as in "restraint"
  double ene = 0, totf2 = 0, cv;

  for(unsigned int i = 0; i < ncvs_; ++i) {
    cv = difference(i, center_[i], getArgument(i));
    double fbar = current_avg_force_[i];
    ene -= fbar*cv;
    setOutputForce(i,fbar);
    totf2 += fbar*fbar;

    std::string fbar_name_ = getPntrToArgument(i)->getName() + "_fbar";
    Value* fbar_ = getPntrToComponent(fbar_name_);
    fbar_->set(fbar);
  };

  setBias(ene);
  value_force2_->set(totf2);
}

void FISST::update_statistics()  {
//get stride is for multiple time stepping
  double dt=getTimeStep()*getStride();
  double h = dt/(period_*getTimeStep());
  int step = getStep();
  if(reset_period_>0 && step>0 && step%reset_period_==0) {
    n_samples_=1;
  } else {
    n_samples_++;
  }
  const double sampleFraction=1.0/static_cast<double>(n_samples_);
  const double logSampleFraction=std::log(sampleFraction);
  const double logOldFraction=n_samples_==1 ? logZeroWeight() : std::log1p(-sampleFraction);
  const double logUpdate=std::log(h);
  const double logOldWeight=h==1.0 ? logZeroWeight() : std::log(std::abs(1.0-h));

  for(unsigned int i = 0; i < ncvs_; ++i) {
    const double coordinate=difference(i,center_[i],getArgument(i));
    const double normalization=logPartition(coordinate);
    for(int j=0; j<n_interpolation_; ++j) {
      const double logSample=(beta_*forces_[j]*coordinate-normalization)+logSampleFraction;
      const double logOldEstimate=n_samples_==1 ? logZeroWeight() : log_partition_estimate_[j]+logOldFraction;
      log_partition_estimate_[j]=logAddExp(logSample,logOldEstimate);
      const double previous=logOldWeight+log_force_weight_[j];
      const double next=logUpdate-log_partition_estimate_[j];
      if(h<=1.0) {
        log_force_weight_[j]=logAddExp(previous,next);
      } else {
        // An update longer than PERIOD subtracts the old contribution.
        if(previous>next) {
          error("the FISST update gives a negative force weight. Use STRIDE <= PERIOD");
        }
        log_force_weight_[j]=previous<next ? next+std::log(-std::expm1(previous-next)) : logZeroWeight();
      }
    }
  }

  // make sure that the weights are normalised
  NormalizeForceWeights();
}


double FISST::logPartition(double coordinate) const {
  double total=logZeroWeight();
  for(int j=0; j<n_interpolation_; ++j) {
    const double logWeight=std::log(gauss_weight_[j])+log_force_weight_[j];
    total=logAddExp(total,logWeight+beta_*forces_[j]*coordinate);
  }
  return total;
}

void FISST::update_bias() {
  for(unsigned int i=0; i<ncvs_; ++i) {
    const double coordinate=difference(i,center_[i],getArgument(i));
    const double normalization=logPartition(coordinate);
    double average=0.0;
    for(int j=0; j<n_interpolation_; ++j) {
      const double logWeight=std::log(gauss_weight_[j])+log_force_weight_[j];
      average+=forces_[j]*std::exp(logWeight+beta_*forces_[j]*coordinate-normalization);
    }
    current_avg_force_[i]=average;
  }
}

void FISST::compute_observable_weight() {
  for(unsigned int i=0; i<ncvs_; ++i) {
    const double coordinate=difference(i,center_[i],getArgument(i));
    const double normalization=logPartition(coordinate);
    const double logRange=std::log(max_force_-min_force_);
    for(int j=0; j<n_interpolation_; ++j) {
      observable_weight_[j]=std::exp(logRange-log_partition_estimate_[j]
                                     +(beta_*forces_[j]*coordinate-normalization));
    }
  }
}

void FISST::update() {
  //pass
}

FISST::~FISST() {
  out_restart_.close();
  out_observable_.close();
}

void FISST::turnOnDerivatives() {
  // do nothing
  // this is to avoid errors triggered when a bias is used as a CV
  // (This is done in ExtendedLagrangian.cpp)
}


}
}//close the 2 namespaces
