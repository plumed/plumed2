/* +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
Copyright (c) 2017 of Glen Hocky and Andrew White

The eds module is free software: you can redistribute it and/or modify
it under the terms of the GNU Lesser General Public License as published by
the Free Software Foundation, either version 3 of the License, or
(at your option) any later version.

The eds module is distributed in the hope that it will be useful,
but WITHOUT ANY WARRANTY; without even the implied warranty of
MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
GNU Lesser General Public License for more details.

You should have received a copy of the GNU Lesser General Public License
along with plumed.  If not, see <http://www.gnu.org/licenses/>.
+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++ */
#include "tools/LogWeights.h"
#include "bias/Bias.h"
#include "bias/ReweightBase.h"
#include "core/ActionAtomistic.h"
#include "core/ActionRegister.h"
#include "core/PlumedMain.h"
#include "core/Checkpointing.h"
#include "tools/Checkpoint.h"
#include "tools/File.h"
#include "tools/Matrix.h"
#include "tools/Random.h"

#include <iostream>

using namespace PLMD;
using namespace bias;

// namespace is lowercase to match
// module names being all lowercase

namespace PLMD {
namespace eds {

//+PLUMEDOC BIAS EDS
/*
Add a linear bias on a set of observables.

This force is the same as the linear part of the bias in
[RESTRAINT](RESTRAINT.md), but this bias has the ability to compute the prefactors
adaptively using the scheme of White and Voth that is discussed in the first paper cited below
in order to match target observable values for a set of CVs.
Further updates to the algorithm are described in the second paper cited below.
The third paper cited below is a review on the method and its applications.

You can
see a tutorial on EDS specifically for biasing coordination number at
<a
href="http://thewhitelab.org/blog/tutorial/2017/05/10/lammps-coordination-number-tutorial/">
Andrew White's webpage</a>.

The addition to the potential is of the form

$$
  \sum_i \frac{\alpha_i}{s_i} x_i
$$

where for CV $x_i$, a coupling constant ${\alpha}_i$ is determined
adaptively or set by the user to match a target value for
$x_i$. $s_i$ is a scale parameter, which by default is set to
the target value. It may also be set separately.

Notice that a similar method is available as [MAXENT](MAXENT.md), although with different features and using a different optimization algorithm.

## Warning

It is not possible to set the target value of the observable
to zero with the default value of $s_i$ as this will cause a
divide-by-zero error. Instead, set $s_i=1$ or modify the CV so the
desired target value is no longer zero.

## Virial

The bias forces modify the virial and this can change your simulation density if the bias is used in an NPT simulation.
One way to avoid changing the virial contribution from the bias is to add the keyword VIRIAL=1.0, which changes how the bias
is computed to minimize its contribution to the virial. This can also lead to smaller magnitude biases that are more robust if
transferred to other systems.  VIRIAL=1.0 can be a reasonable starting point and increasing the value changes the balance between matching
the set-points and minimizing the virial. See the third paper cited below for details on the equations. Since the coupling constants
are unique with a single CV, VIRIAL is not applicable with a single CV. When used with multiple CVs, the CVs should be correlated
which is almost always the case.

## Weighting

EDS computes means and variances as part of its algorithm. If you are
also using a biasing method like metadynamics, you may wish to remove
the effect of this bias in your EDS computations so that EDS works on
the canonical values (reweighted to be unbiased).  For example, you may be using
metadynamics to bias a dihedral angle to enhance sampling and be using
EDS to set the average distance between two particular atoms. Specifically:

```plumed
# set-up metadynamics
t: TORSION ATOMS=1,2,3,4
md: METAD ARG=d SIGMA=0.2 HEIGHT=0.3 PACE=500 TEMP=300
# compute bias weights
bias: REWEIGHT_METAD TEMP=300
# now do EDS on distance while removing effect of metadynamics
d: DISTANCE ATOMS=4,7
eds: EDS ARG=d CENTER=3.0 PERIOD=100 TEMP=300 LOGWEIGHTS=bias
```

This is an approximation though because EDS uses a finite samples while running to get means/variances.
At the end of a run,
you should ensure this approach worked and indeed your reweighted CV matches the target value.

## Examples

The following input for a harmonic oscillator of two beads will
adaptively find a linear bias to change the mean and variance to the
target values. The PRINT line shows how to access the value of the
coupling constants.

```plumed
dist: DISTANCE ATOMS=1,2
# this is the squared of the distance
dist2: COMBINE ARG=dist POWERS=2 PERIODIC=NO

# bias mean and variance
eds: EDS ARG=dist,dist2 CENTER=2.0,1.0 PERIOD=100 TEMP=1.0
PRINT ARG=dist,dist2,eds.dist_coupling,eds.dist2_coupling,eds.bias,eds.force2 FILE=colvars.dat STRIDE=100
```

Rather than trying to find the coupling constants adaptively, one can ramp up to a constant value.

```plumed
dist: DISTANCE ATOMS=1,2
dist2: COMBINE ARG=dist POWERS=2 PERIODIC=NO

# ramp couplings from 0,0 to -1,1 over 50000 steps
eds: EDS ARG=dist,dist2 CENTER=2.0,1.0 FIXED=-1,1 RAMP PERIOD=50000 TEMP=1.0

# same as above, except starting at -0.5,0.5 rather than default of 0,0
eds2: EDS ARG=dist,dist2 CENTER=2.0,1.0 FIXED=-1,1 INIT=-0.5,0.5 RAMP PERIOD=50000 TEMP=1.0
```

A restart file can be added to dump information needed to restart/continue simulation using these parameters every PERIOD.

```plumed
dist: DISTANCE ATOMS=1,2
dist2: COMBINE ARG=dist POWERS=2 PERIODIC=NO

# add the option to write to a restart file
eds: EDS ARG=dist,dist2 CENTER=2.0,1.0 PERIOD=100 TEMP=1.0 OUT_RESTART=checkpoint.eds
```

You can see extracts from the restart files that are output from these simulations in the following example inputs
that fallow as these read in the restart file.

Read in a previous restart file. Adding RESTART flag makes output append

```plumed
#SETTINGS INPUTFILES=extras/restart.eds
d1: DISTANCE ATOMS=1,2

eds: EDS ARG=d1 CENTER=2.0 PERIOD=100 TEMP=1.0 IN_RESTART=extras/restart.eds RESTART=YES
```

Read in a previous restart file and freeze the bias at the final level from the previous simulation

```plumed
#SETTINGS INPUTFILES=extras/restart.eds
d1: DISTANCE ATOMS=1,2

eds: EDS ARG=d1 CENTER=2.0 TEMP=1.0 IN_RESTART=extras/restart.eds FREEZE
```

Read in a previous restart file and freeze the bias at the mean from the previous simulation

```plumed
#SETTINGS INPUTFILES=extras/restart.eds
d1: DISTANCE ATOMS=1,2

eds: EDS ARG=d1 CENTER=2.0 TEMP=1.0 IN_RESTART=extras/restart.eds FREEZE MEAN
```

*/
//+ENDPLUMEDOC

class EDS : public Bias {

private:
  /*We will get this and store it once, since on-the-fly changing number of CVs will be fatal*/
  const unsigned int ncvs_;
  std::vector<double> center_;
  std::vector<Value *> center_values_;
  ReweightBase *logweights_; // weights to use if reweighting averages
  std::vector<double> scale_;
  std::vector<double> current_coupling_;   // actually current coupling
  std::vector<double> set_coupling_;       // what our coupling is ramping up to. Equal to current_coupling when gathering stats
  std::vector<double> target_coupling_;    // used when loaded to reach a value
  std::vector<double> max_coupling_range_; // used for adaptive range
  std::vector<double> max_coupling_grad_;  // maximum allowed gradient
  std::vector<double> coupling_rate_;
  std::vector<double> coupling_accum_;
  std::vector<double> means_;
  std::vector<double> differences_;
  std::vector<double> alpha_vector_;
  std::vector<double> alpha_vector_2_;
  std::vector<double> ssds_;
  std::vector<double> step_size_;
  std::vector<double> pseudo_virial_;
  std::vector<Value *> out_coupling_;
  Matrix<double> covar_;
  Matrix<double> covar2_;
  Matrix<double> lm_inv_;
  std::string in_restart_name_;
  std::string out_restart_name_;
  std::string fmt_;
  OFile out_restart_;
  IFile in_restart_;
  bool b_c_values_;
  bool b_adaptive_;
  bool b_freeze_;
  bool b_equil_;
  bool b_ramp_;
  bool b_covar_;
  bool b_restart_;
  bool b_write_restart_;
  bool b_lm_;
  bool b_virial_;
  bool b_weights_;
  // restarting from a CHECKPOINT: the state is restored by readCheckpoint, IN_RESTART is not read
  bool from_checkpoint_=false;
  int seed_;
  int update_period_;
  int avg_coupling_count_;
  int update_calls_;
  double kbt_;
  double multi_prop_;
  double lm_mixing_par_;
  double virial_scaling_;
  double pseudo_virial_sum_; // net virial for all cvs in current period
  double max_logweight_;     // maximum observed max logweight for period
  double wsum_;              // sum of weights thus far
  Random rand_;
  Value *value_force2_;
  Value *value_pressure_;

  /*read input restart. b_mean sets if we use mean or final value for freeze*/
  void readInRestart(const bool b_mean);
  /*setup output restart*/
  void setupOutRestart();
  /*write output restart*/
  void writeOutRestart();
  void update_statistics();
  void update_pseudo_virial();
  void calc_lm_step_size();
  void calc_covar_step_size();
  double normalizedVariance(unsigned i) const;
  void calc_ssd_step_size();
  void reset_statistics();
  void update_bias();
  void apply_bias();

public:
  explicit EDS(const ActionOptions &);
  void calculate() override;
  void update() override;
  void turnOnDerivatives() override;
  static void registerKeywords(Keywords &keys);
/// The couplings, the running statistics and the random number generator are stored in the checkpoint
  bool hasCheckpointState() const override {
    return true;
  }
  void writeCheckpoint(CheckpointWriter& w) override;
  void readCheckpoint(CheckpointReader& r) override;
  ~EDS();
};

PLUMED_REGISTER_ACTION(EDS, "EDS")

void EDS::registerKeywords(Keywords &keys) {
  Bias::registerKeywords(keys);
  keys.add("optional", "CENTER", "The desired centers (equilibrium values) which will be sought during the adaptive linear biasing. This is for fixed centers");
  keys.addInputKeyword("optional", "CENTER_ARG", "scalar", "The desired centers (equilibrium values) which will be sought during the adaptive linear biasing. "
                       "CENTER_ARG is for calculated centers, e.g. from a CV or analysis. ");

  keys.add("optional", "PERIOD", "Steps over which to adjust bias for adaptive or ramping");
  keys.add("compulsory", "RANGE", "25.0", "The (starting) maximum increase in coupling constant per PERIOD (in k_B T/[BIAS_SCALE unit]) for each CV biased");
  keys.add("compulsory", "SEED", "0", "Seed for random order of changing bias");
  keys.add("compulsory", "INIT", "0", "Starting value for coupling constant");
  keys.add("compulsory", "FIXED", "0", "Fixed target values for coupling constant. Non-adaptive.");
  keys.add("optional", "BIAS_SCALE", "A divisor to set the units of the bias. "
           "If not set, this will be the CENTER value by default (as is done in White and Voth 2014).");
  keys.add("optional", "TEMP", "The system temperature. If not provided will be taken from MD code (if available)");
  keys.add("optional", "MULTI_PROP", "What proportion of dimensions to update at each step. "
           "Must be in interval [1,0), where 1 indicates all and any other indicates a stochastic update. "
           "If not set, default is 1 / N, where N is the number of CVs. ");
  keys.add("optional", "VIRIAL", "Add an update penalty for having non-zero virial contributions. Only makes sense with multiple correlated CVs.");
  keys.addInputKeyword("optional", "LOGWEIGHTS", "scalar", "Add weights to use for computing statistics. For example, if biasing with metadynamics.");
  keys.addFlag("LM", false, "Use Levenberg-Marquadt algorithm along with simultaneous keyword. Otherwise use gradient descent.");
  keys.add("compulsory", "LM_MIXING", "1", "Initial mixing parameter when using Levenberg-Marquadt minimization.");
  keys.add("optional", "RESTART_FMT", "the format that should be used to output real numbers in EDS restarts");
  keys.add("optional", "OUT_RESTART", "Output file for all information needed to continue EDS simulation. "
           "If you have the RESTART directive set (global or for EDS), this file will be appended to. "
           "Note that the header will be printed again if appending.");
  keys.add("optional", "IN_RESTART", "Read this file to continue an EDS simulation (it is not read when restarting from a CHECKPOINT, which stores the full state). "
           "If same as OUT_RESTART and you have not set the RESTART directive, the file will be backed-up and overwritten with new output. "
           "If you do have the RESTART flag set and it is the same name as OUT_RESTART, this file will be appended.");

  keys.addFlag("RAMP", false, "Slowly increase bias constant to a fixed value");
  keys.addFlag("COVAR", false, "Utilize the covariance matrix when updating the bias. Default Off, but may be enabled due to other options");
  keys.addFlag("FREEZE", false, "Fix bias at current level (only used for restarting).");
  keys.addFlag("MEAN", false, "Instead of using final bias level from restart, use average. Can only be used in conjunction with FREEZE");

  keys.use("RESTART");

  keys.addOutputComponent("force2", "default", "scalar", "squared value of force from the bias");
  keys.addOutputComponent("pressure", "default", "scalar", "If using virial keyword, this is the current sum of virial terms. It is in units of pressure (energy / vol^3)");
  keys.addOutputComponent("_coupling", "default", "scalar", "For each named CV biased, there will be a corresponding output CV_coupling storing the current linear bias prefactor.");
  keys.addDOI("10.1021/ct500320c");
  keys.addDOI("10.1021/acs.jctc.7b00690");
  keys.addDOI("10.1080/08927022.2019.1608988");
}

EDS::EDS(const ActionOptions &ao) : PLUMED_BIAS_INIT(ao),
  ncvs_(getNumberOfArguments()),
  scale_(ncvs_, 0.0),
  current_coupling_(ncvs_, 0.0),
  set_coupling_(ncvs_, 0.0),
  target_coupling_(ncvs_, 0.0),
  max_coupling_range_(ncvs_, 25.0),
  max_coupling_grad_(ncvs_, 0.0),
  coupling_rate_(ncvs_, 1.0),
  coupling_accum_(ncvs_, 0.0),
  means_(ncvs_, 0.0),
  step_size_(ncvs_, 0.0),
  pseudo_virial_(ncvs_),
  out_coupling_(ncvs_, NULL),
  in_restart_name_(""),
  out_restart_name_(""),
  fmt_("%f"),
  b_adaptive_(true),
  b_freeze_(false),
  b_equil_(true),
  b_ramp_(false),
  b_covar_(false),
  b_restart_(false),
  b_write_restart_(false),
  b_lm_(false),
  b_virial_(false),
  b_weights_(false),
  seed_(0),
  update_period_(0),
  avg_coupling_count_(1),
  update_calls_(0),
  kbt_(0.0),
  multi_prop_(-1.0),
  lm_mixing_par_(0.1),
  virial_scaling_(0.),
  pseudo_virial_sum_(0.0),
  max_logweight_(0.0),
  wsum_(0.0),
  value_force2_(NULL) {
  bool b_mean = false;
  std::vector<Value *> wvalues;

  addComponent("force2");
  componentIsNotPeriodic("force2");
  value_force2_ = getPntrToComponent("force2");

  for (unsigned int i = 0; i < ncvs_; ++i) {
    std::string comp = getPntrToArgument(i)->getName() + "_coupling";
    addComponent(comp);
    componentIsNotPeriodic(comp);
    out_coupling_[i] = getPntrToComponent(comp);
  }

  parseVector("CENTER", center_);
  parseArgumentList("CENTER_ARG", center_values_);
  parseArgumentList("LOGWEIGHTS", wvalues);
  parseVector("BIAS_SCALE", scale_);
  parseVector("RANGE", max_coupling_range_);
  parseVector("FIXED", target_coupling_);
  parseVector("INIT", set_coupling_);
  parse("PERIOD", update_period_);
  kbt_ = getkBT();
  parse("SEED", seed_);
  parse("MULTI_PROP", multi_prop_);
  parse("LM_MIXING", lm_mixing_par_);
  parse("RESTART_FMT", fmt_);
  parse("VIRIAL", virial_scaling_);
  fmt_ = " " + fmt_; // add space since parse strips them
  parse("OUT_RESTART", out_restart_name_);
  parseFlag("LM", b_lm_);
  parseFlag("RAMP", b_ramp_);
  parseFlag("FREEZE", b_freeze_);
  parseFlag("MEAN", b_mean);
  parseFlag("COVAR", b_covar_);
  parse("IN_RESTART", in_restart_name_);
  checkRead();

  /*
   * Things that are different when using changing centers:
   * 1. Scale
   * 2. The log file
   * 3. Reading Restarts
   */

  if (center_.size() == 0) {
    if (center_values_.size() == 0) {
      error("Must set either CENTER or CENTER_ARG");
    } else if (center_values_.size() != ncvs_) {
      error("CENTER_ARG must contain the same number of variables as ARG");
    }
    b_c_values_ = true;
    center_.resize(ncvs_);
    log.printf("  EDS will use possibly varying centers\n");
  } else {
    if (center_.size() != ncvs_) {
      error("Must have same number of CENTER arguments as ARG arguments");
    } else if (center_values_.size() != 0) {
      error("You can only set CENTER or CENTER_ARG. Not both");
    }
    b_c_values_ = false;
    log.printf("  EDS will use fixed centers\n");
  }

  // check for weights
  if (wvalues.size() > 1) {
    error("LOGWEIGHTS can only support one weight set. Please only pass one action");
  } else if (wvalues.size() == 1) {
    logweights_ = dynamic_cast<ReweightBase *>(wvalues[0]->getPntrToAction());
    if(!logweights_) {
      error("LOGWEIGHTS requires a reweighting action");
    }
    addDependency(logweights_);
    b_weights_ = true;
  }

  log.printf("  setting scaling:");
  if (scale_.size() > 0 && scale_.size() < ncvs_) {
    error("the number of BIAS_SCALE values be the same as number of CVs");
  } else if (scale_.size() == 0 && b_c_values_) {
    log.printf(" Setting SCALE to be 1 for all CVs\n");
    scale_.resize(ncvs_);
    for (unsigned int i = 0; i < ncvs_; ++i) {
      scale_[i] = 1;
    }
  } else if (scale_.size() == 0 && !b_c_values_) {
    log.printf(" (default) ");

    scale_.resize(ncvs_);
    for (unsigned int i = 0; i < scale_.size(); ++i) {
      if (center_[i] == 0) {
        error("BIAS_SCALE parameter has been set to CENTER value of 0 (as is default). This will divide by 0, so giving up. See doc for EDS bias");
      }
      scale_[i] = center_[i];
    }
  } else {
    for (unsigned int i = 0; i < scale_.size(); ++i) {
      log.printf(" %f", scale_[i]);
    }
  }
  log.printf("\n");

  if (b_lm_) {
    log.printf("  EDS will perform Levenberg-Marquardt minimization with mixing parameter = %f\n", lm_mixing_par_);
    differences_.resize(ncvs_);
    alpha_vector_.resize(ncvs_);
    alpha_vector_2_.resize(ncvs_);
    covar_.resize(ncvs_, ncvs_);
    covar2_.resize(ncvs_, ncvs_);
    lm_inv_.resize(ncvs_, ncvs_);
    covar2_ *= 0;
    lm_inv_ *= 0;
    if (multi_prop_ != 1) {
      log.printf("     WARNING - doing LM minimization but MULTI_PROP!=1\n");
    }
  } else if (b_covar_) {
    log.printf("  EDS will utilize covariance matrix for update steps\n");
    covar_.resize(ncvs_, ncvs_);
  } else {
    log.printf("  EDS will utilize variance for update steps\n");
    ssds_.resize(ncvs_);
  }

  b_virial_ = virial_scaling_;

  if (b_virial_) {
    if (ncvs_ == 1) {
      error("Minimizing the virial is only valid with multiply correlated collective variables.");
    }
    // check that the CVs can be used to compute pseudo-virial
    log.printf("  EDS will compute virials of CVs and penalize with scale of %f. Checking CVs are valid...", virial_scaling_);
    for (unsigned int i = 0; i < ncvs_; ++i) {
      auto a = dynamic_cast<ActionAtomistic *>(getPntrToArgument(i)->getPntrToAction());
      if (!a) {
        error("If using VIRIAL keyword, you must have normal CVs as arguments to EDS. Offending action: " + getPntrToArgument(i)->getPntrToAction()->getName());
      }
      // cppcheck-suppress nullPointerRedundantCheck
      if (!(a->getPbc().isOrthorombic())) {
        log.printf("  WARNING: EDS Virial should have a orthorhombic cell\n");
      }
    }
    log.printf("done.\n");
    addComponent("pressure");
    componentIsNotPeriodic("pressure");
    value_pressure_ = getPntrToComponent("pressure");
  }

  if (b_mean && !b_freeze_) {
    error("EDS keyword MEAN can only be used along with keyword FREEZE");
  }

  from_checkpoint_ = getRestart() && plumed.checkpointing.isRestartingFromCheckpoint();
  if (from_checkpoint_ && in_restart_name_ != "") {
    log.printf("  restarting from the checkpoint: IN_RESTART %s is not read\n", in_restart_name_.c_str());
  }
  if (in_restart_name_ != "" && !from_checkpoint_) {
    b_restart_ = true;
    log.printf("  reading simulation information from file: %s\n", in_restart_name_.c_str());
    readInRestart(b_mean);
  } else {

    // in driver, this results in kbt of 0
    if (kbt_ == 0 && !from_checkpoint_) {
      error("  Unable to determine valid kBT. "
            "Could be because you are running from driver or MD didn't give temperature.\n"
            "Consider setting temperature manually with the TEMP keyword.");
      kbt_ = 1;
    }

    log.printf("  kBT = %f\n", kbt_);
    log.printf("  Updating every %i steps\n", update_period_);

    if (!b_c_values_) {
      log.printf("  with centers:");
      for (unsigned int i = 0; i < ncvs_; ++i) {
        log.printf(" %f ", center_[i]);
      }
    } else {
      log.printf("  with actions centers:");
      for (unsigned int i = 0; i < ncvs_; ++i) {
        log.printf(" %s ", center_values_[i]->getName().c_str());
        // add dependency on these actions
        addDependency(center_values_[i]->getPntrToAction());
      }
    }

    log.printf("\n  with initial ranges / rates:\n");
    for (unsigned int i = 0; i < max_coupling_range_.size(); ++i) {
      // this is just an empirical guess. Bigger range, bigger grads. Less frequent updates, bigger changes
      //
      // using the current maxing out scheme, max_coupling_range is the biggest step that can be taken in any given interval
      max_coupling_range_[i] *= kbt_;
      max_coupling_grad_[i] = max_coupling_range_[i];
      log.printf("    %f / %f\n", max_coupling_range_[i], max_coupling_grad_[i]);
    }

    if (seed_ > 0) {
      log.printf("  setting random seed = %i", seed_);
      rand_.setSeed(seed_);
    }

    for (unsigned int i = 0; i < ncvs_; ++i)
      if (target_coupling_[i] != 0.0) {
        b_adaptive_ = false;
      }

    if (!b_adaptive_) {
      if (b_ramp_) {
        log.printf("  ramping up coupling constants over %i steps\n", update_period_);
      }

      log.printf("  with starting coupling constants");
      for (unsigned int i = 0; i < set_coupling_.size(); ++i) {
        log.printf(" %f", set_coupling_[i]);
      }
      log.printf("\n");
      log.printf("  and final coupling constants");
      for (unsigned int i = 0; i < target_coupling_.size(); ++i) {
        log.printf(" %f", target_coupling_[i]);
      }
      log.printf("\n");
    }

    // now do setup
    if (b_ramp_) {
      update_period_ *= -1;
    }

    for (unsigned int i = 0; i < set_coupling_.size(); ++i) {
      current_coupling_[i] = set_coupling_[i];
    }

    // if b_adaptive_, then first half will be used for equilibrating and second half for statistics
    if (update_period_ > 0) {
      update_period_ /= 2;
    }
  }

  if (b_freeze_) {
    b_adaptive_ = false;
    update_period_ = 0;
    if (b_mean) {
      log.printf("  freezing bias at the average level from the restart file\n");
    } else {
      log.printf("  freezing bias at current level\n");
    }
  }

  if (multi_prop_ == -1.0) {
    log.printf("  Will update each dimension stochastically with probability 1 / number of CVs\n");
    multi_prop_ = 1.0 / ncvs_;
  } else if (multi_prop_ > 0 && multi_prop_ <= 1.0) {
    log.printf("  Will update each dimension stochastically with probability %f\n", multi_prop_);
  } else {
    error("  MULTI_PROP must be between 0 and 1\n");
  }

  if (out_restart_name_.length() > 0) {
    log.printf("  writing restart information every %i steps to file %s with format %s\n", abs(update_period_), out_restart_name_.c_str(), fmt_.c_str());
    b_write_restart_ = true;
    setupOutRestart();
  }

  log << "  Bibliography " << plumed.cite("White and Voth, J. Chem. Theory Comput. 10 (8), 3023-3030 (2014)") << "\n";
  log << "  Bibliography " << plumed.cite("G. M. Hocky, T. Dannenhoffer-Lafage, G. A. Voth, J. Chem. Theory Comput. 13 (9), 4593-4603 (2017)") << "\n";
}

void EDS::readInRestart(const bool b_mean) {
  int adaptive_i = 0;

  in_restart_.open(in_restart_name_);

  if (in_restart_.FieldExist("kbt")) {
    in_restart_.scanField("kbt", kbt_);
  } else {
    error("No field 'kbt' in restart file");
  }
  log.printf("  with kBT = %f\n", kbt_);

  if (in_restart_.FieldExist("update_period")) {
    in_restart_.scanField("update_period", update_period_);
  } else {
    error("No field 'update_period' in restart file");
  }
  log.printf("  Updating every %i steps\n", update_period_);

  if (in_restart_.FieldExist("adaptive")) {
    // note, no version of scanField for boolean
    in_restart_.scanField("adaptive", adaptive_i);
  } else {
    error("No field 'adaptive' in restart file");
  }
  b_adaptive_ = bool(adaptive_i);

  if (in_restart_.FieldExist("seed")) {
    in_restart_.scanField("seed", seed_);
  } else {
    error("No field 'seed' in restart file");
  }
  if (seed_ > 0) {
    log.printf("  setting random seed = %i", seed_);
    rand_.setSeed(seed_);
  }

  double time, tmp;
  std::vector<double> avg_bias = std::vector<double>(center_.size());
  unsigned int N = 0;
  std::string cv_name;

  while (in_restart_.scanField("time", time)) {

    for (unsigned int i = 0; i < ncvs_; ++i) {
      cv_name = getPntrToArgument(i)->getName();
      in_restart_.scanField(cv_name + "_center", set_coupling_[i]);
      in_restart_.scanField(cv_name + "_set", set_coupling_[i]);
      in_restart_.scanField(cv_name + "_target", target_coupling_[i]);
      in_restart_.scanField(cv_name + "_coupling", current_coupling_[i]);
      in_restart_.scanField(cv_name + "_maxrange", max_coupling_range_[i]);
      in_restart_.scanField(cv_name + "_maxgrad", max_coupling_grad_[i]);
      in_restart_.scanField(cv_name + "_accum", coupling_accum_[i]);
      in_restart_.scanField(cv_name + "_mean", means_[i]);
      if (in_restart_.FieldExist(cv_name + "_pseudovirial")) {
        if (b_virial_) {
          in_restart_.scanField(cv_name + "_pseudovirial", pseudo_virial_[i]);
        } else { // discard the field
          in_restart_.scanField(cv_name + "_pseudovirial", tmp);
        }
      }
      // unused due to difference between covar/nocovar
      in_restart_.scanField(cv_name + "_std", tmp);

      avg_bias[i] += current_coupling_[i];
    }
    N++;

    in_restart_.scanField();
  }

  log.printf("  with centers:");
  for (unsigned int i = 0; i < center_.size(); ++i) {
    log.printf(" %f", center_[i]);
  }
  log.printf("\n  and scaling:");
  for (unsigned int i = 0; i < scale_.size(); ++i) {
    log.printf(" %f", scale_[i]);
  }

  log.printf("\n  with initial ranges / rates:\n");
  for (unsigned int i = 0; i < max_coupling_range_.size(); ++i) {
    log.printf("    %f / %f\n", max_coupling_range_[i], max_coupling_grad_[i]);
  }

  if (!b_adaptive_ && update_period_ < 0) {
    log.printf("  ramping up coupling constants over %i steps\n", -update_period_);
  }

  if (b_mean) {
    log.printf("Loaded in averages for coupling constants...\n");
    for (unsigned int i = 0; i < current_coupling_.size(); ++i) {
      current_coupling_[i] = avg_bias[i] / N;
    }
    for (unsigned int i = 0; i < current_coupling_.size(); ++i) {
      set_coupling_[i] = avg_bias[i] / N;
    }
  }

  log.printf("  with current coupling constants:\n    ");
  for (unsigned int i = 0; i < current_coupling_.size(); ++i) {
    log.printf(" %f", current_coupling_[i]);
  }
  log.printf("\n");
  log.printf("  with initial coupling constants:\n    ");
  for (unsigned int i = 0; i < set_coupling_.size(); ++i) {
    log.printf(" %f", set_coupling_[i]);
  }
  log.printf("\n");
  log.printf("  and final coupling constants:\n    ");
  for (unsigned int i = 0; i < target_coupling_.size(); ++i) {
    log.printf(" %f", target_coupling_[i]);
  }
  log.printf("\n");

  in_restart_.close();
}

void EDS::setupOutRestart() {
  out_restart_.link(*this);
  out_restart_.fmtField(fmt_);
  out_restart_.open(out_restart_name_);
  out_restart_.setHeavyFlush();

  out_restart_.addConstantField("adaptive").printField("adaptive", b_adaptive_);
  out_restart_.addConstantField("update_period").printField("update_period", update_period_);
  out_restart_.addConstantField("seed").printField("seed", seed_);
  out_restart_.addConstantField("kbt").printField("kbt", kbt_);
}

void EDS::writeOutRestart() {
  std::string cv_name;
  out_restart_.printField("time", getTimeStep() * getStep());

  for (unsigned int i = 0; i < ncvs_; ++i) {
    cv_name = getPntrToArgument(i)->getName();
    out_restart_.printField(cv_name + "_center", center_[i]);
    out_restart_.printField(cv_name + "_set", set_coupling_[i]);
    out_restart_.printField(cv_name + "_target", target_coupling_[i]);
    out_restart_.printField(cv_name + "_coupling", current_coupling_[i]);
    out_restart_.printField(cv_name + "_maxrange", max_coupling_range_[i]);
    out_restart_.printField(cv_name + "_maxgrad", max_coupling_grad_[i]);
    out_restart_.printField(cv_name + "_accum", coupling_accum_[i]);
    out_restart_.printField(cv_name + "_mean", means_[i]);
    if (b_virial_) {
      out_restart_.printField(cv_name + "_pseudovirial", pseudo_virial_[i]);
    }
    if (!b_covar_ && !b_lm_) {
      out_restart_.printField(cv_name + "_std", normalizedVariance(i));
    } else {
      out_restart_.printField(cv_name + "_std", covar_(i, i) / (fmax(1, update_calls_ - 1)));
    }
  }
  out_restart_.printField();
}

void EDS::writeCheckpoint(CheckpointWriter& w) {
  w.write("coupling", current_coupling_);
  w.write("set_coupling", set_coupling_);
  w.write("target_coupling", target_coupling_);
  w.write("max_coupling_range", max_coupling_range_);
  w.write("max_coupling_grad", max_coupling_grad_);
  w.write("coupling_rate", coupling_rate_);
  w.write("coupling_accum", coupling_accum_);
  w.write("means", means_);
  w.write("step_size", step_size_);
  w.write("pseudo_virial", pseudo_virial_);
  w.write("ssds", ssds_);
  std::vector<double> covar;
  if (b_covar_ || b_lm_) {
    for (unsigned int i = 0; i < ncvs_; ++i) {
      for (unsigned int j = 0; j < ncvs_; ++j) {
        covar.push_back(covar_(i, j));
      }
    }
  }
  w.write("covar", covar);
  w.write("pseudo_virial_sum", pseudo_virial_sum_);
  w.write("max_logweight", max_logweight_);
  w.write("wsum", wsum_);
  w.write("kbt", kbt_);
  w.write("update_period", update_period_);
  w.write("avg_coupling_count", avg_coupling_count_);
  w.write("update_calls", update_calls_);
  w.write("adaptive", b_adaptive_ ? 1 : 0);
  w.write("equil", b_equil_ ? 1 : 0);
  w.write("random", rand_.stateToString());
  writeComponentValues(w);
}

void EDS::readCheckpoint(CheckpointReader& r) {
  auto readVector = [&](const std::string &name, std::vector<double> &v) {
    std::vector<double> tmp;
    r.read(name, tmp);
    if (tmp.size() != v.size()) {
      error("the checkpoint was written with a different size of " + name + ": different number of CVs or EDS options");
    }
    v = tmp;
  };
  readVector("coupling", current_coupling_);
  readVector("set_coupling", set_coupling_);
  readVector("target_coupling", target_coupling_);
  readVector("max_coupling_range", max_coupling_range_);
  readVector("max_coupling_grad", max_coupling_grad_);
  readVector("coupling_rate", coupling_rate_);
  readVector("coupling_accum", coupling_accum_);
  readVector("means", means_);
  readVector("step_size", step_size_);
  readVector("pseudo_virial", pseudo_virial_);
  readVector("ssds", ssds_);
  std::vector<double> covar;
  r.read("covar", covar);
  if (covar.size() != ((b_covar_ || b_lm_) ? ncvs_ * ncvs_ : 0)) {
    error("the checkpoint was written with different EDS options (COVAR or LM)");
  }
  for (unsigned int i = 0; i < covar.size() / (ncvs_ > 0 ? ncvs_ : 1); ++i) {
    for (unsigned int j = 0; j < ncvs_; ++j) {
      covar_(i, j) = covar[i * ncvs_ + j];
    }
  }
  r.read("pseudo_virial_sum", pseudo_virial_sum_);
  r.read("max_logweight", max_logweight_);
  r.read("wsum", wsum_);
  r.read("kbt", kbt_);
  r.read("update_period", update_period_);
  r.read("avg_coupling_count", avg_coupling_count_);
  r.read("update_calls", update_calls_);
  b_adaptive_ = r.get<int>("adaptive") != 0;
  b_equil_ = r.get<int>("equil") != 0;
  rand_.stateFromString(r.get<std::string>("random"));
  readComponentValues(r);
}

void EDS::calculate() {

  // get center values from action if necessary
  if (b_c_values_)
    for (unsigned int i = 0; i < ncvs_; ++i) {
      center_[i] = center_values_[i]->get();
    }

  apply_bias();
}

void EDS::apply_bias() {
  // Compute linear force as in "restraint"
  double ene = 0, totf2 = 0, cv, m, f;

  for (unsigned int i = 0; i < ncvs_; ++i) {
    cv = difference(i, center_[i], getArgument(i));
    m = current_coupling_[i];
    f = -m;
    ene += m * cv;
    setOutputForce(i, f);
    totf2 += f * f;
  }

  setBias(ene);
  value_force2_->set(totf2);
}

void EDS::update_statistics() {
  double N, w = 1.0;
  std::vector<double> deltas(ncvs_);

  // update weight max, if necessary
  if (b_weights_) {
    const double logWeight=logweights_->getLogWeight();
    if(std::isinf(logWeight) && logWeight<0.0) {
      return;
    }
    if(!std::isfinite(logWeight)) {
      error("LOGWEIGHTS must be finite or negative infinity");
    }
    if(wsum_==0.0 || logWeight>max_logweight_) {
      const double scale=wsum_==0.0 ? 0.0 : logWeightRescaleFactor(max_logweight_,logWeight);
      wsum_*=scale;
      for(double& ssd : ssds_) {
        ssd*=scale;
      }
      max_logweight_=logWeight;
    }
    w=std::exp(logWeight-max_logweight_);
    wsum_+=w;
    N=wsum_;
  } else {
    N=fmax(1,update_calls_);
  }

  // Weighted online mean, central second moment and covariance.
  const double fraction=w/N;
  for(unsigned i=0; i<ncvs_; ++i) {
    deltas[i]=difference(i,means_[i],getArgument(i));
    means_[i]+=fraction*deltas[i];
    if(!b_covar_ && !b_lm_) {
      ssds_[i]+=w*deltas[i]*difference(i,means_[i],getArgument(i));
    }
  }
  if(b_covar_ || b_lm_) {
    for(unsigned i=0; i<ncvs_; ++i) {
      for(unsigned j=i; j<ncvs_; ++j) {
        covar_(i,j)=(1.0-fraction)*(covar_(i,j)+fraction*deltas[i]*deltas[j]);
        covar_(j,i)=covar_(i,j);
      }
    }
  }
  if (b_virial_) {
    update_pseudo_virial();
  }
}

void EDS::reset_statistics() {
  for (unsigned int i = 0; i < ncvs_; ++i) {
    means_[i] = 0;
    if (!b_covar_ && !b_lm_) {
      ssds_[i] = 0;
    }
  }
  if (b_covar_ || b_lm_)
    for (unsigned int i = 0; i < ncvs_; ++i)
      for (unsigned int j = 0; j < ncvs_; ++j) {
        covar_(i, j) = 0;
      }
  if (b_virial_) {
    for (unsigned int i = 0; i < ncvs_; ++i) {
      pseudo_virial_[i] = 0;
    }
    pseudo_virial_sum_ = 0;
  }
  if (b_weights_) {
    wsum_ = 0;
    max_logweight_ = 0;
  }
}

void EDS::calc_lm_step_size() {
  // calulcate step size
  // uses scale here, which by default is center

  mult(covar_, covar_, covar2_);
  for (unsigned int i = 0; i < ncvs_; ++i) {
    differences_[i] = difference(i, center_[i], means_[i]);
    covar2_[i][i] += lm_mixing_par_ * covar2_[i][i];
  }

  // "step_size_vec" = 2*inv(covar*covar+ lambda diag(covar*covar))*covar*(mean-center)
  mult(covar_, differences_, alpha_vector_);
  Invert(covar2_, lm_inv_);
  mult(lm_inv_, alpha_vector_, alpha_vector_2_);

  for (unsigned int i = 0; i < ncvs_; ++i) {
    step_size_[i] = 2 * alpha_vector_2_[i] / kbt_ / scale_[i];
  }
}

void EDS::calc_covar_step_size() {
  // calulcate step size
  // uses scale here, which by default is center
  double tmp;
  for (unsigned int i = 0; i < ncvs_; ++i) {
    tmp = 0;
    for (unsigned int j = 0; j < ncvs_; ++j) {
      tmp += difference(i, center_[i], means_[i]) * covar_(i, j);
    }
    step_size_[i] = 2 * tmp / kbt_ / scale_[i] * update_calls_ / fmax(1, update_calls_ - 1);
  }
}

double EDS::normalizedVariance(unsigned i) const {
  const double samples=static_cast<double>(update_calls_);
  if(!b_weights_) {
    return ssds_[i]/std::max(1.0,samples-1.0);
  }
  return wsum_>0.0 ? ssds_[i]/wsum_*(samples/std::max(1.0,samples-1.0)) : 0.0;
}

void EDS::calc_ssd_step_size() {
  double tmp;
  for (unsigned int i = 0; i < ncvs_; ++i) {
    // with a single sample the variance is not defined: ssds_ is zero up to
    // rounding, which with LOGWEIGHTS could otherwise give a full-size step
    if (update_calls_ < 2) {
      step_size_[i] = 0;
      continue;
    }
    tmp = 2. * difference(i, center_[i], means_[i]) * normalizedVariance(i);
    step_size_[i] = tmp / kbt_ / scale_[i];
  }
}

void EDS::update_pseudo_virial() {
  // We want to compute the bias force on each atom times the position
  //  of the atoms.
  double p, netp = 0, netpv = 0;
  double volume = 0;
  for (unsigned int i = 0; i < ncvs_; ++i) {
    // checked in setup to ensure this cast is valid.
    ActionAtomistic *cv = dynamic_cast<ActionAtomistic *>(getPntrToArgument(i)->getPntrToAction());
    plumed_assert( cv );
    Tensor v(cv->getVirial());
    Tensor box(cv->getBox());
    const unsigned int natoms = cv->getNumberOfAtoms();
    if (!volume) {
      volume = box.determinant();
    }

    // pressure contribution is -dBias / dV
    // dBias / dV = alpha / w * dCV / dV
    // to get partial of CV wrt to volume
    // dCV/dV = sum dCV/dvij * vij / V
    // where vij is box element
    // add diagonal of virial tensor to get net pressure
    // TODO: replace this with adjugate (Jacobi's Formula)   for non-orthorhombic case(?)
    p = v(0, 0) * box(0, 0) + v(1, 1) * box(1, 1) + v(2, 2) * box(2, 2);
    p /= volume;

    netp += p;

    // now scale for correct units in EDS algorithm
    p *= (volume) / (kbt_ * natoms);

    // compute running mean of scaled
    if (set_coupling_[i] != 0) {
      pseudo_virial_[i] = (p - pseudo_virial_[i]) / (fmax(1, update_calls_));
    } else {
      pseudo_virial_[i] = 0;
    }
    // update net pressure
    netpv += pseudo_virial_[i];
  }
  // update pressure
  value_pressure_->set(netp);
  pseudo_virial_sum_ = netpv;
}

void EDS::update_bias() {
  log.flush();
  if (b_lm_) {
    calc_lm_step_size();
  } else if (b_covar_) {
    calc_covar_step_size();
  } else {
    calc_ssd_step_size();
  }

  for (unsigned int i = 0; i < ncvs_; ++i) {

    // multidimesional stochastic step
    if (ncvs_ == 1 || (rand_.RandU01() < (multi_prop_))) {

      if (b_virial_) {
        // apply virial regularization
        //  P * dP/dcoupling
        //  coupling is already included in virial term due to plumed propogating from bias to forces
        //  thus we need to divide by it to get the derivative (since force is linear in coupling)
        if (fabs(set_coupling_[i]) > 0.000000001) // my heuristic for if EDS has started to prevent / 0
          // scale^2 here is to align units
        {
          step_size_[i] -= 2 * scale_[i] * scale_[i] * virial_scaling_ * pseudo_virial_sum_ * pseudo_virial_sum_ / set_coupling_[i];
        }
      }
      if (step_size_[i] == 0) {
        continue;
      }

      // clip gradient
      step_size_[i] = copysign(fmin(fabs(step_size_[i]), max_coupling_grad_[i]), step_size_[i]);
      coupling_accum_[i] += step_size_[i] * step_size_[i];

      // equation 5 in White and Voth, JCTC 2014
      // no negative sign because it's in step_size
      set_coupling_[i] += step_size_[i] * max_coupling_range_[i] / sqrt(coupling_accum_[i]);
      coupling_rate_[i] = (set_coupling_[i] - current_coupling_[i]) / update_period_;
    } else {
      // do not change the bias
      coupling_rate_[i] = 0;
    }
  }

  // reset means/vars
  reset_statistics();
}

void EDS::update() {
  // adjust parameters according to EDS recipe
  update_calls_++;

  // if we aren't wating for the bias to equilibrate, set flag to collect data
  // want statistics before writing restart
  if (!b_equil_ && update_period_ > 0) {
    update_statistics();
  }

  // write restart with correct statistics before bias update
  // check if we're ramping or doing normal updates and then restart if needed. The ramping check
  // is complicated because we could be frozen, finished ramping or not ramping.
  // The + 2 is so we have an extra line showing that the bias isn't changing (for my sanity and yours)
  if (b_write_restart_) {
    if (getStep() == 0 ||
        ((update_period_ < 0 && !b_freeze_ && update_calls_ <= std::abs(update_period_) + 2) ||
         (update_period_ > 0 && update_calls_ % update_period_ == 0))) {
      writeOutRestart();
    }
  }

  int b_finished_equil_flag = 1;

  // assume forces already applied and saved
  // are we ramping to a constant value and not done equilibrating?
  if (update_period_ < 0) {
    if (update_calls_ <= std::abs(update_period_) && !b_freeze_) {
      for (unsigned int i = 0; i < ncvs_; ++i) {
        current_coupling_[i] += (target_coupling_[i] - set_coupling_[i]) / std::abs(update_period_);
      }
    }
    // make sure we don't reset update calls
    b_finished_equil_flag = 0;
  } else if (update_period_ == 0) {
    // do we have a no-update case?
    // not updating
    // pass
  } else if (b_equil_) {
    // equilibrating
    // check if we've reached the setpoint
    for (unsigned int i = 0; i < ncvs_; ++i) {
      const double delta=set_coupling_[i]-current_coupling_[i];
      const double remaining=std::abs(delta);
      const double increment=std::abs(coupling_rate_[i]);
      // An exactly full remaining step must take the same branch after rounding.
      const double tolerance=8*std::numeric_limits<double>::epsilon()
                             *std::max(std::abs(current_coupling_[i]),std::abs(set_coupling_[i]));
      if (increment==0.0) {
        continue;
      }
      const double next=current_coupling_[i]+std::copysign(std::min(remaining,increment),delta);
      if (remaining<=tolerance || remaining+tolerance<increment || std::fpclassify(next-current_coupling_[i])==FP_ZERO) {
        current_coupling_[i]=set_coupling_[i];
      } else {
        current_coupling_[i]=next;
        b_finished_equil_flag = 0;
      }
    }
  }

  // reduce all the flags
  if (b_equil_ && b_finished_equil_flag) {
    b_equil_ = false;
    update_calls_ = 0;
  }

  // Now we update coupling constant, if necessary
  if (!b_equil_ && update_period_ > 0 && update_calls_ == update_period_ && !b_freeze_) {
    update_bias();
    update_calls_ = 0;
    avg_coupling_count_++;
    b_equil_ = true; // back to equilibration now
  }                  // close update if

  // pass couplings out so they are accessible
  for (unsigned int i = 0; i < ncvs_; ++i) {
    out_coupling_[i]->set(current_coupling_[i]);
  }
}

EDS::~EDS() {
  out_restart_.close();
}

void EDS::turnOnDerivatives() {
  // do nothing
  // this is to avoid errors triggered when a bias is used as a CV
  // (This is done in ExtendedLagrangian.cpp)
}

}
} // close the 2 namespaces
