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
#include "tools/Communicator.h"
#include "tools/File.h"
#include "tools/OpenMP.h"
#include "tools/Checkpoint.h"

#include <algorithm>
#include <numeric>
#include <tuple>

namespace PLMD {
namespace opes {

//+PLUMEDOC BIAS OPES_METAD
/*
On-the-fly probability enhanced sampling with metadynamics-like target distribution.

This On-the-fly probability enhanced sampling (see [OPES](module_opes.md)) method with metadynamics-like target distribution is described in the first paper cited below.

This OPES_METAD action samples target distributions defined via their marginal $p^{\text{tg}}(\mathbf{s})$ over some collective variables (CVs), $\mathbf{s}=\mathbf{s}(\mathbf{x})$.
By default OPES_METAD targets the well-tempered distribution, $p^{\text{WT}}(\mathbf{s})\propto [P(\mathbf{s})]^{1/\gamma}$, where $\gamma$ is known as BIASFACTOR.
Similarly to [METAD](METAD.md), OPES_METAD optimizes the bias on-the-fly, with a given PACE.
It does so by reweighting via kernel density estimation the unbiased distribution in the CV space, $P(\mathbf{s})$.
A compression algorithm is used to prevent the number of kernels from growing linearly with the simulation time.
The bias at step $n$ is

$$
V_n(\mathbf{s}) = (1-1/\gamma)\frac{1}{\beta}\log\left(\frac{P_n(\mathbf{s})}{Z_n}+\epsilon\right)\, .
$$

See the first paper cited below for a complete description of the method.

As an intuitive picture, rather than gradually filling the metastable basins, OPES_METAD quickly tries to get a coarse idea of the full free energy surface (FES), and then slowly refines its details.
It has a fast initial exploration phase, and then becomes extremely conservative and does not significantly change the shape of the deposited bias any more, reaching a regime of quasi-static bias.
For this reason, it is possible to use standard umbrella sampling reweighting (see [REWEIGHT_BIAS](REWEIGHT_BIAS.md)) to analyse the trajectory.
At <a href="https://github.com/invemichele/opes/tree/master/postprocessing">this link</a> you can find some python scripts that work in a similar way to [sum_hills](sum_hills.md), but the preferred way to obtain a FES with OPES is via reweighting
(this is discussed in the tutorials you can access by clicking the button above).
The script that gets the FES from the bias needs a STATE file.
If it was not written during the simulation, the command line tool [opes_metad_state](opes_metad_state.md) can build one from the KERNELS file, for analysis only.
The estimated $c(t)$ is printed for reference only, since it should converge to a fixed value as the bias converges.
This $c(t)$ should NOT be used for reweighting.
Similarly, the $Z_n$ factor is printed only for reference, and it should converge when no new region of the CV-space is explored.

Notice that OPES_METAD is more sensitive to degenerate CVs than [METAD](METAD.md).
If the employed CVs map different metastable basins onto the same CV-space region, then OPES_METAD will remain stuck rather than completely reshaping the bias.
This can be useful to diagnose problems with your collective variable.
If it is not possible to improve the set of CVs and remove this degeneracy, then you might instead consider to use [OPES_METAD_EXPLORE](OPES_METAD_EXPLORE.md) or [METAD](METAD.md).
In this way you will be able to obtain an estimate of the FES, but be aware that you most likely will not reach convergence and thus this estimate will be subjected to systematic errors (see e.g. Fig.3 in the second paper cited below).
On the contrary, if your CVs are not degenerate but only suboptimal, you should converge faster by using OPES_METAD instead of [METAD](METAD.md) as discussed in the first paper cited below.

The parameter BARRIER should be set to be at least equal to the highest free energy barrier you wish to overcome.
If it is much lower than that, you will not cross the barrier, if it is much higher, convergence might take a little longer.
If the system has a basin that is clearly more stable than the others, it is better to start the simulation from there.

By default, the kernels SIGMA is adaptive, estimated from the fluctuations over ADAPTIVE_SIGMA_STRIDE simulation steps (similar to [METAD](METAD.md) ADAPTIVE=DIFF, but contrary to that, no artifacts are introduced and the bias will converge to the correct one).
However, notice that depending on the system this might not be the optimal choice for SIGMA.

The kernels are Gaussians truncated at KERNEL_CUTOFF, in units of SIGMA.
By default they are force-shifted, so that both their value and their derivative go to zero at the cutoff.
At a distance $r$ from its center, in units of SIGMA, a kernel is proportional to $e^{-r^2/2}-c\,\big(1+(r_c^2-r^2)/2\big)$, where $r_c$ is the cutoff and $c=e^{-r_c^2/2}$, and it is zero beyond the cutoff.
The default cutoff is set from BARRIER, and the kernels then differ from Gaussians only in their far tails.

The kernels are summed using a neighbor list, which is rebuilt before any kernel outside it can get within the cutoff.
The result is the same as when summing all the kernels, and with two or more CVs it is usually much faster.
The neighbor list can be switched off with NLIST_OFF.

You can target a uniform flat distribution by explicitly setting BIASFACTOR=inf.
However, this should be useful only in very specific cases.

It is possible to take into account also of other bias potentials besides the one of OPES_METAD during the internal reweighting for $P(\mathbf{s})$ estimation.
To do so, one has to add those biases with the EXTRA_BIAS keyword, as in the example below.
This allows one to define a custom target distribution by adding another bias potential equal to the desired target free energy and setting BIASFACTOR=inf (see example below).
Another possible usage of EXTRA_BIAS is to make sure that OPES_METAD does not push against another fixed bias applied on the same CVs, e.g. an [UPPER_WALLS](UPPER_WALLS.md) added to restrain the CVs range.

Through the EXCLUDED_REGION keywork, it is possible to specify a region of CV space where no kernels will be deposited.
This can be useful for example for making sure the bias does not modify the transition region, thus allowing for rate calculation.
With WALKERS_MPI, a walker that is in the excluded region does not deposit, while the other walkers do.
See below for an example of how to use this keyword.

Restart can be done from a KERNELS file, but it might be not perfect (due to limited precision when printing kernels to file, or if adaptive SIGMA is used).
For an exact restart you must use STATE_RFILE to read a checkpoint with all the needed info.
With [CHECKPOINT](CHECKPOINT.md) the restart is exact without STATE_RFILE: the full state is stored in the PLUMED checkpoint,
the KERNELS file is truncated at the checkpointing step and STATE_RFILE is not read.
To save such checkpoints, define a STATE_WFILE and choose how often to print them with STATE_WSTRIDE.
By default this file is overwritten, but you can instead append to it using the flag STORE_STATES.

Use `LEGACY_KERNEL` to continue a bias generated with the value-shifted kernels of PLUMED 2.9 or 2.10.
Keep the flag on subsequent restarts, including restarts from a binary checkpoint.

To continue a simulation with a static bias, for example once the bias has converged, restart from the STATE file and add UPDATE_UNTIL=0.
No new kernels are then deposited, and the bias remains the one read from STATE_RFILE (no STATE_WFILE is needed).

Multiple walkers are supported only with MPI communication, via the keyword WALKERS_MPI.

For synchronized beads of one ring polymer, WALKERS_SHARED_BIAS selects the
common log weight `mean_b(B(s_b)+EXTRA_BIAS_b)/kBT`, before exponentiation.
Use it only when the sampled bias Hamiltonian is that same bead average.
With a bead-local wall, define the wall before OPES and include its `.bias` in
EXTRA_BIAS to estimate the wall-free marginal; omit it to retain the wall in
the target ensemble. This option changes deposition weights, not bias forces.
It requires WALKERS_MPI, explicit SIGMA, equal temperatures and PACE, no
EXCLUDED_REGION, and synchronized updates on every bead. It is not available
for OPES_METAD_EXPLORE. Each bead still deposits a kernel, so the kernel counter
and neff remain walker counts, not independent ring-polymer sample counts.
The constant number of beads cancels between the KDE numerator and denominator.
A STATE or KERNELS history records this mode and bead count; changing either
requires a fresh history. Legacy histories retain the local-weight convention.

## Examples

Several examples can be found on the <a href="https://www.plumed-nest.org/browse.html">PLUMED-NEST website</a>, by searching for the OPES keyword.
The tutorials on this method that can be accessed by clicking the tutorial button at the top of this page can also be useful to get started with the method.

The following is a minimal working example:

```plumed
cv: DISTANCE ATOMS=1,2
opes: OPES_METAD ARG=cv PACE=200 BARRIER=40
PRINT STRIDE=200 FILE=COLVAR ARG=*
```

Another more articulated one:

```plumed
phi: TORSION ATOMS=5,7,9,15
psi: TORSION ATOMS=7,9,15,17
opes: OPES_METAD ...
  FILE=Kernels.data
  TEMP=300
  ARG=phi,psi
  PACE=500
  BARRIER=50
  SIGMA=0.15,0.15
  SIGMA_MIN=0.01,0.01
  STATE_RFILE=Restart.data
  STATE_WFILE=State.data
  STATE_WSTRIDE=500*100
  STORE_STATES
  WALKERS_MPI
...
PRINT FMT=%g STRIDE=500 FILE=Colvar.data ARG=phi,psi,opes.*
```

Next is an example of how to define a custom target distribution different from the well-tempered one.
Here we chose to focus more on the transition state, that is around $\phi=0$.
Our target distribution is a Gaussian centered there, thus the target free energy we want to sample is a parabola, $F^{\text{tg}}(\mathbf{s})=-\frac{1}{\beta} \log [p^{\text{tg}}(\mathbf{s})]$.

```plumed
phi: TORSION ATOMS=5,7,9,15
FtgValue: CUSTOM ARG=phi PERIODIC=NO FUNC=(x/0.4)^2
Ftg: BIASVALUE ARG=FtgValue
opes: OPES_METAD ...
  ARG=phi
  PACE=500
  BARRIER=50
  SIGMA=0.2
  BIASFACTOR=inf
  EXTRA_BIAS=Ftg.bias
...
PRINT FMT=%g STRIDE=500 FILE=COLVAR ARG=phi,Ftg.bias,opes.bias
```

Notice that in order to reweight for the unbiased $P(\mathbf{s})$ during postprocessing, the total bias `Ftg.bias+opes.bias` must be used.

Finally, an example of how to use the EXCLUDED_REGION keyword.
It expects a characteristic function that is different from zero in the region to be excluded.
You can use [CUSTOM](CUSTOM.md) and a combination of the step function to define it.
With the following input no kernel is deposited in the transition state region of alanine dipeptide, defined by the interval $\phi \in [-0.6, 0.7]$:

```plumed
phi: TORSION ATOMS=5,7,9,15
psi: TORSION ATOMS=7,9,15,17
xx: CUSTOM PERIODIC=NO ARG=phi FUNC=step(x+0.6)-step(x-0.7)
opes: OPES_METAD ...
  ARG=phi,psi
  PACE=500
  BARRIER=30
  EXCLUDED_REGION=xx
...
PRINT FMT=%g STRIDE=500 FILE=COLVAR ARG=phi,psi,xx,opes.*
```

*/
//+ENDPLUMEDOC

template <class mode>
class OPESmetad : public bias::Bias {

private:
  bool isFirstStep_;
  bool fromCheckpoint_; //restart from a CHECKPOINT: the state is restored by readCheckpoint, no file is read
  unsigned NumOMP_;
  unsigned NumParallel_;
  unsigned rank_;
  unsigned NumWalkers_;
  unsigned walker_rank_;
  unsigned long long counter_;
  std::size_t ncv_;

  double kbt_;
  double biasfactor_;
  double bias_prefactor_;
  unsigned stride_;
  std::vector<double> sigma0_;
  std::vector<double> sigma_min_;
  unsigned adaptive_sigma_stride_;
  unsigned long long adaptive_counter_;
  std::vector<double> av_cv_;
  std::vector<double> av_M2_;
  bool fixed_sigma_;
  bool adaptive_sigma_;
  double epsilon_;
  double sum_weights_;
  double sum_weights2_;
  double log_weight_shift_=0.0;

  bool no_Zed_;
  double Zed_;
  double KDEnorm_;

  double threshold2_;
  bool recursive_merge_;
//kernels are truncated diagonal Gaussians
  struct kernel {
    double height;
    std::vector<double> center;
    std::vector<double> sigma;
    kernel(double h, const std::vector<double>& c,const std::vector<double>& s):
      height(h),center(c),sigma(s) {}
  };
  double cutoff2_;
  double val_at_cutoff_;
  bool legacy_kernel_=false;
  bool rescaleWeights(double shift);
  double effectiveSampleSize() const;
  double logMeanWeight() const;
  void mergeKernels(kernel&,const kernel&); //merge the second one into the first one
  double evaluateKernel(const kernel&,const std::vector<double>&) const;
  double shiftedGaussian(const double) const; //for a squared distance within the cutoff
  std::vector<kernel> kernels_; //all compressed kernels
//kernels summed at every step (all of them, or those in the neighbor list), with each CV in a
//contiguous array, so that the distances to all of them are computed in a loop without branches
  bool sum_outdated_; //kernels_ or nlist_index_ changed since the last updateSum()
  std::vector<double> sum_center_; //CV i of the k-th summed kernel is sum_center_[i*size+k]
  std::vector<double> sum_inv_sigma_; //same layout, inverse of sigma
  std::vector<double> sum_height_;
  std::vector<double> period_; //period of each CV, zero if not periodic
  std::vector<double> inv_period_;
  std::vector<double> cv_; //buffers for calculate(), to avoid allocations at every step
  std::vector<double> der_prob_;
  void updateSum();
  void sumKernels(const std::vector<double>&,const unsigned,const unsigned,double&,std::vector<double>&) const;
  OFile kernelsOfile_;
//neighbour list stuff
  bool nlist_;
  double nlist_param_; //kernels within sqrt(nlist_param_)*cutoff are in the list
  std::vector<unsigned> nlist_index_;
  std::vector<double> nlist_center_;
  unsigned nlist_steps_;
  bool nlist_update_;
  bool nlist_components_; //the nlker and nlsteps components, only with the deprecated NLIST flag
  double nlist_skin2_; //square of the largest displacement allowed, in units of nlist_sigma_min_
  std::vector<double> nlist_sigma_min_; //smallest sigma of all kernels, for each CV, at the last rebuild
//all kernels, with the same layout as the summed ones, to rebuild the list and update Zed quickly
  bool nlist_all_outdated_; //kernels_ changed since the last updateNlistAll()
  std::vector<double> nlist_all_center_;
  std::vector<double> nlist_all_inv_sigma_;
  std::vector<double> nlist_all_height_;
  std::vector<double> nlist_all_sigma_min_; //smallest sigma of all kernels, for each CV
  void updateNlistAll();
  void listKernels(const unsigned,const unsigned,std::vector<unsigned>&) const;

  bool calc_work_;
  double work_;
  double old_KDEnorm_;
  std::vector<kernel> delta_kernels_;
  double deltaSumUprob(const unsigned,const unsigned,const bool) const;

  Value* excluded_region_;
  std::vector<Value*> extra_biases_;
  bool walkers_shared_bias_;

  OFile stateOfile_;
  int wStateStride_;
  bool storeOldStates_;

  double getProbAndDerivatives(const std::vector<double>&,std::vector<double>&);
  void addKernel(const double,const std::vector<double>&,const std::vector<double>&);
  void addKernel(const double,const std::vector<double>&,const std::vector<double>&,const double); //also print to file
  unsigned getMergeableKernel(const std::vector<double>&,const unsigned,const bool all_kernels=false);
  void updateNlist(const std::vector<double>&);
  void dumpStateToFile();

public:
  explicit OPESmetad(const ActionOptions&);
  void calculate() override;
  void update() override;
  static void registerKeywords(Keywords& keys);
/// Internal state not stored in the checkpoint yet (see CHECKPOINT): the restart is file-based
  bool hasCheckpointState() const override {
    return true;
  }
  void writeCheckpoint(CheckpointWriter&) override;
  void readCheckpoint(CheckpointReader&) override;
};

struct convergence {
  static const bool explore=false;
};
typedef OPESmetad<convergence> OPESmetad_c;
PLUMED_REGISTER_ACTION(OPESmetad_c,"OPES_METAD")

//OPES_METAD_EXPLORE is very similar from the point of view of the code,
//but conceptually it is better to make it a separate BIAS action

//+PLUMEDOC BIAS OPES_METAD_EXPLORE
/*
On-the-fly probability enhanced sampling with well-tempered target distribution in exploreation mode.

On-the-fly probability enhanced sampling with well-tempered target distribution ([OPES](module_opes.md)) with well-tempered target distribution, exploration mode as discussed in the paper cited below.

This [OPES_METAD_EXPLORE](OPES_METAD_EXPLORE.md) action samples the well-tempered target distribution, that is defined via its marginal $p^{\text{WT}}(\mathbf{s})\propto [P(\mathbf{s})]^{1/\gamma}$ over some collective variables (CVs), $\mathbf{s}=\mathbf{s}(\mathbf{x})$.
While [OPES_METAD](OPES_METAD.md) does so by estimating the unbiased distribution $P(\mathbf{s})$, OPES_METAD_EXPLORE instead estimates on-the-fly the target $p^{\text{WT}}(\mathbf{s})$ and uses it to define the bias.
The bias at step $n$ is

$$
V_n(\mathbf{s}) = (\gamma-1)\frac{1}{\beta}\log\left(\frac{p^{\text{WT}}_n(\mathbf{s})}{Z_n}+\epsilon\right)\, .
$$

See the paper cited below for a complete description of the method.

Intuitively, while [OPES_METAD](OPES_METAD.md) aims at quickly converging the reweighted free energy, OPES_METAD_EXPLORE aims at quickly sampling the target well-tempered distribution.
Given enough simulation time, both will converge to the same bias potential but they do so in a qualitatively different way.
Compared to [OPES_METAD](OPES_METAD.md), OPES_METAD_EXPLORE is more similar to [METAD](METAD.md), because it allows the bias to vary significantly, thus enhancing exploration.
This goes at the expenses of a typically slower convergence of the reweight estimate.
OPES_METAD_EXPLORE can be useful e.g.~for simulating a new system with an unknown BARRIER, or for quickly testing the effectiveness of a new CV that might be degenerate.

Similarly to [OPES_METAD](OPES_METAD.md), also OPES_METAD_EXPLORE uses a kernel density estimation with the same on-the-fly compression algorithm.
The only difference is that the kernels are not weighted, since it estimates the sampled distribution and not the reweighted unbiased one.

All the options of [OPES_METAD](OPES_METAD.md) are also available in OPES_METAD_EXPLORE, except for those that modify the target distribution, since only a well-tempered target is allowed in this case.
Also here, if no STATE file was written during the simulation, the command line tool [opes_metad_state](opes_metad_state.md) can build one from the KERNELS file, for analysis only.

## Examples

The following is a minimal working example:

```plumed
cv: DISTANCE ATOMS=1,2
opes: OPES_METAD_EXPLORE ARG=cv PACE=500 BARRIER=40
PRINT STRIDE=100 FILE=COLVAR ARG=cv,opes.*
```

*/
//+ENDPLUMEDOC

struct exploration {
  static const bool explore=true;
};
typedef OPESmetad<exploration> OPESmetad_e;
PLUMED_REGISTER_ACTION(OPESmetad_e,"OPES_METAD_EXPLORE")

template <class mode>
void OPESmetad<mode>::registerKeywords(Keywords& keys) {
  Bias::registerKeywords(keys);
  keys.add("compulsory","TEMP","-1","temperature. If not set, it is taken from MD engine, but not all MD codes provide it");
  keys.add("compulsory","PACE","the frequency for kernel deposition");
  std::string info_sigma("the initial widths of the kernels");
  if(mode::explore) {
    info_sigma+=", divided by the square root of gamma";
  }
  info_sigma+=". If not set, an adaptive sigma will be used with the given ADAPTIVE_SIGMA_STRIDE";
  keys.add("compulsory","SIGMA","ADAPTIVE",info_sigma);
  keys.add("compulsory","BARRIER","the free energy barrier to be overcome. It is used to set BIASFACTOR, EPSILON, and KERNEL_CUTOFF to reasonable values");
  keys.add("compulsory","COMPRESSION_THRESHOLD","1","merge kernels if closer than this threshold, in units of sigma");
//extra options
  keys.add("optional","ADAPTIVE_SIGMA_STRIDE","number of steps for measuring adaptive sigma. Default is 10xPACE");
  keys.add("optional","SIGMA_MIN","never reduce SIGMA below this value");
  std::string info_biasfactor("the gamma bias factor used for the well-tempered target distribution. ");
  if(mode::explore) {
    info_biasfactor+="Cannot be 'inf'";
  } else {
    info_biasfactor+="Set to 'inf' for uniform flat target";
  }
  keys.add("optional","BIASFACTOR",info_biasfactor);
  keys.add("optional","EPSILON","the value of the regularization constant for the probability");
  keys.add("optional","KERNEL_CUTOFF","truncate kernels at this distance, in units of sigma. By default the truncated kernels are force-shifted, see above");
  keys.addFlag("LEGACY_KERNEL",false,"use the value-shifted kernel of PLUMED 2.9 and 2.10, for continuing a bias generated with that convention");
  keys.add("optional","NLIST_PARAMETERS","( default=3.0 ) the kernels within sqrt(NLIST_PARAMETERS)*KERNEL_CUTOFF are in the neighbor list. "
           "Larger values give a larger list, rebuilt less often. A second value is accepted for backward compatibility, but is not used");
  keys.addFlag("NLIST_OFF",false,"do not use the neighbor list for the kernels summation. The result is the same, but it can be slower when there are many kernels");
  keys.addDeprecatedFlag("NLIST","");
  keys.addDeprecatedFlag("NLIST_PACE_RESET","");
  keys.addFlag("FIXED_SIGMA",false,"do not decrease sigma as the simulation proceeds. Can be added in a RESTART, to keep in check the number of compressed kernels");
  keys.addFlag("RECURSIVE_MERGE_OFF",false,"do not recursively attempt kernel merging when a new one is added");
  keys.addFlag("NO_ZED",false,"do not normalize over the explored CV space, Z_n=1");
//kernels and state files
  keys.add("compulsory","FILE","KERNELS","a file in which the list of all deposited kernels is stored");
  keys.add("optional","FMT","specify format for KERNELS file");
  keys.add("optional","STATE_RFILE","read from this file the compressed kernels and all the info needed to RESTART the simulation");
  keys.add("optional","STATE_WFILE","write to this file the compressed kernels and all the info needed to RESTART the simulation");
  keys.add("optional","STATE_WSTRIDE","number of MD steps between writing the STATE_WFILE. Default is only on CPT events (but not all MD codes set them)");
  keys.addFlag("STORE_STATES",false,"append to STATE_WFILE instead of overwriting it each time");
//miscellaneous
  keys.addInputKeyword("optional","EXCLUDED_REGION","scalar","kernels are not deposited when the action provided here has a nonzero value, see example above");
  if(!mode::explore) {
    keys.addFlag("WALKERS_SHARED_BIAS",false,"use the mean bias plus EXTRA_BIAS over synchronous WALKERS_MPI replicas as the common deposition log weight; for a single ring polymer only");
    keys.addInputKeyword("optional","EXTRA_BIAS","scalar","consider also these other bias potentials for the internal reweighting. This can be used e.g. for sampling a custom target distribution (see example above)");
  }
  keys.addFlag("CALC_WORK",false,"calculate the total accumulated work done by the bias since last restart");
  keys.addFlag("WALKERS_MPI",false,"switch on MPI version of multiple walkers");
  keys.addFlag("SERIAL",false,"perform calculations in serial");
  keys.use("RESTART");
  keys.use("UPDATE_FROM");
  keys.use("UPDATE_UNTIL");

//output components
  keys.addOutputComponent("rct","default","scalar","estimate of c(t). log(exp(beta V)/beta, should become flat as the simulation converges. Do NOT use for reweighting");
  keys.addOutputComponent("zed","default","scalar","estimate of Z_n. should become flat once no new CV-space region is explored");
  keys.addOutputComponent("neff","default","scalar","effective sample size");
  keys.addOutputComponent("nker","default","scalar","total number of compressed kernels used to represent the bias");
  keys.addOutputComponent("work","CALC_WORK","scalar","total accumulated work done by the bias");
  keys.addOutputComponent("nlker","NLIST","scalar","number of kernels in the neighbor list");
  keys.addOutputComponent("nlsteps","NLIST","scalar","number of steps from last neighbor list update");
  if( !mode::explore ) {
    keys.addDOI("10.1021/acs.jpclett.0c00497");
    keys.addDOI("10.1016/j.revip.2017.05.001");
  } else {
    keys.addDOI("10.1021/acs.jctc.2c00152");
  }
}

template <class mode>
OPESmetad<mode>::OPESmetad(const ActionOptions& ao)
  : PLUMED_BIAS_INIT(ao)
  , isFirstStep_(true)
  , fromCheckpoint_(getRestart() && plumed.checkpointing.isRestartingFromCheckpoint())
  , counter_(1)
  , ncv_(getNumberOfArguments())
  , Zed_(1)
  , work_(0)
  , excluded_region_(NULL) {
  std::string error_in_input1("Error in input in action "+getName()+" with label "+getLabel()+": the keyword ");
  std::string error_in_input2(" could not be read correctly");

//set kbt_
  const double kB=getKBoltzmann();
  kbt_=getkBT();
  plumed_massert(std::isfinite(kbt_) && kbt_>0,"OPES requires a finite positive temperature");

//other compulsory input
  long long pace=0;
  parse("PACE",pace);
  plumed_massert(pace>0 && static_cast<unsigned long long>(pace)<=std::numeric_limits<unsigned>::max(),
                 "PACE must be greater than zero and no larger than "+std::to_string(std::numeric_limits<unsigned>::max()));
  stride_=static_cast<unsigned>(pace);

  double barrier=0;
  parse("BARRIER",barrier);
  plumed_massert(barrier>=0,"the BARRIER should be greater than zero");

  biasfactor_=barrier/kbt_;
  std::string biasfactor_str;
  parse("BIASFACTOR",biasfactor_str);
  if(biasfactor_str=="inf" || biasfactor_str=="INF") {
    biasfactor_=std::numeric_limits<double>::infinity();
    bias_prefactor_=1;
  } else {
    if(biasfactor_str.length()>0) {
      plumed_massert(Tools::convertNoexcept(biasfactor_str,biasfactor_),error_in_input1+"BIASFACTOR"+error_in_input2);
    }
    plumed_massert(biasfactor_>1,"BIASFACTOR must be greater than one (use 'inf' for uniform target)");
    bias_prefactor_=1-1./biasfactor_;
  }
  if(mode::explore) {
    plumed_massert(!std::isinf(biasfactor_),"BIASFACTOR=inf is not compatible with EXPLORE mode");
    bias_prefactor_=biasfactor_-1;
  }

  adaptive_sigma_=false;
  adaptive_sigma_stride_=0;
  parse("ADAPTIVE_SIGMA_STRIDE",adaptive_sigma_stride_);
  std::vector<std::string> sigma_str;
  parseVector("SIGMA",sigma_str);
  sigma0_.resize(ncv_);
  double dummy;
  if(sigma_str.size()==1 && !Tools::convertNoexcept(sigma_str[0],dummy)) {
    plumed_massert(sigma_str[0]=="ADAPTIVE" || sigma_str[0]=="adaptive",error_in_input1+"SIGMA"+error_in_input2);
    plumed_massert(!std::isinf(biasfactor_),"cannot use BIASFACTOR=inf with adaptive SIGMA");
    adaptive_counter_=0;
    if(adaptive_sigma_stride_==0) {
      adaptive_sigma_stride_=10*stride_;  //NB: this is arbitrary, chosen from few tests
    }
    av_cv_.resize(ncv_,0);
    av_M2_.resize(ncv_,0);
    plumed_massert(adaptive_sigma_stride_>=stride_,"better to chose ADAPTIVE_SIGMA_STRIDE > PACE");
    adaptive_sigma_=true;
  } else {
    if(sigma_str.size()!=ncv_) {
      error("SIGMA must have one value per ARG");
    }
    plumed_massert(adaptive_sigma_stride_==0,"if SIGMA is not ADAPTIVE you cannot set an ADAPTIVE_SIGMA_STRIDE");
    for(unsigned i=0; i<ncv_; i++) {
      plumed_massert(Tools::convertNoexcept(sigma_str[i],sigma0_[i]),error_in_input1+"SIGMA"+error_in_input2);
      plumed_massert(std::isfinite(sigma0_[i]) && sigma0_[i]>0,"SIGMA values must be finite and greater than zero");
      if(mode::explore) {
        sigma0_[i]*=std::sqrt(biasfactor_);  //the sigma of the target is broader Ftg(s)=1/gamma*F(s)
      }
    }
  }
  parseVector("SIGMA_MIN",sigma_min_);
  plumed_massert(sigma_min_.size()==0 || sigma_min_.size()==ncv_,"number of SIGMA_MIN does not match number of arguments");
  for(double sigma : sigma_min_) {
    plumed_massert(std::isfinite(sigma) && sigma>0,"SIGMA_MIN values must be finite and greater than zero");
  }
  if(sigma_min_.size()>0 && !adaptive_sigma_) {
    for(unsigned i=0; i<ncv_; i++) {
      plumed_massert(sigma_min_[i]<=sigma0_[i],"SIGMA_MIN should be smaller than SIGMA");
    }
  }

  epsilon_=std::exp(-barrier/bias_prefactor_/kbt_);
  parse("EPSILON",epsilon_);
  plumed_massert(epsilon_>0,"you must choose a value for EPSILON greater than zero. Is your BARRIER too high?");
  sum_weights_=std::pow(epsilon_,bias_prefactor_); //to avoid NANs we start with counter_=1 and w0=exp(beta*V0)
  sum_weights2_=sum_weights_*sum_weights_;

  double cutoff=sqrt(2.*barrier/bias_prefactor_/kbt_);
  if(mode::explore) {
    cutoff=sqrt(2.*barrier/kbt_);  //otherwise it is too small
  }
  parse("KERNEL_CUTOFF",cutoff);
  plumed_massert(cutoff>0,"you must choose a value for KERNEL_CUTOFF greater than zero");
  cutoff2_=cutoff*cutoff;
  val_at_cutoff_=std::exp(-0.5*cutoff2_);
  parseFlag("LEGACY_KERNEL",legacy_kernel_);

  threshold2_=1;
  parse("COMPRESSION_THRESHOLD",threshold2_);
  threshold2_*=threshold2_;
  if(threshold2_!=0) {
    plumed_massert(threshold2_>0 && threshold2_<cutoff2_,"COMPRESSION_THRESHOLD cannot be bigger than the KERNEL_CUTOFF");
  }

//setup neighbor list, used by default
  bool nlist_off=false;
  parseFlag("NLIST_OFF",nlist_off);
  bool nlist_flag=false; //deprecated, it only adds the nlker and nlsteps components, as in previous versions
  parseFlag("NLIST",nlist_flag);
  plumed_massert(!(nlist_off && nlist_flag),"NLIST and NLIST_OFF cannot be used together");
  nlist_=!nlist_off;
  nlist_components_=nlist_flag;
  bool nlist_pace_reset=false; //removed, the neighbor list is reset after each deposition with WALKERS_MPI
  parseFlag("NLIST_PACE_RESET",nlist_pace_reset);
  if(nlist_pace_reset) {
    warning("NLIST_PACE_RESET has no effect: the neighbor list is exact, and with WALKERS_MPI it is reset after each deposition");
  }
  std::vector<double> nlist_param;
  parseVector("NLIST_PARAMETERS",nlist_param);
  nlist_param_=3.0;//*cutoff2_ -> max distance of neighbors
  if(nlist_param.size()>0) {
    plumed_massert(!nlist_off,"NLIST_PARAMETERS cannot be used with NLIST_OFF");
    plumed_massert(nlist_param.size()<=2,"NLIST_PARAMETERS takes one value");
    plumed_massert(nlist_param[0]>1.0,"NLIST_PARAMETERS must be greater than 1");
    nlist_param_=nlist_param[0];
  }
  nlist_center_.resize(ncv_);
  nlist_steps_=0;
  nlist_update_=true;
  //the list is rebuilt before any kernel outside it can get within the cutoff,
  //i.e. when the CV moves out of a skin of (sqrt(nlist_param_)-1)*cutoff, in units of the smallest sigma
  nlist_skin2_=std::pow(std::sqrt(nlist_param_)-1,2)*cutoff2_;
  nlist_sigma_min_.resize(ncv_,std::numeric_limits<double>::max());
  nlist_all_outdated_=true;

//setup the sum of the kernels
  sum_outdated_=true;
  period_.resize(ncv_,0.);
  inv_period_.resize(ncv_,0.);
  cv_.resize(ncv_);
  der_prob_.resize(ncv_);
  for(unsigned i=0; i<ncv_; i++) {
    if(getPntrToArgument(i)->isPeriodic()) {
      period_[i]=getPntrToArgument(i)->getMaxMinusMin();
      inv_period_[i]=1./period_[i];
    }
  }

//optional stuff
  no_Zed_=false;
  parseFlag("NO_ZED",no_Zed_);
  if(no_Zed_) {
    //this makes it more gentle in the initial phase
    sum_weights_=1;
    sum_weights2_=1;
  }
  fixed_sigma_=false;
  parseFlag("FIXED_SIGMA",fixed_sigma_);
  bool recursive_merge_off=false;
  parseFlag("RECURSIVE_MERGE_OFF",recursive_merge_off);
  recursive_merge_=!recursive_merge_off;
  parseFlag("CALC_WORK",calc_work_);
  if(!calc_work_) {
    plumed.workNotComputedBy(*this,"use CALC_WORK");
  }

//options involving extra arguments
  std::vector<Value*> args;
  parseArgumentList("EXCLUDED_REGION",args);
  if(args.size()>0) {
    plumed_massert(args.size()==1,"only one characteristic function should define the region to be excluded");
    requestExtraDependencies(args);
    excluded_region_=args[0];
  }
  if(!mode::explore) {
    parseArgumentList("EXTRA_BIAS",extra_biases_);
    if(extra_biases_.size()>0) {
      requestExtraDependencies(extra_biases_);
    }
  }

  walkers_shared_bias_=false;
  if(!mode::explore) {
    parseFlag("WALKERS_SHARED_BIAS",walkers_shared_bias_);
  }

//kernels file
  std::string kernelsFileName;
  parse("FILE",kernelsFileName);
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
    plumed_massert(wStateStride_>=(int)stride_,"STATE_WSTRIDE is in units of MD steps, thus it is suggested to use a multiple of PACE");
  }
  if(stateFileName.length()>0 && wStateStride_==0) {
    wStateStride_=-1;  //will print only on CPT events (checkpoints set by some MD engines, like gromacs)
  }

//multiple walkers //TODO implement also external mw for cp2k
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

// A shared-path estimator needs one synchronous deposition group. Ordinary
// independent walkers retain their original local weights and counters.
  if(walkers_mpi && !mode::explore) {
    std::vector<int> flags(NumWalkers_);
    const int flag=walkers_shared_bias_ ? 1 : 0;
    if(comm.Get_rank()==0) {
      multi_sim_comm.Allgather(flag,flags);
    }
    comm.Bcast(flags,0);
    for(int other : flags) {
      plumed_massert(other==flag,"WALKERS_SHARED_BIAS must agree on every walker");
    }
  }
  if(walkers_shared_bias_) {
    plumed_massert(walkers_mpi,"WALKERS_SHARED_BIAS requires WALKERS_MPI");
    // Reject on every rank before the next collective, even if only one
    // walker requests an option that could skip a deposition collective.
    std::vector<int> unsupported(NumWalkers_);
    const int local_unsupported=(excluded_region_!=NULL || adaptive_sigma_) ? 1 : 0;
    if(comm.Get_rank()==0) {
      multi_sim_comm.Allgather(local_unsupported,unsupported);
    }
    comm.Bcast(unsupported,0);
    for(int flag : unsupported) {
      plumed_massert(flag==0,
                     "WALKERS_SHARED_BIAS requires explicit SIGMA and no EXCLUDED_REGION on every walker");
    }
    std::vector<double> temperatures(NumWalkers_);
    std::vector<unsigned> strides(NumWalkers_);
    if(comm.Get_rank()==0) {
      multi_sim_comm.Allgather(kbt_,temperatures);
      multi_sim_comm.Allgather(stride_,strides);
    }
    comm.Bcast(temperatures,0);
    comm.Bcast(strides,0);
    for(unsigned w=0; w<NumWalkers_; ++w) {
      plumed_massert(temperatures[w]==kbt_ && strides[w]==stride_,
                     "WALKERS_SHARED_BIAS requires identical temperatures and PACE");
    }
    log.printf("  shared-path deposition: mean bias plus mean EXTRA_BIAS; walker counts are not independent frame ESS\n");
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

//restart if needed
  bool convertKernelsToState=false;
  if(fromCheckpoint_) {
    log.printf("  RESTART from the checkpoint: the state is restored from it%s\n",restartFileName.length()>0?", STATE_RFILE is not read":"");
  } else if(getRestart()) {
    bool stateRestart=true;
    if(restartFileName.length()==0) {
      stateRestart=false;
      restartFileName=kernelsFileName;
    }
    // At a restart from a step given by the MD engine the KERNELS file is trimmed at that step before
    // being read (see RESTART). The kernel of that step is computed again, so it is removed and the first
    // update is not skipped; the STATE file written at the checkpoint of the MD engine already contains
    // it, so with STATE_RFILE it is kept (and the first update is skipped as usual).
    if(plumed.checkpointing.trimsAtRestart() && !getNoTrim()) {
      if(comm.Get_rank()==0 && walker_rank_==0) {
        plumed.checkpointing.trimAtRestart(NumWalkers_>1 ? kernelsFileName : FileBase::appendSuffix(kernelsFileName,plumed.getSuffix()),stateRestart);
      }
      comm.Barrier();
      if(walkers_mpi) {
        if(comm.Get_rank()==0) {
          multi_sim_comm.Barrier();
        }
        comm.Barrier();
      }
      if(!stateRestart) {
        isFirstStep_=false;
      }
    }
    IFile ifile;
    ifile.link(*this);
    if(ifile.FileExist(restartFileName)) {
      bool tmp_nlist=nlist_;
      nlist_=false; // NLIST is not needed while restarting
      ifile.open(restartFileName);
      log.printf("  RESTART - make sure all used options are compatible\n");
      log.printf("    restarting from: %s\n",restartFileName.c_str());
      std::string action_name=getName();
      if(stateRestart) {
        log.printf("    it should be a STATE file (not a KERNELS file)\n");
        action_name+="_state";
      } else {
        log.printf(" +++ WARNING +++ RESTART from KERNELS might be approximate, use STATE_WFILE and STATE_RFILE to restart from the exact state\n");
        action_name+="_kernels";
      }
      std::string old_action_name;
      ifile.scanField("action",old_action_name);
      plumed_massert(action_name==old_action_name,"RESTART - mismatch between old and new action name. Expected '"+action_name+"', but found '"+old_action_name+"'");
      std::string weight_mode="local";
      if(ifile.FieldExist("walker_weight_mode")) {
        ifile.scanField("walker_weight_mode",weight_mode);
      }
      plumed_massert(weight_mode==(walkers_shared_bias_ ? "shared_path" : "local"),
                     "RESTART - walker weight mode mismatch; start a new bias history");
      if(walkers_shared_bias_) {
        unsigned old_walkers=0;
        ifile.scanField("shared_path_walkers",old_walkers);
        plumed_massert(old_walkers==NumWalkers_,"RESTART - shared-path bead count mismatch");
      }
      std::string old_biasfactor_str;
      ifile.scanField("biasfactor",old_biasfactor_str);
      if(old_biasfactor_str=="inf" || old_biasfactor_str=="INF") {
        if(!std::isinf(biasfactor_)) {
          log.printf(" +++ WARNING +++ previous bias factor was inf while now it is %g\n",biasfactor_);
        }
      } else {
        double old_biasfactor;
        ifile.scanField("biasfactor",old_biasfactor);
        if(std::abs(biasfactor_-old_biasfactor)>1e-6*biasfactor_) {
          log.printf(" +++ WARNING +++ previous bias factor was %g while now it is %g. diff = %g\n",old_biasfactor,biasfactor_,biasfactor_-old_biasfactor);
        }
      }
      double old_epsilon;
      ifile.scanField("epsilon",old_epsilon);
      if(std::abs(epsilon_-old_epsilon)>1e-6*epsilon_) {
        log.printf(" +++ WARNING +++ previous epsilon was %g while now it is %g. diff = %g\n",old_epsilon,epsilon_,epsilon_-old_epsilon);
      }
      double old_cutoff;
      ifile.scanField("kernel_cutoff",old_cutoff);
      if(std::abs(cutoff-old_cutoff)>1e-6*cutoff) {
        log.printf(" +++ WARNING +++ previous kernel_cutoff was %g while now it is %g. diff = %g\n",old_cutoff,cutoff,cutoff-old_cutoff);
      }
      double old_threshold;
      const double threshold=sqrt(threshold2_);
      ifile.scanField("compression_threshold",old_threshold);
      if(std::abs(threshold-old_threshold)>1e-6*threshold) {
        log.printf(" +++ WARNING +++ previous compression_threshold was %g while now it is %g. diff = %g\n",old_threshold,threshold,threshold-old_threshold);
      }
      if(stateRestart) {
        ifile.scanField("zed",Zed_);
        ifile.scanField("sum_weights",sum_weights_);
        ifile.scanField("sum_weights2",sum_weights2_);
        if(ifile.FieldExist("log_weight_shift")) {
          ifile.scanField("log_weight_shift",log_weight_shift_);
        }
        ifile.scanField("counter",counter_);
        if(adaptive_sigma_) {
          ifile.scanField("adaptive_counter",adaptive_counter_);
          if(NumWalkers_==1) {
            for(unsigned i=0; i<ncv_; i++) {
              ifile.scanField("sigma0_"+getPntrToArgument(i)->getName(),sigma0_[i]);
              ifile.scanField("av_cv_"+getPntrToArgument(i)->getName(),av_cv_[i]);
              ifile.scanField("av_M2_"+getPntrToArgument(i)->getName(),av_M2_[i]);
            }
          } else {
            for(unsigned w=0; w<NumWalkers_; w++)
              for(unsigned i=0; i<ncv_; i++) {
                double tmp0,tmp1,tmp2;
                const std::string arg_iw=getPntrToArgument(i)->getName()+"_"+std::to_string(w);
                ifile.scanField("sigma0_"+arg_iw,tmp0);
                ifile.scanField("av_cv_"+arg_iw,tmp1);
                ifile.scanField("av_M2_"+arg_iw,tmp2);
                if(w==walker_rank_) {
                  sigma0_[i]=tmp0;
                  av_cv_[i]=tmp1;
                  av_M2_[i]=tmp2;
                }
              }
          }
        }
      }
      for(unsigned i=0; i<ncv_; i++) {
        if(getPntrToArgument(i)->isPeriodic()) {
          std::string arg_min,arg_max;
          getPntrToArgument(i)->getDomain(arg_min,arg_max);
          std::string file_min,file_max;
          ifile.scanField("min_"+getPntrToArgument(i)->getName(),file_min);
          ifile.scanField("max_"+getPntrToArgument(i)->getName(),file_max);
          plumed_massert(file_min==arg_min,"RESTART - mismatch between old and new ARG periodicity");
          plumed_massert(file_max==arg_max,"RESTART - mismatch between old and new ARG periodicity");
        }
      }
      if(stateRestart) {
        double time;
        while(ifile.scanField("time",time)) {
          std::vector<double> center(ncv_);
          std::vector<double> sigma(ncv_);
          double height;
          for(unsigned i=0; i<ncv_; i++) {
            ifile.scanField(getPntrToArgument(i)->getName(),center[i]);
          }
          for(unsigned i=0; i<ncv_; i++) {
            ifile.scanField("sigma_"+getPntrToArgument(i)->getName(),sigma[i]);
          }
          ifile.scanField("height",height);
          ifile.scanField();
          kernels_.emplace_back(height,center,sigma);
        }
        log.printf("    a total of %lu kernels where read\n",kernels_.size());
      } else {
        ifile.allowIgnoredFields(); //this allows for multiple restart, but without checking for consistency between them!
        double time;
        while(ifile.scanField("time",time)) {
          std::vector<double> center(ncv_);
          std::vector<double> sigma(ncv_);
          double height;
          double logweight;
          for(unsigned i=0; i<ncv_; i++) {
            ifile.scanField(getPntrToArgument(i)->getName(),center[i]);
          }
          for(unsigned i=0; i<ncv_; i++) {
            ifile.scanField("sigma_"+getPntrToArgument(i)->getName(),sigma[i]);
          }
          ifile.scanField("height",height);
          ifile.scanField("logweight",logweight);
          double fileShift=0.0;
          if(ifile.FieldExist("height_log_scale")) {
            ifile.scanField("height_log_scale",fileShift);
          }
          ifile.scanField();
          rescaleWeights(fileShift);
          if(logweight-log_weight_shift_>300.0) {
            rescaleWeights(logweight);
          }
          if(counter_==(1+walker_rank_) && adaptive_sigma_ && height>0.0) {
            //the first kernel has sigma=s*sigma0, where s is the rescaling at the first deposition,
            //and height=w*prod_i(sigma0_i/sigma_i)=w/s^ncv, with w=1 for EXPLORE, so s can be recovered
            //(exactly, unless SIGMA_MIN was used)
            const double prod_ratio=mode::explore ? height : std::exp(std::log(height)+(fileShift-logweight));
            const double s=std::pow(prod_ratio,-1./ncv_);
            for(unsigned i=0; i<ncv_; i++) {
              sigma0_[i]=sigma[i]/s;
            }
          }
          if(!mode::explore) {
            height*=std::exp(fileShift-log_weight_shift_);
          }
          addKernel(height,center,sigma);
          const double weight=std::exp(logweight-log_weight_shift_);
          sum_weights_+=weight; //this sum is slightly inaccurate, because when printing some precision is lost
          sum_weights2_+=weight*weight;
          counter_++;
        }
        if(!mode::explore && counter_>1 && kernels_.empty()) {
          error("all OPES KERNELS heights are zero. Remove any large negative offset from EXTRA_BIAS before generating KERNELS");
        }
        KDEnorm_=mode::explore?counter_:sum_weights_;
        if(!no_Zed_ && !kernels_.empty()) {
          //all kernels evaluated at all centers, with the kernel sum used for the bias (nlist_ is off here).
          //Each MPI process takes a contiguous share of the centers, split among the OpenMP threads
          updateSum();
          const unsigned size=kernels_.size();
          const unsigned share=(size+NumParallel_-1)/NumParallel_;
          const unsigned begin=std::min(rank_*share,size);
          const unsigned end=std::min(begin+share,size);
          double sum_uprob=0;
          std::vector<double> thread_sum(NumOMP_,0.); //summed in thread order, to be reproducible
          #pragma omp parallel num_threads(NumOMP_)
          {
            std::vector<double> unused_der(ncv_); //derivatives are not needed
            double omp_sum=0;
            #pragma omp for schedule(static) nowait
            for(unsigned k=begin; k<end; k++) {
              sumKernels(kernels_[k].center,0,size,omp_sum,unused_der);
            }
            thread_sum[OpenMP::getThreadNum()]=omp_sum;
          }
          sum_uprob=std::accumulate(thread_sum.begin(),thread_sum.end(),sum_uprob);
          if(NumParallel_>1) {
            comm.Sum(sum_uprob);
          }
          Zed_=sum_uprob/KDEnorm_/kernels_.size();
          sum_outdated_=true; //the neighbor list, if any, is not set yet
        }
        log.printf("    a total of %llu kernels where read, and compressed to %lu\n",counter_-1,kernels_.size());
        convertKernelsToState=true;
      }
      ifile.reset(false);
      ifile.close();
      nlist_=tmp_nlist;
    } else { //same behaviour as METAD
      plumed_merror("RESTART requested, but file '"+restartFileName+"' was not found!\n  Set RESTART=NO or provide a restart file");
    }
    if(NumWalkers_>1) { //make sure that all walkers are doing the same thing
      const unsigned kernels_size=kernels_.size();
      std::vector<unsigned> all_kernels_size(NumWalkers_);
      if(comm.Get_rank()==0) {
        multi_sim_comm.Allgather(kernels_size,all_kernels_size);
      }
      comm.Bcast(all_kernels_size,0);
      bool same_number_of_kernels=true;
      for(unsigned w=1; w<NumWalkers_; w++)
        if(all_kernels_size[0]!=all_kernels_size[w]) {
          same_number_of_kernels=false;
        }
      plumed_massert(same_number_of_kernels,"RESTART - not all walkers are reading the same file!");
    }
  } else if(restartFileName.length()>0) {
    log.printf(" +++ WARNING +++ the provided STATE_RFILE will be ignored, since RESTART was not requested\n");
  }

//sync all walkers to avoid opening files before reading is over (see also METAD)
  comm.Barrier();
  if(comm.Get_rank()==0 && walkers_mpi) {
    multi_sim_comm.Barrier();
  }

//setup output kernels file
  kernelsOfile_.link(*this);
  if(NumWalkers_>1) {
    if(walker_rank_>0) {
      kernelsFileName="/dev/null";  //only first walker writes on file
    }
    kernelsOfile_.enforceSuffix("");
  }
  kernelsOfile_.open(kernelsFileName);
  if(fmt.length()>0) {
    kernelsOfile_.fmtField(" "+fmt);
  }
  kernelsOfile_.setHeavyFlush(); //do I need it?
  //define and set const fields
  if(walkers_shared_bias_) {
    kernelsOfile_.addConstantField("walker_weight_mode");
    kernelsOfile_.addConstantField("shared_path_walkers");
    kernelsOfile_.printField("walker_weight_mode","shared_path");
    kernelsOfile_.printField("shared_path_walkers",NumWalkers_);
  }
  kernelsOfile_.addConstantField("action");
  kernelsOfile_.addConstantField("biasfactor");
  kernelsOfile_.addConstantField("epsilon");
  kernelsOfile_.addConstantField("kernel_cutoff");
  kernelsOfile_.addConstantField("compression_threshold");
  for(unsigned i=0; i<ncv_; i++) {
    kernelsOfile_.setupPrintValue(getPntrToArgument(i));
  }
  kernelsOfile_.printField("action",getName()+"_kernels");
  kernelsOfile_.printField("biasfactor",biasfactor_);
  kernelsOfile_.printField("epsilon",epsilon_);
  kernelsOfile_.printField("kernel_cutoff",sqrt(cutoff2_));
  kernelsOfile_.printField("compression_threshold",sqrt(threshold2_));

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
    if(convertKernelsToState) {
      dumpStateToFile();
    }
  }

//set initial old values
  KDEnorm_=mode::explore?counter_:sum_weights_;
  old_KDEnorm_=KDEnorm_;

//add and set output components
  addComponent("rct");
  componentIsNotPeriodic("rct");
  getPntrToComponent("rct")->set(logMeanWeight());
  addComponent("zed");
  componentIsNotPeriodic("zed");
  getPntrToComponent("zed")->set(Zed_);
  addComponent("neff");
  componentIsNotPeriodic("neff");
  getPntrToComponent("neff")->set(effectiveSampleSize());
  addComponent("nker");
  componentIsNotPeriodic("nker");
  getPntrToComponent("nker")->set(kernels_.size());
  if(calc_work_) {
    addComponent("work");
    componentIsNotPeriodic("work");
  }
  if(nlist_components_) {
    addComponent("nlker");
    componentIsNotPeriodic("nlker");
    addComponent("nlsteps");
    componentIsNotPeriodic("nlsteps");
  }

//printing some info
  log.printf("  temperature = %g\n",kbt_/kB);
  log.printf("  beta = %g\n",1./kbt_);
  log.printf("  depositing new kernels with PACE = %u\n",stride_);
  log.printf("  expected BARRIER is %g\n",barrier);
  log.printf("  using target distribution with BIASFACTOR gamma = %g\n",biasfactor_);
  if(std::isinf(biasfactor_)) {
    log.printf("    (thus a uniform flat target distribution, no well-tempering)\n");
  }
  if(excluded_region_!=NULL) {
    log.printf(" -- EXCLUDED_REGION: kernels will be deposited only when '%s' is equal to zero\n",excluded_region_->getName().c_str());
  }
  if(extra_biases_.size()>0) {
    log.printf(" -- EXTRA_BIAS: ");
    for(unsigned e=0; e<extra_biases_.size(); e++) {
      log.printf("%s ",extra_biases_[e]->getName().c_str());
    }
    log.printf("will be reweighted\n");
  }
  if(adaptive_sigma_) {
    log.printf("  adaptive SIGMA will be used, with ADAPTIVE_SIGMA_STRIDE = %u\n",adaptive_sigma_stride_);
    unsigned x=std::ceil(adaptive_sigma_stride_/stride_);
    log.printf("    thus the first x kernel depositions will be skipped, x = ADAPTIVE_SIGMA_STRIDE/PACE = %u\n",x);
  } else {
    log.printf("  kernels have initial SIGMA = ");
    for(unsigned i=0; i<ncv_; i++) {
      log.printf(" %g",sigma0_[i]);
    }
    log.printf("\n");
  }
  if(sigma_min_.size()>0) {
    log.printf("  kernels have a SIGMA_MIN = ");
    for(unsigned i=0; i<ncv_; i++) {
      log.printf(" %g",sigma_min_[i]);
    }
    log.printf("\n");
  }
  if(fixed_sigma_) {
    log.printf(" -- FIXED_SIGMA: sigma will not decrease as the simulation proceeds\n");
  }
  log.printf("  kernels are truncated with KERNELS_CUTOFF = %g\n",cutoff);
  log.printf("  kernel convention: %s\n",legacy_kernel_ ? "value-shifted (LEGACY_KERNEL)" : "force-shifted");
  if(cutoff<3.5) {
    log.printf(" +++ WARNING +++ probably kernels are truncated too much\n");
  }
  log.printf("  the value at cutoff is = %g\n",val_at_cutoff_);
  log.printf("  regularization EPSILON = %g\n",epsilon_);
  if(val_at_cutoff_>epsilon_*(1+1e-6)) {
    log.printf(" +++ WARNING +++ the KERNEL_CUTOFF might be too small for the given EPSILON\n");
  }
  log.printf("  kernels will be compressed when closer than COMPRESSION_THRESHOLD = %g\n",sqrt(threshold2_));
  if(threshold2_==0) {
    log.printf(" +++ WARNING +++ kernels will never merge, expect slowdowns\n");
  }
  if(!recursive_merge_) {
    log.printf(" -- RECURSIVE_MERGE_OFF: only one merge for each new kernel will be attempted. This is faster only if total number of kernels does not grow too much\n");
  }
  if(nlist_) {
    log.printf("  kernels are summed using a neighbor list, with NLIST_PARAMETERS = %g (NLIST_OFF to disable it)\n",nlist_param_);
    if(nlist_param.size()==2) {
      log.printf(" +++ WARNING +++ the second of NLIST_PARAMETERS is not used anymore, the neighbor list is now exact\n");
    }
    if(nlist_flag) {
      log.printf(" -- NLIST: this flag is not needed anymore, the neighbor list is used by default\n");
    }
  } else {
    log.printf(" -- NLIST_OFF: all kernels are summed, without a neighbor list\n");
  }
  if(no_Zed_) {
    log.printf(" -- NO_ZED: using fixed normalization factor = %g\n",Zed_);
  }
  if(wStateStride_>0) {
    log.printf("  state checkpoints are written on file %s every %d MD steps\n",stateFileName.c_str(),wStateStride_);
  }
  if(wStateStride_==-1) {
    log.printf("  state checkpoints are written on file %s only on CPT events (or never if MD code does define them!)\n",stateFileName.c_str());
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
  log<<plumed.cite("M. Invernizzi and M. Parrinello, J. Phys. Chem. Lett. 11, 2731-2736 (2020)");
  if(mode::explore || adaptive_sigma_) {
    log<<plumed.cite("M. Invernizzi and M. Parrinello, J. Chem. Theory Comput. 18, 3988-3996 (2022)");
  }
  log.printf("\n");
}

template <class mode>
void OPESmetad<mode>::calculate() {
//get cv
  std::vector<double>& cv=cv_;
  for(unsigned i=0; i<ncv_; i++) {
    cv[i]=getArgument(i);
  }

//check neighbor list
  if(nlist_) {
    nlist_steps_++;
    if(getExchangeStep()) {
      nlist_update_=true;
    } else {
      //kernels outside the list cannot be within the cutoff as long as this displacement is within the skin
      double norm2=0;
      for(unsigned i=0; i<ncv_; i++) {
        double diff=cv[i]-nlist_center_[i];
        diff-=period_[i]*std::nearbyint(diff*inv_period_[i]); //zero for non-periodic CVs
        const double dist_i=diff/nlist_sigma_min_[i];
        norm2+=dist_i*dist_i;
      }
      if(norm2>nlist_skin2_) {
        nlist_update_=true;
      }
    }
    if(nlist_update_) {
      updateNlist(cv);
    }
  }

//set bias and forces
  std::vector<double>& der_prob=der_prob_;
  std::fill(der_prob.begin(),der_prob.end(),0.);
  const double prob=getProbAndDerivatives(cv,der_prob);
  const double bias=kbt_*bias_prefactor_*std::log(prob/Zed_+epsilon_);
  setBias(bias);
  for(unsigned i=0; i<ncv_; i++) {
    setOutputForce(i,-kbt_*bias_prefactor_/(prob/Zed_+epsilon_)*der_prob[i]/Zed_);
  }
}

template <class mode>
void OPESmetad<mode>::update() {
  if(isFirstStep_) { //same in MetaD, useful for restarts?
    isFirstStep_=false;
    return;
  }

//update variance if adaptive sigma
  if(adaptive_sigma_) {
    adaptive_counter_++;
    unsigned tau=adaptive_sigma_stride_;
    if(adaptive_counter_<adaptive_sigma_stride_) {
      tau=adaptive_counter_;
    }
    for(unsigned i=0; i<ncv_; i++) {
      //Welford's online algorithm for standard deviation
      const double cv_i=getArgument(i);
      const double diff_i=difference(i,av_cv_[i],cv_i);
      av_cv_[i]+=diff_i/tau; //exponentially decaying average
      av_M2_[i]+=diff_i*difference(i,av_cv_[i],cv_i);
    }
    if(adaptive_counter_<adaptive_sigma_stride_ && counter_==1) { //counter_>1 if restarting
      return;  //do not apply bias before having measured sigma
    }
  }

//do update. A walker in the EXCLUDED_REGION does not deposit, but it still takes part in the
//communication with the other walkers, which might deposit
  const bool deposit=(excluded_region_==NULL || excluded_region_->get()==0);
  std::vector<int> all_deposit(NumWalkers_,deposit?1:0);
  if(NumWalkers_>1 && getStep()%stride_==0) {
    if(comm.Get_rank()==0) {
      multi_sim_comm.Allgather(deposit?1:0,all_deposit);
    }
    comm.Bcast(all_deposit,0);
  }
  const unsigned num_deposit=std::count(all_deposit.begin(),all_deposit.end(),1);
  if(getStep()%stride_==0 && num_deposit>0) {
    delta_kernels_.clear();
    unsigned old_nker=kernels_.size();

    //get new kernel height
    double log_weight=getOutputQuantity(0)/kbt_; //first value is always the current bias
    for(unsigned e=0; e<extra_biases_.size(); e++) {
      log_weight+=extra_biases_[e]->get()/kbt_;  //extra biases contribute to the weight
    }
    if(walkers_shared_bias_) {
      if(comm.Get_rank()==0) {
        multi_sim_comm.Sum(log_weight);
        log_weight/=NumWalkers_;
      }
      comm.Bcast(log_weight,0);
    }
    double largestLogWeight=deposit ? log_weight : -std::numeric_limits<double>::infinity();
    if(NumWalkers_>1) {
      if(comm.Get_rank()==0) {
        multi_sim_comm.Max(largestLogWeight);
      }
      comm.Bcast(largestLogWeight,0);
    }
    const bool kernelsPruned=largestLogWeight-log_weight_shift_>300.0 && rescaleWeights(largestLogWeight);
    if(kernelsPruned && nlist_) {
      std::vector<double> center(ncv_);
      for(unsigned i=0; i<ncv_; ++i) {
        center[i]=getArgument(i);
      }
      updateNlist(center);
    }
    old_KDEnorm_=KDEnorm_;
    double height=deposit ? std::exp(log_weight-log_weight_shift_) : 0.0;

    //update sum_weights_ and neff
    double sum_heights=height;
    double sum_heights2=height*height;
    if(NumWalkers_>1) {
      if(comm.Get_rank()==0) {
        multi_sim_comm.Sum(sum_heights);
        multi_sim_comm.Sum(sum_heights2);
      }
      comm.Bcast(sum_heights,0);
      comm.Bcast(sum_heights2,0);
    }
    if(!mode::explore && kernels_.empty() && sum_heights==0.0) {
      error("OPES cannot deposit a kernel because all new weights underflowed to zero. Remove any large negative offset from EXTRA_BIAS");
    }
    const bool first_deposition=(counter_==1);
    counter_+=num_deposit;
    sum_weights_+=sum_heights;
    sum_weights2_+=sum_heights2;
    const double neff=effectiveSampleSize();
    getPntrToComponent("rct")->set(logMeanWeight());
    getPntrToComponent("neff")->set(neff);
    if(mode::explore) {
      KDEnorm_=counter_;
      height=1; //plain KDE, bias reweight does not enter here
    } else {
      KDEnorm_=sum_weights_;
    }

    //if needed, rescale sigma and height
    std::vector<double> sigma=sigma0_;
    if(adaptive_sigma_) {
      const double factor=mode::explore?1:biasfactor_;
      if(first_deposition) {
        for(unsigned i=0; i<ncv_; i++) {
          av_M2_[i]*=biasfactor_;  //from unbiased, thus must be adjusted
        }
        for(unsigned i=0; i<ncv_; i++) {
          sigma0_[i]=std::sqrt(av_M2_[i]/adaptive_counter_/factor);
        }
        if(sigma_min_.size()==0) {
          for(unsigned i=0; i<ncv_; i++) {
            plumed_massert(sigma0_[i]>1e-6,"ADAPTIVE SIGMA is suspiciously small for CV i="+std::to_string(i)+"\nManually provide SIGMA or set a safe SIGMA_MIN to avoid possible issues");
          }
        } else {
          for(unsigned i=0; i<ncv_; i++) {
            sigma0_[i]=std::max(sigma0_[i],sigma_min_[i]);
          }
        }
      }
      for(unsigned i=0; i<ncv_; i++) {
        sigma[i]=std::sqrt(av_M2_[i]/adaptive_counter_/factor);
      }
      if(sigma_min_.size()==0) {
        for(unsigned i=0; i<ncv_; i++) {
          if(sigma[i]<1e-6) {
            log.printf("+++ WARNING +++ the ADAPTIVE SIGMA is suspiciously small, you should set a safe SIGMA_MIN. 1e-6 will be used here\n");
            sigma[i]=1e-6;
            sigma_min_.resize(ncv_,1e-6);
          }
        }
      } else {
        for(unsigned i=0; i<ncv_; i++) {
          sigma[i]=std::max(sigma[i],sigma_min_[i]);
        }
      }
    }
    if(!fixed_sigma_) {
      const double size=mode::explore?counter_:neff; //for EXPLORE neff is not relevant
      const double s_rescaling=std::pow(size*(ncv_+2.)/4.,-1./(4+ncv_));
      for(unsigned i=0; i<ncv_; i++) {
        sigma[i]*=s_rescaling;
      }
      if(sigma_min_.size()>0) {
        for(unsigned i=0; i<ncv_; i++) {
          sigma[i]=std::max(sigma[i],sigma_min_[i]);
        }
      }
    }
    //the height should be divided by sqrt(2*pi)*sigma0_,
    //but this overall factor would be canceled when dividing by Zed
    //thus we skip it altogether, but keep any other sigma rescaling
    for(unsigned i=0; i<ncv_; i++) {
      height*=(sigma0_[i]/sigma[i]);
    }

    //get new kernel center
    std::vector<double> center(ncv_);
    for(unsigned i=0; i<ncv_; i++) {
      center[i]=getArgument(i);
    }

    //add new kernel(s)
    if(NumWalkers_==1) {
      addKernel(height,center,sigma,log_weight);
    } else {
      std::vector<double> all_height(NumWalkers_,0.0);
      std::vector<double> all_center(NumWalkers_*ncv_,0.0);
      std::vector<double> all_sigma(NumWalkers_*ncv_,0.0);
      std::vector<double> all_logweight(NumWalkers_,0.0);
      if(comm.Get_rank()==0) {
        multi_sim_comm.Allgather(height,all_height);
        multi_sim_comm.Allgather(center,all_center);
        multi_sim_comm.Allgather(sigma,all_sigma);
        multi_sim_comm.Allgather(log_weight,all_logweight);
      }
      comm.Bcast(all_height,0);
      comm.Bcast(all_center,0);
      comm.Bcast(all_sigma,0);
      comm.Bcast(all_logweight,0);
      if(nlist_) {
        //gather all the nlist_index_, so merging can be done using it
        std::vector<int> all_nlist_size(NumWalkers_);
        if(comm.Get_rank()==0) {
          all_nlist_size[walker_rank_]=nlist_index_.size();
          multi_sim_comm.Sum(all_nlist_size);
        }
        comm.Bcast(all_nlist_size,0);
        unsigned tot_size=0;
        for(unsigned w=0; w<NumWalkers_; w++) {
          tot_size+=all_nlist_size[w];
        }
        if(tot_size>0) {
          std::vector<int> disp(NumWalkers_);
          for(unsigned w=0; w<NumWalkers_-1; w++) {
            disp[w+1]=disp[w]+all_nlist_size[w];
          }
          std::vector<unsigned> all_nlist_index(tot_size);
          if(comm.Get_rank()==0) {
            multi_sim_comm.Allgatherv(nlist_index_,all_nlist_index,&all_nlist_size[0],&disp[0]);
          }
          comm.Bcast(all_nlist_index,0);
          std::set<unsigned> nlist_index_set(all_nlist_index.begin(),all_nlist_index.end()); //remove duplicates and sort
          nlist_index_.assign(nlist_index_set.begin(),nlist_index_set.end());
          sum_outdated_=true;
        }
      }
      for(unsigned w=0; w<NumWalkers_; w++) {
        std::vector<double> center_w(all_center.begin()+ncv_*w,all_center.begin()+ncv_*(w+1));
        std::vector<double> sigma_w(all_sigma.begin()+ncv_*w,all_sigma.begin()+ncv_*(w+1));
        if(all_deposit[w]) {
          addKernel(all_height[w],center_w,sigma_w,all_logweight[w]);
        }
      }
    }
    getPntrToComponent("nker")->set(kernels_.size());
    if(nlist_) {
      if(nlist_components_) {
        getPntrToComponent("nlker")->set(nlist_index_.size());
      }
      if(NumWalkers_>1) { //the list is now the union of the walkers' lists, needed only for the merges
        nlist_update_=true;
      }
    }

    //update Zed_
    if(!no_Zed_ && !kernels_.empty()) {
      double sum_uprob=0;
      const double ks=kernels_.size(); //in double, since ks*ks overflows an unsigned for more than 65535 kernels
      const double ds=delta_kernels_.size();
      const bool few_kernels=(ks*ks<(3*ks*ds+2*ds*ds*NumParallel_+100)); //this seems reasonable, but is not rigorous...
      if(kernelsPruned || few_kernels) {
        std::vector<double> thread_sum(NumOMP_,0.); //summed in thread order, to be reproducible
        #pragma omp parallel num_threads(NumOMP_)
        {
          double omp_sum=0;
          #pragma omp for schedule(static) nowait
          for(unsigned k=rank_; k<kernels_.size(); k+=NumParallel_)
            for(unsigned kk=0; kk<kernels_.size(); kk++) {
              omp_sum+=evaluateKernel(kernels_[kk],kernels_[k].center);
            }
          thread_sum[OpenMP::getThreadNum()]=omp_sum;
        }
        sum_uprob=std::accumulate(thread_sum.begin(),thread_sum.end(),sum_uprob);
        if(NumParallel_>1) {
          comm.Sum(sum_uprob);
        }
      } else {
        // Here instead of redoing the full summation, we add only the changes, knowing that
        // uprob = old_uprob + delta_uprob
        // and we also need to consider that in the new sum there are some novel centers and some disappeared ones
        // All kernels are used: the summed ones without the neighbor list, otherwise the copy used to rebuild the list,
        // since a merged kernel changes the sum also at centers outside the list.
        // Each MPI process takes a contiguous share of them, split in blocks among the OpenMP threads
        const bool all=nlist_;
        if(all && nlist_all_outdated_) {
          updateNlistAll();
        }
        if(!all && sum_outdated_) {
          updateSum();
        }
        const unsigned size=all?nlist_all_height_.size():sum_height_.size();
        const unsigned share=(size+NumParallel_-1)/NumParallel_;
        const unsigned begin=std::min(rank_*share,size);
        const unsigned end=std::min(begin+share,size);
        constexpr unsigned omp_block=64;
        double delta_sum_uprob=0;
        if(NumOMP_==1 || end-begin<2*NumOMP_*omp_block) {
          delta_sum_uprob=deltaSumUprob(begin,end,all);
        } else {
          const unsigned nblocks=(end-begin+omp_block-1)/omp_block;
          std::vector<double> thread_sum(NumOMP_,0.); //summed in thread order, to be reproducible
          #pragma omp parallel num_threads(NumOMP_)
          {
            double omp_sum=0;
            #pragma omp for schedule(static) nowait
            for(unsigned n=0; n<nblocks; n++) {
              const unsigned b=begin+n*omp_block;
              omp_sum+=deltaSumUprob(b,std::min(b+omp_block,end),all);
            }
            thread_sum[OpenMP::getThreadNum()]=omp_sum;
          }
          delta_sum_uprob=std::accumulate(thread_sum.begin(),thread_sum.end(),delta_sum_uprob);
        }
        if(NumParallel_>1) {
          comm.Sum(delta_sum_uprob);
        }
        std::vector<double> thread_delta(NumOMP_,0.); //summed in thread order, to be reproducible
        #pragma omp parallel num_threads(NumOMP_)
        {
          double omp_delta=0;
          #pragma omp for schedule(static) nowait
          for(unsigned d=0; d<delta_kernels_.size(); d++) {
            for(unsigned dd=0; dd<delta_kernels_.size(); dd++) {
              //now subtract the delta_uprob added before, but not needed
              const double sign=delta_kernels_[d].height<0?-1:1;
              omp_delta-=sign*evaluateKernel(delta_kernels_[dd],delta_kernels_[d].center);
            }
          }
          thread_delta[OpenMP::getThreadNum()]=omp_delta;
        }
        delta_sum_uprob=std::accumulate(thread_delta.begin(),thread_delta.end(),delta_sum_uprob);
        sum_uprob=Zed_*old_KDEnorm_*old_nker+delta_sum_uprob;
      }
      Zed_=sum_uprob/KDEnorm_/kernels_.size();
      getPntrToComponent("zed")->set(Zed_);
    }

    //calculate work if requested
    if(calc_work_) {
      std::vector<double> dummy(ncv_); //derivatives are not actually needed
      const double prob=getProbAndDerivatives(center,dummy);
      const double new_bias=kbt_*bias_prefactor_*std::log(prob/Zed_+epsilon_);
      work_+=new_bias-getOutputQuantity(0);
      getPntrToComponent("work")->set(work_);
    }
  }

//dump state if requested
  if( (wStateStride_>0 && getStep()%wStateStride_==0) || (wStateStride_==-1 && getCPT()) ) {
    dumpStateToFile();
  }
}

template <class mode>
double OPESmetad<mode>::getProbAndDerivatives(const std::vector<double>& cv,std::vector<double>& der_prob) {
  if(sum_outdated_) {
    updateSum();
  }
  //each MPI process sums a contiguous share of the kernels, split in blocks among the OpenMP threads
  const unsigned size=sum_height_.size();
  const unsigned share=(size+NumParallel_-1)/NumParallel_;
  const unsigned begin=std::min(rank_*share,size);
  const unsigned end=std::min(begin+share,size);
  constexpr unsigned omp_block=64;
  double prob=0.0;
  if(NumOMP_==1 || end-begin<2*NumOMP_*omp_block) {
    sumKernels(cv,begin,end,prob,der_prob);
  } else {
    const unsigned nblocks=(end-begin+omp_block-1)/omp_block;
    //the threads are summed in thread order, so that the result does not change from run to run
    std::vector<double> thread_prob(NumOMP_,0.);
    std::vector<std::vector<double>> thread_deriv(NumOMP_);
    #pragma omp parallel num_threads(NumOMP_)
    {
      double omp_prob=0;
      std::vector<double>& omp_deriv=thread_deriv[OpenMP::getThreadNum()];
      omp_deriv.assign(ncv_,0.);
      #pragma omp for schedule(static) nowait
      for(unsigned n=0; n<nblocks; n++) {
        const unsigned b=begin+n*omp_block;
        sumKernels(cv,b,std::min(b+omp_block,end),omp_prob,omp_deriv);
      }
      thread_prob[OpenMP::getThreadNum()]=omp_prob;
    }
    for(unsigned t=0; t<NumOMP_; t++) {
      prob+=thread_prob[t];
      for(unsigned i=0; i<thread_deriv[t].size(); i++) {
        der_prob[i]+=thread_deriv[t][i];
      }
    }
  }
  if(NumParallel_>1) {
    comm.Sum(prob);
    comm.Sum(der_prob);
  }
//normalize the estimate
  prob/=KDEnorm_;
  for(unsigned i=0; i<ncv_; i++) {
    der_prob[i]/=KDEnorm_;
  }

  return prob;
}

template <class mode>
void OPESmetad<mode>::updateSum() {
  const unsigned size=nlist_?nlist_index_.size():kernels_.size();
  sum_center_.resize(ncv_*size);
  sum_inv_sigma_.resize(ncv_*size);
  sum_height_.resize(size);
  for(unsigned k=0; k<size; k++) {
    const kernel& G=kernels_[nlist_?nlist_index_[k]:k];
    sum_height_[k]=G.height;
    for(unsigned i=0; i<ncv_; i++) {
      sum_center_[i*size+k]=G.center[i];
      sum_inv_sigma_[i*size+k]=1./G.sigma[i];
    }
  }
  sum_outdated_=false;
}

template <class mode>
void OPESmetad<mode>::sumKernels(const std::vector<double>& cv,const unsigned begin,const unsigned end,double& prob,std::vector<double>& der_prob) const {
  //adds the summed kernels from begin to end to prob and der_prob (not normalized).
  //For a block of kernels, the squared distances are first computed for all of them, without branches,
  //then only the few within the cutoff are evaluated. The result is the same as summing one kernel at a time
  constexpr unsigned block=128;
  double norm2[block];
  const unsigned size=sum_height_.size();
  for(unsigned b=begin; b<end; b+=block) {
    const unsigned nb=std::min(block,end-b);
    for(unsigned k=0; k<nb; k++) {
      norm2[k]=0;
    }
    for(unsigned i=0; i<ncv_; i++) {
      const double* center_i=&sum_center_[i*size+b];
      const double* inv_sigma_i=&sum_inv_sigma_[i*size+b];
      const double cv_i=cv[i];
      if(period_[i]>0) {
        const double period=period_[i];
        const double inv_period=inv_period_[i];
        //unlike Tools::pbc, nearbyint has no branches: it is a single instruction on aarch64 and on x86 with SSE4.1
        for(unsigned k=0; k<nb; k++) {
          double diff=cv_i-center_i[k];
          diff-=period*std::nearbyint(diff*inv_period);
          const double dist=diff*inv_sigma_i[k];
          norm2[k]+=dist*dist;
        }
      } else {
        for(unsigned k=0; k<nb; k++) {
          const double dist=(cv_i-center_i[k])*inv_sigma_i[k];
          norm2[k]+=dist*dist;
        }
      }
    }
    for(unsigned k=0; k<nb; k++) {
      if(norm2[k]>=cutoff2_) {
        continue;
      }
      const double height=sum_height_[b+k];
      const double gaussian=std::exp(-0.5*norm2[k]);
      double der_val;
      if(legacy_kernel_) {
        der_val=height*gaussian;
        prob+=der_val-height*val_at_cutoff_;
      } else {
        der_val=height*(gaussian-val_at_cutoff_);
        prob+=der_val-height*val_at_cutoff_*0.5*(cutoff2_-norm2[k]);
      }
      for(unsigned i=0; i<ncv_; i++) {
        double diff=cv[i]-sum_center_[i*size+b+k];
        if(period_[i]>0) {
          diff-=period_[i]*std::nearbyint(diff*inv_period_[i]);
        }
        const double inv_sigma=sum_inv_sigma_[i*size+b+k];
        der_prob[i]-=diff*inv_sigma*inv_sigma*der_val; //NB: we accumulate the derivative into der_prob
      }
    }
  }
}

template <class mode>
double OPESmetad<mode>::deltaSumUprob(const unsigned begin,const unsigned end,const bool all) const {
  //change of the sum of all kernels evaluated at all centers due to the delta_kernels_, for the kernels from
  //begin to end: the delta kernels evaluated at the centers of these kernels, plus these kernels evaluated at the
  //centers of the delta kernels (minus, for those that are gone). The kernels are the summed ones, or with all=true
  //the nlist_all_ ones. As in sumKernels(), the squared distances of a block of kernels are computed without
  //branches, both in units of the delta kernel sigma and of their own sigma
  const std::vector<double>& center=all?nlist_all_center_:sum_center_;
  const std::vector<double>& inv_sigma=all?nlist_all_inv_sigma_:sum_inv_sigma_;
  const std::vector<double>& height=all?nlist_all_height_:sum_height_;
  constexpr unsigned block=128;
  double norm2_d[block]; //in units of the delta kernel sigma
  double norm2_k[block]; //in units of their own sigma
  const unsigned size=height.size();
  double delta_sum_uprob=0;
  for(unsigned b=begin; b<end; b+=block) {
    const unsigned nb=std::min(block,end-b);
    for(const kernel& D : delta_kernels_) {
      for(unsigned k=0; k<nb; k++) {
        norm2_d[k]=0;
        norm2_k[k]=0;
      }
      for(unsigned i=0; i<ncv_; i++) {
        const double* center_i=&center[i*size+b];
        const double* inv_sigma_i=&inv_sigma[i*size+b];
        const double c_i=D.center[i];
        const double inv_sigma_d=1./D.sigma[i];
        if(period_[i]>0) {
          const double period=period_[i];
          const double inv_period=inv_period_[i];
          for(unsigned k=0; k<nb; k++) {
            double diff=c_i-center_i[k];
            diff-=period*std::nearbyint(diff*inv_period);
            const double dist_d=diff*inv_sigma_d;
            const double dist_k=diff*inv_sigma_i[k];
            norm2_d[k]+=dist_d*dist_d;
            norm2_k[k]+=dist_k*dist_k;
          }
        } else {
          for(unsigned k=0; k<nb; k++) {
            const double diff=c_i-center_i[k];
            const double dist_d=diff*inv_sigma_d;
            const double dist_k=diff*inv_sigma_i[k];
            norm2_d[k]+=dist_d*dist_d;
            norm2_k[k]+=dist_k*dist_k;
          }
        }
      }
      const double sign=D.height<0?-1:1; //take away contribution from kernels that are gone, and add the one from new ones
      for(unsigned k=0; k<nb; k++) {
        if(norm2_d[k]<cutoff2_) {
          delta_sum_uprob+=D.height*shiftedGaussian(norm2_d[k]);
        }
        if(norm2_k[k]<cutoff2_) {
          delta_sum_uprob+=sign*height[b+k]*shiftedGaussian(norm2_k[k]);
        }
      }
    }
  }
  return delta_sum_uprob;
}

template <class mode>
void OPESmetad<mode>::addKernel(const double height,const std::vector<double>& center,const std::vector<double>& sigma) {
  // Keep the deposition in the history and its log weight in the statistics.
  // A zero-height kernel has no KDE contribution or center for normalization.
  if(height==0.0) {
    return;
  }
  sum_outdated_=true;
  nlist_all_outdated_=true;
  bool no_match=true;
  if(threshold2_!=0) {
    unsigned taker_k=getMergeableKernel(center,kernels_.size());
    if(taker_k<kernels_.size()) {
      no_match=false;
      delta_kernels_.emplace_back(-1*kernels_[taker_k].height,kernels_[taker_k].center,kernels_[taker_k].sigma);
      mergeKernels(kernels_[taker_k],kernel(height,center,sigma));
      delta_kernels_.push_back(kernels_[taker_k]);
      if(recursive_merge_) { //the overhead is worth it if it keeps low the total number of kernels
        //the neighbor list holds all kernels within the cutoff of the current CV, thus also those that can
        //merge with the new kernel, but the merged kernel has moved: search all kernels
        unsigned giver_k=taker_k;
        taker_k=getMergeableKernel(kernels_[giver_k].center,giver_k,true);
        while(taker_k<kernels_.size()) {
          delta_kernels_.pop_back();
          delta_kernels_.emplace_back(-1*kernels_[taker_k].height,kernels_[taker_k].center,kernels_[taker_k].sigma);
          if(taker_k>giver_k) { //saves time when erasing
            std::swap(taker_k,giver_k);
          }
          mergeKernels(kernels_[taker_k],kernels_[giver_k]);
          delta_kernels_.push_back(kernels_[taker_k]);
          kernels_.erase(kernels_.begin()+giver_k);
          if(nlist_) { //remove the giver from the sorted list, shift the indexes after it, and make sure the taker is listed
            std::vector<unsigned> new_nlist_index;
            new_nlist_index.reserve(nlist_index_.size()+1);
            for(unsigned k : nlist_index_) {
              if(k!=giver_k) {
                new_nlist_index.push_back(k<giver_k?k:k-1);
              }
            }
            const auto taker_pos=std::lower_bound(new_nlist_index.begin(),new_nlist_index.end(),taker_k); //taker_k<giver_k
            if(taker_pos==new_nlist_index.end() || *taker_pos!=taker_k) { //possible, since all kernels are searched
              new_nlist_index.insert(taker_pos,taker_k);
            }
            nlist_index_.swap(new_nlist_index);
          }
          giver_k=taker_k;
          taker_k=getMergeableKernel(kernels_[giver_k].center,giver_k,true);
        }
      }
    }
  }
  if(no_match) {
    kernels_.emplace_back(height,center,sigma);
    delta_kernels_.emplace_back(height,center,sigma);
    if(nlist_) {
      nlist_index_.push_back(kernels_.size()-1);
    }
  }
}

template <class mode>
bool OPESmetad<mode>::rescaleWeights(double shift) {
  if(shift<=log_weight_shift_) {
    return false;
  }
  const double delta=log_weight_shift_-shift;
  const auto rescale=[](double weight,double difference) {
    const double scale=std::exp(difference);
    return weight>0.0 && !std::isnormal(scale) ? std::exp(std::log(weight)+difference) : weight*scale;
  };
  sum_weights_=rescale(sum_weights_,delta);
  sum_weights2_=rescale(sum_weights2_,2.0*delta);
  bool kernelsPruned=false;
  if(!mode::explore) {
    for(auto& kernel : kernels_) {
      kernel.height=rescale(kernel.height,delta);
    }
    const auto kept=std::remove_if(kernels_.begin(),kernels_.end(),[](const kernel& entry) {
      return entry.height==0.0;
    });
    kernelsPruned=kept!=kernels_.end();
    kernels_.erase(kept,kernels_.end());
    if(kernelsPruned) {
      nlist_index_.clear();
      nlist_update_=true;
    }
    KDEnorm_=sum_weights_;
    sum_outdated_=true;
    nlist_all_outdated_=true;
  }
  log_weight_shift_=shift;
  return kernelsPruned;
}

template <class mode>
double OPESmetad<mode>::effectiveSampleSize() const {
  // The added unit weight keeps the first-sample behavior of the estimate.
  const double unit=std::exp(-log_weight_shift_);
  const double total=unit+sum_weights_;
  return total*total/(unit*unit+sum_weights2_);
}

template <class mode>
double OPESmetad<mode>::logMeanWeight() const {
  return kbt_*(log_weight_shift_+(std::log(sum_weights_)-std::log(counter_)));
}

template <class mode>
void OPESmetad<mode>::addKernel(const double height,const std::vector<double>& center,const std::vector<double>& sigma,const double logweight) {
  addKernel(height,center,sigma);
//write to file
  kernelsOfile_.printField("time",getTime());
  for(unsigned i=0; i<ncv_; i++) {
    kernelsOfile_.printField(getPntrToArgument(i),center[i]);
  }
  for(unsigned i=0; i<ncv_; i++) {
    kernelsOfile_.printField("sigma_"+getPntrToArgument(i)->getName(),sigma[i]);
  }
  kernelsOfile_.printField("height",height);
  kernelsOfile_.printField("logweight",logweight);
  if(!mode::explore && log_weight_shift_!=0.0) {
    kernelsOfile_.printField("height_log_scale",log_weight_shift_);
  }
  kernelsOfile_.printField();
}

template <class mode>
unsigned OPESmetad<mode>::getMergeableKernel(const std::vector<double>& giver_center,const unsigned giver_k,const bool all_kernels) {
  //returns kernels_.size() if no match is found
  //with NLIST only the kernels in the list are searched, unless all_kernels is true
  const bool use_nlist=(nlist_ && !all_kernels);
  const unsigned size=use_nlist?nlist_index_.size():kernels_.size();
  unsigned min_k=kernels_.size();
  double min_norm2=threshold2_;
  OpenMPLock minimumLock;
  #pragma omp parallel num_threads(NumOMP_)
  {
    unsigned min_k_omp = kernels_.size(); //not min_k: another thread may be writing it
    double min_norm2_omp = threshold2_;
    #pragma omp for nowait
    for(unsigned nk=rank_; nk<size; nk+=NumParallel_) {
      const unsigned k=use_nlist?nlist_index_[nk]:nk;
      if(k==giver_k) { //a kernel should not be merged with itself
        continue;
      }
      double norm2=0;
      for(unsigned i=0; i<ncv_; i++) {
        const double dist_i=difference(i,giver_center[i],kernels_[k].center[i])/kernels_[k].sigma[i];
        norm2+=dist_i*dist_i;
        if(norm2>=min_norm2_omp) {
          break;
        }
      }
      if(norm2<min_norm2_omp) {
        min_norm2_omp=norm2;
        min_k_omp=k;
      }
    }
    {
      std::lock_guard<OpenMPLock> lock(minimumLock);
      //on a tie the smallest index wins, as with one thread, whatever the order of the threads
      if(std::tie(min_norm2_omp,min_k_omp)<std::tie(min_norm2,min_k)) {
        min_norm2 = min_norm2_omp;
        min_k = min_k_omp;
      }
    }
  }
  if(NumParallel_>1) {
    std::vector<double> all_min_norm2(NumParallel_);
    std::vector<unsigned> all_min_k(NumParallel_);
    comm.Allgather(min_norm2,all_min_norm2);
    comm.Allgather(min_k,all_min_k);
    //on a tie the smallest index wins, as with one process (the kernels are split cyclically among the processes)
    unsigned best=0;
    for(unsigned r=1; r<NumParallel_; r++) {
      if(all_min_norm2[r]<all_min_norm2[best] || (all_min_norm2[r]==all_min_norm2[best] && all_min_k[r]<all_min_k[best])) {
        best=r;
      }
    }
    min_k=all_min_k[best];
  }
  return min_k;
}

template <class mode>
void OPESmetad<mode>::updateNlist(const std::vector<double>& new_center) {
  if(kernels_.size()==0) { //no need to check for neighbors
    return;
  }

  nlist_center_=new_center;
  nlist_index_.clear();
  if(nlist_all_outdated_) {
    updateNlistAll();
  }
  //smallest sigma of all kernels: it bounds the distance of the kernels outside the list from below.
  //Using only those outside would never trigger a rebuild when all kernels are in the list
  nlist_sigma_min_=nlist_all_sigma_min_;
  //each MPI process lists a contiguous share of the kernels, split in blocks among the OpenMP threads
  const unsigned size=kernels_.size();
  const unsigned share=(size+NumParallel_-1)/NumParallel_;
  const unsigned begin=std::min(rank_*share,size);
  const unsigned end=std::min(begin+share,size);
  constexpr unsigned omp_block=64;
  if(NumOMP_==1 || end-begin<2*NumOMP_*omp_block) {
    listKernels(begin,end,nlist_index_);
  } else {
    const unsigned nblocks=(end-begin+omp_block-1)/omp_block;
    OpenMPLock neighborListLock;
    #pragma omp parallel num_threads(NumOMP_)
    {
      std::vector<unsigned> private_nlist_index;
      #pragma omp for nowait
      for(unsigned n=0; n<nblocks; n++) {
        const unsigned b=begin+n*omp_block;
        listKernels(b,std::min(b+omp_block,end),private_nlist_index);
      }
      {
        std::lock_guard<OpenMPLock> lock(neighborListLock);
        nlist_index_.insert(nlist_index_.end(),private_nlist_index.begin(),private_nlist_index.end());
      }
    }
    //the threads finish in any order: sorted, the list is the same as with one thread
    std::sort(nlist_index_.begin(),nlist_index_.end());
  }
  if(NumParallel_>1) {
    std::vector<int> all_nlist_size(NumParallel_);
    all_nlist_size[rank_]=nlist_index_.size();
    comm.Sum(all_nlist_size);
    unsigned tot_size=0;
    for(unsigned r=0; r<NumParallel_; r++) {
      tot_size+=all_nlist_size[r];
    }
    if(tot_size>0) {
      std::vector<int> disp(NumParallel_);
      for(unsigned r=0; r<NumParallel_-1; r++) {
        disp[r+1]=disp[r]+all_nlist_size[r];
      }
      std::vector<unsigned> local_nlist_index=nlist_index_;
      nlist_index_.resize(tot_size);
      comm.Allgatherv(local_nlist_index,nlist_index_,&all_nlist_size[0],&disp[0]);
      if(recursive_merge_) {
        std::sort(nlist_index_.begin(),nlist_index_.end());
      }
    }
  }
  if(nlist_components_) {
    getPntrToComponent("nlker")->set(nlist_index_.size());
    getPntrToComponent("nlsteps")->set(nlist_steps_);
  }
  nlist_steps_=0;
  nlist_update_=false;
  sum_outdated_=true;
}

template <class mode>
void OPESmetad<mode>::updateNlistAll() {
  //all kernels with each CV in a contiguous array, as for the sum, refreshed only when they changed
  const unsigned size=kernels_.size();
  nlist_all_center_.resize(ncv_*size);
  nlist_all_inv_sigma_.resize(ncv_*size);
  nlist_all_height_.resize(size);
  nlist_all_sigma_min_.assign(ncv_,std::numeric_limits<double>::max());
  for(unsigned k=0; k<size; k++) {
    nlist_all_height_[k]=kernels_[k].height;
    for(unsigned i=0; i<ncv_; i++) {
      nlist_all_center_[i*size+k]=kernels_[k].center[i];
      nlist_all_inv_sigma_[i*size+k]=1./kernels_[k].sigma[i];
      nlist_all_sigma_min_[i]=std::min(nlist_all_sigma_min_[i],kernels_[k].sigma[i]);
    }
  }
  nlist_all_outdated_=false;
}

template <class mode>
void OPESmetad<mode>::listKernels(const unsigned begin,const unsigned end,std::vector<unsigned>& index) const {
  //appends to index the kernels from begin to end within the neighbor list cutoff.
  //As in sumKernels(), the squared distances of a block of kernels are computed without branches
  constexpr unsigned block=128;
  double norm2[block];
  const unsigned size=kernels_.size();
  for(unsigned b=begin; b<end; b+=block) {
    const unsigned nb=std::min(block,end-b);
    for(unsigned k=0; k<nb; k++) {
      norm2[k]=0;
    }
    for(unsigned i=0; i<ncv_; i++) {
      const double* center_i=&nlist_all_center_[i*size+b];
      const double* inv_sigma_i=&nlist_all_inv_sigma_[i*size+b];
      const double c_i=nlist_center_[i];
      if(period_[i]>0) {
        const double period=period_[i];
        const double inv_period=inv_period_[i];
        for(unsigned k=0; k<nb; k++) {
          double diff=c_i-center_i[k];
          diff-=period*std::nearbyint(diff*inv_period);
          const double dist=diff*inv_sigma_i[k];
          norm2[k]+=dist*dist;
        }
      } else {
        for(unsigned k=0; k<nb; k++) {
          const double dist=(c_i-center_i[k])*inv_sigma_i[k];
          norm2[k]+=dist*dist;
        }
      }
    }
    for(unsigned k=0; k<nb; k++) {
      if(norm2[k]<=nlist_param_*cutoff2_) {
        index.push_back(b+k);
      }
    }
  }
}

//the state at the start of a step (see CHECKPOINT)
template <class mode>
void OPESmetad<mode>::writeCheckpoint(CheckpointWriter& w) {
  w.write("isFirstStep",isFirstStep_);
  w.write("counter",counter_);
  if(adaptive_sigma_) {
    w.write("adaptive_counter",adaptive_counter_);
    w.write("av_cv",av_cv_);
    w.write("av_M2",av_M2_);
  }
  w.write("sigma0",sigma0_);
  w.write("sigma_min",sigma_min_);
  w.write("sum_weights",sum_weights_);
  w.write("sum_weights2",sum_weights2_);
  w.write("log_weight_shift",log_weight_shift_);
  w.write("zed",Zed_);
  w.write("KDEnorm",KDEnorm_);
  w.write("work",work_);
  std::vector<double> height,center,sigma;
  for(const auto & k : kernels_) {
    height.push_back(k.height);
    center.insert(center.end(),k.center.begin(),k.center.end());
    sigma.insert(sigma.end(),k.sigma.begin(),k.sigma.end());
  }
  w.write("kernels_height",height);
  w.write("kernels_center",center);
  w.write("kernels_sigma",sigma);
  if(nlist_) {
    w.write("nlist_index",nlist_index_);
    w.write("nlist_center",nlist_center_);
    w.write("nlist_sigma_min",nlist_sigma_min_);
    w.write("nlist_steps",nlist_steps_);
    w.write("nlist_update",nlist_update_);
  }
  writeComponentValues(w);
}

template <class mode>
void OPESmetad<mode>::readCheckpoint(CheckpointReader& r) {
  r.read("isFirstStep",isFirstStep_);
  r.read("counter",counter_);
  if(adaptive_sigma_) {
    r.read("adaptive_counter",adaptive_counter_);
    r.read("av_cv",av_cv_);
    r.read("av_M2",av_M2_);
  }
  r.read("sigma0",sigma0_);
  r.read("sigma_min",sigma_min_);
  r.read("sum_weights",sum_weights_);
  r.read("sum_weights2",sum_weights2_);
  if(r.has("log_weight_shift")) {
    r.read("log_weight_shift",log_weight_shift_);
  }
  r.read("zed",Zed_);
  r.read("KDEnorm",KDEnorm_);
  r.read("work",work_);
  plumed_massert(sigma0_.size()==ncv_,"checkpoint: wrong number of arguments for "+getLabel());
  std::vector<double> height,center,sigma;
  r.read("kernels_height",height);
  r.read("kernels_center",center);
  r.read("kernels_sigma",sigma);
  plumed_massert(center.size()==ncv_*height.size() && sigma.size()==ncv_*height.size(),"checkpoint: wrong size of the kernels of "+getLabel());
  kernels_.clear();
  for(unsigned k=0; k<height.size(); k++) {
    kernels_.emplace_back(height[k],std::vector<double>(center.begin()+k*ncv_,center.begin()+(k+1)*ncv_),
                          std::vector<double>(sigma.begin()+k*ncv_,sigma.begin()+(k+1)*ncv_));
  }
  delta_kernels_.clear();
  sum_outdated_=true;
  if(nlist_) {
    if(r.has("nlist_index")) {
      r.read("nlist_index",nlist_index_);
      //a checkpoint written by an older version can hold the list in the order in which the threads
      //finished: sorted, the kernels are searched and summed as in a run that was not interrupted
      std::sort(nlist_index_.begin(),nlist_index_.end());
      r.read("nlist_center",nlist_center_);
      r.read("nlist_sigma_min",nlist_sigma_min_);
      r.read("nlist_steps",nlist_steps_);
      r.read("nlist_update",nlist_update_);
    } else {
      nlist_update_=true;
    }
    nlist_all_outdated_=true;
  }
  readComponentValues(r);
}

template <class mode>
void OPESmetad<mode>::dumpStateToFile() {
//gather adaptive sigma info if needed
//doing this while writing to file can lead to misterious slowdowns
  std::vector<double> all_sigma0;
  std::vector<double> all_av_cv;
  std::vector<double> all_av_M2;
  if(adaptive_sigma_ && NumWalkers_>1) {
    all_sigma0.resize(NumWalkers_*ncv_);
    all_av_cv.resize(NumWalkers_*ncv_);
    all_av_M2.resize(NumWalkers_*ncv_);
    if(comm.Get_rank()==0) {
      multi_sim_comm.Allgather(sigma0_,all_sigma0);
      multi_sim_comm.Allgather(av_cv_,all_av_cv);
      multi_sim_comm.Allgather(av_M2_,all_av_M2);
    }
    comm.Bcast(all_sigma0,0);
    comm.Bcast(all_av_cv,0);
    comm.Bcast(all_av_M2,0);
  }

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
  if(walkers_shared_bias_) {
    stateOfile_.addConstantField("walker_weight_mode");
    stateOfile_.addConstantField("shared_path_walkers");
    stateOfile_.printField("walker_weight_mode","shared_path");
    stateOfile_.printField("shared_path_walkers",NumWalkers_);
  }
  stateOfile_.addConstantField("action");
  stateOfile_.addConstantField("biasfactor");
  stateOfile_.addConstantField("epsilon");
  stateOfile_.addConstantField("kernel_cutoff");
  stateOfile_.addConstantField("compression_threshold");
  stateOfile_.addConstantField("zed");
  stateOfile_.addConstantField("sum_weights");
  stateOfile_.addConstantField("sum_weights2");
  if(log_weight_shift_!=0.0) {
    stateOfile_.addConstantField("log_weight_shift");
  }
  stateOfile_.addConstantField("counter");
  if(adaptive_sigma_) {
    stateOfile_.addConstantField("adaptive_counter");
    if(NumWalkers_==1) {
      for(unsigned i=0; i<ncv_; i++) {
        stateOfile_.addConstantField("sigma0_"+getPntrToArgument(i)->getName());
        stateOfile_.addConstantField("av_cv_"+getPntrToArgument(i)->getName());
        stateOfile_.addConstantField("av_M2_"+getPntrToArgument(i)->getName());
      }
    } else {
      for(unsigned w=0; w<NumWalkers_; w++)
        for(unsigned i=0; i<ncv_; i++) {
          const std::string arg_iw=getPntrToArgument(i)->getName()+"_"+std::to_string(w);
          stateOfile_.addConstantField("sigma0_"+arg_iw);
          stateOfile_.addConstantField("av_cv_"+arg_iw);
          stateOfile_.addConstantField("av_M2_"+arg_iw);
        }
    }
  }
//print fields
  for(unsigned i=0; i<ncv_; i++) { //periodicity of CVs
    stateOfile_.setupPrintValue(getPntrToArgument(i));
  }
  stateOfile_.printField("action",getName()+"_state");
  stateOfile_.printField("biasfactor",biasfactor_);
  stateOfile_.printField("epsilon",epsilon_);
  stateOfile_.printField("kernel_cutoff",sqrt(cutoff2_));
  stateOfile_.printField("compression_threshold",sqrt(threshold2_));
  stateOfile_.printField("zed",Zed_);
  stateOfile_.printField("sum_weights",sum_weights_);
  stateOfile_.printField("sum_weights2",sum_weights2_);
  if(log_weight_shift_!=0.0) {
    stateOfile_.printField("log_weight_shift",log_weight_shift_);
  }
  stateOfile_.printField("counter",counter_);
  if(adaptive_sigma_) {
    stateOfile_.printField("adaptive_counter",adaptive_counter_);
    if(NumWalkers_==1) {
      for(unsigned i=0; i<ncv_; i++) {
        stateOfile_.printField("sigma0_"+getPntrToArgument(i)->getName(),sigma0_[i]);
        stateOfile_.printField("av_cv_"+getPntrToArgument(i)->getName(),av_cv_[i]);
        stateOfile_.printField("av_M2_"+getPntrToArgument(i)->getName(),av_M2_[i]);
      }
    } else {
      for(unsigned w=0; w<NumWalkers_; w++)
        for(unsigned i=0; i<ncv_; i++) {
          const std::string arg_iw=getPntrToArgument(i)->getName()+"_"+std::to_string(w);
          stateOfile_.printField("sigma0_"+arg_iw,all_sigma0[w*ncv_+i]);
          stateOfile_.printField("av_cv_"+arg_iw,all_av_cv[w*ncv_+i]);
          stateOfile_.printField("av_M2_"+arg_iw,all_av_M2[w*ncv_+i]);
        }
    }
  }
//print kernels
  for(unsigned k=0; k<kernels_.size(); k++) {
    stateOfile_.printField("time",getTime()); //this is not very usefull
    for(unsigned i=0; i<ncv_; i++) {
      stateOfile_.printField(getPntrToArgument(i),kernels_[k].center[i]);
    }
    for(unsigned i=0; i<ncv_; i++) {
      stateOfile_.printField("sigma_"+getPntrToArgument(i)->getName(),kernels_[k].sigma[i]);
    }
    stateOfile_.printField("height",kernels_[k].height);
    stateOfile_.printField();
  }
//make sure file is written even if small
  if(!storeOldStates_) {
    stateOfile_.flush();
  }
}

template <class mode>
inline double OPESmetad<mode>::evaluateKernel(const kernel& G,const std::vector<double>& x) const {
  //NB: cannot be a method of kernel class, because uses external variables (for cutoff)
  double norm2=0;
  for(unsigned i=0; i<ncv_; i++) {
    const double dist_i=difference(i,G.center[i],x[i])/G.sigma[i];
    norm2+=dist_i*dist_i;
    if(norm2>=cutoff2_) {
      return 0;
    }
  }
  return G.height*shiftedGaussian(norm2);
}

template <class mode>
inline double OPESmetad<mode>::shiftedGaussian(const double norm2) const {
  const double shift=legacy_kernel_ ? val_at_cutoff_ : val_at_cutoff_*(1+0.5*(cutoff2_-norm2));
  return std::exp(-0.5*norm2)-shift;
}

template <class mode>
inline void OPESmetad<mode>::mergeKernels(kernel& k1,const kernel& k2) {
  const double h=k1.height+k2.height;
  if(h==0.0) {
    return;
  }
  for(unsigned i=0; i<k1.center.size(); i++) {
    const bool isPeriodic_i=getPntrToArgument(i)->isPeriodic();
    if(isPeriodic_i) {
      k1.center[i]=k2.center[i]+difference(i,k2.center[i],k1.center[i]);  //fix PBC
    }
    const double w1=k1.height/h;
    const double w2=k2.height/h;
    const double delta=k2.center[i]-k1.center[i];
    const double c_i=k1.center[i]+w2*delta;
    // Merge centered second moments. Subtracting E[x]^2 from E[x^2]
    // loses the width for narrow kernels far from the CV origin and can
    // produce zero or negative variance from entirely finite input.
    const double ss_i=w1*k1.sigma[i]*k1.sigma[i]+
                      w2*k2.sigma[i]*k2.sigma[i]+w1*w2*delta*delta;
    if(isPeriodic_i) {
      k1.center[i]=bringBackInPbc(i,c_i);
    } else {
      k1.center[i]=c_i;
    }
    k1.sigma[i]=sqrt(ss_i);
  }
  k1.height=h;
}

}
}
