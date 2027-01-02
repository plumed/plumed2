/* +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
   Copyright (c) 2017-2026 The plumed team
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
#include "MetainferenceCore.h"
#include "core/PlumedMain.h"
#include "core/Checkpointing.h"
#include "core/Value.h"
#include "tools/Communicator.h"
#include "tools/File.h"
#include "tools/Keywords.h"
#include "tools/Log.h"
#include "tools/Tools.h"
#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cmath>
#include <initializer_list>
#include <iomanip>
#include <limits>
#include <numeric>
#include <sstream>

namespace PLMD {
namespace isdb {

namespace {
/// data per chunk in the sums over the data (see OpenMP::chunkedSum), for about 10 microseconds of work
/// per chunk, the minimum for a thread. Measured cost of a datum with one thread (2026, Apple silicon and Xeon):
/// 1-2 ns for the Gaussian energy and the three sums of the forces, 4-5 ns for moveTilde, 7-33 ns for the
/// energies with logarithms (MGAUSS, OUTLIERS, MOUTLIERS, GENERIC)
constexpr std::size_t cheapDataChunkSize=8192;
constexpr std::size_t dataChunkSize=1024;

/// reflect a Monte Carlo move into [lo,hi]; the first two reflections are done as
/// in the previous versions so that the results do not change when they suffice
/// (a move larger than the interval needs more reflections); if hi<=lo the
/// interval has collapsed and the value is lo
double reflect(double x, const double lo, const double hi) {
  if(hi<=lo) {
    return lo;
  }
  if(x > hi) {
    x = 2.0 * hi - x;
  }
  if(x < lo) {
    x = 2.0 * lo - x;
  }
  if(x > hi || x < lo) {
    const double w = hi - lo;
    double y = std::fmod(x - lo, 2.0*w);
    if(y < 0.0) {
      y += 2.0*w;
    }
    x = (y <= w) ? lo + y : lo + 2.0*w - y;
  }
  return x;
}

/// Gauss-Legendre quadrature with 8 points in [0,1]: calls f(x,weight) for each point
template<class F>
void quadrature01(F&& f) {
  constexpr double x[4] = {0.1834346424956498,0.5255324099163290,0.7966664774136267,0.9602898564975363};
  constexpr double w[4] = {0.3626837833783620,0.3137066458778873,0.2223810344533745,0.1012285362903763};
  for(unsigned k=0; k<4; ++k) {
    f(0.5*(1.-x[k]),0.5*w[k]);
    f(0.5*(1.+x[k]),0.5*w[k]);
  }
}

/// exp(x*x)*erfc(x) for x>=0; for a large x erfc(x) underflows, and the asymptotic series is exact to machine precision
double scaledErfc(const double x) {
  if(x<20.) {
    return std::exp(x*x)*std::erfc(x);
  }
  const double y = 0.5/(x*x);
  return (1.-y*(1.-3.*y*(1.-5.*y*(1.-7.*y*(1.-9.*y*(1.-11.*y))))))/(x*std::sqrt(pi));
}

/// integral of erfc(y)/y between a1 and a2, multiplied by exp(a1^2); logratio is log(a2/a1), and de is a2^2-a1^2
double scaledIntegralErfcOverY(const double a1, const double a2, const double logratio, const double de) {
  // the integral of erf(y)/y between 0 and x, as a power series
  auto series=[](const double x) {
    double sum = 0.;
    double term = 2./std::sqrt(pi)*x;
    for(unsigned k=0; std::fabs(term)>1e-18&&k<100; ++k) {
      sum  += term/((2.*k+1.)*(2.*k+1.));
      term *= -x*x/(k+1.);
    }
    return sum;
  };
  // the integral between x and infinity, multiplied by exp(x^2): with v=y^2-x^2 it is that of exp(-v) times a smooth function
  auto tail=[](const double x) {
    constexpr double width = 2.5;
    double sum = 0.;
    for(unsigned k=0; k<16; ++k) {
      quadrature01([&](const double u,const double w) {
        const double v = width*(k+u);
        sum += 0.5*width*w*std::exp(-v)*scaledErfc(std::sqrt(x*x+v))/(x*x+v);
      });
    }
    return sum;
  };
  // above this value the series would lose digits
  constexpr double large = 2.;
  if(a2<=large) {
    return std::exp(a1*a1)*(logratio+series(a1)-series(a2));
  }
  constexpr double gamma = 0.57721566490153286;
  const double t1 = (a1<=large) ? std::exp(a1*a1)*(series(a1)-std::log(2.*a1)-0.5*gamma) : tail(a1);
  return (de<45.) ? t1-std::exp(-de)*tail(a2) : t1;
}

/// Gaussian likelihood of the deviation dev whose uncertainty s is integrated between smin and smax (given squared) with
/// the prior 1/(s*log(smax/smin)). With smin=smax it is a Gaussian.
/// With t=1/s it is an integral of exp(-dev^2*t^2/2), i.e. a difference of error functions.
MarginalLikelihood marginalGaussian(const double dev, const double smin2, const double smax2) {
  const double t1 = 1./std::sqrt(smax2);
  const double t2 = 1./std::sqrt(smin2);
  const double h  = t2-t1;
  // h divided by log(smax/smin)
  const double norm = (h>0.) ? h/std::log1p(h/t1) : t1;
  const double dev2 = dev*dev;
  const double e1 = 0.5*dev2*t1*t1;
  // how much the exponent changes between the two limits
  const double de = 0.5*dev2*h*(t2+t1);
  // average over t of exp(e1-dev^2*t^2/2)
  double z = 0.;
  double inv_s2 = 0.;
  if(de<0.5) {
    // the difference of the error functions would lose digits, while the integrand is almost constant
    quadrature01([&](const double u,const double w) {
      const double dt = h*u;
      const double p  = w*std::exp(-0.5*dev2*dt*(dt+2.*t1));
      z      += p;
      inv_s2 += p*(t1+dt)*(t1+dt);
    });
    inv_s2 /= z;
  } else {
    const double ede = std::exp(-de);
    const double zh  = std::sqrt(0.5*pi/dev2)*(scaledErfc(std::sqrt(e1))-ede*scaledErfc(std::sqrt(e1+de)));
    inv_s2 = (1.+(t1-t2*ede)/zh)/dev2;
    z = zh/h;
  }
  return {0.5*std::log(2.*pi)+e1-std::log(z*norm),dev*inv_s2,inv_s2,z*norm};
}

/// Likelihood of a datum of which only an upper limit is known: the probability that a value with the noise of
/// marginalGaussian() is below the limit, where dev is the calculated value minus the limit.
/// The derivative of this probability is minus the likelihood of marginalGaussian().
MarginalLikelihood marginalUpperLimit(const double dev, const double smin2, const double smax2) {
  const MarginalLikelihood gauss = marginalGaussian(dev,smin2,smax2);
  const double t1 = 1./std::sqrt(smax2);
  const double t2 = 1./std::sqrt(smin2);
  const double logratio = std::log1p((t2-t1)/t1);
  const double a1 = std::fabs(dev)*t1/std::sqrt(2.);
  const double a2 = std::fabs(dev)*t2/std::sqrt(2.);
  // a2^2-a1^2, and below a1^2-a^2: the difference of the squares would have an error of the order of their rounding, that is large for a
  // large deviation (also if they are equal, with the fused operations of some processors)
  const double de = 0.5*dev*dev*(t2-t1)*(t2+t1);
  const double ede = std::exp(-de);
  // average over log(s) of the probability of a deviation larger than |dev|, multiplied by exp(a1^2)
  double q = 0.;
  if(logratio<1.&&de<0.5) {
    quadrature01([&](const double u,const double w) {
      const double a = a1*std::exp(logratio*u);
      q += 0.5*w*std::exp(-a1*a1*std::expm1(2.*logratio*u))*scaledErfc(a);
    });
  } else {
    q = 0.5*scaledIntegralErfcOverY(a1,a2,logratio,de)/logratio;
  }
  MarginalLikelihood limit;
  // the probability at the two extremes of s, and the common factor taken out of all the probabilities
  double p1 = 0.5*scaledErfc(a1);
  double p2 = 0.5*ede*scaledErfc(a2);
  double shift = a1*a1;
  if(dev<=0.) {
    const double e = std::exp(-a1*a1);
    q  = 1.-e*q;
    p1 = 1.-e*p1;
    p2 = 1.-e*p2;
    shift = 0.;
  }
  limit.energy = shift-std::log(q);
  // the likelihood of marginalGaussian() divided by the probability, without the exponential of the difference of two energies that
  // are large and almost equal; for dev>0 the factors exp(-a1^2) cancel
  limit.derivative = gauss.scaled/(std::sqrt(2.*pi)*q);
  if(dev<=0.) {
    limit.derivative *= std::exp(-a1*a1);
  }
  // integral over s, by parts
  limit.inv_s2 = (logratio>0.) ? (0.5*(t2*t2*p2-t1*t1*p1)/(logratio*q)+0.5*gauss.derivative*limit.derivative) : t1*t1;
  limit.inv_s2 = std::min(std::max(limit.inv_s2,t1*t1),t2*t2);
  return limit;
}
}

void MetainferenceCore::registerKeywords( Keywords& keys ) {
  keys.addFlag("NOENSEMBLE",false,"don't perform any replica-averaging");
  keys.addFlag("REWEIGHT",false,"simple REWEIGHT using a bias given in ARG as energy (for METAINFERENCE the last argument, for the other actions the only argument)");
  keys.add("optional","AVERAGING", "Stride for calculation of averaged weights and sigma_mean");
  keys.add("compulsory","NOISETYPE","MGAUSS","functional form of the noise (GAUSS,MGAUSS,MARGINAL,OUTLIERS,MOUTLIERS,GENERIC)");
  keys.add("optional","DATA_TYPE","one value for each data point (or one for all of them): VALUE (default), UPPER or LOWER if the experimental value is an upper or a lower limit. It needs NOISETYPE=MARGINAL");
  keys.add("compulsory","LIKELIHOOD","GAUSS","the likelihood for the GENERIC metainference model, GAUSS or LOGN");
  keys.add("compulsory","DFTILDE","0.1","fraction of sigma_mean used to evolve ftilde");
  keys.addFlag("SCALEDATA",false,"Set to TRUE if you want to sample a scaling factor common to all values and replicas");
  keys.add("compulsory","SCALE0","1.0","initial value of the scaling factor");
  keys.add("compulsory","SCALE_PRIOR","FLAT","either FLAT or GAUSSIAN");
  keys.add("optional","SCALE_MIN","minimum value of the scaling factor");
  keys.add("optional","SCALE_MAX","maximum value of the scaling factor");
  keys.add("optional","DSCALE","width of the gaussian MC moves of the scaling factor. With SCALE_PRIOR=GAUSSIAN it is the width of the prior, that also sets the size of the moves");
  keys.addFlag("ADDOFFSET",false,"Set to TRUE if you want to sample an offset common to all values and replicas");
  keys.add("compulsory","OFFSET0","0.0","initial value of the offset");
  keys.add("compulsory","OFFSET_PRIOR","FLAT","either FLAT or GAUSSIAN");
  keys.add("optional","OFFSET_MIN","minimum value of the offset");
  keys.add("optional","OFFSET_MAX","maximum value of the offset");
  keys.add("optional","DOFFSET","width of the gaussian MC moves of the offset. With OFFSET_PRIOR=GAUSSIAN it is the width of the prior, that also sets the size of the moves");
  keys.add("hidden","REGRES_ZERO","removed in PLUMED 2.12: use SCALEDATA instead");
  keys.add("compulsory","SIGMA0","1.0","initial value of the uncertainty parameter (not used with NOISETYPE=MARGINAL)");
  keys.add("compulsory","SIGMA_MIN","0.0","minimum value of the uncertainty parameter");
  keys.add("compulsory","SIGMA_MAX","10.","maximum value of the uncertainty parameter");
  keys.add("optional","DSIGMA","width of the gaussian MC moves of the uncertainty parameter, by default 5% of the interval between SIGMA_MIN and SIGMA_MAX. With 0 the uncertainty is fixed");
  keys.add("compulsory","OPTSIGMAMEAN","NONE","NONE to set sigma mean manually, SEM to estimate it on the fly, SEM_MAX to also estimate SIGMA_MAX once, after SIGMA_MAX_STEPS");
  keys.add("optional","SIGMA_MEAN0","starting value for the uncertainty in the mean estimate (with OPTSIGMAMEAN=SEM and SEM_MAX the default is 0.001)");
  keys.add("optional","SIGMA_MAX_STEPS", "Number of steps used to optimise SIGMA_MAX, before that the SIGMA_MAX value is used. It must be greater than AVERAGING, the default is 2000 times AVERAGING");
  keys.add("optional","TEMP","the system temperature - this is only needed if code doesn't pass the temperature to plumed");
  keys.add("optional","MC_STEPS","number of MC steps. With MC_CHUNKSIZE they are not more than those needed to move each uncertainty once");
  keys.add("optional","MC_CHUNKSIZE","number of uncertainty parameters that are changed together in each Monte Carlo move (by default all of them)");
  keys.add("optional","SEED","seed of the random number generators used by the Monte Carlo sampling (by default a different seed is taken from the clock at every run). Actions with the same SEED use the same random numbers: give a different SEED to each of them");
  keys.add("optional","STATUS_FILE","write a file with all the data useful for restart/continuation of Metainference. With a CHECKPOINT the state is restored from the checkpoint and this file is not read");
  keys.add("optional","FMT","specify format for STATUS files (useful for decrease the number of digits in regtests)");
  keys.add("compulsory","WRITE_STRIDE","10000","write the status to a file every N steps, this can be used for restart/continuation");
  keys.add("optional","SELECTOR","name of the [SELECTOR](SELECTOR.md) used to choose which set of parameters is active, e.g. in multiple-temperature simulations");
  keys.add("optional","NSELECT","range of values for selector [0, N-1]");
  keys.use("RESTART");
  keys.addOutputComponent("sigma",        "default",      "scalar","uncertainty parameter (with NOISETYPE=MARGINAL, its estimate given the current data)");
  keys.addOutputComponent("sigmaMean",    "default",      "scalar","uncertainty in the mean estimate");
  keys.addOutputComponent("neff",         "default",      "scalar","effective number of replicas");
  keys.addOutputComponent("acceptSigma",  "default",      "scalar","MC acceptance for sigma values (not with NOISETYPE=MARGINAL)");
  keys.addOutputComponent("acceptScale",  "SCALEDATA",    "scalar","MC acceptance for scale value");
  keys.addOutputComponent("acceptFT",     "GENERIC",      "scalar","MC acceptance for general metainference f tilde value");
  keys.addOutputComponent("weight",       "REWEIGHT",     "scalar","weights of the weighted average");
  keys.addOutputComponent("biasDer",      "REWEIGHT",     "scalar","derivatives with respect to the bias");
  keys.addOutputComponent("scale",        "SCALEDATA",    "scalar","scale parameter");
  keys.addOutputComponent("offset",       "ADDOFFSET",    "scalar","offset parameter");
  keys.addOutputComponent("ftilde",       "GENERIC",      "scalar","ensemble average estimator");
}

MetainferenceCore::MetainferenceCore(Action& action, const bool active):
  action_(action),
  comm(action.comm),
  multi_sim_comm(action.multi_sim_comm),
  log(action.log),
  active_(active),
  write_stride_(0),
  narg(0),
  doscale_(false),
  scale_(1.),
  scale_mu_(0),
  scale_min_(1),
  scale_max_(-1),
  Dscale_(-1),
  dooffset_(false),
  offset_(0.),
  offset_mu_(0),
  offset_min_(1),
  offset_max_(-1),
  Doffset_(-1),
  Dftilde_(0.1),
  random(3),
  MCsteps_(1),
  MCaccept_(0),
  MCacceptScale_(0),
  MCacceptFT_(0),
  MCtrial_(0),
  MCchunksize_(0),
  firstTime(true),
  do_reweight_(false),
  do_optsigmamean_(0),
  nsel_(1),
  iselect(0),
  optsigmamean_stride_(0),
  N_optimized_step_(0),
  optimized_step_(0),
  sigmamax_opt_done_(false),
  decay_w_(1.),
  biasDer_(0.),
  reweight_bias_(0.) {
  bool noensemble = false;
  action_.parseFlag("NOENSEMBLE", noensemble);

  // set up replica stuff
  master = (comm.Get_rank()==0);
  nrep_    = action_.getNumberOfReplicas();
  replica_ = action_.getReplicaIndex();
  if(noensemble) {
    nrep_ = 1;
    replica_ = 0;
  }

  action_.parse("SELECTOR", selector_);
  action_.parse("NSELECT", nsel_);
  // do checks
  if(selector_.length()>0 && nsel_<=1) {
    action_.error("With SELECTOR active, NSELECT must be greater than 1");
  }
  if(selector_.length()==0 && nsel_>1) {
    action_.error("With NSELECT greater than 1, you must specify SELECTOR");
  }

  // initialise firstTimeW
  firstTimeW.resize(nsel_, true);

  // reweight implies a different number of arguments (the latest one must always be the bias)
  action_.parseFlag("REWEIGHT", do_reweight_);
  if(do_reweight_&&nrep_<2) {
    action_.error("REWEIGHT can only be used in parallel with 2 or more replicas");
  }
  if(!action_.getRestart()) {
    average_weights_.resize(nsel_, std::vector<double> (nrep_, 1./static_cast<double>(nrep_)));
  } else {
    average_weights_.resize(nsel_, std::vector<double> (nrep_, 0.));
  }

  unsigned averaging=0;
  action_.parse("AVERAGING", averaging);
  if(averaging>0) {
    decay_w_ = 1./static_cast<double> (averaging);
    optsigmamean_stride_ = averaging;
  }
  {
    std::string stringa_noise;
    action_.parse("NOISETYPE",stringa_noise);
    if(stringa_noise=="GAUSS") {
      noise_type_ = GAUSS;
    } else if(stringa_noise=="MGAUSS") {
      noise_type_ = MGAUSS;
    } else if(stringa_noise=="MARGINAL") {
      noise_type_ = MARGINAL;
    } else if(stringa_noise=="OUTLIERS") {
      noise_type_ = OUTLIERS;
    } else if(stringa_noise=="MOUTLIERS") {
      noise_type_ = MOUTLIERS;
    } else if(stringa_noise=="GENERIC") {
      noise_type_ = GENERIC;
    } else {
      action_.error("Unknown noise type!");
    }
  }
  if(noise_type_== GENERIC) {
    std::string stringa_like;
    action_.parse("LIKELIHOOD",stringa_like);
    if(stringa_like=="GAUSS") {
      gen_likelihood_ = LIKE_GAUSS;
    } else if(stringa_like=="LOGN") {
      gen_likelihood_ = LIKE_LOGN;
    } else {
      action_.error("Unknown likelihood type!");
    }

    action_.parse("DFTILDE",Dftilde_);
  }

  std::vector<std::string> data_type;
  action_.parseVector("DATA_TYPE",data_type);
  for(const auto& t : data_type) {
    if(t=="VALUE") {
      limit_.push_back(0);
    } else if(t=="UPPER") {
      limit_.push_back(1);
    } else if(t=="LOWER") {
      limit_.push_back(-1);
    } else {
      action_.error("Unknown DATA_TYPE! It should be VALUE, UPPER or LOWER");
    }
    if(limit_.back()!=0&&noise_type_!=MARGINAL) {
      action_.error("DATA_TYPE=UPPER and LOWER need NOISETYPE=MARGINAL");
    }
  }

  action_.parse("WRITE_STRIDE",write_stride_);
  action_.parse("STATUS_FILE",status_file_name_);
  if(status_file_name_=="") {
    status_file_name_ = "MISTATUS"+action_.getLabel();
  } else {
    status_file_name_ = status_file_name_+action_.getLabel();
  }

  std::string stringa_optsigma;
  action_.parse("OPTSIGMAMEAN", stringa_optsigma);
  if(stringa_optsigma=="NONE") {
    do_optsigmamean_=0;
  } else if(stringa_optsigma=="SEM") {
    do_optsigmamean_=1;
  } else if(stringa_optsigma=="SEM_MAX") {
    do_optsigmamean_=2;
  } else {
    action_.error("Unknown OPTSIGMAMEAN type! It should be NONE, SEM or SEM_MAX (without quotes)");
  }

  unsigned aver_max_steps=0;
  action_.parse("SIGMA_MAX_STEPS", aver_max_steps);
  if(aver_max_steps==0&&do_optsigmamean_==2) {
    aver_max_steps=averaging*2000;
  }
  if(aver_max_steps>0&&do_optsigmamean_<2) {
    action_.error("SIGMA_MAX_STEPS can only be used together with OPTSIGMAMEAN=SEM_MAX");
  }
  if(aver_max_steps>0&&do_optsigmamean_==2) {
    N_optimized_step_=aver_max_steps;
  }
  // SIGMA_MAX is estimated on the steps after the first AVERAGING ones
  if(do_optsigmamean_==2&&aver_max_steps==0) {
    action_.error("OPTSIGMAMEAN=SEM_MAX needs AVERAGING or SIGMA_MAX_STEPS");
  }
  if(aver_max_steps>0&&aver_max_steps<=averaging) {
    action_.error("SIGMA_MAX_STEPS must be greater than AVERAGING");
  }

  std::vector<double> read_sigma_mean_;
  action_.parseVector("SIGMA_MEAN0",read_sigma_mean_);
  if(do_optsigmamean_==0 && read_sigma_mean_.size()==0 && !action_.getRestart() && active_) {
    action_.error("If you don't use OPTSIGMAMEAN and you are not RESTARTING then you MUST SET SIGMA_MEAN0");
  }

  if(sigmaPerDatum()) {
    if(read_sigma_mean_.size()>0) {
      sigma_mean2_.resize(read_sigma_mean_.size());
      for(unsigned i=0; i<read_sigma_mean_.size(); i++) {
        sigma_mean2_[i]=read_sigma_mean_[i]*read_sigma_mean_[i];
      }
    } else {
      sigma_mean2_.resize(1,0.000001);
    }
  } else {
    if(read_sigma_mean_.size()==1) {
      sigma_mean2_.resize(1, read_sigma_mean_[0]*read_sigma_mean_[0]);
    } else if(read_sigma_mean_.size()==0) {
      sigma_mean2_.resize(1, 0.000001);
    } else {
      action_.error("If you want to use more than one SIGMA_MEAN0 you should use NOISETYPE=MGAUSS|MARGINAL|MOUTLIERS|GENERIC");
    }
  }

  action_.parseFlag("SCALEDATA", doscale_);
  if(doscale_) {
    std::string stringa_noise;
    action_.parse("SCALE_PRIOR",stringa_noise);
    if(stringa_noise=="GAUSSIAN") {
      scale_prior_ = SC_GAUSS;
    } else if(stringa_noise=="FLAT") {
      scale_prior_ = SC_FLAT;
    } else {
      action_.error("Unknown SCALE_PRIOR type!");
    }
    action_.parse("SCALE0",scale_);
    action_.parse("DSCALE",Dscale_);
    if(Dscale_<0.) {
      action_.error("DSCALE must be set when using SCALEDATA");
    }
    if(scale_prior_==SC_GAUSS) {
      scale_mu_=scale_;
    } else {
      action_.parse("SCALE_MIN",scale_min_);
      action_.parse("SCALE_MAX",scale_max_);
      if(scale_max_<scale_min_) {
        action_.error("SCALE_MAX and SCALE_MIN must be set when using SCALE_PRIOR=FLAT");
      }
    }
  }

  action_.parseFlag("ADDOFFSET", dooffset_);
  if(dooffset_) {
    std::string stringa_noise;
    action_.parse("OFFSET_PRIOR",stringa_noise);
    if(stringa_noise=="GAUSSIAN") {
      offset_prior_ = SC_GAUSS;
    } else if(stringa_noise=="FLAT") {
      offset_prior_ = SC_FLAT;
    } else {
      action_.error("Unknown OFFSET_PRIOR type!");
    }
    action_.parse("OFFSET0",offset_);
    action_.parse("DOFFSET",Doffset_);
    if(offset_prior_==SC_GAUSS) {
      offset_mu_=offset_;
      if(Doffset_<0.) {
        action_.error("DOFFSET must be set when using OFFSET_PRIOR=GAUSS");
      }
    } else {
      action_.parse("OFFSET_MIN",offset_min_);
      action_.parse("OFFSET_MAX",offset_max_);
      if(Doffset_<0) {
        Doffset_ = 0.05*(offset_max_ - offset_min_);
      }
      if(offset_max_<offset_min_) {
        action_.error("OFFSET_MAX and OFFSET_MIN must be set when using OFFSET_PRIOR=FLAT");
      }
    }
  }

  // REGRES_ZERO was removed: say what to write instead
  std::string regres_zero;
  action_.parse("REGRES_ZERO", regres_zero);
  if(regres_zero.length()>0) {
    action_.error("REGRES_ZERO was removed in PLUMED 2.12: use SCALEDATA to sample the scale, or to fix it to a value calculated before the simulation (see the manual of METAINFERENCE)");
  }

  std::vector<double> readsigma;
  action_.parseVector("SIGMA0",readsigma);
  if(!sigmaPerDatum()&&readsigma.size()>1) {
    action_.error("If you want to use more than one SIGMA you should use NOISETYPE=MGAUSS|MARGINAL|MOUTLIERS|GENERIC");
  }
  if(sigmaPerDatum()) {
    sigma_.resize(readsigma.size());
    sigma_=readsigma;
  } else {
    sigma_.resize(1, readsigma[0]);
  }

  std::vector<double> readsigma_min;
  action_.parseVector("SIGMA_MIN",readsigma_min);
  if(!sigmaPerDatum()&&readsigma_min.size()>1) {
    action_.error("If you want to use more than one SIGMA you should use NOISETYPE=MGAUSS|MARGINAL|MOUTLIERS|GENERIC");
  }
  if(sigmaPerDatum()) {
    sigma_min_.resize(readsigma_min.size());
    sigma_min_=readsigma_min;
  } else {
    sigma_min_.resize(1, readsigma_min[0]);
  }

  std::vector<double> readsigma_max;
  action_.parseVector("SIGMA_MAX",readsigma_max);
  if(!sigmaPerDatum()&&readsigma_max.size()>1) {
    action_.error("If you want to use more than one SIGMA you should use NOISETYPE=MGAUSS|MARGINAL|MOUTLIERS|GENERIC");
  }
  if(sigmaPerDatum()) {
    sigma_max_.resize(readsigma_max.size());
    sigma_max_=readsigma_max;
  } else {
    sigma_max_.resize(1, readsigma_max[0]);
  }

  if(sigma_max_.size()!=sigma_min_.size()) {
    action_.error("The number of values for SIGMA_MIN and SIGMA_MAX must be the same");
  }

  std::vector<double> read_dsigma;
  action_.parseVector("DSIGMA",read_dsigma);
  if(!sigmaPerDatum()&&read_dsigma.size()>1) {
    action_.error("If you want to use more than one DSIGMA you should use NOISETYPE=MGAUSS|MOUTLIERS|GENERIC");
  }
  if(noise_type_==MARGINAL&&read_dsigma.size()>0) {
    action_.error("DSIGMA cannot be used with NOISETYPE=MARGINAL, that does not sample the uncertainties");
  }
  if(read_dsigma.size()>0) {
    Dsigma_.resize(read_dsigma.size());
    Dsigma_=read_dsigma;
  } else {
    Dsigma_.resize(sigma_max_.size(), -1.);
    /* in this case Dsigma is initialised after reading the restart file if present */
  }

  action_.parse("FMT",fmt_);

  // monte carlo stuff
  action_.parse("MC_STEPS",MCsteps_);
  action_.parse("MC_CHUNKSIZE", MCchunksize_);
  if(noise_type_==MARGINAL&&MCchunksize_>0) {
    action_.error("MC_CHUNKSIZE cannot be used with NOISETYPE=MARGINAL, that does not sample the uncertainties");
  }
  action_.parse("SEED",seed_);
  if(seed_<-1) {
    action_.error("SEED must be a non-negative integer");
  }
  const bool fixed_seed=(seed_>=0);
  // get temperature
  kbt_=action_.getkBT();
  if(kbt_==0.0&&active_) {
    action_.error("Unless the MD engine passes the temperature to plumed, you must specify it using TEMP");
  }

  // initialize random seed: each generator k (0: sigma and ftilde, 1: scale and offset, 2: chunks of sigmas)
  // of each replica r gets its own seed 1+3*(SEED*nreplicas+r)+k. Without SEED the clock of the first process is used
  unsigned own_seed = fixed_seed ? static_cast<unsigned>(seed_)
                      : static_cast<unsigned>(std::chrono::time_point_cast<std::chrono::nanoseconds>(std::chrono::steady_clock::now()).time_since_epoch().count());
  comm.Bcast(own_seed,0);
  // scale and offset need the same random numbers in all the replicas, unless they are independent (NOENSEMBLE):
  // those of the first replica, as also SEED can be different in the others. Without them the replicas do not communicate here,
  // as they can have different inputs
  unsigned common_seed = own_seed;
  if(active_&&(doscale_||dooffset_)&&nrep_>1) {
    if(master) {
      multi_sim_comm.Bcast(common_seed,0);
    }
    comm.Bcast(common_seed,0);
  }
  const unsigned ireplica = action_.getReplicaIndex();
  auto setSeed=[&](const unsigned k, const std::uint64_t seed, const unsigned replica) {
    random[k].setLongSeed(1+3*(seed*action_.getNumberOfReplicas()+replica)+k);
  };
  setSeed(0,own_seed,ireplica);
  setSeed(1,common_seed,nrep_>1 ? 0 : ireplica);
  setSeed(2,own_seed,ireplica);

}

MetainferenceCore::~MetainferenceCore() {
  if(sfile_.isOpen()) {
    sfile_.close();
  }
}

void MetainferenceCore::setup(const std::vector<double>& params, ActionWithValue& av, const ComponentGetter& getComponent) {
  parameters = params;
  narg = parameters.size();

  // resize std::vector for sigma_mean history
  sigma_mean2_last_.resize(nsel_);
  for(unsigned i=0; i<nsel_; i++) {
    // the history is longer than one value only when sigma mean is optimised
    sigma_mean2_last_[i].resize(narg, SigmaMeanHistory(do_optsigmamean_>0 ? optsigmamean_stride_ : 1));
  }
  if(sigmaPerDatum()) {
    if(sigma_mean2_.size()==1) {
      double tmp = sigma_mean2_[0];
      sigma_mean2_.resize(narg, tmp);
    } else if(sigma_mean2_.size()>1&&sigma_mean2_.size()!=narg) {
      action_.error("SIGMA_MEAN0 can accept either one single value or as many values as the number of arguments (with NOISETYPE=MGAUSS|MARGINAL|MOUTLIERS|GENERIC)");
    }
    // set the initial value for the history
    for(unsigned i=0; i<nsel_; i++)
      for(unsigned j=0; j<narg; j++) {
        sigma_mean2_last_[i][j].push(sigma_mean2_[j]);
      }
  } else {
    // set the initial value for the history
    for(unsigned i=0; i<nsel_; i++)
      for(unsigned j=0; j<narg; j++) {
        sigma_mean2_last_[i][j].push(sigma_mean2_[0]);
      }
  }

  // set sigma_bias
  if(sigmaPerDatum()) {
    // SIGMA0 is not used with MARGINAL, whatever the number of its values
    if(sigma_.size()==1||noise_type_==MARGINAL) {
      const double tmp = sigma_[0];
      sigma_.assign(narg, tmp);
    } else if(sigma_.size()>1&&sigma_.size()!=narg) {
      action_.error("SIGMA0 can accept either one single value or as many values as the number of arguments (with NOISETYPE=MGAUSS|MARGINAL|MOUTLIERS|GENERIC)");
    }
    if(sigma_min_.size()==1) {
      double tmp = sigma_min_[0];
      sigma_min_.resize(narg, tmp);
    } else if(sigma_min_.size()>1&&sigma_min_.size()!=narg) {
      action_.error("SIGMA_MIN can accept either one single value or as many values as the number of arguments (with NOISETYPE=MGAUSS|MARGINAL|MOUTLIERS|GENERIC)");
    }
    if(sigma_max_.size()==1) {
      double tmp = sigma_max_[0];
      sigma_max_.resize(narg, tmp);
    } else if(sigma_max_.size()>1&&sigma_max_.size()!=narg) {
      action_.error("SIGMA_MAX can accept either one single value or as many values as the number of arguments (with NOISETYPE=MGAUSS|MARGINAL|MOUTLIERS|GENERIC)");
    }
    if(Dsigma_.size()==1) {
      double tmp = Dsigma_[0];
      Dsigma_.resize(narg, tmp);
    } else if(Dsigma_.size()>1&&Dsigma_.size()!=narg) {
      action_.error("DSIGMA can accept either one single value or as many values as the number of arguments (with NOISETYPE=MGAUSS|MOUTLIERS|GENERIC)");
    }
  }

  // with DSIGMA=0 in the input the uncertainties are fixed, also after the estimate of SIGMA_MAX
  fixed_sigma_.resize(Dsigma_.size());
  for(unsigned i=0; i<Dsigma_.size(); ++i) {
    fixed_sigma_[i]=(Dsigma_[i]==0.);
  }

  if(limit_.size()<=1) {
    limit_.resize(narg, limit_.empty() ? 0 : limit_[0]);
  } else if(limit_.size()!=narg) {
    action_.error("DATA_TYPE can accept either one single value or as many values as the number of arguments");
  }

  if(!sigma_floor_.empty()) {
    if(!sigmaPerDatum()) {
      action_.error("a minimum uncertainty for each data point needs NOISETYPE=MGAUSS|MARGINAL|MOUTLIERS|GENERIC");
    }
    if(noise_type_==GENERIC&&do_optsigmamean_>0) {
      action_.error("with NOISETYPE=GENERIC and OPTSIGMAMEAN the minimum uncertainty is the standard error of the mean and cannot be set");
    }
    if(noise_type_==GENERIC&&gen_likelihood_==LIKE_LOGN) {
      action_.error("with LIKELIHOOD=LOGN the uncertainties are relative to the data: the experimental errors cannot be used as their minimum");
    }
    plumed_massert(sigma_floor_.size()==narg,"wrong number of minimum uncertainties");
    for(unsigned i=0; i<narg; i++) {
      sigma_min_[i] = std::max(sigma_min_[i],sigma_floor_[i]);
      sigma_[i] = std::max(sigma_[i],sigma_min_[i]);
    }
  }

  for(unsigned i=0; i<sigma_max_.size(); i++) {
    if(sigma_min_[i]>sigma_max_[i]) {
      action_.error("SIGMA_MIN must not be larger than SIGMA_MAX");
    }
    if(noise_type_==MARGINAL&&sigma_min_[i]<=0.) {
      action_.error("SIGMA_MIN must be larger than zero with NOISETYPE=MARGINAL");
    }
  }

  sigma_max_est_.resize(sigma_max_.size(), 0.);

  IFile restart_sfile;
  restart_sfile.link(action_);
  bool restart_found=false;
  double dummy=0.;
  // with a checkpoint the state comes from the checkpoint (readCheckpoint), not from the status file
  const bool from_checkpoint=action_.getRestart() && action_.plumed.checkpointing.isRestartingFromCheckpoint();
  if(from_checkpoint&&active_) {
    log.printf("  Restarting from the checkpoint: the status file %s is not read\n", status_file_name_.c_str());
  }
  if(action_.getRestart()&&!from_checkpoint&&restart_sfile.FileExist(status_file_name_)) {
    restart_sfile.open(status_file_name_);
    restart_found=restart_sfile.scanField("time",dummy);
    if(restart_found) {
      log.printf("  Restarting from %s\n", status_file_name_.c_str());
    } else {
      log.printf("  The status file %s is empty: starting from scratch\n", status_file_name_.c_str());
      restart_sfile.close();
    }
  }
  // reading the status files involves communication between the replicas,
  // so either all the replicas or none of them must restart from their status files
  if(nrep_>1) {
    std::vector<int> nfound(1,restart_found?1:0);
    if(master) {
      multi_sim_comm.Sum(nfound);
    }
    comm.Bcast(nfound,0);
    if(nfound[0]!=0 && nfound[0]!=static_cast<int>(nrep_)) {
      action_.error("the Metainference status file " + status_file_name_ + " is missing or empty for some replicas only");
    }
  }
  if(restart_found) {
    // the weights and ftilde are not initialised from the first step
    for(unsigned i=0; i<nsel_; i++) {
      firstTimeW[i] = false;
    }
    if(noise_type_!=GENERIC) {
      firstTime = false;
    }
    // check for syncronisation
    std::vector<double> dummy_time(nrep_,0);
    if(master&&nrep_>1) {
      dummy_time[replica_] = dummy;
      multi_sim_comm.Sum(dummy_time);
    }
    comm.Sum(dummy_time);
    for(unsigned i=1; i<nrep_; i++) {
      std::string msg = "METAINFERENCE restart files " + status_file_name_ + "  are not in sync";
      if(dummy_time[i]!=dummy_time[0]) {
        plumed_merror(msg);
      }
    }
    // nsel
    const bool restart_sigma_history=restart_sfile.FieldExist("sigmaMean2History_0_0");
    for(unsigned i=0; i<sigma_mean2_last_.size(); i++) {
      std::string msg_i;
      Tools::convert(i,msg_i);
      // narg
      if(sigmaPerDatum()) {
        for(unsigned j=0; j<narg; ++j) {
          std::string msg_j;
          Tools::convert(j,msg_j);
          std::string msg = msg_i+"_"+msg_j;
          double read_sm;
          restart_sfile.scanField("sigmaMean_"+msg,read_sm);
          sigma_mean2_last_[i][j].setFirst(read_sm*read_sm);
        }
      }
      if(noise_type_==GAUSS||noise_type_==OUTLIERS) {
        double read_sm;
        std::string msg_j;
        Tools::convert(0,msg_j);
        std::string msg = msg_i+"_"+msg_j;
        restart_sfile.scanField("sigmaMean_"+msg,read_sm);
        for(unsigned j=0; j<narg; j++) {
          sigma_mean2_last_[i][j].setFirst(read_sm*read_sm);
        }
      }
      if(restart_sigma_history) {
        for(unsigned j=0; j<narg; ++j) {
          std::string msg_j;
          Tools::convert(j,msg_j);
          std::string msg = msg_i+"_"+msg_j;
          std::string read_history;
          restart_sfile.scanField("sigmaMean2History_"+msg,read_history);
          std::vector<std::string> history_values=Tools::getWords(read_history,",");
          plumed_massert(!history_values.empty(),"empty sigma mean history in restart file");
          if(optsigmamean_stride_>0) {
            plumed_massert(history_values.size()<=optsigmamean_stride_,"sigma mean history is longer than AVERAGING in restart file");
          } else {
            plumed_massert(history_values.size()==1,"sigma mean history has invalid size in restart file");
          }
          sigma_mean2_last_[i][j].clear();
          // without OPTSIGMAMEAN only the first value is used
          const unsigned nvalues = (do_optsigmamean_>0 ? history_values.size() : 1);
          for(unsigned k=0; k<nvalues; ++k) {
            double value;
            Tools::convert(history_values[k],value);
            sigma_mean2_last_[i][j].push(value);
          }
        }
      }
    }

    for(unsigned i=0; i<sigma_.size(); ++i) {
      std::string msg;
      Tools::convert(i,msg);
      restart_sfile.scanField("sigma_"+msg,sigma_[i]);
    }
    for(unsigned i=0; i<sigma_max_.size(); ++i) {
      std::string msg;
      Tools::convert(i,msg);
      restart_sfile.scanField("sigma_max_"+msg,sigma_max_[i]);
    }
    if(do_optsigmamean_>1&&restart_sfile.FieldExist("optimized_step_")) {
      restart_sfile.scanField("optimized_step_",optimized_step_);
      sigmamax_opt_done_=optimized_step_>N_optimized_step_;
      for(unsigned i=0; i<sigma_max_est_.size(); ++i) {
        std::string msg;
        Tools::convert(i,msg);
        restart_sfile.scanField("sigma_max_est_"+msg,sigma_max_est_[i]);
        if(sigmamax_opt_done_) {
          restart_sfile.scanField("dsigma_"+msg,Dsigma_[i]);
          if(fixed_sigma_[i]) {
            Dsigma_[i]=0.;
          }
        } else {
          double restart_Dsigma;
          restart_sfile.scanField("dsigma_"+msg,restart_Dsigma);
        }
      }
    } else {
      sigmamax_opt_done_=true;
      if(do_optsigmamean_>1) {
        optimized_step_=N_optimized_step_+1;
      }
    }
    // ftilde is written only after the first step
    if(noise_type_==GENERIC&&restart_sfile.FieldExist("ftilde_0")) {
      ftilde_.resize(narg);
      for(unsigned i=0; i<ftilde_.size(); ++i) {
        std::string msg;
        Tools::convert(i,msg);
        restart_sfile.scanField("ftilde_"+msg,ftilde_[i]);
      }
      firstTime = false;
    }
    double saved_scale, saved_offset;
    restart_sfile.scanField("scale0_",saved_scale);
    restart_sfile.scanField("offset0_",saved_offset);
    restoreScaleOffset(saved_scale, saved_offset);

    for(unsigned i=0; i<nsel_; i++) {
      std::string msg;
      Tools::convert(i,msg);
      double tmp_w;
      restart_sfile.scanField("weight_"+msg,tmp_w);
      if(master) {
        average_weights_[i][replica_] = tmp_w;
        if(nrep_>1) {
          multi_sim_comm.Sum(&average_weights_[i][0], nrep_);
        }
      }
      comm.Sum(&average_weights_[i][0], nrep_);
    }

    // files written when SEM_MAX could give a SIGMA_MAX smaller than SIGMA_MIN
    for(unsigned i=0; i<sigma_.size(); ++i) {
      // with GENERIC and OPTSIGMAMEAN the lower limit is not SIGMA_MIN but sigma mean, and it is applied by get_sigma_mean()
      if(noise_type_==GENERIC && do_optsigmamean_>0) {
        continue;
      }
      sigma_max_[i] = std::max(sigma_max_[i],sigma_min_[i]);
      sigma_[i] = std::max(std::min(sigma_[i],sigma_max_[i]),sigma_min_[i]);
    }
    restart_sfile.scanField();
    restart_sfile.close();
  }

  /* If DSIGMA is not yet initialised do it now */
  for(unsigned i=0; i<sigma_max_.size(); i++)
    if(Dsigma_[i]==-1) {
      Dsigma_[i] = 0.05*(sigma_max_[i] - sigma_min_[i]);
    }

  // add the components (the owner action has already added its own value, if any)
  auto addComp=[&](const std::string& name) {
    av.addComponent(name);
    av.componentIsNotPeriodic(name);
    return getComponent(name);
  };

  if(do_reweight_) {
    valueBiasDer_=addComp("biasDer");
    valueWeight_=addComp("weight");
  }

  valueNeff_=addComp("neff");

  if(doscale_) {
    valueScale=addComp("scale");
  }

  if(dooffset_) {
    valueOffset=addComp("offset");
  }

  if(dooffset_||doscale_) {
    valueAcceptScale=addComp("acceptScale");
  }

  if(noise_type_==GENERIC) {
    valueAcceptFT=addComp("acceptFT");
  }

  if(noise_type_!=MARGINAL) {
    valueAccept=addComp("acceptSigma");
  }

  if(sigmaPerDatum()) {
    for(unsigned i=0; i<sigma_mean2_.size(); ++i) {
      std::string num;
      Tools::convert(i,num);
      valueSigmaMean.push_back(addComp("sigmaMean-"+num));
      valueSigmaMean.back()->set(std::sqrt(sigma_mean2_[i]));
      valueSigma.push_back(addComp("sigma-"+num));
      valueSigma.back()->set(sigma_[i]);
      if(noise_type_==GENERIC) {
        valueFtilde.push_back(addComp("ftilde-"+num));
      }
    }
  } else {
    valueSigmaMean.push_back(addComp("sigmaMean"));
    valueSigmaMean.back()->set(std::sqrt(sigma_mean2_[0]));
    valueSigma.push_back(addComp("sigma"));
    valueSigma.back()->set(sigma_[0]);
  }

  switch(noise_type_) {
  case GENERIC:
    log.printf("  with general metainference ");
    if(gen_likelihood_==LIKE_GAUSS) {
      log.printf(" and a gaussian likelihood\n");
    } else if(gen_likelihood_==LIKE_LOGN) {
      log.printf(" and a log-normal likelihood\n");
    }
    log.printf("  ensemble average parameter sampled with a step %lf of sigma_mean\n", Dftilde_);
    break;
  case GAUSS:
    log.printf("  with gaussian noise and a single noise parameter for all the data\n");
    break;
  case MGAUSS:
    log.printf("  with gaussian noise and a noise parameter for each data point\n");
    break;
  case MARGINAL:
    log.printf("  with gaussian noise and a noise parameter for each data point, integrated between its minimum and its maximum\n");
    log.printf("  with %u upper limits and %u lower limits\n",static_cast<unsigned>(std::count(limit_.begin(),limit_.end(),1)),
               static_cast<unsigned>(std::count(limit_.begin(),limit_.end(),-1)));
    break;
  case OUTLIERS:
    log.printf("  with long tailed gaussian noise and a single noise parameter for all the data\n");
    break;
  case MOUTLIERS:
    log.printf("  with long tailed gaussian noise and a noise parameter for each data point\n");
    break;
  }

  if(doscale_) {
    // check that the scale value is the same for all replicas
    std::vector<double> dummy_scale(nrep_,0);
    if(master&&nrep_>1) {
      dummy_scale[replica_] = scale_;
      multi_sim_comm.Sum(dummy_scale);
    }
    comm.Sum(dummy_scale);
    for(unsigned i=1; i<nrep_; i++) {
      std::string msg = "The SCALE value must be the same for all replicas: check your input or restart file";
      if(dummy_scale[i]!=dummy_scale[0]) {
        plumed_merror(msg);
      }
    }
    log.printf("  sampling a common scaling factor with:\n");
    log.printf("    initial scale parameter %f\n",scale_);
    if(scale_prior_==SC_GAUSS) {
      log.printf("    gaussian prior with mean %f and width %f\n",scale_mu_,Dscale_);
    }
    if(scale_prior_==SC_FLAT) {
      log.printf("    flat prior between %f - %f\n",scale_min_,scale_max_);
      log.printf("    width of the MC moves of scale parameter %f\n",Dscale_);
    }
  }

  if(dooffset_) {
    // check that the offset value is the same for all replicas
    std::vector<double> dummy_offset(nrep_,0);
    if(master&&nrep_>1) {
      dummy_offset[replica_] = offset_;
      multi_sim_comm.Sum(dummy_offset);
    }
    comm.Sum(dummy_offset);
    for(unsigned i=1; i<nrep_; i++) {
      std::string msg = "The OFFSET value must be the same for all replicas: check your input or restart file";
      if(dummy_offset[i]!=dummy_offset[0]) {
        plumed_merror(msg);
      }
    }
    log.printf("  sampling a common offset with:\n");
    log.printf("    initial offset parameter %f\n",offset_);
    if(offset_prior_==SC_GAUSS) {
      log.printf("    gaussian prior with mean %f and width %f\n",offset_mu_,Doffset_);
    }
    if(offset_prior_==SC_FLAT) {
      log.printf("    flat prior between %f - %f\n",offset_min_,offset_max_);
      log.printf("    width of the MC moves of offset parameter %f\n",Doffset_);
    }
  }

  log.printf("  number of experimental data points %u\n",narg);
  log.printf("  number of replicas %u\n",nrep_);
  if(noise_type_!=MARGINAL) {
    log.printf("  initial data uncertainties");
    for(unsigned i=0; i<sigma_.size(); ++i) {
      log.printf(" %f", sigma_[i]);
    }
    log.printf("\n");
  }
  log.printf("  minimum data uncertainties");
  for(unsigned i=0; i<sigma_.size(); ++i) {
    log.printf(" %f",sigma_min_[i]);
  }
  log.printf("\n");
  log.printf("  maximum data uncertainties");
  for(unsigned i=0; i<sigma_.size(); ++i) {
    log.printf(" %f",sigma_max_[i]);
  }
  log.printf("\n");
  if(noise_type_!=MARGINAL) {
    log.printf("  width of the MC moves of data uncertainties");
    for(unsigned i=0; i<sigma_.size(); ++i) {
      log.printf(" %f",Dsigma_[i]);
    }
    log.printf("\n");
  }
  log.printf("  temperature of the system %f\n",kbt_);
  // with MC_CHUNKSIZE every sigma is moved once at most
  if(MCchunksize_>0) {
    MCsteps_=std::min(MCsteps_,static_cast<unsigned>((sigma_.size()+MCchunksize_-1)/MCchunksize_));
  }
  // at every move of the scale and of the offset the replicas sum their energies
  if((doscale_||dooffset_)&&nrep_>1) {
    std::vector<unsigned> nsteps(nrep_,0);
    if(master) {
      nsteps[replica_]=MCsteps_;
      multi_sim_comm.Sum(nsteps);
    }
    comm.Bcast(nsteps,0);
    for(unsigned i=1; i<nrep_; ++i) {
      if(nsteps[i]!=nsteps[0]) {
        action_.error("the number of MC steps (MC_STEPS, or with MC_CHUNKSIZE the steps needed to move each uncertainty once) must be the same for all replicas when the scale or the offset are sampled");
      }
    }
  }
  log.printf("  MC steps %u\n",MCsteps_);
  if(do_optsigmamean_>0&&nrep_<2) {
    log.printf("  WARNING: with a single replica the standard error of the mean is not defined: OPTSIGMAMEAN keeps the initial value of sigma mean\n");
  }
  log.printf("  initial standard errors of the mean");
  for(unsigned i=0; i<sigma_mean2_.size(); ++i) {
    log.printf(" %f", std::sqrt(sigma_mean2_[i]));
  }
  log.printf("\n");

  //resize the number of metainference derivatives and the number of back-calculated data
  metader_.resize(narg, 0.);
  calc_data_.resize(narg, 0.);

  // status file
  if(write_stride_>0&&active_) {
    sfile_.link(action_);
    sfile_.open(status_file_name_);
    if(fmt_.length()>0) {
      sfile_.fmtField(fmt_);
    }
  }

  log<<"  Bibliography "<<action_.plumed.cite("Bonomi, Camilloni, Cavalli, Vendruscolo, Sci. Adv. 2, e150117 (2016)");
  if(do_reweight_) {
    log<<action_.plumed.cite("Bonomi, Camilloni, Vendruscolo, Sci. Rep. 6, 31232 (2016)");
  }
  if(do_optsigmamean_>0) {
    log<<action_.plumed.cite("Loehr, Jussupow, Camilloni, J. Chem. Phys. 146, 165102 (2017)");
  }
  log<<action_.plumed.cite("Bonomi, Camilloni, Bioinformatics, 33, 3999 (2017)");
  log<<"\n";
}

unsigned MetainferenceCore::getSelector() const {
  // set the value of selector for  REM-like stuff
  if(selector_.length()>0) {
    return static_cast<unsigned>(action_.plumed.passMap[selector_]);
  }
  return 0;
}

// The energies below include the Jeffreys prior of the uncertainties, 1/sigma for each sigma.
// With one sigma for all the data (GAUSS, OUTLIERS) the scale and the offset add one more factor 1/sigma each, as in the
// joint Jeffreys prior: this compensates for the integration over them, that otherwise would favour large sigmas.
// With one sigma per datum (MGAUSS, MARGINAL, MOUTLIERS, GENERIC) they add none: one factor per datum would double the forces, while
// the joint prior has a single factor that depends on the calculated data and has a small effect.

double MetainferenceCore::getEnergySP(const std::vector<double> &mean, const std::vector<double> &sigma,
                                      const double scale, const double offset) {
  const double scale2 = scale*scale;
  const double sm2    = sigma_mean2_[0];
  // sigma mean in the units of the experimental data
  const double ssm2   = scale2*sm2;
  const double ss2    = sigma[0]*sigma[0] + ssm2;
  const double sss    = sigma[0]*sigma[0] + sm2;

  // summed over fixed chunks of the data, in chunk order: the result does not change from run to run
  double ene = OpenMP::chunkedSum(narg,dataChunkSize,[&](const std::size_t i,double& omp_ene) {
    const double dev = scale*mean[i]-parameters[i]+offset;
    const double a2 = 0.5*dev*dev + ss2;
    if(ssm2 > 0.0) {
      omp_ene += std::log(2.0*a2/(1.0-std::exp(-a2/ssm2)));
    } else {
      omp_ene += std::log(2.0*a2);
    }
  });
  // add one single Jeffrey's prior and one normalisation per data point, and one more prior for each parameter common
  // to all the data (scale and offset)
  ene += 0.5*std::log(sss) + static_cast<double>(narg)*0.5*std::log(0.5*pi*pi/ss2);
  if(doscale_) {
    ene += 0.5*std::log(sss);
  }
  if(dooffset_) {
    ene += 0.5*std::log(sss);
  }
  return kbt_ * ene;
}

double MetainferenceCore::getEnergySPE(const std::vector<double> &mean, const std::vector<double> &sigma,
                                       const double scale, const double offset) {
  const double scale2 = scale*scale;
  // summed over fixed chunks of the data, in chunk order: the result does not change from run to run
  double ene = OpenMP::chunkedSum(narg,dataChunkSize,[&](const std::size_t i,double& omp_ene) {
    const double sm2 = sigma_mean2_[i];
    // sigma mean in the units of the experimental data
    const double ssm2 = scale2*sm2;
    const double ss2 = sigma[i]*sigma[i] + ssm2;
    const double sss = sigma[i]*sigma[i] + sm2;
    const double dev = scale*mean[i]-parameters[i]+offset;
    const double a2  = 0.5*dev*dev + ss2;
    if(ssm2 > 0.0) {
      omp_ene += 0.5*std::log(sss) + 0.5*std::log(0.5*pi*pi/ss2) + std::log(2.0*a2/(1.0-std::exp(-a2/ssm2)));
    } else {
      omp_ene += 0.5*std::log(sss) + 0.5*std::log(0.5*pi*pi/ss2) + std::log(2.0*a2);
    }
  });
  return kbt_ * ene;
}

double MetainferenceCore::getEnergyMIGEN(const std::vector<double> &mean, const std::vector<double> &ftilde, const std::vector<double> &sigma,
    const double scale, const double offset) {
  // summed over fixed chunks of the data, in chunk order: the result does not change from run to run
  double ene = OpenMP::chunkedSum(narg,dataChunkSize,[&](const std::size_t i,double& omp_ene) {
    const double inv_sb2  = 1./(sigma[i]*sigma[i]);
    const double inv_sm2  = 1./sigma_mean2_[i];
    double devb = 0;
    if(gen_likelihood_==LIKE_GAUSS) {
      devb = scale*ftilde[i]-parameters[i]+offset;
    } else if(gen_likelihood_==LIKE_LOGN) {
      devb = std::log(scale*ftilde[i]/parameters[i]);
    }
    double devm = mean[i] - ftilde[i];
    // deviation + normalisation + jeffrey
    double normb = 0.;
    if(gen_likelihood_==LIKE_GAUSS) {
      normb = -0.5*std::log(0.5/pi*inv_sb2);
    } else if(gen_likelihood_==LIKE_LOGN) {
      normb = -0.5*std::log(0.5/pi*inv_sb2/(parameters[i]*parameters[i]));
    }
    const double normm         = -0.5*std::log(0.5/pi*inv_sm2);
    const double jeffreys      = -0.5*std::log(2.*inv_sb2);
    omp_ene += 0.5*devb*devb*inv_sb2 + 0.5*devm*devm*inv_sm2 + normb + normm + jeffreys;
  });
  return kbt_ * ene;
}

double MetainferenceCore::getEnergyGJ(const std::vector<double> &mean, const std::vector<double> &sigma,
                                      const double scale, const double offset) {
  const double scale2  = scale*scale;
  const double inv_s2  = 1./(sigma[0]*sigma[0] + scale2*sigma_mean2_[0]);
  const double inv_sss = 1./(sigma[0]*sigma[0] + sigma_mean2_[0]);

  // summed over fixed chunks of the data, in chunk order: the result does not change from run to run
  double ene = OpenMP::chunkedSum(narg,cheapDataChunkSize,[&](const std::size_t i,double& omp_ene) {
    double dev = scale*mean[i]-parameters[i]+offset;
    omp_ene += 0.5*dev*dev*inv_s2;
  });
  const double normalisation = -0.5*std::log(0.5/pi*inv_s2);
  const double jeffreys = -0.5*std::log(2.*inv_sss);
  // add Jeffrey's prior in case one sigma for all data points + one normalisation per datapoint, and one more prior
  // for each parameter common to all the data (scale and offset)
  ene += jeffreys + static_cast<double>(narg)*normalisation;
  if(doscale_) {
    ene += jeffreys;
  }
  if(dooffset_) {
    ene += jeffreys;
  }

  return kbt_ * ene;
}

double MetainferenceCore::getEnergyGJE(const std::vector<double> &mean, const std::vector<double> &sigma,
                                       const double scale, const double offset) {
  const double scale2 = scale*scale;

  // summed over fixed chunks of the data, in chunk order: the result does not change from run to run
  double ene = OpenMP::chunkedSum(narg,dataChunkSize,[&](const std::size_t i,double& omp_ene) {
    const double inv_s2  = 1./(sigma[i]*sigma[i] + scale2*sigma_mean2_[i]);
    const double inv_sss = 1./(sigma[i]*sigma[i] + sigma_mean2_[i]);
    double dev = scale*mean[i]-parameters[i]+offset;
    // deviation + normalisation + jeffrey
    const double normalisation = -0.5*std::log(0.5/pi*inv_s2);
    const double jeffreys      = -0.5*std::log(2.*inv_sss);
    omp_ene += 0.5*dev*dev*inv_s2 + normalisation + jeffreys;
  });
  return kbt_ * ene;
}

MarginalLikelihood MetainferenceCore::getMarginal(const unsigned i, const double mean_i, const double scale, const double offset) const {
  const double ssm2  = scale*scale*sigma_mean2_[i];
  const double smin2 = sigma_min_[i]*sigma_min_[i]+ssm2;
  const double smax2 = sigma_max_[i]*sigma_max_[i]+ssm2;
  const double dev   = scale*mean_i-parameters[i]+offset;
  if(limit_[i]==0) {
    return marginalGaussian(dev,smin2,smax2);
  }
  // a lower limit is an upper limit with the opposite sign
  MarginalLikelihood m = marginalUpperLimit(limit_[i]*dev,smin2,smax2);
  m.derivative *= limit_[i];
  return m;
}

double MetainferenceCore::getEnergyMarginal(const std::vector<double> &mean, const double scale, const double offset) {
  // summed over fixed chunks of the data, in chunk order: the result does not change from run to run
  double ene = OpenMP::chunkedSum(narg,dataChunkSize,[&](const std::size_t i,double& omp_ene) {
    omp_ene += getMarginal(i,mean[i],scale,offset).energy;
  });
  return kbt_ * ene;
}

double MetainferenceCore::getEnergy(const std::vector<double> &mean, const std::vector<double> &sigma,
                                    const double scale, const double offset) {
  switch(noise_type_) {
  case GAUSS:
    return getEnergyGJ(mean,sigma,scale,offset);
  case MGAUSS:
    return getEnergyGJE(mean,sigma,scale,offset);
  case MARGINAL:
    return getEnergyMarginal(mean,scale,offset);
  case OUTLIERS:
    return getEnergySP(mean,sigma,scale,offset);
  case MOUTLIERS:
    return getEnergySPE(mean,sigma,scale,offset);
  case GENERIC:
    return getEnergyMIGEN(mean,ftilde_,sigma,scale,offset);
  default:
    plumed_error();
  }
}

// energy (in kBT) of datum i with uncertainty sigma_i, for the noise models with one sigma per datum;
// these are the terms summed in getEnergyGJE, getEnergySPE and getEnergyMIGEN, and are used to
// compute the change of the energy when only a chunk of the sigmas is moved (MC_CHUNKSIZE)
double MetainferenceCore::getEnergyTerm(const unsigned i, const double mean_i, const double sigma_i) const {
  const double scale=scale_;
  const double offset=offset_;
  double ene=0.;
  switch(noise_type_) {
  case MGAUSS: {
    const double scale2 = scale*scale;
    const double inv_s2  = 1./(sigma_i*sigma_i + scale2*sigma_mean2_[i]);
    const double inv_sss = 1./(sigma_i*sigma_i + sigma_mean2_[i]);
    const double dev = scale*mean_i-parameters[i]+offset;
    const double normalisation = -0.5*std::log(0.5/pi*inv_s2);
    const double jeffreys      = -0.5*std::log(2.*inv_sss);
    ene = 0.5*dev*dev*inv_s2 + normalisation + jeffreys;
    break;
  }
  case MOUTLIERS: {
    const double scale2 = scale*scale;
    const double sm2 = sigma_mean2_[i];
    // sigma mean in the units of the experimental data
    const double ssm2 = scale2*sm2;
    const double ss2 = sigma_i*sigma_i + ssm2;
    const double sss = sigma_i*sigma_i + sm2;
    const double dev = scale*mean_i-parameters[i]+offset;
    const double a2  = 0.5*dev*dev + ss2;
    if(ssm2 > 0.0) {
      ene = 0.5*std::log(sss) + 0.5*std::log(0.5*pi*pi/ss2) + std::log(2.0*a2/(1.0-std::exp(-a2/ssm2)));
    } else {
      ene = 0.5*std::log(sss) + 0.5*std::log(0.5*pi*pi/ss2) + std::log(2.0*a2);
    }
    break;
  }
  case GENERIC: {
    const double inv_sb2  = 1./(sigma_i*sigma_i);
    const double inv_sm2  = 1./sigma_mean2_[i];
    double devb = 0;
    if(gen_likelihood_==LIKE_GAUSS) {
      devb = scale*ftilde_[i]-parameters[i]+offset;
    } else if(gen_likelihood_==LIKE_LOGN) {
      devb = std::log(scale*ftilde_[i]/parameters[i]);
    }
    const double devm = mean_i - ftilde_[i];
    double normb = 0.;
    if(gen_likelihood_==LIKE_GAUSS) {
      normb = -0.5*std::log(0.5/pi*inv_sb2);
    } else if(gen_likelihood_==LIKE_LOGN) {
      normb = -0.5*std::log(0.5/pi*inv_sb2/(parameters[i]*parameters[i]));
    }
    const double normm         = -0.5*std::log(0.5/pi*inv_sm2);
    const double jeffreys      = -0.5*std::log(2.*inv_sb2);
    ene = 0.5*devb*devb*inv_sb2 + 0.5*devm*devm*inv_sm2 + normb + normm + jeffreys;
    break;
  }
  default:
    plumed_error();
  }
  return ene;
}

void MetainferenceCore::moveTilde(const std::vector<double> &mean_, double &old_energy) {
  std::vector<double> new_ftilde(sigma_.size());
  new_ftilde = ftilde_;

  // change all tildes
  for(unsigned j=0; j<sigma_.size(); j++) {
    const double r3 = random[0].Gaussian();
    const double ds3 = Dftilde_*std::sqrt(sigma_mean2_[j])*r3;
    new_ftilde[j] = ftilde_[j] + ds3;
  }
  // calculate new energy: the normalisations and the priors do not depend on ftilde,
  // so only the change of the deviations is needed
  // summed over fixed chunks of the data, in chunk order: the result does not change from run to run
  double diff = OpenMP::chunkedSum(narg,cheapDataChunkSize,[&](const std::size_t i,double& omp_diff) {
    const double inv_sb2  = 1./(sigma_[i]*sigma_[i]);
    const double inv_sm2  = 1./sigma_mean2_[i];
    double devb_new = 0;
    double devb_old = 0;
    if(gen_likelihood_==LIKE_GAUSS) {
      devb_new = scale_*new_ftilde[i]-parameters[i]+offset_;
      devb_old = scale_*ftilde_[i]-parameters[i]+offset_;
    } else if(gen_likelihood_==LIKE_LOGN) {
      devb_new = std::log(scale_*new_ftilde[i]/parameters[i]);
      devb_old = std::log(scale_*ftilde_[i]/parameters[i]);
    }
    const double devm_new = mean_[i] - new_ftilde[i];
    const double devm_old = mean_[i] - ftilde_[i];
    omp_diff += 0.5*(devb_new*devb_new-devb_old*devb_old)*inv_sb2 + 0.5*(devm_new*devm_new-devm_old*devm_old)*inv_sm2;
  });
  const double new_energy = old_energy + kbt_*diff;

  // accept or reject
  const double delta = ( new_energy - old_energy ) / kbt_;
  // if delta is negative always accept move
  if( delta <= 0.0 ) {
    old_energy = new_energy;
    ftilde_ = new_ftilde;
    MCacceptFT_++;
    energy_from_differences_ = true;
    // otherwise extract random number
  } else {
    const double s = random[0].RandU01();
    if( s < std::exp(-delta) ) {
      old_energy = new_energy;
      ftilde_ = new_ftilde;
      MCacceptFT_++;
      energy_from_differences_ = true;
    }
  }
}

void MetainferenceCore::moveScaleOffset(const std::vector<double> &mean_, double &old_energy) {
  double new_scale = scale_;

  if(doscale_) {
    if(scale_prior_==SC_FLAT) {
      const double r1 = random[1].Gaussian();
      const double ds1 = Dscale_*r1;
      new_scale += ds1;
      // check boundaries
      new_scale = reflect(new_scale, scale_min_, scale_max_);
    } else {
      // GAUSSIAN prior: the proposal s' = s + (mu-s)/2 + c*r, with r a standard normal number and
      // c = D*e/pi, is an autoregressive move that is reversible with respect to a Gaussian centred
      // in mu with standard deviation 2c/sqrt(3) = 0.9991*D. Accepting with the likelihood alone
      // (no Hastings correction) samples the likelihood times this Gaussian, i.e. the Gaussian prior
      // of mean SCALE0 (OFFSET0) and width DSCALE (DOFFSET); D also sets the size of the moves.
      const double r1 = random[1].Gaussian();
      const double ds1 = 0.5*(scale_mu_-new_scale)+Dscale_*std::exp(1)/pi*r1;
      new_scale += ds1;
    }
  }

  double new_offset = offset_;

  if(dooffset_) {
    if(offset_prior_==SC_FLAT) {
      const double r1 = random[1].Gaussian();
      const double ds1 = Doffset_*r1;
      new_offset += ds1;
      // check boundaries
      new_offset = reflect(new_offset, offset_min_, offset_max_);
    } else {
      // GAUSSIAN prior, see the scale above
      const double r1 = random[1].Gaussian();
      const double ds1 = 0.5*(offset_mu_-new_offset)+Doffset_*std::exp(1)/pi*r1;
      new_offset += ds1;
    }
  }

  // With GENERIC and OPTSIGMAMEAN the lower limit of sigma is sigma mean multiplied by the scale (not with LOGN), so it moves with the scale:
  // a move that would leave a sigma below its new limit is refused. If the limit is already above SIGMA_MAX sigma is equal to the limit,
  // and it follows it: refusing the move the scale could only decrease
  const bool move_limits = doscale_ && noise_type_==GENERIC && gen_likelihood_==LIKE_GAUSS && do_optsigmamean_>0;
  bool refused = false;
  std::vector<double> new_sigma(sigma_);
  std::vector<double> new_sigma_min(sigma_min_);
  if(move_limits) {
    for(unsigned i=0; i<narg; ++i) {
      new_sigma_min[i] = std::fabs(new_scale)*std::sqrt(sigma_mean2_[i]);
      if(sigma_min_[i]>sigma_max_[i]) {
        new_sigma[i] = std::max(new_sigma_min[i],sigma_max_[i]);
      } else if(sigma_[i]<new_sigma_min[i]) {
        refused = true;
      }
    }
  }

  // calculate new energy
  double new_energy = getEnergy(mean_,new_sigma,new_scale,new_offset);
  // it is summed over the replicas: the move is refused by all of them
  if(refused) {
    new_energy = std::numeric_limits<double>::infinity();
  }

  // for the scale/offset we need to consider the total energy;
  // scale and offset stay the same on all the replicas because they use the same random numbers
  // (random[1]) and the same total energy (this assumes that the sums over the replicas give the
  // same result everywhere, which is the case for the MPI implementations we know of)
  std::vector<double> totenergies(2);
  if(master) {
    totenergies[0] = old_energy;
    totenergies[1] = new_energy;
    if(nrep_>1) {
      multi_sim_comm.Sum(totenergies);
    }
  } else {
    totenergies[0] = 0;
    totenergies[1] = 0;
  }
  comm.Sum(totenergies);

  // accept or reject
  const double delta = ( totenergies[1] - totenergies[0] ) / kbt_;
  // if delta is negative always accept move
  if( delta <= 0.0 ) {
    old_energy = new_energy;
    scale_ = new_scale;
    offset_ = new_offset;
    sigma_ = new_sigma;
    sigma_min_ = new_sigma_min;
    MCacceptScale_++;
    // otherwise extract random number
  } else {
    double s = random[1].RandU01();
    if( s < std::exp(-delta) ) {
      old_energy = new_energy;
      scale_ = new_scale;
      offset_ = new_offset;
      sigma_ = new_sigma;
      sigma_min_ = new_sigma_min;
      MCacceptScale_++;
    }
  }
}

void MetainferenceCore::moveSigmas(const std::vector<double> &mean_, double &old_energy, const unsigned i, const std::vector<unsigned> &indices) {
  std::vector<double> new_sigma(sigma_.size());
  new_sigma = sigma_;

  moved_.clear();
  // change MCchunksize_ sigmas
  if (MCchunksize_ > 0) {
    // change random sigmas
    for(unsigned j=0; j<MCchunksize_; j++) {
      const unsigned shuffle_index = j + MCchunksize_ * i;
      if (shuffle_index >= sigma_.size()) {
        // Going any further will segfault but we should still evaluate the sigmas we changed
        break;
      }
      const unsigned index = indices[shuffle_index];
      const double r2 = random[0].Gaussian();
      const double ds2 = Dsigma_[index]*r2;
      new_sigma[index] = sigma_[index] + ds2;
      // check boundaries
      new_sigma[index] = reflect(new_sigma[index], sigma_min_[index], sigma_max_[index]);
      moved_.push_back(index);
    }
  } else {
    // change all sigmas
    for(unsigned j=0; j<sigma_.size(); j++) {
      const double r2 = random[0].Gaussian();
      const double ds2 = Dsigma_[j]*r2;
      new_sigma[j] = sigma_[j] + ds2;
      // check boundaries
      new_sigma[j] = reflect(new_sigma[j], sigma_min_[j], sigma_max_[j]);
    }
  }

  // calculate new energy
  double new_energy = 0.;
  // with one sigma per datum, moving a chunk of sigmas only changes the energy of those data
  const bool chunk_delta = MCchunksize_>0 && sigmaPerDatum();
  if(chunk_delta) {
    double diff = 0.;
    for(const auto j : moved_) {
      diff += getEnergyTerm(j,mean_[j],new_sigma[j]) - getEnergyTerm(j,mean_[j],sigma_[j]);
    }
    new_energy = old_energy + kbt_*diff;
  } else {
    new_energy = getEnergy(mean_,new_sigma,scale_,offset_);
  }

  // accept or reject
  const double delta = ( new_energy - old_energy ) / kbt_;
  // if delta is negative always accept move
  if( delta <= 0.0 ) {
    old_energy = new_energy;
    sigma_ = new_sigma;
    MCaccept_++;
    energy_from_differences_ = energy_from_differences_ || chunk_delta;
    // otherwise extract random number
  } else {
    const double s = random[0].RandU01();
    if( s < std::exp(-delta) ) {
      old_energy = new_energy;
      sigma_ = new_sigma;
      MCaccept_++;
      energy_from_differences_ = energy_from_differences_ || chunk_delta;
    }
  }
}

double MetainferenceCore::doMonteCarlo(const std::vector<double> &mean_) {
  // calculate old energy with the updated coordinates
  double old_energy = getEnergy(mean_,sigma_,scale_,offset_);

  // every evaluation starts from the state at the beginning of the step (see beginEvaluation()),
  // so the trial evaluations of replica exchange repeat the same moves and keep nothing

  // Create std::vector of random sigma indices
  std::vector<unsigned> indices;
  if (MCchunksize_ > 0) {
    for (unsigned j=0; j<sigma_.size(); j++) {
      indices.push_back(j);
    }
    random[2].Shuffle(indices);
  }

  // cycle on MC steps
  for(unsigned i=0; i<MCsteps_; ++i) {
    MCtrial_++;
    // propose move for ftilde
    if(noise_type_==GENERIC) {
      moveTilde(mean_, old_energy);
    }
    // propose move for scale and/or offset
    if(doscale_||dooffset_) {
      moveScaleOffset(mean_, old_energy);
    }
    // propose move for sigma
    if(noise_type_!=MARGINAL) {
      moveSigmas(mean_, old_energy, i, indices);
    }
  }
  // the energy obtained by adding differences is recomputed, so that it does not depend on the history of the moves
  if(energy_from_differences_) {
    energy_from_differences_=false;
    old_energy = getEnergy(mean_,sigma_,scale_,offset_);
  }

  if(noise_type_==MARGINAL) {
    // sigma is not sampled: this is its estimate given the data
    for(unsigned i=0; i<narg; ++i) {
      const double s2 = 1./getMarginal(i,mean_[i],scale_,offset_).inv_s2-scale_*scale_*sigma_mean2_[i];
      sigma_[i] = std::min(std::max(std::sqrt(std::max(s2,0.)),sigma_min_[i]),sigma_max_[i]);
    }
  }

  /* save the result of the sampling */
  /* ftilde */
  if(noise_type_==GENERIC) {
    double accept = static_cast<double>(MCacceptFT_) / static_cast<double>(MCtrial_);
    valueAcceptFT->set(accept);
    for(unsigned i=0; i<sigma_.size(); i++) {
      valueFtilde[i]->set(ftilde_[i]);
    }
  }
  /* scale and offset */
  if(doscale_) {
    valueScale->set(scale_);
  }
  if(dooffset_) {
    valueOffset->set(offset_);
  }
  if(doscale_||dooffset_) {
    double accept = static_cast<double>(MCacceptScale_) / static_cast<double>(MCtrial_);
    valueAcceptScale->set(accept);
  }
  /* sigmas */
  for(unsigned i=0; i<sigma_.size(); i++) {
    valueSigma[i]->set(sigma_[i]);
  }
  if(valueAccept) {
    valueAccept->set(static_cast<double>(MCaccept_) / static_cast<double>(MCtrial_));
  }

  // here we sum the score over the replicas to get the full metainference score that we save as a bias
  if(master) {
    if(nrep_>1) {
      multi_sim_comm.Sum(old_energy);
    }
  } else {
    old_energy=0;
  }
  comm.Sum(old_energy);

  // this is the energy with current coordinates and parameters
  return old_energy;
}

/*
   In the following energy-force functions we don't add the normalisation and the jeffreys priors
   because they are not needed for the forces, the correct MetaInference energy is the one calculated
   in the Monte-Carlo
*/

void MetainferenceCore::getEnergyForceSP(const std::vector<double> &mean, const std::vector<double> &dmean_x,
    const std::vector<double> &dmean_b) {
  const double scale2 = scale_*scale_;
  // sigma mean in the units of the experimental data
  const double ssm2   = scale2*sigma_mean2_[0];
  const double ss2    = sigma_[0]*sigma_[0] + ssm2;
  std::vector<double> f(narg,0);

  if(master) {
    OpenMP::parallel(OpenMP::getNumThreads(),[&]() {
      #pragma omp for
      for(unsigned i=0; i<narg; ++i) {
        const double dev = scale_*mean[i]-parameters[i]+offset_;
        const double a2 = 0.5*dev*dev + ss2;
        if(ssm2 > 0.0) {
          const double t = std::exp(-a2/ssm2);
          const double dit = t/(t-1.); // t can be zero
          f[i] = -scale_*dev*(dit/ssm2 + 1./a2);
        } else {
          f[i] = -scale_*dev*(1./a2);
        }
      }
    });
    // collect contribution to forces and energy from other replicas
    if(nrep_>1) {
      multi_sim_comm.Sum(&f[0],narg);
    }
  }
  // intra-replica summation
  comm.Sum(&f[0],narg);

  double w_tmp = 0.;
  for(unsigned i=0; i<narg; ++i) {
    metader_[i] = -kbt_*f[i]*dmean_x[i];
    w_tmp += kbt_*f[i]*dmean_b[i];
  }

  if(do_reweight_) {
    biasDer_ = -w_tmp;
    valueBiasDer_->set(-w_tmp);
  }
}

void MetainferenceCore::getEnergyForceSPE(const std::vector<double> &mean, const std::vector<double> &dmean_x,
    const std::vector<double> &dmean_b) {
  const double scale2 = scale_*scale_;
  std::vector<double> f(narg,0);

  if(master) {
    OpenMP::parallel(OpenMP::getNumThreads(),[&]() {
      #pragma omp for
      for(unsigned i=0; i<narg; ++i) {
        // sigma mean in the units of the experimental data
        const double ssm2 = scale2*sigma_mean2_[i];
        const double ss2 = sigma_[i]*sigma_[i] + ssm2;
        const double dev = scale_*mean[i]-parameters[i]+offset_;
        const double a2  = 0.5*dev*dev + ss2;
        if(ssm2 > 0.0) {
          const double t   = std::exp(-a2/ssm2);
          const double dit = t/(t-1.); // t can be zero
          f[i] = -scale_*dev*(dit/ssm2 + 1./a2);
        } else {
          f[i] = -scale_*dev*(1./a2);
        }
      }
    });
    // collect contribution to forces and energy from other replicas
    if(nrep_>1) {
      multi_sim_comm.Sum(&f[0],narg);
    }
  }
  comm.Sum(&f[0],narg);

  double w_tmp = 0.;
  for(unsigned i=0; i<narg; ++i) {
    metader_[i] = -kbt_ * dmean_x[i] * f[i];
    w_tmp += kbt_ * dmean_b[i] *f[i];
  }

  if(do_reweight_) {
    biasDer_ = -w_tmp;
    valueBiasDer_->set(-w_tmp);
  }
}

void MetainferenceCore::getEnergyForceGJ(const std::vector<double> &mean, const std::vector<double> &dmean_x,
    const std::vector<double> &dmean_b) {
  const double scale2 = scale_*scale_;
  double inv_s2=0.;

  if(master) {
    inv_s2 = 1./(sigma_[0]*sigma_[0] + scale2*sigma_mean2_[0]);
    if(nrep_>1) {
      multi_sim_comm.Sum(inv_s2);
    }
  }
  comm.Sum(inv_s2);

  // summed over fixed chunks of the data, in chunk order: the result does not change from run to run
  double w_tmp = OpenMP::chunkedSum(narg,cheapDataChunkSize,[&](const std::size_t i,double& omp_w_tmp) {
    const double dev = scale_*mean[i]-parameters[i]+offset_;
    const double mult = dev*scale_*inv_s2;
    metader_[i] = kbt_*dmean_x[i]*mult;
    omp_w_tmp += kbt_*dmean_b[i]*mult;
  });

  if(do_reweight_) {
    biasDer_ = w_tmp;
    valueBiasDer_->set(w_tmp);
  }
}

void MetainferenceCore::getEnergyForceGJE(const std::vector<double> &mean, const std::vector<double> &dmean_x,
    const std::vector<double> &dmean_b) {
  const double scale2 = scale_*scale_;
  std::vector<double> inv_s2(sigma_.size(),0.);

  if(master) {
    for(unsigned i=0; i<sigma_.size(); ++i) {
      inv_s2[i] = 1./(sigma_[i]*sigma_[i] + scale2*sigma_mean2_[i]);
    }
    if(nrep_>1) {
      multi_sim_comm.Sum(&inv_s2[0],sigma_.size());
    }
  }
  comm.Sum(&inv_s2[0],sigma_.size());

  // summed over fixed chunks of the data, in chunk order: the result does not change from run to run
  double w_tmp = OpenMP::chunkedSum(narg,cheapDataChunkSize,[&](const std::size_t i,double& omp_w_tmp) {
    const double dev  = scale_*mean[i]-parameters[i]+offset_;
    const double mult = dev*scale_*inv_s2[i];
    metader_[i] = kbt_*dmean_x[i]*mult;
    omp_w_tmp += kbt_*dmean_b[i]*mult;
  });

  if(do_reweight_) {
    biasDer_ = w_tmp;
    valueBiasDer_->set(w_tmp);
  }
}

void MetainferenceCore::getEnergyForceMarginal(const std::vector<double> &mean, const std::vector<double> &dmean_x,
    const std::vector<double> &dmean_b) {
  std::vector<double> der(narg,0.);

  if(master) {
    OpenMP::parallelFor(narg,OpenMP::getGoodNumThreads(narg,dataChunkSize),[&](const std::size_t i) {
      der[i] = getMarginal(i,mean[i],scale_,offset_).derivative;
    });
    if(nrep_>1) {
      multi_sim_comm.Sum(&der[0],narg);
    }
  }
  comm.Sum(&der[0],narg);

  double w_tmp = 0.;
  for(unsigned i=0; i<narg; ++i) {
    metader_[i] = kbt_*dmean_x[i]*scale_*der[i];
    w_tmp += kbt_*dmean_b[i]*scale_*der[i];
  }

  if(do_reweight_) {
    biasDer_ = w_tmp;
    valueBiasDer_->set(w_tmp);
  }
}

void MetainferenceCore::getEnergyForceMIGEN(const std::vector<double> &mean, const std::vector<double> &dmean_x, const std::vector<double> &dmean_b) {
  std::vector<double> inv_s2(sigma_.size(),0.);
  std::vector<double> dev(sigma_.size(),0.);

  for(unsigned i=0; i<sigma_.size(); ++i) {
    inv_s2[i]   = 1./sigma_mean2_[i];
    if(master) {
      dev[i]  = (mean[i]-ftilde_[i]);
    }
  }
  if(master&&nrep_>1) {
    multi_sim_comm.Sum(&dev[0],dev.size());
  }
  comm.Sum(&dev[0],dev.size());

  // summed over fixed chunks of the data, in chunk order: the result does not change from run to run
  double dene_b = OpenMP::chunkedSum(narg,cheapDataChunkSize,[&](const std::size_t i,double& omp_dene_b) {
    const double dene_x  = kbt_*inv_s2[i]*dmean_x[i]*dev[i];
    omp_dene_b += kbt_*inv_s2[i]*dmean_b[i]*dev[i];
    metader_[i] = dene_x;
  });

  if(do_reweight_) {
    biasDer_ = dene_b;
    valueBiasDer_->set(dene_b);
  }
}

double MetainferenceCore::get_weights(double &weight, double &norm, double &neff) {
  double bias_decay=decay_w_;
  const double dnrep = static_cast<double>(nrep_);
  // calculate the weights either from BIAS
  if(do_reweight_) {
    std::vector<double> bias(nrep_,0);
    if(master) {
      bias[replica_] = reweight_bias_;
      if(nrep_>1) {
        multi_sim_comm.Sum(&bias[0], nrep_);
      }
    }
    comm.Sum(&bias[0], nrep_);

    // accumulate weights
    if(!firstTimeW[iselect]) {
      for(unsigned i=0; i<nrep_; ++i) {
        const double delta=bias[i]-average_weights_[iselect][i];
        average_weights_[iselect][i]+=decay_w_*delta;
      }
    } else {
      // the first bias sets the average directly
      firstTimeW[iselect] = false;
      bias_decay=1.0;
      for(unsigned i=0; i<nrep_; ++i) {
        average_weights_[iselect][i] = bias[i];
      }
    }

    // set average back into bias and set norm to one
    const double maxbias = *(std::max_element(average_weights_[iselect].begin(), average_weights_[iselect].end()));
    for(unsigned i=0; i<nrep_; ++i) {
      bias[i] = std::exp((average_weights_[iselect][i]-maxbias)/kbt_);
    }
    // set local weight, norm and weight variance
    weight = bias[replica_];
    double w2=0.;
    for(unsigned i=0; i<nrep_; ++i) {
      w2 += bias[i]*bias[i];
      norm += bias[i];
    }
    neff = norm*norm/w2;
    valueWeight_->set(weight/norm);
  } else {
    // or arithmetic ones
    neff = dnrep;
    weight = 1.0;
    norm = dnrep;
  }
  valueNeff_->set(neff);
  return bias_decay;
}

void MetainferenceCore::get_sigma_mean(const double weight, const double norm, const double neff, const std::vector<double> &mean) {
  const double dnrep    = static_cast<double>(nrep_);
  std::vector<double> sigma_mean2_tmp(sigma_mean2_.size());

  if(do_optsigmamean_>0) {
    /* this is the current estimate of sigma mean for each argument
       there is one of this per argument in any case  because it is
       the maximum among these to be used in case of GAUSS/OUTLIER */
    std::vector<double> sigma_mean2_now(narg,0);
    if(master) {
      for(unsigned i=0; i<narg; ++i) {
        sigma_mean2_now[i] = weight*(calc_data_[i]-mean[i])*(calc_data_[i]-mean[i]);
      }
      if(nrep_>1) {
        multi_sim_comm.Sum(&sigma_mean2_now[0], narg);
      }
    }
    comm.Sum(&sigma_mean2_now[0], narg);

    // the standard error of the mean is not defined with a single (effective) replica:
    // in that case the history is not updated (neff can differ between replicas with
    // SELECTOR, so this test must not skip the sums above)
    if(neff>1.) {
      for(unsigned i=0; i<narg; ++i) {
        sigma_mean2_now[i] *= 1.0/(neff-1.)/norm;
      }

      // the history is changed by update(): here its maximum is computed as if the value were already added
      pendingSigmaMean2_=sigma_mean2_now;
      pendingSelector_=iselect;
      historyPending_=true;
    }
  }
  // the maximum of the history of datum i, including the value of this evaluation
  auto historyMax=[&](const unsigned i) {
    const SigmaMeanHistory& h=sigma_mean2_last_[iselect][i];
    if(!historyPending_) {
      return h.max();
    }
    return optsigmamean_stride_>0 ? h.maxAfterPush(pendingSigmaMean2_[i]) : h.maxAfterRaiseFirst(pendingSigmaMean2_[i]);
  };

  if(do_optsigmamean_>0) {
    if(sigmaPerDatum()) {
      for(unsigned i=0; i<narg; ++i) {
        /* set to the maximum in history std::vector */
        sigma_mean2_tmp[i] = historyMax(i);
        /* the standard error of the mean */
        valueSigmaMean[i]->set(std::sqrt(sigma_mean2_tmp[i]));
        if(noise_type_==GENERIC) {
          // sigma is in the units of the data (relative to the data with LOGN)
          const double scale = (gen_likelihood_==LIKE_LOGN) ? 1. : std::fabs(scale_);
          sigma_min_[i] = scale*std::sqrt(sigma_mean2_tmp[i]);
          if(sigma_[i] < sigma_min_[i]) {
            sigma_[i] = sigma_min_[i];
          }
          if(sigma_min_[i] > sigma_max_[i] && !warned_sigma_max_) {
            warned_sigma_max_ = true;
            log.printf("  WARNING: the standard error of the mean of datum %u (%f) is larger than SIGMA_MAX (%f): sigma is set to the standard error of the mean\n",i,sigma_min_[i],sigma_max_[i]);
          }
        }
      }
    } else if(noise_type_==GAUSS||noise_type_==OUTLIERS) {
      // find maximum for each data point
      std::vector <double> max_values;
      for(unsigned i=0; i<narg; ++i) {
        max_values.push_back(historyMax(i));
      }
      // find maximum across data points
      const double max_now = *max_element(max_values.begin(), max_values.end());
      // set new value
      sigma_mean2_tmp[0] = max_now;
      valueSigmaMean[0]->set(std::sqrt(sigma_mean2_tmp[0]));
    }
    // endif sigma mean optimization
    // start sigma max optimization
    if(do_optsigmamean_>1&&!sigmamax_opt_done_) {
      for(unsigned i=0; i<sigma_max_.size(); i++) {
        if(sigma_max_est_[i]<sigma_mean2_tmp[i]&&optimized_step_>optsigmamean_stride_) {
          sigma_max_est_[i]=sigma_mean2_tmp[i];
        }
      }
      // ready to set once and for all the value of sigma_max
      if(optimized_step_==N_optimized_step_) {
        // sigma is in the units of the data: sigma mean is multiplied by the largest value allowed for the scale
        double maxscale=1.;
        if(noise_type_!=GENERIC||gen_likelihood_!=LIKE_LOGN) {
          if(doscale_&&scale_prior_==SC_FLAT) {
            maxscale=std::max(std::fabs(scale_min_),std::fabs(scale_max_));
          } else if(doscale_) {
            maxscale=std::fabs(scale_mu_)+3.*Dscale_;
          }
        }
        sigmamax_opt_done_=true;
        // written in the log by update(): a trial evaluation can give another estimate
        std::ostringstream message;
        unsigned nreduced=0;
        for(unsigned i=0; i<sigma_max_.size(); i++) {
          const double estimate=maxscale*std::sqrt(sigma_max_est_[i]*dnrep);
          if(estimate>0. || sigma_min_[i]>0.) {
            sigma_max_[i]=estimate;
          } else {
            // sigma would be zero, and the energy infinite when also sigma mean is zero
            message<<"  WARNING: the SIGMA_MAX estimated for datum "<<i<<" is zero (equal replicas, or a scale equal to zero), as SIGMA_MIN: SIGMA_MAX is not changed ("<<sigma_max_[i]<<")\n";
          }
          if(sigma_max_[i]<sigma_min_[i]) {
            message<<"  WARNING: the SIGMA_MAX estimated for datum "<<i<<" ("<<sigma_max_[i]<<") is smaller than SIGMA_MIN ("<<sigma_min_[i]<<"): sigma is set to SIGMA_MIN\n";
            sigma_max_[i]=sigma_min_[i];
          }
          if(!fixed_sigma_[i]) {
            Dsigma_[i] = 0.05*(sigma_max_[i] - sigma_min_[i]);
          }
          if(sigma_[i]>sigma_max_[i]) {
            sigma_[i]=sigma_max_[i];
            nreduced++;
          }
        }
        const auto range=std::minmax_element(sigma_max_.begin(),sigma_max_.end());
        message<<"  OPTSIGMAMEAN=SEM_MAX: the estimated SIGMA_MAX is between "<<*range.first<<" and "<<*range.second;
        // with MARGINAL sigma is not sampled: it is calculated after this, with the new limits
        if(noise_type_!=MARGINAL) {
          message<<", "<<nreduced<<" of "<<sigma_.size()<<" uncertainties were larger and have been reduced to it";
        }
        message<<"\n";
        pendingMessage_=message.str();
      }
      optimized_step_++;
    }
    // end sigma max optimization
  } else {
    if(sigmaPerDatum()) {
      for(unsigned i=0; i<narg; ++i) {
        sigma_mean2_tmp[i] = sigma_mean2_last_[iselect][i].get(0);
        valueSigmaMean[i]->set(std::sqrt(sigma_mean2_tmp[i]));
      }
    } else if(noise_type_==GAUSS||noise_type_==OUTLIERS) {
      sigma_mean2_tmp[0] = sigma_mean2_last_[iselect][0].get(0);
      valueSigmaMean[0]->set(std::sqrt(sigma_mean2_tmp[0]));
    }
  }

  // GENERIC divides by sigma mean: if the replicas are equal the previous value is kept
  if(noise_type_==GENERIC) {
    for(unsigned i=0; i<narg; ++i) {
      if(sigma_mean2_tmp[i]<=0.) {
        sigma_mean2_tmp[i] = sigma_mean2_[i];
        valueSigmaMean[i]->set(std::sqrt(sigma_mean2_tmp[i]));
      }
    }
  }

  sigma_mean2_ = sigma_mean2_tmp;
}

void MetainferenceCore::replica_averaging(const double weight, const double norm, const double bias_decay, std::vector<double> &mean, std::vector<double> &dmean_b) {
  if(master) {
    for(unsigned i=0; i<narg; ++i) {
      mean[i] = weight/norm*calc_data_[i];
    }
    if(nrep_>1) {
      multi_sim_comm.Sum(&mean[0], narg);
    }
  }
  comm.Sum(&mean[0], narg);
  // set the derivative of the mean with respect to the bias
  for(unsigned i=0; i<narg; ++i) {
    dmean_b[i] = weight/norm/kbt_*(calc_data_[i]-mean[i])*bias_decay;
  }

  // this is only for generic metainference
  if(firstTime) {
    ftilde_ = mean;
    firstTime = false;
  }
}

void MetainferenceCore::saveState(State& s) const {
  s.scale=scale_;
  s.offset=offset_;
  s.sigma=sigma_;
  s.sigma_min=sigma_min_;
  s.sigma_max=sigma_max_;
  s.Dsigma=Dsigma_;
  s.sigma_mean2=sigma_mean2_;
  s.ftilde=ftilde_;
  s.sigma_max_est=sigma_max_est_;
  s.random=random;
  s.MCaccept=MCaccept_;
  s.MCacceptScale=MCacceptScale_;
  s.MCacceptFT=MCacceptFT_;
  s.MCtrial=MCtrial_;
  s.optimized_step=optimized_step_;
  s.sigmamax_opt_done=sigmamax_opt_done_;
  s.firstTime=firstTime;
  s.firstTimeW=firstTimeW;
  s.average_weights=average_weights_;
}

void MetainferenceCore::loadState(const State& s) {
  scale_=s.scale;
  offset_=s.offset;
  sigma_=s.sigma;
  sigma_min_=s.sigma_min;
  sigma_max_=s.sigma_max;
  Dsigma_=s.Dsigma;
  sigma_mean2_=s.sigma_mean2;
  ftilde_=s.ftilde;
  sigma_max_est_=s.sigma_max_est;
  random=s.random;
  MCaccept_=s.MCaccept;
  MCacceptScale_=s.MCacceptScale;
  MCacceptFT_=s.MCacceptFT;
  MCtrial_=s.MCtrial;
  optimized_step_=s.optimized_step;
  sigmamax_opt_done_=s.sigmamax_opt_done;
  firstTime=s.firstTime;
  firstTimeW=s.firstTimeW;
  average_weights_=s.average_weights;
}

void MetainferenceCore::beginEvaluation() {
  const long long int step=action_.getStep();
  if(step!=baseStep_) {
    for(auto& selector : sigma_mean2_last_) {
      for(auto& history : selector) {
        history.beginStep();
      }
    }
    // first evaluation of this step: it starts from the state kept by the last update()
    if(committedSaved_) {
      base_=std::move(committed_);
      committedSaved_=false;
    } else if(working_==Working::committed) {
      saveState(base_);
      working_=Working::base;
    }
    // otherwise nothing was kept since base_ was saved, and base_ is that state
    baseStep_=step;
  } else if(working_==Working::committed) {
    // a further evaluation of a step after its update(): what update() kept must not be lost
    saveState(committed_);
    committedSaved_=true;
  }
  if(working_!=Working::base) {
    loadState(base_);
  }
  working_=Working::evaluated;
  historyPending_=false;
  pendingMessage_.clear();
}

void MetainferenceCore::restoreCommitted() {
  if(committedSaved_) {
    loadState(committed_);
    committedSaved_=false;
    working_=Working::committed;
  } else if(working_==Working::evaluated) {
    // no update() since base_ was saved
    loadState(base_);
    working_=Working::base;
  }
}

double MetainferenceCore::calculate(const unsigned isel, const double reweight_bias) {
  beginEvaluation();
  iselect = isel;
  reweight_bias_ = reweight_bias;
  /* Metainference */
  /* 1) collect weights */
  double weight = 0.;
  double neff = 0.;
  double norm = 0.;
  const double bias_decay=get_weights(weight, norm, neff);

  /* 2) calculate average */
  std::vector<double> mean(narg,0);
  // this is the derivative of the mean with respect to the argument
  std::vector<double> dmean_x(narg,weight/norm);
  // this is the derivative of the mean with respect to the bias
  std::vector<double> dmean_b(narg,0);
  // calculate it
  replica_averaging(weight, norm, bias_decay, mean, dmean_b);

  /* 3) calculates parameters */
  get_sigma_mean(weight, norm, neff, mean);

  /* 4) run monte carlo */
  double ene = doMonteCarlo(mean);

  // calculate bias and forces
  switch(noise_type_) {
  case GAUSS:
    getEnergyForceGJ(mean, dmean_x, dmean_b);
    break;
  case MGAUSS:
    getEnergyForceGJE(mean, dmean_x, dmean_b);
    break;
  case MARGINAL:
    getEnergyForceMarginal(mean, dmean_x, dmean_b);
    break;
  case OUTLIERS:
    getEnergyForceSP(mean, dmean_x, dmean_b);
    break;
  case MOUTLIERS:
    getEnergyForceSPE(mean, dmean_x, dmean_b);
    break;
  case GENERIC:
    getEnergyForceMIGEN(mean, dmean_x, dmean_b);
    break;
  }

  return ene;
}

void MetainferenceCore::update() {
  // keep the state of the last evaluation
  if(working_==Working::evaluated) {
    if(historyPending_) {
      for(unsigned i=0; i<narg; ++i) {
        SigmaMeanHistory& h=sigma_mean2_last_[pendingSelector_][i];
        if(optsigmamean_stride_>0) {
          h.commitPush(pendingSigmaMean2_[i]);
        } else {
          h.commitRaiseFirst(pendingSigmaMean2_[i]);
        }
      }
      historyPending_=false;
    }
    if(!pendingMessage_.empty()) {
      log<<pendingMessage_;
      pendingMessage_.clear();
    }
    working_=Working::committed;
    committedSaved_=false;
  }
  // write status file
  if(write_stride_>0&& (action_.getStep()%write_stride_==0 || action_.getCPT()) ) {
    writeStatus();
  }
}

void MetainferenceCore::writeStatus() {
  if(!active_) {
    return;
  }
  restoreCommitted();
  sfile_.rewind();
  sfile_.printField("time",action_.getTimeStep()*action_.getStep());
  //nsel
  for(unsigned i=0; i<sigma_mean2_last_.size(); i++) {
    std::string msg_i,msg_j;
    Tools::convert(i,msg_i);
    std::vector <double> max_values;
    //narg
    for(unsigned j=0; j<narg; ++j) {
      Tools::convert(j,msg_j);
      std::string msg = msg_i+"_"+msg_j;
      if(sigmaPerDatum()) {
        sfile_.printField("sigmaMean_"+msg,std::sqrt(sigma_mean2_last_[i][j].max()));
      } else {
        // find maximum for each data point
        max_values.push_back(sigma_mean2_last_[i][j].max());
      }
    }
    if(noise_type_==GAUSS||noise_type_==OUTLIERS) {
      // find maximum across data points
      const double max_now = std::sqrt(*max_element(max_values.begin(), max_values.end()));
      Tools::convert(0,msg_j);
      std::string msg = msg_i+"_"+msg_j;
      sfile_.printField("sigmaMean_"+msg, max_now);
    }
  }
  if(do_optsigmamean_>0) {
    for(unsigned i=0; i<sigma_mean2_last_.size(); ++i) {
      std::string msg_i;
      Tools::convert(i,msg_i);
      for(unsigned j=0; j<narg; ++j) {
        std::string msg_j;
        Tools::convert(j,msg_j);
        std::string msg = msg_i+"_"+msg_j;
        std::ostringstream history;
        history << " " << std::setprecision(std::numeric_limits<double>::max_digits10);
        for(unsigned k=0; k<sigma_mean2_last_[i][j].size(); ++k) {
          if(k>0) {
            history << ",";
          }
          history << sigma_mean2_last_[i][j].get(k);
        }
        sfile_.printField("sigmaMean2History_"+msg,history.str());
      }
    }
  }
  for(unsigned i=0; i<sigma_.size(); ++i) {
    std::string msg;
    Tools::convert(i,msg);
    sfile_.printField("sigma_"+msg,sigma_[i]);
  }
  for(unsigned i=0; i<sigma_max_.size(); ++i) {
    std::string msg;
    Tools::convert(i,msg);
    sfile_.printField("sigma_max_"+msg,sigma_max_[i]);
  }
  if(do_optsigmamean_>1) {
    sfile_.printField("optimized_step_",optimized_step_);
    for(unsigned i=0; i<sigma_max_est_.size(); ++i) {
      std::string msg;
      Tools::convert(i,msg);
      sfile_.printField("sigma_max_est_"+msg,sigma_max_est_[i]);
      sfile_.printField("dsigma_"+msg,Dsigma_[i]);
    }
  }
  if(noise_type_==GENERIC) {
    for(unsigned i=0; i<ftilde_.size(); ++i) {
      std::string msg;
      Tools::convert(i,msg);
      sfile_.printField("ftilde_"+msg,ftilde_[i]);
    }
  }
  sfile_.printField("scale0_",scale_);
  sfile_.printField("offset0_",offset_);
  for(unsigned i=0; i<average_weights_.size(); i++) {
    std::string msg_i;
    Tools::convert(i,msg_i);
    sfile_.printField("weight_"+msg_i,average_weights_[i][replica_]);
  }
  sfile_.printField();
  sfile_.flush();
}

}
}

namespace PLMD {
namespace isdb {

void MetainferenceCore::writeCheckpoint(CheckpointWriter& w) {
  if(!active_) {
    return;
  }
  restoreCommitted();
  w.write("narg",narg);
  w.write("nsel",nsel_);
  w.write("nrep",nrep_);
  w.write("scale",scale_);
  w.write("offset",offset_);
  w.write("sigma",sigma_);
  w.write("sigma_min",sigma_min_);
  w.write("sigma_max",sigma_max_);
  w.write("dsigma",Dsigma_);
  w.write("sigma_mean2",sigma_mean2_);
  w.write("ftilde",ftilde_);
  w.write("first_time",firstTime?1:0);
  std::vector<int> ftw(firstTimeW.begin(),firstTimeW.end());
  w.write("first_time_w",ftw);
  for(unsigned i=0; i<random.size(); ++i) {
    w.write("random"+std::to_string(i),random[i].stateToString());
  }
  w.write("mc_accept",MCaccept_);
  w.write("mc_accept_scale",MCacceptScale_);
  w.write("mc_accept_ft",MCacceptFT_);
  w.write("mc_trial",MCtrial_);
  w.write("optimized_step",optimized_step_);
  w.write("sigmamax_opt_done",sigmamax_opt_done_?1:0);
  w.write("sigma_max_est",sigma_max_est_);
  w.write("warned_sigma_max",warned_sigma_max_?1:0);
  for(unsigned i=0; i<nsel_; ++i) {
    w.write("average_weights"+std::to_string(i),average_weights_[i]);
    for(unsigned j=0; j<sigma_mean2_last_[i].size(); ++j) {
      w.write("sigma_mean2_history"+std::to_string(i)+"_"+std::to_string(j),sigma_mean2_last_[i][j].values());
    }
  }
}

void MetainferenceCore::restoreScaleOffset(const double saved_scale, const double saved_offset) {
  // the saved value, if the input allows it: a parameter that is not sampled, or whose interval has changed, is that of the input
  auto restore=[&](const std::string& name, const bool sampled, const bool flat, const double min, const double max, const double saved, double& value) {
    double allowed = sampled ? saved : value;
    if(sampled&&flat) {
      allowed = std::min(std::max(saved,min),max);
    }
    if(allowed!=saved) {
      log.printf("  WARNING: the saved %s (%f) is not compatible with the input: %f is used\n",name.c_str(),saved,allowed);
    }
    value = allowed;
  };
  restore("scale",doscale_,scale_prior_==SC_FLAT,scale_min_,scale_max_,saved_scale,scale_);
  restore("offset",dooffset_,offset_prior_==SC_FLAT,offset_min_,offset_max_,saved_offset,offset_);
}

void MetainferenceCore::readCheckpoint(CheckpointReader& r) {
  if(!active_) {
    return;
  }
  if(r.get<unsigned>("narg")!=narg||r.get<unsigned>("nsel")!=nsel_||r.get<unsigned>("nrep")!=nrep_) {
    action_.error("the checkpoint was written with a different number of data, selectors or replicas");
  }
  auto readVector=[&](const std::string& name,std::vector<double>& v) {
    std::vector<double> tmp;
    r.read(name,tmp);
    if(tmp.size()!=v.size()) {
      action_.error("the checkpoint was written with a different size of "+name);
    }
    v=tmp;
  };
  double saved_scale, saved_offset;
  r.read("scale",saved_scale);
  r.read("offset",saved_offset);
  restoreScaleOffset(saved_scale, saved_offset);
  readVector("sigma",sigma_);
  std::vector<double> saved_sigma_min(sigma_min_.size());
  readVector("sigma_min",saved_sigma_min);
  readVector("sigma_max",sigma_max_);
  if(noise_type_==GENERIC&&do_optsigmamean_>0) {
    // the minimum changes during the simulation
    sigma_min_=saved_sigma_min;
  } else if(sigma_min_!=saved_sigma_min) {
    // the minimum is that of the input (SIGMA_MIN, or the experimental errors): the uncertainties are put back in the interval
    log.printf("  the minimum uncertainties are not those of the checkpoint: those of the input are used\n");
    for(unsigned i=0; i<sigma_.size(); ++i) {
      sigma_max_[i] = std::max(sigma_max_[i],sigma_min_[i]);
      sigma_[i] = std::max(sigma_[i],sigma_min_[i]);
    }
  }
  readVector("dsigma",Dsigma_);
  for(unsigned i=0; i<Dsigma_.size(); ++i) {
    if(fixed_sigma_[i]) {
      Dsigma_[i]=0.;
    }
  }
  readVector("sigma_mean2",sigma_mean2_);
  // ftilde is set at the first step only (GENERIC), so it can be empty before it
  r.read("ftilde",ftilde_);
  if(!ftilde_.empty()&&ftilde_.size()!=narg) {
    action_.error("the checkpoint was written with a different size of ftilde");
  }
  firstTime=r.get<int>("first_time")!=0;
  std::vector<int> ftw;
  r.read("first_time_w",ftw);
  if(ftw.size()!=firstTimeW.size()) {
    action_.error("the checkpoint was written with a different number of selectors");
  }
  for(unsigned i=0; i<ftw.size(); ++i) {
    firstTimeW[i]=(ftw[i]!=0);
  }
  for(unsigned i=0; i<random.size(); ++i) {
    random[i].stateFromString(r.get<std::string>("random"+std::to_string(i)));
  }
  MCaccept_=r.get<long long>("mc_accept");
  MCacceptScale_=r.get<long long>("mc_accept_scale");
  MCacceptFT_=r.get<long long>("mc_accept_ft");
  MCtrial_=r.get<long long>("mc_trial");
  optimized_step_=r.get<unsigned>("optimized_step");
  sigmamax_opt_done_=r.get<int>("sigmamax_opt_done")!=0;
  readVector("sigma_max_est",sigma_max_est_);
  warned_sigma_max_=r.get<int>("warned_sigma_max")!=0;
  for(unsigned i=0; i<nsel_; ++i) {
    readVector("average_weights"+std::to_string(i),average_weights_[i]);
    for(unsigned j=0; j<sigma_mean2_last_[i].size(); ++j) {
      std::vector<double> h;
      r.read("sigma_mean2_history"+std::to_string(i)+"_"+std::to_string(j),h);
      if(!sigma_mean2_last_[i][j].setValues(h)) {
        action_.error("the sigma mean history in the checkpoint is longer than AVERAGING");
      }
    }
  }
  // the next evaluation starts from the state just read
  working_=Working::committed;
  committedSaved_=false;
  baseStep_=-1;
  historyPending_=false;
}

}
}
