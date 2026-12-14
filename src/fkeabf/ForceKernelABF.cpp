/* +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
   Copyright (c) 2026 of Christopher Kang, Rahul Verma, Aditya Sonpal, Alyson Shoji,
   Christophe Chipot and Jim Pfaendtner.

   This file is part of the FK-eABF plumed module.

   The FK-eABF plumed module is free software: you can redistribute it and/or modify
   it under the terms of the GNU Lesser General Public License as published by
   the Free Software Foundation, either version 3 of the License, or
   (at your option) any later version.

   The FK-eABF plumed module is distributed in the hope that it will be useful,
   but WITHOUT ANY WARRANTY; without even the implied warranty of
   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
   GNU Lesser General Public License for more details.

   You should have received a copy of the GNU Lesser General Public License
   along with plumed.  If not, see <http://www.gnu.org/licenses/>.
+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++ */
// ===========================================================================
// FKERNELABF: Force-Kernel extended ABF (FK-eABF), a gridless extended ABF.  The lambda
// dynamics run on a frozen applied field refreshed every REFRESH_STRIDE (sigma snapshot
// -> per-kernel widths -> freeze -> Z0), which decouples the bias timescale from PACE.
// Reference: Kang et al., J. Chem. Theory Comput. 22, 7313 (2026), doi 10.1021/acs.jctc.6c00879.
// ===========================================================================
#include "bias/Bias.h"
#include "core/ActionRegister.h"
#include "tools/IFile.h"
#include "tools/OFile.h"
#include "tools/Communicator.h"
#include "tools/OpenMP.h"
#include "tools/Tools.h"
#include "core/PlumedMain.h"   // getSuffix(): the replica suffix of the raw output files

#include "core/ActionForInterface.h"
#include "core/ActionSet.h"
#include <vector>
#include <array>
#include <unordered_map>
#include <unordered_set>
#include <cmath>
#include <algorithm>
#include <string>
#include <sstream>
#include <iomanip>
#include <cstdio>
#include <cstdarg>
#include <cerrno>
#include <cstring>
#include <cstdint>
#include <cstddef>
#include <utility>
#include <limits>
#include <exception>
#include <functional>
#include <locale>
#if __cplusplus >= 201703L && defined(__has_include)
#  if __has_include(<charconv>)
#    include <charconv>
// libc++ keeps the stream path: on macOS its floating-point to_chars needs macOS 13.3 or later.
#    if defined(__cpp_lib_to_chars) && __cpp_lib_to_chars >= 201611L && !defined(_LIBCPP_VERSION)
#      define FK_STATE_TO_CHARS 1
#    endif
#  endif
#endif
#include <cstdlib>
#ifdef _WIN32
#  include "tools/FileTools.h"
#include <filesystem>
#include <system_error>
#include <io.h>
#else
#include <sys/stat.h>
#include <unistd.h>
#include <fcntl.h>
#endif

// The CHECKPOINT action, output components with a type, and DOIs in the manual.
#include "core/Checkpointing.h"
#include "tools/Checkpoint.h"
#define FK_ADD_COMPONENT(keys, name, descr) (keys).addOutputComponent(name, "default", "scalar", descr)
#define FK_ADD_DOI(keys, doi) (keys).addDOI(doi)

// Pool size from which the k-d tree (KdTree below) replaces full scans of a kernel pool.
// Results do not depend on it; -DFK_KDTREE_MIN_KERNELS=1 sends every pool through the tree.
#ifndef FK_KDTREE_MIN_KERNELS
#define FK_KDTREE_MIN_KERNELS 4096
#endif

namespace PLMD {
namespace fkeabf {

// The lambda noise: the mt19937 sequence with normals from the polar method, drawn, written and read as libstdc++'s
// std::mt19937 and std::normal_distribution<double>(0, 1) do it, so that a state file continues the same stream with
// any C++ library (libc++ draws the normals of a pair in the other order and writes its state in another form).
class LambdaNoise {
public:
  explicit LambdaNoise(uint32_t s) {
    seed(s);
  }
  void seed(uint32_t s) {
    x_[0] = s;
    for (unsigned i = 1; i < N; ++i) {
      x_[i] = 1812433253u * (x_[i - 1] ^ (x_[i - 1] >> 30)) + i;
    }
    p_ = N;
    haveSaved_ = false;
  }
  double normal() {
    double r;
    if (haveSaved_) {
      haveSaved_ = false;
      r = saved_;
    } else {
      double x, y, r2;
      do {
        x = 2.0 * uniform() - 1.0;
        y = 2.0 * uniform() - 1.0;
        r2 = x * x + y * y;
      } while (r2 > 1.0 || r2 == 0.0);
      const double m = std::sqrt(-2 * std::log(r2) / r2);
      saved_ = x * m;
      haveSaved_ = true;
      r = y * m;
    }
    return r + 0.0;   // libstdc++ adds the mean, 0, which turns -0 into +0
  }
  // "x[0] .. x[623] p 0 1 haveSaved [saved]", the engine's and the distribution's text
  void write(std::ostream& os) const {
    const std::ios_base::fmtflags flags = os.flags();
    const std::streamsize precision = os.precision();
    os.flags(std::ios_base::dec | std::ios_base::left);
    for (unsigned i = 0; i < N; ++i) {
      os << x_[i] << ' ';
    }
    os << p_;
    os.flags(std::ios_base::scientific | std::ios_base::left);
    os.precision(17);
    os << ' ' << 0.0 << ' ' << 1.0 << ' ' << (haveSaved_ ? 1 : 0);
    if (haveSaved_) {
      os << ' ' << saved_;
    }
    os.flags(flags);
    os.precision(precision);
  }
  // False, with the state unchanged, if the text is not in that form.
  bool read(std::istream& is) {
    uint32_t x[N];
    for (unsigned i = 0; i < N; ++i) {
      unsigned long long w;
      if (!(is >> w) || w > 0xffffffffull) {
        return false;
      }
      x[i] = static_cast<uint32_t>(w);
    }
    unsigned long long p;
    double mean, stddev, saved = 0.0;
    int h;
    if (!(is >> p >> mean >> stddev >> h) || p > N || mean != 0.0 || stddev != 1.0 || (h != 0 && h != 1)) {
      return false;
    }
    const bool have = h == 1;
    if (have && (!(is >> saved) || !std::isfinite(saved))) {
      return false;
    }
    std::copy(x, x + N, x_);
    p_ = static_cast<unsigned>(p);
    haveSaved_ = have;
    saved_ = saved;
    return true;
  }

private:
  static const unsigned N = 624;
  uint32_t next() {
    if (p_ >= N) {
      for (unsigned k = 0; k < N; ++k) {
        const uint32_t y = (x_[k] & 0x80000000u) | (x_[(k + 1) % N] & 0x7fffffffu);
        x_[k] = x_[(k + 397) % N] ^ (y >> 1) ^ ((y & 1u) ? 0x9908b0dfu : 0u);
      }
      p_ = 0;
    }
    uint32_t z = x_[p_++];
    z ^= z >> 11;
    z ^= (z << 7) & 0x9d2c5680u;
    z ^= (z << 15) & 0xefc60000u;
    z ^= z >> 18;
    return z;
  }
  double uniform() {   // in [0, 1) from two draws, as generate_canonical<double, 53>
    double sum = static_cast<double>(next());
    sum += static_cast<double>(next()) * 4294967296.0;
    const double u = sum / 18446744073709551616.0;
    return u >= 1.0 ? std::nextafter(1.0, 0.0) : u;
  }
  uint32_t x_[N];
  unsigned p_ = N;
  bool haveSaved_ = false;
  double saved_ = 0.0;
};

//+PLUMEDOC BIAS FKERNELABF
/*
Force-kernel extended adaptive biasing force (FK-eABF): extended-system ABF with kernels in place of a grid.

This method is described in the paper cited below. As in [DRR](DRR.md), each argument $z_i$ is coupled to a fictitious
coordinate $\lambda_i$ by a spring of energy $\frac{1}{2}\kappa_i(z_i-\lambda_i)^2$ (KAPPA), and $\lambda$ follows Langevin
dynamics, integrated by this action, with mass $\kappa_i\tau_i^2/4\pi^2$ (TAU) and friction FRICTION. The spring acts on
the atoms through the arguments; its energy is the `bias` component. Where DRR accumulates the mean force on a grid,
FKERNELABF stores it in Gaussian kernels, so that the memory and the cost grow with the region sampled rather than with the
volume of the domain, and the estimate is applied in full from the first refresh, with no ramp such as FULLSAMPLES.

Every PACE steps the spring force $\kappa(z-\lambda)$ is taken as a sample twice: at $\lambda$, for the biasing force, and
at $z$, for the free energy. A sample is merged into the nearest kernel within THRESH kernel widths, or starts a new
kernel; the default THRESH should not normally be changed. Kernel $k$ holds a center, the mean $\boldsymbol{\mu}_k$ of its
samples, their number $N_k$ and widths $\sigma_{k,i}$. The mean force is estimated as

$$
\hat{\mathbf{g}}(\boldsymbol{\lambda}) = \frac{\sum_k \alpha_k N_k\,\phi_k(\boldsymbol{\lambda})\,\boldsymbol{\mu}_k}
{\sum_k \alpha_k N_k\,\phi_k(\boldsymbol{\lambda})}, \qquad \alpha_k = \prod_i \frac{\sigma_{0,i}}{\sigma_{k,i}},
$$

where $\sigma_{0,i}$ is SIGMA and $\phi_k$ is a Gaussian of widths $\sigma_{k,i}$, truncated at NSIGMACUT widths and shifted
so that its value and slope vanish there, like the kernels of [OPES_METAD](OPES_METAD.md). The widths follow Silverman's
rule, $\sigma_i=\sigma_{0,i}\,[n_{\text{eff}}(d+2)/4]^{-1/(d+4)}$ for $d$ arguments and
$n_{\text{eff}}=(\sum_k N_k)^2/\sum_k N_k^2$ effective samples, down to SIGMA_MIN. Production runs should set SIGMA, close
to the typical fluctuation of each argument, and SIGMA_MIN: without SIGMA_MIN the widths keep shrinking, and from three
arguments up the kernel pools keep growing and the run slows down. Without SIGMA the width is measured over the first
ADAPTIVE_SIGMA_STRIDE steps, during which the action applies no force; this is meant for tests. The biasing force on
$\lambda$ is

$$
\mathbf{F}(\boldsymbol{\lambda}) = -\hat{\mathbf{g}}(\boldsymbol{\lambda})
- k_BT(\gamma-1)\,\frac{\nabla Z(\boldsymbol{\lambda})}{Z_0+Z(\boldsymbol{\lambda})},
\qquad Z(\boldsymbol{\lambda}) = \sum_k \alpha_k N_k\,\phi_k(\boldsymbol{\lambda}),
$$

where both terms come from a copy of the $\lambda$ kernels that is frozen between refreshes, every REFRESH_STRIDE steps;
$\mathbf{F}$ is zero before the first refresh, while the spring acts from the start (without SIGMA, after the first
ADAPTIVE_SIGMA_STRIDE steps). The second term, with $\gamma$ given by BIASFACTOR, pushes $\lambda$ out of the regions
it has sampled and fades as $Z$ flattens; values of $\gamma$ from 5 to 20 are typical. $Z_0$ is the median of $Z$ at up
to Z0_SAMPLE_CAP of the frozen kernel centers, and the term is $-\nabla V_{\text{ex}}$, with
$V_{\text{ex}}=k_BT(\gamma-1)\ln(1+Z/Z_0)$ the `Vex` component. The first term is not, in general, the gradient of a
potential, and `bias` holds the spring energy only. Each component of $\mathbf{F}$ is limited to MAXFORCE, and each sample
taken at $\lambda$ to MUXCLAMP, which must lie well above the thermal spread of the spring force, $\sqrt{\kappa k_BT}$; the
samples taken at $z$ are not limited.

On a periodic argument the mean of $\hat{\mathbf{g}}$ around each loop that the frozen kernels cover in full is subtracted
from it, so that a constant offset in the estimate does not drive $\lambda$ around the period. This is on by default for up
to two arguments (ZEROMEAN, NOZEROMEAN), and the free-energy estimate does not use it.

The kernels of the samples taken at $z$ give the free-energy gradient with the corrected z-averaged restraint (CZAR)
estimator, as in DRR,

$$
\nabla A(z) = -\langle\kappa(z-\lambda)\rangle_z - k_BT\,\nabla\ln\tilde\rho(z),
$$

where $\tilde\rho$ is the biased density of $z$, also taken from the kernels. They are written to
`<label>.czar_kernels_<step>.dat` every CZARSTRIDE steps and at the end of the run, and the free energy is computed from
them by `czar_integrate`, a separate program distributed in the [FK-eABF repository](https://github.com/chrisalkang/fk-eabf).

SIGMA, SIGMA_MIN, LAMBDA_MIN and LAMBDA_MAX are in the units of each argument, KAPPA in energy per squared unit of the
argument, and MAXFORCE and MUXCLAMP in energy per unit of the argument; periodic distances use the minimum image.
Non-periodic arguments need LAMBDA_MIN and LAMBDA_MAX, at which $\lambda$ is reflected and which also bound the domain of
the CZAR files. On a periodic argument SIGMA may not exceed a quarter of the period, and the widths are capped (NSIGMACUT)
so that no kernel reaches past the point opposite its center. FKERNELABF accepts up to eight scalar arguments and requires
STRIDE=1. It cannot be inside an [UPDATE_IF](UPDATE_IF.md) block.

The state file, `<label>.state.dat`, written every STATESTRIDE steps, at engine checkpoints and at the end of the run,
continues a run exactly with RESTART. With the [CHECKPOINT](CHECKPOINT.md) action the state is also stored in PLUMED's
checkpoint, and a restart from one takes it from there. A restart compares the settings of the method with those saved in
the state and stops on a difference.

With WALKERS_MPI the replicas of a multi-replica run (`plumed driver --multi`, GROMACS `-multidir`) are multiple walkers
that share their samples: at every deposition each walker's sample is deposited by all of them, in the order of the
replicas, so that they hold the same kernels, and each applies the field to its own $\lambda$. The walkers need SIGMA
and the same settings, and must run the same steps; give each its own SEED. Each writes its own files, with the replica
suffix; the CZAR files are the same in all of them. A restart takes all walkers from states of the same step, or all from
one state file without the suffix (each walker's noise then restarts from its SEED). Both conditions are checked when
the run starts.

The `<arg>_fict` components are $\lambda$ after this step's move, one step ahead of the arguments and `bias`; walls on
$\lambda$ act on them. The `<arg>_springforce` components are the spring force $F=\kappa(z-\lambda)$ from the $z$ and
$\lambda$ of `bias`, so $\lambda=z-F/\kappa$ on the same step. Print them: eABF reweighting needs these pairs of $z$ and
$\lambda$.

## Examples

A distance, with the exploration force:

```plumed
d: DISTANCE ATOMS=1,2
fk: FKERNELABF ...
  ARG=d
  KAPPA=5000
  SIGMA=0.05
  SIGMA_MIN=0.025
  LAMBDA_MIN=0.2
  LAMBDA_MAX=1.2
  BIASFACTOR=4
  CZARSTRIDE=500000
...
PRINT ARG=d,fk.d_fict,fk.d_springforce,fk.bias STRIDE=500 FILE=COLVAR
```

The two backbone dihedrals of alanine dipeptide, with walls that keep one fictitious coordinate between -2.5 and 2.5
(walls do not wrap a periodic argument, so a wall on one needs both sides):

```plumed
phi: TORSION ATOMS=5,7,9,15
psi: TORSION ATOMS=7,9,15,17
fk: FKERNELABF ...
  ARG=phi,psi
  KAPPA=500,500
  SIGMA=0.17,0.17
  SIGMA_MIN=0.0705,0.0705
  BIASFACTOR=10
  SEED=1
  CZARSTRIDE=250000
  STATESTRIDE=1000000
...
LOWER_WALLS ARG=fk.psi_fict AT=-2.5 KAPPA=1000
UPPER_WALLS ARG=fk.psi_fict AT=2.5 KAPPA=1000
PRINT ARG=phi,psi,fk.* STRIDE=500 FILE=COLVAR
```

Four walkers, one per replica:

```plumed
#SETTINGS NREPLICAS=4
phi: TORSION ATOMS=5,7,9,15
psi: TORSION ATOMS=7,9,15,17
fk: FKERNELABF ...
  ARG=phi,psi
  KAPPA=500,500
  SIGMA=0.17,0.17
  SIGMA_MIN=0.0705,0.0705
  BIASFACTOR=10
  SEED=@replicas:{1,2,3,4}
  WALKERS_MPI
  CZARSTRIDE=250000
...
```

The free energy from the last snapshot of a run of $10^6$ steps:

```bash
czar_integrate -i fk.czar_kernels_01000000.dat -o pmf.dat
```
*/
//+ENDPLUMEDOC

class ForceKernelABF : public bias::Bias {
private:
  // The MD engine's kBT, 0 if it passes none.  Not getkBT(), which parses TEMP again and so lists
  // TEMP=-1 among the defaults of the expanded input.
  double engineKbT() {
    const ActionForInterface* kb = plumed.getActionSet().selectWithLabel<ActionForInterface*>("kBT");
    return kb ? kb->copyOutput(0)->get() : 0.0;
  }
  static constexpr unsigned MAX_DIM = 8;

  unsigned dim_;

  // --- internal extended Lagrangian ---
  std::vector<double> kappa_;
  std::vector<double> mass_;
  std::vector<double> friction_;
  double kT_;
  std::vector<double> s_fict_;
  std::vector<double> v_fict_;
  bool firstStep_;

  // --- adaptive sigma warmup (when SIGMA is not given) ---
  bool adaptiveSigma_;
  unsigned adaptiveSigmaStride_;
  unsigned adaptiveCounter_;
  std::vector<double> av_cv_;  // Welford running mean of z
  std::vector<double> av_M2_;  // Welford running sum of squared deviations
  LambdaNoise rng_;

  // --- kernel / ABF parameters ---
  unsigned pace_;
  double thresh_;     // compression threshold (default 1.0)
  double nsigmaCut_;  // kernel cutoff in width units (default 4.0)
  // Force-shifted kernel phi = (w - c) - c*(NSIGMACUT^2 - d^2)/2, c = exp(-NSIGMACUT^2/2):
  // value and slope vanish at the cutoff, so Z, grad Z and the forces are continuous.
  double valAtCutoff_;
  // BIASFACTOR gamma > 1 adds F_ex = -kT(gamma-1) grad Z/(Z0+Z) on lambda; Z0 is the
  // median of Z over the frozen kernel centers (or a sample of them, Z0_SAMPLE_CAP), recomputed at each freeze.
  double biasFactor_;
  double Z0_density_;
  // --- gauge fix for periodic axes ---
  // On a periodic CV oint dA/dlambda dlambda = 0, which the NW estimate does not enforce:
  // a constant offset in ghat drives lambda round the loop, decays only slowly, and
  // breaks the Boltzmann premise of CZAR.  The mean of ghat_i is removed on every slice
  // {lambda_i varies, lambda_{-i} fixed}: a field over lambda_{-i}, a scalar in 1D (as in
  // Colvars).  Curl with zero mean on every slice is not removed.
  std::vector<std::vector<double>> sliceGauge_;  // [dim_][prod_{j!=i} n_j]
  std::vector<std::vector<char>>   sliceOk_;     // slice spans axis i -> correction valid
  std::vector<size_t>              gaugeN_;      // [dim_] grid points per axis, for lookup
  std::vector<double> gaugeShift_;   // [dim_] slice-mean, reported and used as fallback
  std::vector<double> gaugeMin_, gaugeMax_, gaugeRms_;   // over slices, per axis
  bool zeroMeanPeriodic_ = true;     // on up to 2D by default; NOZEROMEAN / ZEROMEAN override
  double gaugeCoverage_ = 0.0;       // fraction of quadrature points with Z>0
  bool anyPeriodicAxis() const {
    for (unsigned i = 0; i < dim_; ++i)
      if (periodic_[i]) {
        return true;
      }
    return false;
  }

  // Flattened index over the axes j != i, in increasing j, with axis i removed.
  size_t sliceKey(unsigned i, const size_t* idx) const {
    size_t k = 0;
    for (unsigned j = 0; j < dim_; ++j) {
      if (j == i) {
        continue;
      }
      k = k * gaugeN_[j] + idx[j];
    }
    return k;
  }
  size_t sliceCount(unsigned i) const {
    size_t t = 1;
    for (unsigned j = 0; j < dim_; ++j)
      if (j != i) {
        t *= gaugeN_[j];
      }
    return t;
  }

  // Multilinear interpolation of sliceGauge_[i] at lambda_{-i}, so the applied force has
  // no steps; slices whose loop is not closed (!sliceOk_) contribute 0.
  double sliceGaugeAt(unsigned i, const std::vector<double>& lam) const {
    if (i >= sliceGauge_.size() || sliceGauge_[i].empty()) {
      return 0.0;
    }
    if (dim_ == 1) {
      return sliceOk_[i][0] ? sliceGauge_[i][0] : 0.0;
    }
    unsigned other[MAX_DIM];
    unsigned nOther = 0;
    size_t b0[MAX_DIM];
    double fr[MAX_DIM];
    for (unsigned j = 0; j < dim_; ++j) {
      if (j == i) {
        continue;
      }
      const size_t nj = gaugeN_[j];
      double t = (lam[j] - domMin_[j]) / domLen_[j] * (double)nj - 0.5;
      double fl = std::floor(t);
      long long b = (long long)fl;
      double f = t - fl;
      if (periodic_[j]) {
        b = ((b % (long long)nj) + (long long)nj) % (long long)nj;
      } else {
        if (b < 0) {
          b = 0;
          f = 0.0;
        }
        if (b >= (long long)nj - 1) {
          b = (long long)nj - 1;
          f = 0.0;
        }
      }
      other[nOther] = j;
      b0[nOther] = (size_t)b;
      fr[nOther] = f;
      ++nOther;
    }
    double acc = 0.0, wsum = 0.0;
    const unsigned corners = 1u << nOther;
    size_t idx[MAX_DIM] = {};
    for (unsigned c = 0; c < corners; ++c) {
      double w = 1.0;
      for (unsigned m = 0; m < nOther; ++m) {
        const bool hi = (c >> m) & 1u;
        w *= hi ? fr[m] : (1.0 - fr[m]);
        size_t bj = b0[m] + (hi ? 1 : 0);
        const size_t nj = gaugeN_[other[m]];
        if (periodic_[other[m]]) {
          if (bj >= nj) {
            bj -= nj;
          }
        } else if (bj >= nj)       {
          bj = nj - 1;
        }
        idx[other[m]] = bj;
      }
      if (w == 0.0) {
        continue;
      }
      const size_t k = sliceKey(i, idx);
      wsum += w;
      if (sliceOk_[i][k]) {
        acc += w * sliceGauge_[i][k];
      }
    }
    return (wsum > 0.0) ? acc / wsum : 0.0;
  }
  std::vector<double> z0WorkBuf_;
  bool z0Ready_ = false;
  bool zDomainWarned_ = false;       // one-shot z-outside-CZAR-domain warning
  uint64_t muxClampHitCount_   = 0;  // cumulative MUXCLAMP clip counters
  uint64_t muxClampTotalCount_ = 0;
  bool     muxClampWarned_     = false;
  uint64_t maxForceHitCount_   = 0;  // axis-steps where MAXFORCE capped the non-spring force
  uint64_t maxForceTotalCount_ = 0;
  bool     maxForceWarned_     = false;
  double muxClamp_;   // per-kernel mu clamp
  double maxForce_;   // NW mean-force clamp
  std::vector<double> sigma0_;       // base width: SIGMA, or the warmup estimate in adaptive mode
  // sigma_init (SIGMA, or the warmup estimate): anchors the static bounds and alpha;
  // saved, so a restart re-derives the same bounds.
  std::vector<double> sigma0_anchor_;
  std::vector<double> sigmaMin_;   // SIGMA_MIN, or 0 (no floor) when not given
  bool sigmaMinSet_ = false;
  // sigma_k cap = min(SIGMA_MAX_FACTOR*sigma_anchor, periodicWidthCap() for periodic CVs).
  std::vector<double> sigmaMaxEffective_;
  bool fixedSigma_;
  double sigmaMaxFactor_ = 4.0;

  // --- lambda kernels (drive the bias, indexed at lambda) ---
  struct Kernel {
    std::array<double,MAX_DIM> center = {};
    std::array<double,MAX_DIM> mu = {};      // running mean of kappa(z-lambda), lambda-side; clamped to +/-MUXCLAMP per update
    std::array<double,MAX_DIM> sigma = {};   // effective local bandwidth (= sigma_merge snapshot, clamped per kernel)
    // Welford/Chan second moment of the clamped samples (diagnostic, varF column).
    std::array<double,MAX_DIM> M2_force = {};
    double Nk = 0.0;
    uint64_t id = 0;
  };
  std::vector<Kernel> kernels_;
  // Per-kernel eval cache: inv_sig2 = 1/(sigma^2 + eps), alpha = prod sigma0/sigma, for
  // kernel = alpha * exp(-0.5 sum d^2/sigma^2).  THRESH and NSIGMACUT are in widths.
  struct KernelEvalCache {
    std::array<double,MAX_DIM> inv_sig2 = {};
    double               alpha    = 1.0;
  };
  std::vector<KernelEvalCache> kernelCache_;
  unsigned nKernels_;
  double totalN_;
  double sumNk2_;   // sum N_k^2; neff = totalN_^2 / sumNk2_

  // --- frozen applied field ---
  // Between freezes the lambda dynamics read only this snapshot (never kernels_), so the
  // applied field is fixed in time.  Flat arrays: kernel k, axis i at [k*dim_+i].
  std::vector<double>   fCenter_;    // [M*dim_] hot (reject scan)
  std::vector<double>   fInvSig2_;   // [M*dim_] hot (reject) + pass (dZ); 1/(sigma_k^2+eps)
  std::vector<double>   fMu_;        // [M*dim_] cold: clamped mean force at freeze
  std::vector<double>   fAlpha_;     // [M]      cold: product sigma0_anchor/sigma_k (KDE norm)
  std::vector<double>   fNk_;        // [M]      cold
  std::vector<uint64_t> fId_;        // [M]      cold: source id (restart + Z0 hash)
  size_t frozenCount_ = 0;           // # frozen kernels (== fAlpha_.size())
  size_t frozenSize()  const {
    return frozenCount_;
  }
  bool   frozenEmpty() const {
    return frozenCount_ == 0;
  }
  void   frozenClear() {
    fCenter_.clear();
    fInvSig2_.clear();
    fMu_.clear();
    fAlpha_.clear();
    fNk_.clear();
    fId_.clear();
    frozenCount_ = 0;
    dropFrozenIndex();
  }
  void   frozenReserve(size_t n) {
    fCenter_.reserve(n*dim_);
    fInvSig2_.reserve(n*dim_);
    fMu_.reserve(n*dim_);
    fAlpha_.reserve(n);
    fNk_.reserve(n);
    fId_.reserve(n);
  }
  void   frozenPush(const double* center, const double* inv_sig2, const double* mu,
                    double alpha, double Nk, uint64_t id) {
    for (unsigned i = 0; i < dim_; ++i) {
      fCenter_.push_back(center[i]);
      fInvSig2_.push_back(inv_sig2[i]);
      fMu_.push_back(mu[i]);
    }
    fAlpha_.push_back(alpha);
    fNk_.push_back(Nk);
    fId_.push_back(id);
    ++frozenCount_;
  }
  unsigned long long freezeCount_ = 0;     // diagnostic: # of freezes so far
  // Z0_SAMPLE_CAP (0 = all centers).
  size_t z0SampleCap_ = 256;
  // Frozen-field neighbor list around lambda: rebuilt at each freeze and when lambda
  // drifts far enough that a kernel outside it could reach the cutoff.
  std::vector<unsigned> frozenNlist_;
  std::vector<double>   frozenNlistCenter_;
  std::vector<double>   frozenNlistMaxInvSig2_;  // max 1/sigma^2 per CV over ALL frozen kernels
  bool frozenNlistUpdate_ = true;

  // Cell list over the frozen field (up to three CVs): cells at least one kernel cutoff wide,
  // tiling periodic axes exactly, so the stencils find every kernel in reach.
  std::vector<std::vector<unsigned>> frozenCellBins_;   // bin -> frozen-kernel indices
  std::array<double, 3> frozenCellWidth_ = {1.0, 1.0, 1.0};
  std::array<int,    3> frozenCellCount_ = {1, 1, 1};
  bool frozenCellListValid_ = false;

  // Static k-d tree over kernel centers (axes scaled by a width, periodic ones by minimum
  // image).  A query may also return farther points; callers keep their exact test and
  // walk the result in pool order, so the sums are bit-identical to a full scan.
  static constexpr size_t KD_LEAF   = 16;     // points per leaf
  static constexpr double KD_MARGIN = 1e-9;   // relative margin on every query radius
  struct KdTree {
    size_t d = 0;
    std::vector<double> invScale, period;     // per axis; period in scaled units, 0 if none
    std::vector<double> pts;                  // scaled coordinates, in tree order
    std::vector<uint64_t> keys;               // key of each point, in tree order
    std::vector<int> left, right;             // per node: children, -1 for a leaf
    std::vector<size_t> begin, end;           // per node: range of points
    std::vector<double> lo, hi;               // per node: bounding box, scaled
    // Every point within one period [win0, win0 + P) on each periodic axis: a query then
    // wraps once, with no division per node.
    bool windowed = false;
    std::vector<double> win0, halfP;          // per axis: window start, half period (scaled)
    void clear() {
      d = 0;
      invScale.clear();
      period.clear();
      pts.clear();
      keys.clear();
      left.clear();
      right.clear();
      begin.clear();
      end.clear();
      lo.clear();
      hi.clear();
      windowed = false;
      win0.clear();
      halfP.clear();
    }
    bool empty() const {
      return keys.empty();
    }

    // Distance from x to [l, h] along one scaled axis (an arc if periodic, P > 0).
    static double gap(double x, double l, double h, double P) {
      if (P > 0.0) {
        const double ext = h - l;
        if (ext >= P) {
          return 0.0;
        }
        double y = x - l;
        y -= P * std::floor(y / P);            // offset past l, in [0, P]
        if (y <= ext) {
          return 0.0;
        }
        return std::min(y - ext, P - y);
      }
      if (x < l) {
        return l - x;
      }
      if (x > h) {
        return x - h;
      }
      return 0.0;
    }

    // Build from centers[k*dim + i] (key keysIn[k], or k), splitting at the median of the
    // widest axis.  Left empty, and callers scan, if a width or coordinate is unusable.
    void build(size_t dim, const double* centers, const uint64_t* keysIn, size_t n,
               const std::vector<double>& scale, const std::vector<double>& periodIn) {
      clear();
      if (dim == 0 || n == 0 || scale.size() < dim || periodIn.size() < dim) {
        return;
      }
      // The tree works in scaled units (one width per axis), and so do the periods.
      for (size_t i = 0; i < dim; ++i)
        if (!std::isfinite(scale[i]) || !(scale[i] > 0.0)) {
          return;
        }
      for (size_t j = 0; j < n * dim; ++j)
        if (!std::isfinite(centers[j])) {
          return;
        }
      d = dim;
      invScale.assign(d, 0.0);
      period.assign(d, 0.0);
      win0.assign(d, 0.0);
      halfP.assign(d, 0.0);
      for (size_t i = 0; i < d; ++i) {
        invScale[i] = 1.0 / scale[i];
        if (periodIn[i] > 0.0) {
          period[i] = periodIn[i] * invScale[i];
          halfP[i] = 0.5 * period[i];
        }
      }
      pts.resize(n * d);
      keys.resize(n);
      for (size_t k = 0; k < n; ++k) {
        keys[k] = keysIn ? keysIn[k] : (uint64_t)k;
        for (size_t i = 0; i < d; ++i) {
          pts[k*d + i] = centers[k*d + i] * invScale[i];
        }
      }
      // Windowed: on every periodic axis the points span less than a period, so a query wraps
      // once into the window from the lowest point instead of dividing by the period at each node.
      windowed = true;
      for (size_t i = 0; i < d; ++i) {
        if (!(period[i] > 0.0)) {
          continue;
        }
        double mn = pts[i], mx = pts[i];
        for (size_t k = 1; k < n; ++k) {
          const double v = pts[k*d + i];
          if (v < mn) {
            mn = v;
          }
          if (v > mx) {
            mx = v;
          }
        }
        win0[i] = mn;
        if (!(mx - mn < period[i])) {
          windowed = false;
        }
      }
      const size_t nodesEst = 2 * (n / KD_LEAF + 1) + 1;
      left.reserve(nodesEst);
      right.reserve(nodesEst);
      begin.reserve(nodesEst);
      end.reserve(nodesEst);
      lo.reserve(nodesEst * d);
      hi.reserve(nodesEst * d);
      auto newNode = [&](size_t b, size_t e) -> int {
        const int id = (int)left.size();
        left.push_back(-1);
        right.push_back(-1);
        begin.push_back(b);
        end.push_back(e);
        lo.resize(lo.size() + d, 0.0);
        hi.resize(hi.size() + d, 0.0);
        return id;
      };
      std::vector<std::pair<double, size_t>> kv;
      std::vector<double> rowTmp;
      std::vector<uint64_t> keyTmp;
      // Each node holds the points [begin, end) of pts and keys and their bounding box; a node
      // with more than KD_LEAF points is split in two at the median of its widest axis.
      std::vector<int> work(1, newNode(0, n));
      while (!work.empty()) {
        const int nd = work.back();
        work.pop_back();
        const size_t b = begin[nd], e = end[nd], off = (size_t)nd * d;
        double mn[MAX_DIM], mx[MAX_DIM];
        for (size_t i = 0; i < d; ++i) {
          mn[i] = mx[i] = pts[b*d + i];
        }
        for (size_t p = b + 1; p < e; ++p) {
          const double* r = &pts[p*d];
          for (size_t i = 0; i < d; ++i) {
            if (r[i] < mn[i]) {
              mn[i] = r[i];
            }
            if (r[i] > mx[i]) {
              mx[i] = r[i];
            }
          }
        }
        for (size_t i = 0; i < d; ++i) {
          lo[off + i] = mn[i];
          hi[off + i] = mx[i];
        }
        if (e - b <= KD_LEAF) {
          continue;
        }
        // Pick the widest axis and reorder the node's points (and keys) so its lower half comes first.
        size_t axis = 0;
        for (size_t i = 1; i < d; ++i)
          if (mx[i] - mn[i] > mx[axis] - mn[axis]) {
            axis = i;
          }
        const size_t m = e - b, half = m / 2;
        kv.resize(m);
        for (size_t p = 0; p < m; ++p) {
          kv[p] = std::make_pair(pts[(b + p)*d + axis], p);
        }
        std::nth_element(kv.begin(), kv.begin() + half, kv.end(),
        [](const std::pair<double,size_t>& a, const std::pair<double,size_t>& c) {
          return a.first < c.first;
        });
        rowTmp.resize(m * d);
        keyTmp.resize(m);
        for (size_t p = 0; p < m; ++p) {
          const size_t s = b + kv[p].second;
          for (size_t i = 0; i < d; ++i) {
            rowTmp[p*d + i] = pts[s*d + i];
          }
          keyTmp[p] = keys[s];
        }
        std::copy(rowTmp.begin(), rowTmp.begin() + m*d, pts.begin() + b*d);
        std::copy(keyTmp.begin(), keyTmp.begin() + m, keys.begin() + b);
        const size_t mid = b + half;
        const int l = newNode(b, mid);
        const int r = newNode(mid, e);
        left[nd] = l;
        right[nd] = r;
        work.push_back(r);
        work.push_back(l);
      }
    }

    // Append the key of every point within radius (scaled units) of q (unscaled).
    template<typename T>
    void query(const double* q, double radius, std::vector<T>& out) const {
      if (keys.empty()) {
        return;
      }
      double x[MAX_DIM];
      for (size_t i = 0; i < d; ++i) {
        x[i] = q[i] * invScale[i];
        if (windowed && period[i] > 0.0) {          // the image of q inside the window
          double y = x[i] - win0[i];
          y -= period[i] * std::floor(y / period[i]);
          if (!(y < period[i])) {
            y = 0.0;
          }
          x[i] = win0[i] + y;
        }
      }
      const double r2 = radius * radius;
      int stackBuf[128];                            // holds at most depth + 1 nodes
      int sp = 0;
      stackBuf[sp++] = 0;
      while (sp > 0) {
        const int nd = stackBuf[--sp];
        const double* L = &lo[(size_t)nd * d];
        const double* H = &hi[(size_t)nd * d];
        double g2 = 0.0;
        for (size_t i = 0; i < d && g2 <= r2; ++i) {
          const double xi = x[i];
          double g;
          if (period[i] > 0.0) {
            if (!windowed) {
              g = gap(xi, L[i], H[i], period[i]);
            } else if (xi < L[i]) {
              g = std::min(L[i] - xi, xi + period[i] - H[i]);
            } else if (xi > H[i]) {
              g = std::min(xi - H[i], L[i] + period[i] - xi);
            } else {
              g = 0.0;
            }
          } else {
            g = (xi < L[i]) ? L[i] - xi : ((xi > H[i]) ? xi - H[i] : 0.0);
          }
          g2 += g * g;
        }
        if (g2 > r2) {
          continue;
        }
        if (left[nd] < 0) {
          for (size_t p = begin[nd]; p < end[nd]; ++p) {
            const double* c = &pts[p*d];
            double s = 0.0;
            for (size_t i = 0; i < d; ++i) {
              double dd = x[i] - c[i];
              if (period[i] > 0.0) {
                if (windowed) {
                  if (dd > halfP[i]) {
                    dd -= period[i];
                  } else if (dd < -halfP[i]) {
                    dd += period[i];
                  }
                } else {
                  dd -= period[i] * std::floor(dd / period[i] + 0.5);
                }
              }
              s += dd * dd;
              if (s > r2) {
                break;
              }
            }
            if (s <= r2) {
              out.push_back((T)keys[p]);
            }
          }
        } else {
          stackBuf[sp++] = right[nd];
          stackBuf[sp++] = left[nd];
        }
      }
    }
  };

  // Sort pool indices and drop duplicates (a bitmap for large sets).
  static void sortUnique(std::vector<unsigned>& v, size_t poolSize) {
    if (poolSize > 0 && v.size() * 64 > poolSize) {
      std::vector<uint64_t> bits((poolSize + 63) / 64, 0);
      for (unsigned k : v)
        if (k < poolSize) {
          bits[k >> 6] |= (uint64_t(1) << (k & 63));
        }
      v.clear();
      for (size_t w = 0; w < bits.size(); ++w) {
        const uint64_t b = bits[w];
        for (unsigned t = 0; t < 64 && (b >> t) != 0; ++t)
          if ((b >> t) & 1u) {
            v.push_back((unsigned)(w * 64 + t));
          }
      }
    } else {
      std::sort(v.begin(), v.end());
      v.erase(std::unique(v.begin(), v.end()), v.end());
    }
  }

  // Above three CVs: the tree over the frozen field, for FK_KDTREE_MIN_KERNELS or more kernels.
  KdTree frozenTree_;
  // The tree is kept across freezes for unchanged rows; changed or new rows (fLoose_)
  // are checked directly, and fRho_ widens the radius if the widths grew.
  bool fIdxValid_ = false;
  std::vector<double> fIdxScale_;
  std::vector<unsigned> fLoose_;
  std::vector<unsigned char> fLooseFlag_;
  double fRho_ = 1.0;
  bool fIdxKept_ = false;            // the tree was kept at a freeze since its build
  KdTree fLooseTree_;                // the loose rows, rebuilt at every freeze that keeps the tree
  void dropFrozenIndex() {
    frozenTree_.clear();
    fIdxValid_ = false;
    fIdxKept_ = false;
    fLoose_.clear();
    fLooseFlag_.clear();
    fLooseTree_.clear();
  }
  void fLooseAdd(size_t k) {
    if (k >= fLooseFlag_.size()) {
      fLooseFlag_.resize(k + 1, 0);
    }
    if (!fLooseFlag_[k]) {
      fLooseFlag_[k] = 1;
      fLoose_.push_back((unsigned)k);
    }
  }

  // --- z kernels (CZAR estimator, indexed at z; mu unclamped) ---
  struct ZKernel {
    std::array<double,MAX_DIM> center = {};
    std::array<double,MAX_DIM> mu = {};
    std::array<double,MAX_DIM> sigma = {};
    double Nk = 0.0;
    uint64_t id = 0;
  };
  std::vector<ZKernel> zKernels_;
  unsigned nZKernels_;
  double zTotalN_;
  double zSumNk2_;

  // --- stable kernel IDs and id->index maps ---
  uint64_t nextKernelId_;
  uint64_t nextZKernelId_;
  std::unordered_map<uint64_t, unsigned> idMap_;   // lambda kernel id -> index
  std::unordered_map<uint64_t, unsigned> zIdMap_;  // z-kernel id -> index

  // --- neighbor list (for lambda-kernels only) ---
  bool nlist_;
  double nlistCutFactor_;
  double nlistSkinFactor_;
  // nlistCutFactor_ * NSIGMACUT^2
  double nlistBroadphaseCutoff2_ = 0.0;
  // Squared drift (in widths) a list tolerates before a rebuild.
  double mergeNlistMargin2_  = 0.0;
  double frozenNlistMargin2_ = 0.0;
  std::vector<unsigned> nlistIdx_;
  std::vector<double> nlistCenter_;
  bool nlistUpdate_;
  // sigma_merge at last merge-nlist build; rebuild trigger on sigma growth.
  std::array<double,MAX_DIM> nlistMaxSig_ = {};

  // --- neighbor list (for z-kernels; accelerates geometric merge search) ---
  std::vector<unsigned> znlistIdx_;
  // Large z-pools skip the z merge list (z outruns its margin between deposits) and
  // query the merge index directly; the chosen kernel is the same.
  bool zIndexMode() const {
    return nlist_ && nZKernels_ >= (unsigned)FK_KDTREE_MIN_KERNELS;
  }
  bool zWasIndexMode_ = false;
  std::vector<double> znlistCenter_;
  bool znlistUpdate_;
  std::array<double,MAX_DIM> znlistMaxSig_ = {};   // sigma_merge_z at last z-merge-nlist build

  // --- merge-search index per live pool (FK_KDTREE_MIN_KERNELS kernels or more).  The
  // tree is a snapshot: kernels created since, or moved more than KD_SLACK merge widths,
  // sit on a loose list that every search checks.  Results equal the full scan's.
  static constexpr double   KD_SLACK = 0.25;          // merge widths
  static constexpr unsigned KD_NONE  = 0xFFFFFFFFu;   // slot of a kernel not indexed
  static constexpr size_t   KD_LOOSE_MAX = 2048;      // largest loose list before a rebuild
  struct MergeIndex {
    KdTree tree;
    std::vector<double> scale;        // merge width, sqrt(sigma^2 + 1e-300), at the build
    std::vector<unsigned> slotOfId;   // tree slot by kernel id; KD_NONE when not indexed
    std::vector<uint64_t> loose;      // ids created, or moved too far, since the build
    bool valid = false;
    void clear() {
      tree.clear();
      scale.clear();
      slotOfId.clear();
      loose.clear();
      valid = false;
    }
  };
  MergeIndex mergeIndex_, zMergeIndex_;
  std::vector<unsigned> mergeCand_;   // candidate scratch for the merge searches

  // --- lambda-domain bounds for non-periodic BAOAB reflection (LAMBDA_MIN/MAX) ---
  std::vector<double> gridMin_, gridMax_;
  // REFRESH_STRIDE cadence (Z0 regularizer, sigma refresh, eval-nlist rebuild).
  unsigned gridPace_;

  // --- domain ---
  std::vector<double> domMin_, domMax_, domLen_;
  std::vector<bool> periodic_;

  // --- output files (snapshots step-stamped; the state replaced in place) ---
  std::string kernelFile_;
  unsigned kernelStride_;
  std::string czarFile_;
  unsigned czarStride_;
  std::string suffix_;       // the replica suffix of the raw files, kept by value: the destructor needs it
  std::string stateFile_;    // this replica's state file (raw writes), suffix included
  std::string stateBase_;    // the same name without the suffix, for IFile
  // The states at the last two engine checkpoints ([1] the older), kept apart from STATESTRIDE
  // writes; after a crash the one of the MD's resume step is loaded instead of a state file that
  // is ahead of the MD.  The older one serves an engine killed while it replaced its checkpoint.
  std::string stateCptBase_[2], stateCptFile_[2];
  long long cptAltStep_[2] = {-1, -1};  // their steps, on restart, where they differ from the state file's
  long long cptLinkedStep_ = -1;  // the checkpoint step [0] was made for; the same on every rank
  unsigned seed_ = 123456789u; // SEED, to restart a replica's lambda noise from a shared state
  // WALKERS_MPI: the replicas that share their samples and this replica's index among them; whether their kernels
  // have been compared (at the first step).
  unsigned walkers_ = 1, walkerRank_ = 0;
  bool walkersChecked_ = false;
  unsigned stateStride_;
  bool restartAllowFresh_;   // RESTART_ALLOW_FRESH: warn-continue on missing state file
  bool postRestartLogPending_;
  long long restartFileStep_ = -1;  // FK state file step, for the restart step-mismatch check
  // On a restart from another time than the MD's, a lambda this many sqrt(kT/kappa) from z is reset to z.
  static constexpr double STALE_LAMBDA_TOL = 5.0;
  std::string kernelInfoFile_;
  unsigned kernelInfoStride_;
  OFile kernelInfoOFile_;
  bool kernelInfoFileOpen_;

  std::vector<std::string> fictNames_;
  std::vector<double> fictExtForce_;  // ext force on fk.*_fict (PLUMED walls), read in update()
  Value* valueVex_ = nullptr;
  Value* valueForce2_ = nullptr;
  std::vector<Value*> valueFict_;
  std::vector<Value*> valueSpringForce_;

  // --- sigma_merge snapshots, constant between REFRESH_STRIDE events, so all kernels of
  // an interval share one width.
  std::vector<double> sigma_merge_snapshot_;     // lambda-side
  std::vector<double> sigma_z_merge_snapshot_;   // z-side
  std::vector<double> cachedSig_;
  std::vector<double> cachedZSig_;
  bool sigDirty_;
  bool zSigDirty_;
  inline void markSigDirty()  {
    sigDirty_  = true;
  }
  inline void markZSigDirty() {
    zSigDirty_ = true;
  }

  // --- BAOAB constants. c1 = exp(-friction*dt), c2 = sqrt(kT/m*(1-c1^2)).
  std::vector<double> baoab_c1_;
  std::vector<double> baoab_c2_;
  bool baoabReady_;
  double last_dt_ = 0.0;  // BAOAB coefficient cache key - recompute if dt changes

  // Checkpoint bookkeeping.  An engine restarting from a checkpoint of step N computes
  // step N again (GROMACS -cpi), so the state records the last processed step and its
  // outputs, and calculate() replays that step instead of integrating it twice.
  long long lastStep_ = -1;          // last step fully processed by calculate()
  std::vector<double> lastLambda_;   // lambda the coupling spring used on that step
  std::vector<double> lastZ_;        // z of that step: a replay must see the same z
  // A replay needs the MD to reproduce the saved z to this many sqrt(kT/kappa) (the
  // margin allows for reduced-precision checkpoints).
  static constexpr double REPLAY_Z_TOL = 1e-2;
  // Per axis: v_fict_ still owes the last step's closing half-kick.
  std::vector<char> kickPending_;
  double kickHalfDt_ = 0.0;  // half the timestep of the interval whose closing half-kick is pending (0: unknown)
  double lastVex_ = 0.0;             // Vex and force2 reported on that step
  double lastForce2_ = 0.0;
  bool replayStep_ = false;          // the current step is a replay of lastStep_
  bool stepOpen_ = false;            // calculate() ran for this step but update() has not
  bool openStepLogged_ = false;      // the end-of-run note on an open step, logged once
  long long stateWrittenStep_ = -1;  // lastStep_ at the most recent successful state write
  double czarWrittenN_ = 0.0;        // zTotalN_ held by the most recent CZAR snapshot
  // Every rank computes the same; only rank 0 writes the raw files (its log messages: see appendLog).
  bool writer_ = true;
  bool multiRank_ = false;   // more than one rank

  // --- per-step work arrays, reused from step to step ---
  std::vector<double> work_cv_, work_springF_;
  std::vector<double> work_s_, work_f_, work_z_;
  std::vector<double> work_gf_, work_gf2_;
  // The post-drift eval of step N, reused bit-identically as the pre-drift eval of step
  // N+1 (same lambda and frozen field); invalidated at a freeze.
  double eval_cache_Z_ = 0.0;
  std::array<double,MAX_DIM> eval_cache_dZ_{};
  bool eval_cache_valid_ = false;
  // The sample, taken before the integration and deposited after it.
  std::vector<double> sampleSnap_s_, sampleSnap_z_, sampleSnap_f_;

  // ================ helpers ================
  double sq(double x) const {
    return x * x;
  }

  // |x| <= c, as max(-c, min(c, x)), except that a NaN stays NaN instead of becoming +c.
  static double clampAbs(double x, double c) {
    return (x > c) ? c : ((x < -c) ? -c : x);
  }

  bool explorationActive() const {
    return biasFactor_ > 1.0;
  }

  // Read as signed and range-checked: PLUMED wraps a negative value into an unsigned.
  unsigned parseCount(const std::string& key, unsigned def) {
    long long v = def;
    parse(key, v);
    if (v < 0 || v > (long long)std::numeric_limits<unsigned>::max())
      error(key + " must be an integer from 0 to " +
            std::to_string(std::numeric_limits<unsigned>::max()) + " (got " +
            std::to_string(v) + ").");
    return (unsigned)v;
  }
  // A finite number of at least lo (above lo if strict).  isfinite also rejects NaN, which v < lo lets through.
  double parseFinite(const std::string& key, double def, double lo, bool strict) {
    double v = def;
    parse(key, v);
    if (!std::isfinite(v) || (strict ? v <= lo : v < lo)) {
      error(key + " must be a finite number " + (strict ? "> " : ">= ") + (lo == 0.0 ? "0" : "1") + ".");
    }
    return v;
  }
  // One value per CV from a keyword given one value or one per CV, each finite and > 0 (>= 0 with allowZero);
  // empty when an optional keyword is not given.
  std::vector<double> parsePerCV(const std::string& key, bool allowZero, bool required = false) {
    std::vector<double> v;
    parseVector(key, v);
    if (required && v.empty()) {
      error(key + " needs one value or one per CV.");
    }
    if (v.size() == 1) {
      const double x = v[0];   // assign() may not be given a reference into v
      v.assign(dim_, x);
    } else if (!v.empty() && v.size() != dim_) {
      error(key + ": one value or one per CV.");
    }
    for (double x : v)
      if (!std::isfinite(x) || x < 0.0 || (x == 0.0 && !allowZero)) {
        error(key + " must be a finite number " + (allowZero ? ">= 0" : "> 0") + " for every CV.");
      }
    return v;
  }

  // x moved inside the reflecting walls of a non-periodic CV, where lambda must start.
  double insideWalls(unsigned i, double x) const {
    return periodic_[i] ? x : std::min(std::max(x, gridMin_[i]), gridMax_[i]);
  }
  double wrapToDomain(unsigned i, double x) const {
    if (!periodic_[i]) {
      return x;
    }
    double L = domLen_[i];
    if (L <= 0) {
      return x;
    }
    double y = x - domMin_[i];
    y -= L * std::floor(y / L);
    return domMin_[i] + y;
  }

  double periodicDelta(unsigned i, double from, double to) const {
    double d = to - from;
    if (periodic_[i] && domLen_[i] > 0) {
      d -= domLen_[i] * std::round(d / domLen_[i]);
    }
    return d;
  }

  // While uniformValid_, all live kernels hold uniformSig_ and uniformCache_.
  bool uniformValid_ = false;
  std::array<double,MAX_DIM> uniformSig_ = {};
  KernelEvalCache uniformCache_;
  // Refresh one kernel's eval cache (whenever K.sigma changes).  alpha uses the fixed
  // sigma0_anchor_, so Z keeps one normalization over the run.
  inline void refreshKernelCacheAt(unsigned k) {
    const Kernel& K = kernels_[k];
    KernelEvalCache& c = kernelCache_[k];
    double a = 1.0;
    const std::vector<double>& s0 =
      (sigma0_anchor_.size() == dim_) ? sigma0_anchor_ : sigma0_;
    for (unsigned i = 0; i < dim_; ++i) {
      const double s = K.sigma[i];
      c.inv_sig2[i] = 1.0 / (s * s + 1e-300);
      a *= s0[i] / (s + 1e-300);
    }
    c.alpha = a;
    if (uniformValid_) {
      bool same = (c.alpha == uniformCache_.alpha);
      for (unsigned i = 0; i < dim_ && same; ++i) {
        same = (K.sigma[i] == uniformSig_[i]) && (c.inv_sig2[i] == uniformCache_.inv_sig2[i]);
      }
      if (!same) {
        uniformValid_ = false;
      }
    }
  }

  inline void pushKernelCacheBack() {
    kernelCache_.emplace_back();
    refreshKernelCacheAt((unsigned)kernels_.size() - 1);
  }
  inline void swapKernelCacheTail(unsigned dst, unsigned last) {
    kernelCache_[dst] = kernelCache_[last];
    kernelCache_.pop_back();
  }
  inline void popKernelCacheBack() {
    kernelCache_.pop_back();
  }
  // resize (not assign) so readState push_back values survive.
  void refreshAllKernelCaches() {
    uniformValid_ = false;
    kernelCache_.resize(nKernels_);
    for (unsigned k = 0; k < nKernels_; ++k) {
      refreshKernelCacheAt(k);
    }
  }

  // sigma_k = the sigma_merge snapshot, clamped to [sigmaMin_, sigmaMaxEffective_].
  inline void recomputeSigmaForKernel(unsigned k) {
    const auto& sig = currentSigma();
    Kernel& K = kernels_[k];
    for (unsigned i = 0; i < dim_; ++i) {
      double s = sig[i];
      s = std::max(s, sigmaMin_[i]);
      if (!sigmaMaxEffective_.empty()) {
        s = std::min(s, sigmaMaxEffective_[i]);  // empty until the bounds are set
      }
      K.sigma[i] = s;
    }
  }

  // The same for every live kernel, so a continuous run matches a restart.
  void refreshAllSigmas() {
    // All kernels get the same width and cache; nothing to do if they hold them already.
    const auto& sig = currentSigma();
    std::array<double,MAX_DIM> s = {};
    KernelEvalCache c;
    const std::vector<double>& s0 =
      (sigma0_anchor_.size() == dim_) ? sigma0_anchor_ : sigma0_;
    double a = 1.0;
    for (unsigned i = 0; i < dim_; ++i) {
      double v = sig[i];
      v = std::max(v, sigmaMin_[i]);
      if (!sigmaMaxEffective_.empty()) {
        v = std::min(v, sigmaMaxEffective_[i]);
      }
      s[i] = v;
      c.inv_sig2[i] = 1.0 / (v * v + 1e-300);
      a *= s0[i] / (v + 1e-300);
    }
    c.alpha = a;
    bool same = uniformValid_ && (c.alpha == uniformCache_.alpha);
    for (unsigned i = 0; i < dim_ && same; ++i) {
      same = (s[i] == uniformSig_[i]) && (c.inv_sig2[i] == uniformCache_.inv_sig2[i]);
    }
    if (same && kernelCache_.size() == nKernels_) {
      return;
    }
    for (unsigned k = 0; k < nKernels_; ++k) {
      for (unsigned i = 0; i < dim_; ++i) {
        kernels_[k].sigma[i] = s[i];
        kernelCache_[k].inv_sig2[i] = c.inv_sig2[i];
      }
      kernelCache_[k].alpha = c.alpha;
    }
    uniformSig_ = s;
    uniformCache_ = c;
    uniformValid_ = true;
  }
  // Static bounds anchored to sigma0_anchor_: the cap sigmaMaxEffective_ =
  // min(SIGMA_MAX_FACTOR*anchor, periodicWidthCap()), at least SIGMA_MIN (0 when not given).  With explicit SIGMA
  // a SIGMA_MIN above the cap is an error; after the adaptive warmup the cap is raised to it.
  void finalizeStaticBounds() {
    if (sigma0_anchor_.size() != dim_) {
      error("internal: sigma0_anchor_ unset when finalizeStaticBounds() called.");
    }
    const bool raiseCap = adaptiveSigma_;

    // An anchor above domLen/4 on a periodic CV is an error; below it the kernels are capped.
    for (unsigned i = 0; i < dim_; ++i) {
      if (!periodic_[i] || domLen_[i] <= 0.0) {
        continue;
      }
      if (sigma0_anchor_[i] > 0.25 * domLen_[i])
        error("SIGMA[" + std::to_string(i) + "]=" + std::to_string(sigma0_anchor_[i])
              + " exceeds domLen/4 on a periodic CV; reduce SIGMA.");
    }
    sigmaMaxEffective_.assign(dim_, 0.0);
    for (unsigned i = 0; i < dim_; ++i) {
      double naive_cap = sigmaMaxFactor_ * sigma0_anchor_[i];
      const bool periodicAxis = periodic_[i] && domLen_[i] > 0.0;
      const double periodicCap = periodicAxis ? periodicWidthCap(i) : HUGE_VAL;
      bool capFromPeriodicDomain = false;
      if (periodicAxis && periodicCap < naive_cap) {
        naive_cap = periodicCap;
        capFromPeriodicDomain = true;
      }
      const double sigma_floor_i = std::max(sigma0_anchor_[i], sigmaMin_[i]);
      // A SIGMA_MIN above the periodic limit would push the kernels past the antipode.
      if (periodicAxis && sigmaMin_[i] > periodicCap) {
        error("SIGMA_MIN[" + std::to_string(i) + "]=" + std::to_string(sigmaMin_[i]) +
              " exceeds the periodic width limit min(domLen/6, domLen/(2*NSIGMACUT))=" +
              std::to_string(periodicCap) + "; lower SIGMA_MIN (or NSIGMACUT), or use a "
              "non-periodic CV.");
      }
      // An anchor above the periodic limit stays the anchor; the kernels are capped.
      if (capFromPeriodicDomain && sigma_floor_i > naive_cap) {
        log.printf("  [FKERNELABF] WARNING: periodic CV %u - sigma_anchor=%.4f exceeds "
                   "the periodic width limit min(domLen/6, domLen/(2*NSIGMACUT))=%.4f; kernel "
                   "widths are capped at %.4f, so that no kernel reaches past the antipode of "
                   "its center.  %s\n",
                   i, sigma0_anchor_[i], naive_cap, naive_cap,
                   adaptiveSigma_ ? "(The anchor is the width measured over the warmup.)"
                   : "Lower SIGMA to keep the kernels at the anchor width.");
      }
      if (sigmaMin_[i] > naive_cap) {
        if (!raiseCap)
          error("SIGMA_MIN[" + std::to_string(i) + "] exceeds sigma_max; lower SIGMA_MIN "
                "or raise SIGMA_MAX_FACTOR/SIGMA.");
        log.printf("  [FKERNELABF] WARNING: CV[%u] SIGMA_MIN=%g exceeds the width cap %g "
                   "(SIGMA_MAX_FACTOR x the warmup width %g); the cap is raised to "
                   "SIGMA_MIN.\n", i, sigmaMin_[i], naive_cap, sigma0_anchor_[i]);
      }
      if (naive_cap < sigma_floor_i) {
        const double raised = std::min(sigma_floor_i, periodicCap);
        if (raised > naive_cap) {
          log.printf("  [FKERNELABF] NOTE: sigma_max cap (%.4f) below floor (%.4f); raising "
                     "to %.4f.\n", naive_cap, sigma_floor_i, raised);
          naive_cap = raised;
        }
      }
      sigmaMaxEffective_[i] = naive_cap;
    }

    for (unsigned i = 0; i < dim_; ++i)
      if (periodic_[i] && domLen_[i] > 0.0 && sigmaMaxEffective_[i] > periodicWidthCap(i) * (1.0 + 1e-12))
        error("internal: the width cap of periodic CV " + std::to_string(i) +
              " exceeds the periodic width limit.");
    log.printf("  [FKERNELABF] Static bounds (anchored to sigma_init):\n");
    for (unsigned i = 0; i < dim_; ++i)
      log.printf("    CV[%u]:  sigma_init=%.6g  sigma_min=%.6g  sigma_max=%.6g\n",
                 i, sigma0_anchor_[i], sigmaMin_[i], sigmaMaxEffective_[i]);
  }

  // Widest kernel on a periodic CV: its support must end before the antipode, where the
  // minimum-image slope jumps (NSIGMACUT*sigma <= domLen/2), and sigma <= domLen/6.
  double periodicWidthCap(unsigned i) const {
    return std::min(domLen_[i] / 6.0, domLen_[i] / (2.0 * nsigmaCut_));
  }

  // A state from an earlier version of the FK-eABF plugin can hold periodic widths above the cap: they
  // are clamped (frozen alpha scaled to match), so no restored kernel reaches past its antipode.
  void clampRestoredPeriodicWidths() {
    if (sigmaMaxEffective_.size() != dim_) {
      return;
    }
    size_t nz = 0, nf = 0, ns = 0;
    for (unsigned i = 0; i < dim_; ++i) {
      if (!periodic_[i] || domLen_[i] <= 0.0) {
        continue;
      }
      const double cap = sigmaMaxEffective_[i], tol = cap * (1.0 + 1e-12);
      for (std::vector<double>* snap : {
             &sigma_merge_snapshot_, &sigma_z_merge_snapshot_
           })
        if (snap->size() == dim_ && (*snap)[i] > tol) {
          (*snap)[i] = cap;
          ++ns;
        }
      for (unsigned k = 0; k < nZKernels_; ++k)
        if (zKernels_[k].sigma[i] > tol) {
          zKernels_[k].sigma[i] = cap;
          ++nz;
        }
      for (size_t k = 0; k < frozenCount_; ++k) {
        double &inv = fInvSig2_[k*dim_ + i];
        const double s = 1.0 / std::sqrt(inv);
        if (s > tol) {
          fAlpha_[k] *= s / cap;
          inv = 1.0 / (cap * cap + 1e-300);
          ++nf;
        }
      }
    }
    if (nz + nf + ns > 0) {
      sigDirty_ = true;
      zSigDirty_ = true;
      log.printf("  [FKERNELABF] NOTE: restored widths above the periodic width limit were "
                 "clamped to the cap (a state from an earlier version of the FK-eABF plugin): %zu z-kernel, "
                 "%zu frozen-kernel and %zu snapshot entries.\n", nz, nf, ns);
    }
  }

  // A warmup width measured on a wrapping distribution stays below domLen/4.
  inline void clampPeriodicSigma0() {
    for (unsigned i = 0; i < dim_; ++i) {
      if (!periodic_[i] || domLen_[i] <= 0.0) {
        continue;
      }
      const double cap = 0.25 * domLen_[i];
      if (sigma0_[i] > cap) {
        sigma0_[i] = cap;
      }
    }
  }


  // Compute sigma_merge from the base width, optional Silverman shrinkage and the static clamps.
  inline std::vector<double> computeSigmaMerge(double pool_neff_proxy,
      unsigned pool_size_for_silverman) const {
    std::vector<double> s = sigma0_;
    if (!fixedSigma_ && pool_size_for_silverman > 1) {
      const double rescale = std::pow(pool_neff_proxy*(dim_+2.0)/4.0,
                                      -1.0/(4.0+dim_));
      for (unsigned i = 0; i < dim_; ++i) {
        s[i] *= rescale;
      }
    }
    for (unsigned i = 0; i < dim_; ++i) {
      s[i] = std::max(s[i], sigmaMin_[i]);
      if (!sigmaMaxEffective_.empty()) {
        s[i] = std::min(s[i], sigmaMaxEffective_[i]);
      }
    }
    return s;
  }

  // Snapshot sigma_merge for both pools (warmup end and every REFRESH_STRIDE).
  void snapshotSigmaMerge() {
    const double neff_lam = (sumNk2_  > 0.0)
                            ? (totalN_*totalN_/sumNk2_)   : (double)nKernels_;
    const double neff_z   = (zSumNk2_ > 0.0)
                            ? (zTotalN_*zTotalN_/zSumNk2_) : (double)nZKernels_;
    sigma_merge_snapshot_   = computeSigmaMerge(neff_lam, nKernels_);
    sigma_z_merge_snapshot_ = computeSigmaMerge(neff_z,   nZKernels_);
    sigDirty_ = zSigDirty_ = true;   // force cached values to refresh on next read
  }

  // lambda-side sigma_merge: the snapshot, constant within a refresh interval.
  const std::vector<double>& currentSigma() {
    if (!sigDirty_) {
      return cachedSig_;
    }
    if (sigma_merge_snapshot_.size() == dim_) {
      cachedSig_ = sigma_merge_snapshot_;
    } else {
      // No snapshot yet: computed from sigma0_.
      const double neff = (sumNk2_ > 0.0) ? (totalN_*totalN_/sumNk2_) : (double)nKernels_;
      cachedSig_ = computeSigmaMerge(neff, nKernels_);
    }
    sigDirty_ = false;
    return cachedSig_;
  }

  // z-side sigma_merge - same logic as lambda-side, separate snapshot.
  const std::vector<double>& currentZSigma() {
    if (!zSigDirty_) {
      return cachedZSig_;
    }
    if (sigma_z_merge_snapshot_.size() == dim_) {
      cachedZSig_ = sigma_z_merge_snapshot_;
    } else {
      const double neff = (zSumNk2_ > 0.0) ? (zTotalN_*zTotalN_/zSumNk2_) : (double)nZKernels_;
      cachedZSig_ = computeSigmaMerge(neff, nZKernels_);
    }
    zSigDirty_ = false;
    return cachedZSig_;
  }

  // Periods for the k-d trees: the domain length on periodic axes, 0 elsewhere.
  std::vector<double> kdPeriods() const {
    std::vector<double> p(dim_, 0.0);
    for (unsigned i = 0; i < dim_; ++i)
      if (periodic_[i] && domLen_[i] > 0.0) {
        p[i] = domLen_[i];
      }
    return p;
  }

  // Pool indices within `radius` merge widths of q (and possibly farther), in pool order,
  // from the merge index; false, and the caller scans, for a small pool or no index.
  template<typename K>
  bool mergeIndexCandidates(const std::vector<K>& pool,
                            const std::unordered_map<uint64_t, unsigned>& idMap,
                            MergeIndex& mi, const double* q,
                            const std::vector<double>& sig, double radius,
                            std::vector<unsigned>& out) {
    out.clear();
    const size_t M = pool.size();
    if (M < (size_t)FK_KDTREE_MIN_KERNELS || sig.size() < dim_) {
      return false;
    }
    std::vector<double> w(dim_);
    for (unsigned i = 0; i < dim_; ++i) {
      w[i] = std::sqrt(sq(sig[i]) + 1e-300);
      if (!std::isfinite(w[i]) || !(w[i] > 0.0)) {
        return false;
      }
    }
    // Tree distances are at most rho times today's, so the radius is scaled by rho.
    double rho = 0.0;
    if (mi.valid)
      for (unsigned i = 0; i < dim_; ++i) {
        rho = std::max(rho, w[i] / mi.scale[i]);
      }
    size_t looseCap = M / 64;
    if (looseCap > KD_LOOSE_MAX) {
      looseCap = KD_LOOSE_MAX;
    }
    if (looseCap < 256) {
      looseCap = 256;
    }
    if (!mi.valid || rho > 1.25 || mi.loose.size() > looseCap) {
      mi.clear();
      std::vector<double> centers(M * dim_);
      std::vector<uint64_t> ids(M);
      uint64_t maxId = 0;
      for (size_t k = 0; k < M; ++k) {
        for (unsigned i = 0; i < dim_; ++i) {
          centers[k*dim_ + i] = pool[k].center[i];
        }
        ids[k] = pool[k].id;
        maxId = std::max(maxId, ids[k]);
      }
      // The slot table is indexed by id; keep it bounded.
      if (maxId >= 0xFFFFFFF0ULL || maxId > 64ULL * M + (1ULL << 24)) {
        return false;
      }
      mi.tree.build(dim_, centers.data(), ids.data(), M, w, kdPeriods());
      if (mi.tree.empty()) {
        return false;
      }
      mi.slotOfId.assign((size_t)maxId + 1, (unsigned)KD_NONE);
      for (size_t j = 0; j < mi.tree.keys.size(); ++j) {
        mi.slotOfId[(size_t)mi.tree.keys[j]] = (unsigned)j;
      }
      mi.scale = w;
      mi.valid = true;
      rho = 1.0;
    }
    // Indexed kernels lie within KD_SLACK of their tree position; the others are loose.
    std::vector<uint64_t> ids;
    mi.tree.query(q, (rho * radius + KD_SLACK) * (1.0 + KD_MARGIN), ids);
    ids.insert(ids.end(), mi.loose.begin(), mi.loose.end());
    out.reserve(ids.size());
    for (uint64_t id : ids) {
      auto it = idMap.find(id);
      if (it != idMap.end() && it->second < M) {
        out.push_back(it->second);
      }
    }
    sortUnique(out, M);
    return true;
  }

  // Record that kernel `id` moved to c, or (fresh) was created.
  void mergeIndexNote(MergeIndex& mi, uint64_t id, const double* c, bool fresh) {
    if (!mi.valid) {
      return;
    }
    if (fresh) {
      mi.loose.push_back(id);
    } else if (id < mi.slotOfId.size()) {            // else created since the build: loose
      const unsigned slot = mi.slotOfId[(size_t)id];
      if (slot == KD_NONE) {
        return;  // already loose
      }
      const KdTree& t = mi.tree;
      double s = 0.0;
      for (unsigned i = 0; i < dim_; ++i) {
        double dd = c[i] * t.invScale[i] - t.pts[(size_t)slot * t.d + i];
        if (t.period[i] > 0.0) {
          dd -= t.period[i] * std::floor(dd / t.period[i] + 0.5);
        }
        s += dd * dd;
      }
      if (s <= KD_SLACK * KD_SLACK) {
        return;
      }
      mi.slotOfId[(size_t)id] = KD_NONE;
      mi.loose.push_back(id);
    }
    // A list this long forces a rebuild anyway: drop the index.
    if (mi.loose.size() > KD_LOOSE_MAX) {
      mi.clear();
    }
  }

  // Merge search: the kernel (not `exclude`) with the smallest sum d^2/sigma^2 below
  // THRESH^2, from the merge list, the merge index or a full scan (same result).
  template<typename K>
  int findMergeableIn(const std::vector<K>& pool, unsigned n, const std::vector<unsigned>& list,
                      bool useList, const std::unordered_map<uint64_t, unsigned>& idMap,
                      MergeIndex& index, const double* s, const std::vector<double>& sig,
                      int exclude) {
    const double cutoff2 = sq(thresh_);
    int    best  = -1;
    double bestd2 = cutoff2;
    auto evalKernel = [&](unsigned k) {
      if ((int)k == exclude) {
        return;
      }
      double d2 = 0.0;
      for (unsigned i = 0; i < dim_; ++i) {
        double d = s[i] - pool[k].center[i];
        if (periodic_[i] && domLen_[i] > 0) {
          d -= domLen_[i] * std::round(d / domLen_[i]);
        }
        d2 += sq(d) / (sq(sig[i]) + 1e-300);
        if (d2 >= bestd2) {
          return;  // partial sums only grow
        }
      }
      if (d2 < bestd2) {
        bestd2 = d2;
        best = (int)k;
      }
    };
    if (useList) {
      for (unsigned idx : list) {
        evalKernel(idx);
      }
    } else if (nlist_ && mergeIndexCandidates(pool, idMap, index, s, sig, thresh_, mergeCand_)) {
      for (unsigned idx : mergeCand_) {
        evalKernel(idx);
      }
    } else {
      for (unsigned k = 0; k < n; ++k) {
        evalKernel(k);
      }
    }
    return best;
  }
  int findMergeable(const double* s, const std::vector<double>& sig, int exclude = -1) {
    return findMergeableIn(kernels_, nKernels_, nlistIdx_, nlist_ && !nlistIdx_.empty(),
                           idMap_, mergeIndex_, s, sig, exclude);
  }
  int findMergeableZ(const double* s, const std::vector<double>& sig, int exclude = -1) {
    return findMergeableIn(zKernels_, nZKernels_, znlistIdx_,
                           nlist_ && !zIndexMode() && !znlistIdx_.empty(),
                           zIdMap_, zMergeIndex_, s, sig, exclude);
  }

  // ================ merge lists (one per pool) ================
  // A pool's merge list at cv: the kernels within the broadphase in the merge widths, in
  // pool order (the same list from the merge index or a full scan).
  template<typename K>
  void buildMergeList(const std::vector<K>& pool, unsigned n,
                      const std::unordered_map<uint64_t, unsigned>& idMap, MergeIndex& index,
                      const std::vector<double>& cv, const std::vector<double>& sig,
                      std::vector<double>& center, std::vector<unsigned>& list,
                      std::array<double,MAX_DIM>& maxSig, bool& updateFlag) {
    center = cv;
    list.clear();
    if (n == 0) {
      updateFlag = false;
      return;
    }

    const double cutoff2 = nlistBroadphaseCutoff2_;
    const bool fromIndex = mergeIndexCandidates(pool, idMap, index, cv.data(), sig,
                           std::sqrt(cutoff2), mergeCand_);
    const unsigned nWalk = fromIndex ? (unsigned)mergeCand_.size() : n;
    for (unsigned w = 0; w < nWalk; ++w) {
      const unsigned k = fromIndex ? mergeCand_[w] : w;
      double norm2 = 0.0;
      for (unsigned i = 0; i < dim_; ++i) {
        double d = periodicDelta(i, center[i], pool[k].center[i]);
        norm2 += sq(d) / (sq(sig[i]) + 1e-300);
        if (norm2 > cutoff2) {
          break;
        }
      }
      if (norm2 <= cutoff2) {
        list.push_back(k);
      }
    }
    for (unsigned i = 0; i < dim_; ++i) {
      maxSig[i] = sig[i];
    }
    updateFlag = false;
  }
  void updateNlist(const std::vector<double>& cv, const std::vector<double>& sig) {
    buildMergeList(kernels_, nKernels_, idMap_, mergeIndex_, cv, sig,
                   nlistCenter_, nlistIdx_, nlistMaxSig_, nlistUpdate_);
  }
  void updateZNlist(const std::vector<double>& cv, const std::vector<double>& sig) {
    buildMergeList(zKernels_, nZKernels_, zIdMap_, zMergeIndex_, cv, sig,
                   znlistCenter_, znlistIdx_, znlistMaxSig_, znlistUpdate_);
  }

  // Rebuild when the query has drifted past the margin (an excluded kernel cannot become
  // a candidate before that) or the merge width has grown beyond the skin.
  bool mergeListStale(const std::vector<double>& cv, const std::vector<double>& center,
                      const std::array<double,MAX_DIM>& maxSig, bool zPool) {
    if (mergeNlistMargin2_ <= 0.0) {
      return true;  // no safe margin: always rebuild
    }
    double disp2 = 0.0;
    for (unsigned i = 0; i < dim_; ++i) {
      const double d = periodicDelta(i, cv[i], center[i]);
      disp2 += sq(d) / (sq(maxSig[i]) + 1e-300);
    }
    if (disp2 > mergeNlistMargin2_) {
      return true;
    }
    const std::vector<double>& sig = zPool ? currentZSigma() : currentSigma();
    for (unsigned i = 0; i < dim_; ++i)
      if (sig[i] > (1.0 + nlistSkinFactor_) * maxSig[i]) {
        return true;
      }
    return false;
  }
  bool needsNlistUpdate(const std::vector<double>& cv) {
    return mergeListStale(cv, nlistCenter_, nlistMaxSig_, false);
  }
  bool needsZNlistUpdate(const std::vector<double>& cv) {
    return mergeListStale(cv, znlistCenter_, znlistMaxSig_, true);
  }

  // Merge cascade for either pool: fuse giver with its nearest mergeable neighbor until
  // none is left.  Swap-and-pop moves indices, so the merge list is cleared on a fusion.
  template<typename K, typename FindFn, typename MuFn, typename CacheOpsT>
  void mergeKernelPool(unsigned giver,
                       std::vector<K>& kernels,
                       unsigned& M,
                       double& sumNk2,
                       std::vector<unsigned>& nlistIdx,
                       std::unordered_map<uint64_t, unsigned>& idMap,
                       FindFn findMerge,
                       MuFn muUpdate,
                       CacheOpsT cacheOps) {
    int taker = findMerge(kernels[giver].center, (int)giver);
    while (taker >= 0) {
      if (M == 0) {
        error("mergeKernelPool: kernel count reached zero during cascade - logic error");
      }
      if (giver >= kernels.size() || (unsigned)taker >= kernels.size())
        error("mergeKernelPool: kernel index out of bounds (giver=" + std::to_string(giver)
              + " taker=" + std::to_string(taker) + " size=" + std::to_string(kernels.size()) + ")");

      double Nt = kernels[taker].Nk, Ng = kernels[giver].Nk, Ntot = Nt + Ng;
      if (Ntot <= 0.0)
        error("mergeKernelPool: merged Nk total is non-positive (Nt=" + std::to_string(Nt)
              + " Ng=" + std::to_string(Ng) + ") - corrupted kernel data");
      sumNk2 -= (Nt*Nt + Ng*Ng);

      cacheOps.beforeMerge((unsigned)taker, giver, Nt, Ng);

      const double inv = 1.0 / Ntot;
      for (unsigned i = 0; i < dim_; ++i) {
        double ct = kernels[taker].center[i];
        double cg = kernels[giver].center[i];
        if (periodic_[i] && domLen_[i] > 0) {
          cg = ct + periodicDelta(i, ct, cg);
        }
        double c_new = (Nt*ct + Ng*cg) * inv;
        kernels[taker].center[i] = wrapToDomain(i, c_new);
        double mu_new = (Nt*kernels[taker].mu[i] + Ng*kernels[giver].mu[i]) * inv;
        kernels[taker].mu[i] = muUpdate(mu_new);
      }
      kernels[taker].Nk = Ntot;
      sumNk2 += Ntot*Ntot;
      // sigma_k from the snapshot, so the changes of sumNk2 within the cascade do not leak in.
      cacheOps.refresh((unsigned)taker);

      // Swap-and-pop the giver; newGiver follows a relocated taker.
      uint64_t giver_id = kernels[giver].id;
      unsigned last = M - 1;
      unsigned newGiver = (unsigned)taker;
      if (giver != last && (unsigned)taker == last) {
        newGiver = giver;
      }
      if (giver != last) {
        kernels[giver] = std::move(kernels[last]);
        cacheOps.swapAndPop(giver, last);
      } else {
        cacheOps.pop();
      }
      kernels.resize(last);
      --M;
      idMap.erase(giver_id);
      if (giver != last) {
        idMap[kernels[giver].id] = giver;
      }
      giver = newGiver;
      // The survivor may have left the list's coverage: clear it (full scans until the
      // rebuild flagged for the next addSample).
      nlistIdx.clear();
      cacheOps.markNlistDirty();
      taker = findMerge(kernels[giver].center, (int)giver);
    }
  }


  // ================ lambda-kernel deposition (drives the bias) ================
  void addSample(const std::vector<double>& s_in, const std::vector<double>& f_in) {
    for (unsigned i = 0; i < dim_; ++i) {
      work_s_[i] = wrapToDomain(i, s_in[i]);
      const double f_raw = f_in[i];
      work_f_[i] = clampAbs(f_raw, muxClamp_);
      if (std::abs(f_raw) > muxClamp_) {
        ++muxClampHitCount_;
      }
      ++muxClampTotalCount_;
    }

    if (nlist_ && nKernels_ > 0) {
      if (nlistUpdate_ || needsNlistUpdate(s_in)) {
        updateNlist(s_in, currentSigma());
      }
    }

    const std::vector<double>& sig = currentSigma();

    int k = findMergeable(work_s_.data(), sig, -1);
    unsigned giver;
    bool spawned = false;

    if (k >= 0) {
      const double Nold = kernels_[k].Nk;

      sumNk2_ -= Nold*Nold;
      kernels_[k].Nk += 1.0;
      const double Nnew = kernels_[k].Nk;
      sumNk2_ += Nnew*Nnew;
      totalN_ += 1.0;
      markSigDirty();
      const double inv_Nnew = 1.0 / Nnew;

      for (unsigned i = 0; i < dim_; ++i) {
        const double mu_old     = kernels_[k].mu[i];          // clamped running mean
        const double f          = work_f_[i];                  // clamped sample
        const double mu_new_pre = (Nold * mu_old + f) * inv_Nnew;
        // Keep the running mean within MUXCLAMP.
        kernels_[k].mu[i] = clampAbs(mu_new_pre, muxClamp_);
        // Welford: delta M2 = (f - mu_old)(f - mu_new), on the clamped samples.
        {
          const double delta1 = f - mu_old;
          const double delta2 = f - mu_new_pre;
          kernels_[k].M2_force[i] += delta1 * delta2;
        }

        const double ct    = kernels_[k].center[i];
        const double cs    = ct + periodicDelta(i, ct, work_s_[i]);
        const double c_new = (Nold * ct + cs) * inv_Nnew;
        kernels_[k].center[i] = wrapToDomain(i, c_new);
      }
      recomputeSigmaForKernel((unsigned)k);
      refreshKernelCacheAt((unsigned)k);
      mergeIndexNote(mergeIndex_, kernels_[k].id, kernels_[k].center.data(), false);
      giver = (unsigned)k;
      // Pure absorption keeps the merge list: the survivor moved at most THRESH widths, and
      // cutFactor*NSIGMACUT^2 >= (2*THRESH)^2 keeps all its merge partners in the list.

    } else {
      spawned = true;
      Kernel nk;
      for (unsigned i = 0; i < dim_; ++i) {
        nk.center[i] = work_s_[i];
        nk.mu[i]     = work_f_[i];   // clamped - used for bias deposition
        double s_init = sig[i];
        s_init = std::max(s_init, sigmaMin_[i]);
        if (!sigmaMaxEffective_.empty()) {
          s_init = std::min(s_init, sigmaMaxEffective_[i]);
        }
        nk.sigma[i] = s_init;
      }
      nk.Nk = 1.0;
      nk.id = nextKernelId_++;
      kernels_.push_back(std::move(nk));
      ++nKernels_;
      pushKernelCacheBack();
      totalN_ += 1.0;
      sumNk2_ += 1.0;
      markSigDirty();
      idMap_[kernels_.back().id] = nKernels_ - 1;
      mergeIndexNote(mergeIndex_, kernels_.back().id, kernels_.back().center.data(), true);
      if (nlist_) {
        nlistIdx_.push_back(nKernels_-1);
      }
      giver = nKernels_ - 1;
    }

    struct LambdaCacheOps {
      ForceKernelABF* self;
      explicit LambdaCacheOps(ForceKernelABF* s) : self(s) {}
      // Chan: M2 <- M2_t + M2_g + Nt*Ng/(Nt+Ng) (mu_t - mu_g)^2, before mu is merged.
      void beforeMerge(unsigned taker, unsigned giver, double Nt, double Ng) {
        const double Ntot = Nt + Ng;
        if (Ntot <= 0.0) {
          return;
        }
        const double interFactor = (Nt * Ng) / Ntot;
        Kernel& T = self->kernels_[taker];
        const Kernel& G = self->kernels_[giver];
        for (unsigned i = 0; i < self->dim_; ++i) {
          const double dmu = T.mu[i] - G.mu[i];
          T.M2_force[i] = T.M2_force[i] + G.M2_force[i] + interFactor * dmu * dmu;
        }
      }
      void refresh(unsigned taker) {
        self->recomputeSigmaForKernel(taker);
        self->refreshKernelCacheAt(taker);
        const Kernel& T = self->kernels_[taker];
        self->mergeIndexNote(self->mergeIndex_, T.id, T.center.data(), false);
      }
      void swapAndPop(unsigned dst, unsigned last) {
        self->swapKernelCacheTail(dst, last);
      }
      void pop() {
        self->popKernelCacheBack();
      }
      void markNlistDirty() {
        self->nlistUpdate_ = true;
      }
    };
    // After a pure spawn the cascade would repeat the search that just failed, so it is
    // skipped, once the snapshot fixes sigma (before it, the spawn can change sigma).
    const bool skipCascade = spawned && (sigma_merge_snapshot_.size() == dim_);
    if (!skipCascade) {
      const std::vector<double>& sig_now = currentSigma();
      mergeKernelPool(
        giver, kernels_, nKernels_, sumNk2_, nlistIdx_, idMap_,
      [this, &sig_now](const std::array<double,MAX_DIM>& c, int ex) {
        return findMergeable(c.data(), sig_now, ex);
      },
      [this](double mu) {
        return clampAbs(mu, muxClamp_);
      },
      LambdaCacheOps{this});
    }
    markSigDirty();
  }

  // ================ z-kernel accumulation (CZAR) ================
  // As addSample, but unclamped (CZAR needs the exact mean of kappa(z-lambda)), with
  // per-kernel widths and no eval cache; czar_integrate applies alpha offline.
  void addZSample(const std::vector<double>& z_in,
                  const std::vector<double>& f_raw) {
    // A z outside the CZAR domain is kept, with a warning.
    for (unsigned i = 0; i < dim_; ++i) {
      if (!periodic_[i] && (z_in[i] < domMin_[i] || z_in[i] > domMax_[i])) {
        if (!zDomainWarned_) {
          log.printf("  [FKERNELABF] WARNING: z[%u]=%.4f outside CZAR domain "
                     "[%.4f,%.4f] (set by LAMBDA_MIN/MAX).  CZAR integration "
                     "outside this range will be ambiguous.  Widen "
                     "LAMBDA_MIN/MAX or add restraints on z.\n",
                     i, z_in[i], domMin_[i], domMax_[i]);
          zDomainWarned_ = true;
        }
      }
    }

    for (unsigned i = 0; i < dim_; ++i) {
      work_z_[i] = wrapToDomain(i, z_in[i]);
    }

    if (zIndexMode()) {
      znlistIdx_.clear();
      zWasIndexMode_ = true;
    } else if (nlist_ && nZKernels_ > 0) {
      if (zWasIndexMode_) {
        znlistUpdate_ = true;
        zWasIndexMode_ = false;
      }
      if (znlistUpdate_ || needsZNlistUpdate(work_z_)) {
        updateZNlist(work_z_, currentZSigma());
      }
    }

    const std::vector<double>& sig = currentZSigma();

    int k = findMergeableZ(work_z_.data(), sig, -1);
    unsigned giver;
    bool spawned = false;

    if (k >= 0) {
      const double Nold = zKernels_[k].Nk;

      zSumNk2_ -= Nold*Nold;
      zKernels_[k].Nk += 1.0;
      const double Nnew = zKernels_[k].Nk;
      zSumNk2_ += Nnew*Nnew;
      zTotalN_ += 1.0;
      markZSigDirty();
      const double inv_Nnew = 1.0 / Nnew;

      for (unsigned i = 0; i < dim_; ++i) {
        const double mu_old     = zKernels_[k].mu[i];
        const double f          = f_raw[i];          // unclamped (see above)
        const double mu_new_raw = (Nold * mu_old + f) * inv_Nnew;
        zKernels_[k].mu[i]      = mu_new_raw;        // no muxClamp on z-side

        // Chan-style width update, the sample counting as a kernel of width sig, N = 1.
        const double ct      = zKernels_[k].center[i];
        const double sigma_t = zKernels_[k].sigma[i];
        const double cs      = ct + periodicDelta(i, ct, work_z_[i]);
        const double c_new   = (Nold * ct + cs) * inv_Nnew;
        const double d_t     = c_new - ct;
        const double d_g     = c_new - cs;
        double var = (Nold * (sq(sigma_t) + sq(d_t)) +
                      1.0  * (sq(sig[i])  + sq(d_g))) * inv_Nnew;
        double s_new = std::sqrt(std::max(var, 0.0));
        s_new = std::max(s_new, sigmaMin_[i]);
        if (!sigmaMaxEffective_.empty()) {
          s_new = std::min(s_new, sigmaMaxEffective_[i]);
        }
        zKernels_[k].sigma[i]  = s_new;
        zKernels_[k].center[i] = wrapToDomain(i, c_new);
      }
      mergeIndexNote(zMergeIndex_, zKernels_[k].id, zKernels_[k].center.data(), false);
      giver = (unsigned)k;

    } else {
      spawned = true;
      ZKernel nk;
      for (unsigned i = 0; i < dim_; ++i) {
        nk.center[i] = work_z_[i];
        nk.mu[i]     = f_raw[i];
        double s_init = sig[i];
        s_init = std::max(s_init, sigmaMin_[i]);
        if (!sigmaMaxEffective_.empty()) {
          s_init = std::min(s_init, sigmaMaxEffective_[i]);
        }
        nk.sigma[i]  = s_init;
      }
      nk.Nk = 1.0;
      nk.id = nextZKernelId_++;
      zKernels_.push_back(std::move(nk));
      ++nZKernels_;
      zTotalN_ += 1.0;
      zSumNk2_ += 1.0;
      markZSigDirty();
      zIdMap_[zKernels_.back().id] = nZKernels_ - 1;
      mergeIndexNote(zMergeIndex_, zKernels_.back().id, zKernels_.back().center.data(), true);
      if (nlist_ && !zIndexMode()) {
        znlistIdx_.push_back(nZKernels_ - 1);
      }
      giver = nZKernels_ - 1;
    }

    struct ZCacheOps {
      ForceKernelABF* self;
      explicit ZCacheOps(ForceKernelABF* s) : self(s) {}
      // Before the merge: sigma^2 = [Nt (sigma_t^2 + d_t^2) + Ng (sigma_g^2 + d_g^2)]/(Nt+Ng),
      // d the displacements from the new center (unwrapped).
      void beforeMerge(unsigned taker, unsigned giver, double Nt, double Ng) {
        const double Ntot = Nt + Ng;
        if (Ntot <= 0.0) {
          return;
        }
        const double inv_Ntot = 1.0 / Ntot;
        ZKernel& T = self->zKernels_[taker];
        const ZKernel& G = self->zKernels_[giver];
        for (unsigned i = 0; i < self->dim_; ++i) {
          const double ct  = T.center[i];
          const double cg  = ct + self->periodicDelta(i, ct, G.center[i]);
          const double cn  = (Nt * ct + Ng * cg) * inv_Ntot;
          const double d_t = cn - ct;
          const double d_g = cn - cg;
          double var = (Nt * (T.sigma[i]*T.sigma[i] + d_t*d_t) +
                        Ng * (G.sigma[i]*G.sigma[i] + d_g*d_g)) * inv_Ntot;
          double s = std::sqrt(std::max(var, 0.0));
          s = std::max(s, self->sigmaMin_[i]);
          if (!self->sigmaMaxEffective_.empty()) {
            s = std::min(s, self->sigmaMaxEffective_[i]);
          }
          T.sigma[i] = s;
        }
      }
      // z-kernel widths are state: not reset here.
      void refresh(unsigned taker) {
        const ZKernel& T = self->zKernels_[taker];
        self->mergeIndexNote(self->zMergeIndex_, T.id, T.center.data(), false);
      }
      void swapAndPop(unsigned /*dst*/, unsigned /*last*/) {}
      void pop() {}
      void markNlistDirty() {
        self->znlistUpdate_ = true;
      }
    };
    const bool skipZCascade = spawned && (sigma_z_merge_snapshot_.size() == dim_);
    if (!skipZCascade) {
      const std::vector<double>& zsig_now = currentZSigma();
      mergeKernelPool(giver, zKernels_, nZKernels_, zSumNk2_, znlistIdx_, zIdMap_,
      [this, &zsig_now](const std::array<double,MAX_DIM>& c, int ex) {
        return findMergeableZ(c.data(), zsig_now, ex);
      },
      [](double mu) {
        return mu;
      },
      ZCacheOps{this});
    }
    markZSigDirty();
  }


  // ================ frozen applied field: snapshot, neighbor list, evaluator ================
  // Snapshot the live pool at warmup completion and each REFRESH_STRIDE.
  void freezeAppliedField() {
    // Rows changed since the last freeze go on the kept tree's loose list.
    const size_t Mold = frozenCount_, M = nKernels_;
    const bool track = fIdxValid_;
    fCenter_.resize(M * dim_);
    fInvSig2_.resize(M * dim_);
    fMu_.resize(M * dim_);
    fAlpha_.resize(M);
    fNk_.resize(M);
    fId_.resize(M);
    for (size_t k = 0; k < M; ++k) {
      const Kernel& K = kernels_[k];
      const KernelEvalCache& c = kernelCache_[k];
      double* fc = &fCenter_[k*dim_];
      bool moved = (k >= Mold);
      for (unsigned i = 0; i < dim_; ++i) {
        if (fc[i] < K.center[i] || fc[i] > K.center[i]) {
          moved = true;  // the center changed
        }
        fc[i] = K.center[i];
        fInvSig2_[k*dim_ + i] = c.inv_sig2[i];
        fMu_[k*dim_ + i] = K.mu[i];
      }
      fAlpha_[k] = c.alpha;
      fNk_[k] = K.Nk;
      fId_[k] = K.id;
      if (track && moved) {
        fLooseAdd(k);
      }
    }
    frozenCount_ = M;
    frozenNlistUpdate_ = true;   // force a frozen-nlist rebuild against new set
    ++freezeCount_;
    rebuildFrozenCellList();
    eval_cache_valid_ = false;
    refreshGaugeShift();
  }

  // Mean of ghat on each slice of each periodic axis, by quadrature over the domain
  // (the circulation must vanish, so a mean over samples or centers would be wrong).
  // Points per axis ~ 1.5 L_i/sigma_i, the total capped at GAUGE_BUDGET.
  static constexpr size_t GAUGE_BUDGET = 1u << 16;   // total quadrature points
  void refreshGaugeShift() {
    gaugeShift_.assign(dim_, 0.0);
    gaugeMin_.assign(dim_, 0.0);
    gaugeMax_.assign(dim_, 0.0);
    gaugeRms_.assign(dim_, 0.0);
    sliceGauge_.assign(dim_, {});
    sliceOk_.assign(dim_, {});
    if (!zeroMeanPeriodic_) {
      return;
    }
    gaugeCoverage_ = 0.0;
    if (!anyPeriodicAxis() || frozenEmpty()) {
      return;
    }

    const std::vector<double>& sig = currentSigma();
    std::vector<size_t> n(dim_);
    for (unsigned i = 0; i < dim_; ++i) {
      const double si = (i < sig.size() && sig[i] > 0.0) ? sig[i] : domLen_[i];
      double want = (si > 0.0) ? 1.5 * domLen_[i] / si : 16.0;
      n[i] = (size_t)std::max(8.0, std::min(256.0, std::ceil(want)));
    }
    // Saturating: eight axes of 256 points would wrap to 0.
    auto total = [&]() {
      size_t t = 1;
      for (unsigned i = 0; i < dim_; ++i) {
        if (t > std::numeric_limits<size_t>::max() / n[i]) {
          return std::numeric_limits<size_t>::max();
        }
        t *= n[i];
      }
      return t;
    };
    while (total() > GAUGE_BUDGET) {
      unsigned big = 0;
      for (unsigned i = 1; i < dim_; ++i)
        if (n[i] > n[big]) {
          big = i;
        }
      if (n[big] <= 4) {
        break;
      }
      n[big] = (n[big] * 3) / 4;
      if (n[big] < 4) {
        n[big] = 4;
      }
    }
    const size_t Npts = total();
    if (Npts == 0) {
      return;
    }

    // Only covered points (Z > 0) count, and a slice is corrected only if they span the
    // axis: an arc confined by walls has no loop to close.
    gaugeN_ = n;
    std::vector<size_t> idx(dim_, 0);
    // Per slice: a slice spans axis i iff all its n[i] points are covered.
    std::vector<std::vector<double>> sSum(dim_);
    std::vector<std::vector<size_t>> sCnt(dim_);
    std::vector<unsigned> per;                            // the periodic axes
    for (unsigned i = 0; i < dim_; ++i)
      if (periodic_[i]) {
        const size_t ns = sliceCount(i);
        sSum[i].assign(ns, 0.0);
        sCnt[i].assign(ns, 0);
        per.push_back(i);
      }
    const size_t nPer = per.size();

    // ghat at the grid points by scatter: each kernel adds Z and Z*ghat_i to the points
    // within its cutoff (same test as the evaluator; equal up to rounding).  Points are
    // cell-centered, so a periodic axis gets the trapezoid rule.
    std::vector<size_t> stride(dim_, 1);                  // flat index, axis 0 fastest
    for (unsigned j = 1; j < dim_; ++j) {
      stride[j] = stride[j-1] * n[j-1];
    }
    std::vector<double> accZ(Npts, 0.0), accG(Npts * nPer, 0.0);
    const double cutoff2 = sq(nsigmaCut_);
    struct Hit {
      size_t off;
      double d2;
      double e;
    };
    std::vector<std::vector<Hit>> hits(dim_);
    std::vector<size_t> pos(dim_, 0);
    for (size_t k = 0; k < frozenCount_; ++k) {
      const double* Kc = &fCenter_[k*dim_];
      const double* Ki = &fInvSig2_[k*dim_];
      bool none = false;
      for (unsigned j = 0; j < dim_ && !none; ++j) {
        std::vector<Hit>& h = hits[j];
        h.clear();
        const long long nj = (long long)n[j];
        const double step = domLen_[j] / (double)n[j];
        const double reach = nsigmaCut_ / std::sqrt(Ki[j]) / step;   // in grid steps
        const double t = (Kc[j] - domMin_[j]) / step - 0.5;           // center, grid units
        long long p0 = (long long)std::floor(t - reach) - 1;
        long long p1 = (long long)std::ceil(t + reach) + 1;
        if (!periodic_[j]) {
          p0 = std::max(p0, 0LL);
          p1 = std::min(p1, nj - 1);
        } else if (p1 - p0 + 1 >= nj) {
          p0 = 0;
          p1 = nj - 1;                            // the cutoff spans the period
        }
        for (long long pp = p0; pp <= p1; ++pp) {
          const size_t pt = (size_t)(((pp % nj) + nj) % nj);
          const double q = domMin_[j] + domLen_[j] * (pt + 0.5) / (double)n[j];
          const double dd = periodicDelta(j, Kc[j], q);
          const double d2 = dd * dd * Ki[j];
          if (d2 <= cutoff2)
            h.push_back(Hit{pt * stride[j], d2, std::exp(-0.5 * d2)});
        }
        none = h.empty();
      }
      if (none) {
        continue;
      }
      const double* Km = &fMu_[k*dim_];
      const double A = fNk_[k] * fAlpha_[k];
      std::fill(pos.begin(), pos.end(), 0);
      while (true) {
        double d2 = 0.0, e = 1.0;
        size_t off = 0;
        for (unsigned j = 0; j < dim_; ++j) {
          const Hit& hj = hits[j][pos[j]];
          d2 += hj.d2;
          e *= hj.e;
          off += hj.off;
        }
        if (d2 <= cutoff2) {
          const double w_shifted = e - valAtCutoff_;
          const double phi       = w_shifted - valAtCutoff_ * 0.5 * (cutoff2 - d2);
          if (phi > 1e-300) {
            const double wPhi = phi * A;
            accZ[off] += wPhi;
            for (size_t m = 0; m < nPer; ++m) {
              accG[off*nPer + m] += wPhi * Km[per[m]];
            }
          }
        }
        unsigned j = 0;                                   // odometer over the hit lists
        for (; j < dim_; ++j) {
          if (++pos[j] < hits[j].size()) {
            break;
          }
          pos[j] = 0;
        }
        if (j == dim_) {
          break;
        }
      }
    }

    size_t nCov = 0;
    for (size_t p = 0; p < Npts; ++p) {                   // p = sum_i idx[i]*stride[i]
      const double Zp = accZ[p];
      if (Zp > 0.0) {
        ++nCov;
        for (size_t m = 0; m < nPer; ++m) {
          const unsigned i = per[m];
          const double g = (Zp > 1e-300) ? accG[p*nPer + m] / Zp : 0.0;
          const size_t key = sliceKey(i, idx.data());
          sSum[i][key] += g;
          ++sCnt[i][key];
        }
      }
      for (unsigned i = 0; i < dim_; ++i) {               // odometer
        if (++idx[i] < n[i]) {
          break;
        }
        idx[i] = 0;
      }
    }
    gaugeCoverage_ = Npts ? (double)nCov / (double)Npts : 0.0;
    if (nCov == 0) {
      return;
    }
    // No global coverage threshold: with one stiff CV most of the grid is empty.
    for (unsigned i = 0; i < dim_; ++i) {
      if (!periodic_[i]) {
        continue;
      }
      const size_t ns = sliceCount(i);
      sliceGauge_[i].assign(ns, 0.0);
      sliceOk_[i].assign(ns, 0);
      double sum = 0.0, sum2 = 0.0, lo = 0.0, hi = 0.0;
      size_t nok = 0;
      for (size_t k = 0; k < ns; ++k) {
        if (sCnt[i][k] != n[i]) {
          continue;  // slice does not span axis i
        }
        const double v = sSum[i][k] / (double)n[i];       // its loop integral / 2*pi
        if (!std::isfinite(v)) {
          continue;
        }
        sliceGauge_[i][k] = v;
        sliceOk_[i][k] = 1;
        if (nok == 0) {
          lo = hi = v;
        } else {
          lo = std::min(lo, v);
          hi = std::max(hi, v);
        }
        sum += v;
        sum2 += v * v;
        ++nok;
      }
      if (nok) {
        gaugeShift_[i] = sum / (double)nok;               // reported slice-mean
        gaugeMin_[i] = lo;
        gaugeMax_[i] = hi;
        gaugeRms_[i] = std::sqrt(sum2 / (double)nok);
      }
    }
  }

  // Cell list over the frozen field (the k-d tree above three CVs); none before the anchor is set.
  void rebuildFrozenCellList() {
    frozenCellListValid_ = false;
    if (frozenEmpty() || sigma0_anchor_.size() != dim_) {   // pre-warmup, no anchor yet
      dropFrozenIndex();
      return;
    }
    if (dim_ > 3) {
      rebuildFrozenTree();  // k-d tree above three CVs
      return;
    }
    dropFrozenIndex();

    // Cell width = the largest kernel cutoff radius in the pool.
    std::array<double,3> minInvSig2 = {HUGE_VAL, HUGE_VAL, HUGE_VAL};
    for (size_t k = 0; k < frozenCount_; ++k)
      for (unsigned i = 0; i < dim_; ++i) {
        minInvSig2[i] = std::min(minInvSig2[i], fInvSig2_[k*dim_ + i]);
      }
    for (unsigned i = 0; i < dim_; ++i) {
      const double maxSig = (minInvSig2[i] > 0.0 && minInvSig2[i] < HUGE_VAL)
                            ? 1.0 / std::sqrt(minInvSig2[i])
                            : sigmaMaxFactor_ * sigma0_anchor_[i];
      const double R    = nsigmaCut_ * maxSig;         // true max kernel cutoff radius
      const double minW = 0.01 * std::max(domLen_[i], 1.0);
      const double Wbase = std::max(R, minW);
      const double extent = domLen_[i] > 0.0 ? domLen_[i]
                            : (domMax_[i] - domMin_[i]);
      if (periodic_[i] && extent > 0.0) {
        // Exact tiling: a narrow sliver cell at the seam would break the stencils.
        const int count = std::max(1, (int)std::floor(extent / Wbase));
        frozenCellCount_[i] = count;
        frozenCellWidth_[i] = extent / count;
      } else {
        frozenCellWidth_[i] = Wbase;
        frozenCellCount_[i] = std::max(1, (int)std::ceil(extent / Wbase));
      }
    }
    for (unsigned i = dim_; i < 3; ++i) {
      frozenCellWidth_[i] = 1.0;
      frozenCellCount_[i] = 1;
    }
    const size_t totalBins = (size_t)frozenCellCount_[0]
                             * (size_t)frozenCellCount_[1]
                             * (size_t)frozenCellCount_[2];
    frozenCellBins_.assign(totalBins, {});

    // Also max 1/sigma^2 per CV, for the drift bound of needsFrozenNlistUpdate.
    frozenNlistMaxInvSig2_.assign(dim_, 0.0);

    for (size_t k = 0; k < frozenCount_; ++k) {
      const double* Kc = &fCenter_[k*dim_];
      const double* Ki = &fInvSig2_[k*dim_];
      for (unsigned i = 0; i < dim_; ++i) {
        frozenNlistMaxInvSig2_[i] = std::max(frozenNlistMaxInvSig2_[i], Ki[i]);
      }
      int b[3] = {0, 0, 0};
      for (unsigned i = 0; i < dim_; ++i) {
        double v = Kc[i] - domMin_[i];
        if (periodic_[i] && domLen_[i] > 0.0) {
          v -= domLen_[i] * std::floor(v / domLen_[i]);
        }
        int bi = (int)std::floor(v / frozenCellWidth_[i]);
        if (bi < 0) {
          bi = 0;
        }
        if (bi >= frozenCellCount_[i]) {
          bi = frozenCellCount_[i] - 1;
        }
        b[i] = bi;
      }
      const size_t flat = (size_t)b[0]
                          + (size_t)frozenCellCount_[0] *
                          ((size_t)b[1] + (size_t)frozenCellCount_[1] * (size_t)b[2]);
      frozenCellBins_[flat].push_back((unsigned)k);
    }
    frozenCellListValid_ = true;
  }

  // Above three CVs, a k-d tree (cells one cutoff wide would hold most of the pool).  Axes
  // are scaled by the largest frozen width, so a scaled distance never exceeds a kernel's own.
  void rebuildFrozenTree() {
    std::vector<double> minInvSig2(dim_, HUGE_VAL);
    frozenNlistMaxInvSig2_.assign(dim_, 0.0);
    for (size_t k = 0; k < frozenCount_; ++k)
      for (unsigned i = 0; i < dim_; ++i) {
        const double v = fInvSig2_[k*dim_ + i];
        minInvSig2[i] = std::min(minInvSig2[i], v);
        frozenNlistMaxInvSig2_[i] = std::max(frozenNlistMaxInvSig2_[i], v);
      }
    if (frozenCount_ < (size_t)FK_KDTREE_MIN_KERNELS) {
      dropFrozenIndex();
      return;
    }
    if (frozenCount_ > (size_t)std::numeric_limits<unsigned>::max()) {
      dropFrozenIndex();
      return;
    }
    std::vector<double> scale(dim_);
    for (unsigned i = 0; i < dim_; ++i) {
      if (!(minInvSig2[i] > 0.0 && minInvSig2[i] < HUGE_VAL)) {
        dropFrozenIndex();
        return;
      }
      scale[i] = 1.0 / std::sqrt(minInvSig2[i]);
    }
    // Keep the earlier tree while its loose list is short and the widths grew by at most
    // 25%, evenly across axes.
    if (fIdxValid_ && !frozenTree_.empty() && fIdxScale_.size() == dim_) {
      double rho = 0.0, rhoMin = HUGE_VAL;
      for (unsigned i = 0; i < dim_; ++i) {
        const double r = scale[i] / fIdxScale_[i];
        rho = std::max(rho, r);
        rhoMin = std::min(rhoMin, r);
      }
      size_t cap = frozenCount_ / 64;
      if (cap > 2048) {
        cap = 2048;
      }
      if (cap < 256) {
        cap = 256;
      }
      if (rho <= 1.25 && rho <= 1.25 * rhoMin && fLoose_.size() <= cap) {
        size_t w = 0;
        for (size_t r = 0; r < fLoose_.size(); ++r) {
          if (fLoose_[r] < frozenCount_) {
            fLoose_[w++] = fLoose_[r];
          } else {
            fLooseFlag_[fLoose_[r]] = 0;
          }
        }
        fLoose_.resize(w);
        fLooseTree_.clear();
        bool looseOk = true;
        if (!fLoose_.empty()) {
          std::vector<double> lc(fLoose_.size() * dim_);
          std::vector<uint64_t> lk(fLoose_.size());
          for (size_t r = 0; r < fLoose_.size(); ++r) {
            lk[r] = fLoose_[r];
            for (unsigned i = 0; i < dim_; ++i) {
              lc[r*dim_ + i] = fCenter_[(size_t)fLoose_[r]*dim_ + i];
            }
          }
          fLooseTree_.build(dim_, lc.data(), lk.data(), fLoose_.size(), scale, kdPeriods());
          looseOk = !fLooseTree_.empty();
        }
        if (looseOk) {
          fRho_ = rho;
          fIdxKept_ = true;
          return;
        }
      }
    }
    frozenTree_.build(dim_, fCenter_.data(), nullptr, frozenCount_, scale, kdPeriods());
    fIdxValid_ = !frozenTree_.empty();
    fIdxScale_ = scale;
    fRho_ = 1.0;
    fIdxKept_ = false;
    fLooseTree_.clear();
    fLoose_.clear();
    fLooseFlag_.assign(frozenCount_, 0);
  }

  // Frozen kernels within `radius` of their own widths of lambda (and possibly farther),
  // in pool order, the order of the full scan.
  void frozenTreeQuery(const double* lambda, double radius, std::vector<unsigned>& out) const {
    out.clear();
    frozenTree_.query(lambda, radius * fRho_ * (1.0 + KD_MARGIN), out);
    if (fIdxKept_) {
      size_t w = 0;
      for (size_t r = 0; r < out.size(); ++r)
        if (out[r] < frozenCount_) {
          out[w++] = out[r];
        }
      out.resize(w);
      if (!fLooseTree_.empty()) {
        fLooseTree_.query(lambda, radius * (1.0 + KD_MARGIN), out);
      }
    }
    sortUnique(out, frozenCount_);
  }

  int normalizeFrozenCellIndex(unsigned axis, int b) const {
    const int n = frozenCellCount_[axis];
    if (n <= 0) {
      return -1;
    }
    if (axis < dim_ && periodic_[axis]) {
      return ((b % n) + n) % n;
    }
    if (b < 0 || b >= n) {
      return -1;
    }
    return b;
  }

  void collectFrozenStencilBins(const int qb[3], const int rng[3],
                                std::vector<size_t>& bins) const {
    bins.clear();
    for (int dz = -rng[2]; dz <= rng[2]; ++dz) {
      const int bz = normalizeFrozenCellIndex(2, qb[2] + dz);
      if (bz < 0) {
        continue;
      }
      for (int dy = -rng[1]; dy <= rng[1]; ++dy) {
        const int by = normalizeFrozenCellIndex(1, qb[1] + dy);
        if (by < 0) {
          continue;
        }
        for (int dx = -rng[0]; dx <= rng[0]; ++dx) {
          const int bx = normalizeFrozenCellIndex(0, qb[0] + dx);
          if (bx < 0) {
            continue;
          }
          const size_t flat = (size_t)bx
                              + (size_t)frozenCellCount_[0] *
                              ((size_t)by + (size_t)frozenCellCount_[1] * (size_t)bz);
          if (std::find(bins.begin(), bins.end(), flat) == bins.end()) {
            bins.push_back(flat);
          }
        }
      }
    }
  }

  // Z(lambda) = sum phi*Nk*alpha over the frozen field, for the Z0 pass (no nlist).
  double evaluateFrozenDensityOnly(const std::vector<double>& lambda) const {
    if (frozenEmpty()) {
      return 0.0;
    }
    const double cutoff2 = sq(nsigmaCut_);
    double Z = 0.0;
    // The kernels within the cutoff come from the cell list (up to three CVs), else the k-d
    // tree, else a scan of all; Z sums phi*Nk*alpha over them, with phi the force-shifted
    // kernel (see valAtCutoff_).

    // Cells are one cutoff wide, so the 3^d stencil is exact.
    if (frozenCellListValid_) {
      int qb[3] = {0, 0, 0};
      for (unsigned i = 0; i < dim_; ++i) {
        double v = lambda[i] - domMin_[i];
        if (periodic_[i] && domLen_[i] > 0.0) {
          v -= domLen_[i] * std::floor(v / domLen_[i]);
        }
        int bi = (int)std::floor(v / frozenCellWidth_[i]);
        if (bi < 0) {
          bi = 0;
        }
        if (bi >= frozenCellCount_[i]) {
          bi = frozenCellCount_[i] - 1;
        }
        qb[i] = bi;
      }
      const int rng[3] = {dim_ > 0 ? 1 : 0,
                          dim_ > 1 ? 1 : 0,
                          dim_ > 2 ? 1 : 0
                         };
      std::vector<size_t> bins;
      collectFrozenStencilBins(qb, rng, bins);
      for (size_t flat : bins) {
        for (unsigned k : frozenCellBins_[flat]) {
          const double* Kc = &fCenter_[(size_t)k*dim_];
          const double* Ki = &fInvSig2_[(size_t)k*dim_];
          double d2 = 0.0;
          for (unsigned i = 0; i < dim_; ++i) {
            const double dd = periodicDelta(i, Kc[i], lambda[i]);
            d2 += dd * dd * Ki[i];
            if (d2 > cutoff2) {
              break;
            }
          }
          if (d2 > cutoff2) {
            continue;
          }
          const double w_raw     = std::exp(-0.5 * d2);
          const double w_shifted = w_raw - valAtCutoff_;
          const double phi       = w_shifted - valAtCutoff_ * 0.5 * (cutoff2 - d2);
          if (phi <= 1e-300) {
            continue;
          }
          Z += phi * fNk_[k] * fAlpha_[k];
        }
      }
      return Z;
    }

    // The k-d tree returns every kernel within the cutoff, possibly with others; each is tested.
    if (!frozenTree_.empty()) {
      std::vector<unsigned> occ;
      frozenTreeQuery(lambda.data(), nsigmaCut_, occ);
      for (unsigned k : occ) {
        const double* Kc = &fCenter_[(size_t)k*dim_];
        const double* Ki = &fInvSig2_[(size_t)k*dim_];
        double d2 = 0.0;
        for (unsigned i = 0; i < dim_; ++i) {
          const double dd = periodicDelta(i, Kc[i], lambda[i]);
          d2 += dd * dd * Ki[i];
          if (d2 > cutoff2) {
            break;
          }
        }
        if (d2 > cutoff2) {
          continue;
        }
        const double w_raw     = std::exp(-0.5 * d2);
        const double w_shifted = w_raw - valAtCutoff_;
        const double phi       = w_shifted - valAtCutoff_ * 0.5 * (cutoff2 - d2);
        if (phi <= 1e-300) {
          continue;
        }
        Z += phi * fNk_[k] * fAlpha_[k];
      }
      return Z;
    }

    for (size_t k = 0; k < frozenCount_; ++k) {
      const double* Kc = &fCenter_[k*dim_];
      const double* Ki = &fInvSig2_[k*dim_];
      double d2 = 0.0;
      for (unsigned i = 0; i < dim_; ++i) {
        const double dd = periodicDelta(i, Kc[i], lambda[i]);
        d2 += dd * dd * Ki[i];
        if (d2 > cutoff2) {
          break;
        }
      }
      if (d2 > cutoff2) {
        continue;
      }
      const double w_raw     = std::exp(-0.5 * d2);
      const double w_shifted = w_raw - valAtCutoff_;
      const double phi       = w_shifted - valAtCutoff_ * 0.5 * (cutoff2 - d2);
      if (phi <= 1e-300) {
        continue;
      }
      Z += phi * fNk_[k] * fAlpha_[k];
    }
    return Z;
  }

  // Hash of the kernel id, so the Z0 sample does not depend on pool order.
  static inline uint64_t splitmix64(uint64_t x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
  }

  // Z0 = median of the frozen density over the frozen centers (or a hashed sample of
  // z0SampleCap_ of them).  Pure, so a restart recomputes the same value.
  static constexpr double   Z0_MIN_TOTAL_N_ = 64.0;  // min deposited samples
  static constexpr size_t   Z0_MIN_CENTERS_ = 8;     // min frozen support points
  bool computeZ0FromFrozenCenters(double& z0_out, bool enforceGate) {
    const size_t M = frozenCount_;
    if (enforceGate && (totalN_ < Z0_MIN_TOTAL_N_ || M < Z0_MIN_CENTERS_)) {
      return false;
    }
    if (M == 0) {
      return false;
    }
    const bool exact = (z0SampleCap_ == 0) || (M <= z0SampleCap_);
    auto evalCenterLocal = [&](size_t k, std::vector<double>& lamc) {
      for (unsigned i = 0; i < dim_; ++i) {
        lamc[i] = fCenter_[k*dim_ + i];
      }
      return evaluateFrozenDensityOnly(lamc);
    };
    const size_t nSample = exact ? M : (size_t)z0SampleCap_;
    std::vector<size_t> sampleIdx;
    sampleIdx.reserve(nSample);
    if (exact) {
      for (size_t k = 0; k < M; ++k) {
        sampleIdx.push_back(k);
      }
    } else {
      std::vector<std::pair<uint64_t,size_t>> h;
      h.reserve(M);
      for (size_t k = 0; k < M; ++k) {
        h.emplace_back(splitmix64(fId_[k]), k);
      }
      std::nth_element(h.begin(), h.begin() + z0SampleCap_, h.end());
      for (size_t j = 0; j < z0SampleCap_; ++j) {
        sampleIdx.push_back(h[j].second);
      }
    }
    // Each sample has its own slot, so no thread number is needed.  Threads: PLUMED_NUM_THREADS, as in
    // other PLUMED actions (not OMP_NUM_THREADS).
    z0WorkBuf_.assign(nSample, 0.0);
#ifdef _OPENMP
    const int nThr = (int)std::max(1u, OpenMP::getNumThreads());
    #pragma omp parallel num_threads(nThr)
    {
      std::vector<double> lamc(dim_);
      #pragma omp for schedule(static)
      for (std::ptrdiff_t j = 0; j < (std::ptrdiff_t)nSample; ++j) {   // signed, for OpenMP 2.0
        z0WorkBuf_[(size_t)j] = evalCenterLocal(sampleIdx[(size_t)j], lamc);
      }
    }
#else
    std::vector<double> lamc(dim_);
    for (size_t j = 0; j < nSample; ++j) {
      z0WorkBuf_[j] = evalCenterLocal(sampleIdx[j], lamc);
    }
#endif
    // The centers of positive density.
    z0WorkBuf_.erase(std::remove_if(z0WorkBuf_.begin(), z0WorkBuf_.end(),
    [](double Zc) {
      return !(Zc > 0.0 && std::isfinite(Zc));
    }),
    z0WorkBuf_.end());
    if (z0WorkBuf_.size() < Z0_MIN_CENTERS_) {
      return false;
    }
    const size_t n = z0WorkBuf_.size();
    std::nth_element(z0WorkBuf_.begin(), z0WorkBuf_.begin() + n/2, z0WorkBuf_.end());
    double med = z0WorkBuf_[n/2];
    if (n % 2 == 0) {
      const double lower = *std::max_element(z0WorkBuf_.begin(), z0WorkBuf_.begin() + n/2);
      med = 0.5 * (lower + med);
    }
    // Floor relative to the largest Z (unit-safe).
    const double zc_max  = *std::max_element(z0WorkBuf_.begin(), z0WorkBuf_.end());
    const double z_floor = std::max(zc_max * 1e-18, 1e-300);
    z0_out = (med < z_floor) ? z_floor : med;
    return true;
  }

  // At a refresh: recompute Z0 and arm the boost (the only place z0Ready_ is set).
  bool refreshZ0FromFrozenCenters() {
    double z0 = 0.0;
    if (!computeZ0FromFrozenCenters(z0, /*enforceGate=*/true)) {
      return false;
    }
    Z0_density_ = z0;
    z0Ready_ = true;
    return true;
  }

  // Frozen-field eval nlist: the frozen kernels within the broadphase of lambda.
  void updateFrozenNlist(const std::vector<double>& lambda) {
    frozenNlistCenter_ = lambda;
    frozenNlist_.clear();
    const double cutoff2 = nlistBroadphaseCutoff2_;

    // Stencil reach ceil(sqrt(cutFactor)) cells per axis.
    if (frozenCellListValid_) {
      const int reach = (int)std::ceil(std::sqrt(nlistCutFactor_));
      int qb[3] = {0, 0, 0};
      for (unsigned i = 0; i < dim_; ++i) {
        double v = lambda[i] - domMin_[i];
        if (periodic_[i] && domLen_[i] > 0.0) {
          v -= domLen_[i] * std::floor(v / domLen_[i]);
        }
        int bi = (int)std::floor(v / frozenCellWidth_[i]);
        if (bi < 0) {
          bi = 0;
        }
        if (bi >= frozenCellCount_[i]) {
          bi = frozenCellCount_[i] - 1;
        }
        qb[i] = bi;
      }
      const int rng[3] = {dim_ > 0 ? reach : 0,
                          dim_ > 1 ? reach : 0,
                          dim_ > 2 ? reach : 0
                         };
      std::vector<size_t> bins;
      collectFrozenStencilBins(qb, rng, bins);
      for (size_t flat : bins) {
        for (unsigned k : frozenCellBins_[flat]) {
          const double* Kc = &fCenter_[(size_t)k*dim_];
          const double* Ki = &fInvSig2_[(size_t)k*dim_];
          double norm2 = 0.0;
          bool out = false;
          for (unsigned i = 0; i < dim_; ++i) {
            const double d = periodicDelta(i, lambda[i], Kc[i]);
            norm2 += d * d * Ki[i];
            if (norm2 > cutoff2) {
              out = true;
              break;
            }
          }
          if (!out) {
            frozenNlist_.push_back(k);
          }
        }
      }
      // With count <= 2*reach on a periodic axis the bin order depends on the query cell,
      // and a restart would sum in another order: sort.
      {
        bool canAlias = false;
        for (unsigned i = 0; i < dim_ && !canAlias; ++i)
          if (periodic_[i] && frozenCellCount_[i] <= 2 * reach) {
            canAlias = true;
          }
        if (canAlias) {
          std::sort(frozenNlist_.begin(), frozenNlist_.end());
        }
      }
      frozenNlistUpdate_ = false;
      return;
    }

    if (!frozenTree_.empty()) {
      std::vector<unsigned> occ;
      frozenTreeQuery(lambda.data(), std::sqrt(cutoff2), occ);
      for (unsigned k : occ) {
        const double* Kc = &fCenter_[(size_t)k*dim_];
        const double* Ki = &fInvSig2_[(size_t)k*dim_];
        double norm2 = 0.0;
        bool out = false;
        for (unsigned i = 0; i < dim_; ++i) {
          const double d = periodicDelta(i, lambda[i], Kc[i]);
          norm2 += d * d * Ki[i];
          if (norm2 > cutoff2) {
            out = true;
            break;
          }
        }
        if (!out) {
          frozenNlist_.push_back(k);
        }
      }
      frozenNlistUpdate_ = false;
      return;
    }

    frozenNlistMaxInvSig2_.assign(dim_, 0.0);
    for (unsigned k = 0; k < frozenCount_; ++k) {
      const double* Kc = &fCenter_[(size_t)k*dim_];
      const double* Ki = &fInvSig2_[(size_t)k*dim_];
      for (unsigned i = 0; i < dim_; ++i) {
        frozenNlistMaxInvSig2_[i] = std::max(frozenNlistMaxInvSig2_[i], Ki[i]);
      }
      double norm2 = 0.0;
      bool out = false;
      for (unsigned i = 0; i < dim_; ++i) {
        const double d = periodicDelta(i, lambda[i], Kc[i]);
        norm2 += d * d * Ki[i];
        if (norm2 > cutoff2) {
          out = true;
          break;
        }
      }
      if (!out) {
        frozenNlist_.push_back(k);
      }
    }
    frozenNlistUpdate_ = false;
  }

  bool needsFrozenNlistUpdate(const std::vector<double>& lambda) {
    if (frozenNlistCenter_.size() != dim_ ||
        frozenNlistMaxInvSig2_.size() != dim_ || frozenNlistMargin2_ <= 0.0) {
      return true;
    }
    // No kernel outside the list can reach the cutoff before lambda drifts past the
    // margin, measured in the smallest frozen width (widths are static between freezes).
    double disp2 = 0.0;
    for (unsigned i = 0; i < dim_; ++i) {
      const double d = periodicDelta(i, lambda[i], frozenNlistCenter_[i]);
      disp2 += sq(d) * frozenNlistMaxInvSig2_[i];
    }
    return disp2 > frozenNlistMargin2_;
  }

  // NW mean force ghat(lambda) = sum w mu / sum w over the frozen field; optionally Z, grad Z.
  void evaluateFrozenNWForce(const std::vector<double>& lambda,
                             std::vector<double>& bias_force,
                             double* Z_out = nullptr,
                             std::array<double,MAX_DIM>* dZ_out = nullptr) {
    bias_force.assign(dim_, 0.0);
    if (Z_out) {
      *Z_out  = 0.0;
    }
    if (dZ_out)
      *dZ_out = std::array<double,MAX_DIM> {};
    if (frozenEmpty()) {
      return;
    }

    const bool nl = nlist_;
    if (nl && (frozenNlistUpdate_ || needsFrozenNlistUpdate(lambda))) {
      updateFrozenNlist(lambda);
    }

    const double cutoff2 = sq(nsigmaCut_);
    double Z_nw = 0.0;
    double ghatN[MAX_DIM] = {};
    double dZ[MAX_DIM]    = {};
    const bool want_dZ = (dZ_out != nullptr);

    const unsigned* walk = nl ? frozenNlist_.data() : nullptr;
    const unsigned nWalk = nl ? (unsigned)frozenNlist_.size() : (unsigned)frozenCount_;
    for (unsigned nn = 0; nn < nWalk; ++nn) {
      const unsigned kk = walk ? walk[nn] : nn;
      const double* Kc = &fCenter_[(size_t)kk*dim_];
      const double* Ki = &fInvSig2_[(size_t)kk*dim_];
      const double* Km = &fMu_[(size_t)kk*dim_];
      double d2 = 0.0;
      double dd_dim[MAX_DIM] = {};
      for (unsigned i = 0; i < dim_; ++i) {
        const double dd = periodicDelta(i, Kc[i], lambda[i]);
        dd_dim[i] = dd;
        d2 += dd * dd * Ki[i];
        if (d2 > cutoff2) {
          break;  // partial sums only grow
        }
      }
      if (d2 > cutoff2) {
        continue;
      }
      const double w_raw     = std::exp(-0.5 * d2);
      const double w_shifted = w_raw - valAtCutoff_;
      const double phi       = w_shifted - valAtCutoff_ * 0.5 * (cutoff2 - d2);
      if (phi <= 1e-300) {
        continue;
      }
      const double A    = fNk_[kk] * fAlpha_[kk];
      const double wPhi = phi * A;
      Z_nw += wPhi;
      for (unsigned i = 0; i < dim_; ++i) {
        ghatN[i] += wPhi * Km[i];
      }
      if (want_dZ) {
        const double wShN = w_shifted * A;
        for (unsigned i = 0; i < dim_; ++i) {
          dZ[i] -= wShN * dd_dim[i] * Ki[i];
        }
      }
    }
    if (Z_out) {
      *Z_out  = Z_nw;
    }
    if (dZ_out)
      for (unsigned i = 0; i < dim_; ++i) {
        (*dZ_out)[i] = dZ[i];
      }
    if (!(Z_nw > 1e-300)) {
      return;
    }
    for (unsigned i = 0; i < dim_; ++i) {
      bias_force[i] = ghatN[i] / Z_nw;
    }
  }

  // Append one line to {label}.kernelinfo.dat (FIELDS header is the schema).
  void writeKernelInfo() {
    if (!kernelInfoFileOpen_) {
      return;
    }
    if (getStep() % kernelInfoStride_ != 0) {
      return;
    }

    const double neff = (sumNk2_ > 0.0) ? (totalN_*totalN_/sumNk2_) : (double)nKernels_;
    const std::vector<double>& sig = currentSigma();

    // PLUMED writes the header from the field names.
    // At a restart it trims the file by its time field.
    OFile& o = kernelInfoOFile_;
    auto field = [this](unsigned i, const char* tail) {
      return getPntrToArgument(i)->getName() + tail;
    };
    o.fmtField(" %f");
    o.printField("time", getTime());
    o.printField("step", (long long int)getStep());
    o.printField("M", nKernels_);
    o.printField("zM", nZKernels_);
    o.fmtField(" %.4f");
    o.printField("neff", neff);
    o.fmtField(" %.6f");
    for (unsigned i = 0; i < dim_; ++i) {
      o.printField(field(i, "_sigma_merge"), sig[i]);
    }
    // nlker: merge list size; frozenM: frozen kernels; frznl: frozen eval list size.
    o.printField("nlker", (long unsigned)nlistIdx_.size());
    o.printField("frozenM", (long unsigned)frozenSize());
    o.printField("frznl", (long unsigned)frozenNlist_.size());
    // gauge_i: the mean removed from ghat on each periodic axis; it should decay
    // toward 0 (a plateau means the field was circulating and the gauge fix holds it down).
    for (unsigned i = 0; i < dim_; ++i)
      if (periodic_[i]) {
        o.printField(field(i, "_gauge"), gaugeShift_[i]);
      }
    // gaugecov: covered fraction of the grid; a gauge of exactly 0 with gaugecov < 1
    // means no slice spans the axis yet (or walls confine lambda to an arc).
    if (anyPeriodicAxis()) {
      o.fmtField(" %.4f");
      o.printField("gaugecov", gaugeCoverage_);
      o.fmtField(" %.6f");
    }
    // gmin/gmax/grms over slices: the mean can be near 0 while slices are driven in
    // opposite directions; grms must fall for closure everywhere.
    for (unsigned i = 0; i < dim_; ++i)
      if (periodic_[i]) {
        o.printField(field(i, "_gmin"), gaugeMin_[i]);
        o.printField(field(i, "_gmax"), gaugeMax_[i]);
        o.printField(field(i, "_grms"), gaugeRms_[i]);
      }
    o.printField();
  }

  // One-shot warnings when MUXCLAMP or MAXFORCE act on more than 1% of the force
  // components, checked every 100 PACE.
  void checkSaturationWarnings() {
    if ((unsigned long long)getStep() % (100ULL * pace_) != 0) {
      return;
    }
    if (muxClampTotalCount_ > 1000) {
      const double frac = (double)muxClampHitCount_ / (double)muxClampTotalCount_;
      if (frac > 0.01 && !muxClampWarned_) {
        log.printf("  [FKERNELABF] WARNING: %.2f%% of lambda-side force-component "
                   "samples have been clipped at MUXCLAMP=%.0f over %llu "
                   "(N_deposits x dim) checks.  This biases the ABF estimator "
                   "in high-force regions; consider raising MUXCLAMP or "
                   "investigating why forces are saturating.\n",
                   100.0 * frac, muxClamp_,
                   (unsigned long long)muxClampTotalCount_);
        muxClampWarned_ = true;
      }
    }
    if (maxForceTotalCount_ > 1000) {
      const double frac = (double)maxForceHitCount_ / (double)maxForceTotalCount_;
      if (frac > 0.01 && !maxForceWarned_) {
        log.printf("  [FKERNELABF] WARNING: MAXFORCE=%.6g capped the non-spring lambda force "
                   "(F_ABF + F_explore) on %.2f%% of %llu axis-steps.  The cap does not touch the "
                   "samples CZAR records, but where it holds the bias on lambda is weaker than its "
                   "estimate: that changes the sampling and so the finite-time estimate, and a cap "
                   "that holds persistently leaves the applied field non-conservative there; raise "
                   "MAXFORCE unless the cap is intended.\n",
                   maxForce_, 100.0 * frac, (unsigned long long)maxForceTotalCount_);
        maxForceWarned_ = true;
      }
    }
  }

  // The writer's messages, collected during a write and then printed; the writer is the first rank,
  // the only one that writes the log.
#if defined(__GNUC__)
  __attribute__((format(printf, 2, 3)))
#endif
  static void appendLog(std::string& out, const char* fmt, ...) {
    va_list ap;
    va_start(ap, fmt);
    va_list ap2;
    va_copy(ap2, ap);
    const int n = std::vsnprintf(nullptr, 0, fmt, ap);
    va_end(ap);
    if (n > 0) {
      const size_t old = out.size();
      out.resize(old + (size_t)n + 1);
      std::vsnprintf(&out[old], (size_t)n + 1, fmt, ap2);
      out.resize(old + (size_t)n);
    }
    va_end(ap2);
  }
  void printWriterLog(std::string& text) {
    if (!text.empty()) {
      log.printf("%s", text.c_str());
    }
  }

  // Step-stamped human-readable dump of the lambda-kernel pool.
  void dumpKernelsIfNeeded() {
    if (kernelFile_.empty() || kernelStride_ == 0) {
      return;
    }
    if (getStep() % kernelStride_ != 0) {
      return;
    }
    if (nKernels_ == 0) {
      return;
    }
    std::string msg;
    if (writer_) {
      writeKernelDump(msg);  // one rank writes; the pools are identical
    }
    printWriterLog(msg);
  }
  void writeKernelDump(std::string& msg) {
    std::string path = stampedPath(kernelFile_, getStep());
    std::FILE* kfile = openSnapshot(path);
    if (!kfile) {
      appendLog(msg, "  [FKERNELABF] WARNING: cannot open kernel-dump file '%s.tmp' (errno=%d: %s); "
                "skipping this stride.\n", path.c_str(), errno, std::strerror(errno));
      return;
    }

    const std::vector<double>& sig = currentSigma();
    const double neff_sil = (sumNk2_ > 0.0) ? (totalN_*totalN_/sumNk2_) : (double)nKernels_;
    std::fprintf(kfile, "# ========================================================\n");
    std::fprintf(kfile, "# Lambda-kernel snapshot  step=%-10lld  M=%-6u  totalN=%-8.0f\n",
                 (long long)getStep(), nKernels_, totalN_);
    std::fprintf(kfile, "#   neff(Silverman)=%-8.1f  sigma_merge=(", neff_sil);
    for (unsigned i = 0; i < dim_; ++i) {
      std::fprintf(kfile, "%s%.4f", i?",":"", sig[i]);
    }
    std::fprintf(kfile, ")\n");
    std::fprintf(kfile, "# --------------------------------------------------------\n");

    std::vector<std::string> cvNames(dim_);
    for (unsigned i = 0; i < dim_; ++i) {
      cvNames[i] = getPntrToArgument(i)->getName();
    }

    std::fprintf(kfile, "# %5s  %8s", "k", "Nk");
    for (unsigned i = 0; i < dim_; ++i) {
      std::fprintf(kfile, "  %12s", ("c_"+cvNames[i]).c_str());
    }
    for (unsigned i = 0; i < dim_; ++i) {
      std::fprintf(kfile, "  %12s", ("mu_"+cvNames[i]).c_str());
    }
    for (unsigned i = 0; i < dim_; ++i) {
      std::fprintf(kfile, "  %10s", ("sig_"+cvNames[i]).c_str());
    }
    for (unsigned i = 0; i < dim_; ++i) {
      std::fprintf(kfile, "  %12s", ("varF_"+cvNames[i]).c_str());
    }
    std::fprintf(kfile, "  %10s  %8s\n", "|mu|", "wt");

    for (unsigned kk = 0; kk < nKernels_; ++kk) {
      double mu2 = 0;
      for (unsigned i = 0; i < dim_; ++i) {
        mu2 += sq(kernels_[kk].mu[i]);
      }
      double mu_mag = std::sqrt(mu2);
      double wt_val = (totalN_ > 0) ? kernels_[kk].Nk / totalN_ : 0.0;

      std::fprintf(kfile, "  %5u  %8.1f", kk, kernels_[kk].Nk);
      for (unsigned i = 0; i < dim_; ++i) {
        std::fprintf(kfile, "  %12.6f", kernels_[kk].center[i]);
      }
      for (unsigned i = 0; i < dim_; ++i) {
        std::fprintf(kfile, "  %12.4f", kernels_[kk].mu[i]);
      }
      for (unsigned i = 0; i < dim_; ++i) {
        std::fprintf(kfile, "  %10.6f", kernels_[kk].sigma[i]);
      }
      for (unsigned i = 0; i < dim_; ++i) {
        // Force variance M2/N (diagnostic).
        const double Nk = kernels_[kk].Nk;
        const double v_emp = (Nk > 0.0) ? (kernels_[kk].M2_force[i] / Nk) : 0.0;
        std::fprintf(kfile, "  %12.6g", v_emp);
      }
      std::fprintf(kfile, "  %10.4f  %8.5f\n", mu_mag, wt_val);
    }
    int err = 0;
    if (!finishSnapshot(kfile, path, err)) {
      appendLog(msg, "  [FKERNELABF] WARNING: kernel-dump file '%s' could not be written "
                "(errno=%d: %s); skipping this stride.\n", path.c_str(), err, std::strerror(err));
      return;
    }
    appendLog(msg, "  [FKERNELABF] Kernel file written: %s  (M=%u, step %lld)\n",
              path.c_str(), nKernels_, (long long)getStep());
  }

  // _{step:08d} before the extension, then the replica suffix.
  std::string stampedPath(const std::string& base, long long step) const {
    char buf[32];
    std::snprintf(buf, sizeof(buf), "_%08lld", step);
    auto dot = base.rfind('.');
    if (dot == std::string::npos) {
      return withSuffix(base + buf);
    }
    return withSuffix(base.substr(0, dot) + buf + base.substr(dot));
  }
  // The replica suffix, placed as OFile and IFile place it.
  std::string withSuffix(const std::string& path) const {
    return FileBase::appendSuffix(path, suffix_);
  }
  static std::FILE* openFile(const std::string& path, const char* mode) {
#ifdef _WIN32
    return fopenUTF8(path, mode);
#else
    return std::fopen(path.c_str(), mode);
#endif
  }
  static int syncFile(std::FILE* f) {
#ifdef _WIN32
    return ::_commit(::_fileno(f));
#else
    return ::fsync(fileno(f));
#endif
  }
  static void removeFile(const std::string& path) {
#ifdef _WIN32
    ::_wremove(pathFromUTF8(path).c_str());
#else
    std::remove(path.c_str());
#endif
  }
  // Replace an existing destination atomically, including on Windows.
  static int replaceFile(const std::string& from, const std::string& to) {
#ifdef _WIN32
    std::error_code ec;
    std::filesystem::rename(pathFromUTF8(from), pathFromUTF8(to), ec);
    if (!ec) {
      return 0;
    }
    const std::error_condition cond = ec.default_error_condition();
    errno = (cond.category() == std::generic_category()) ? cond.value() : EIO;
    return -1;
#else
    return std::rename(from.c_str(), to.c_str());
#endif
  }
  static std::int64_t fileSize(const std::string& path) {
#ifdef _WIN32
    std::error_code ec;
    const auto size = std::filesystem::file_size(pathFromUTF8(path), ec);
    return ec ? -1 : static_cast<std::int64_t>(size);
#else
    struct stat st;
    return ::stat(path.c_str(), &st) == 0 ? st.st_size : -1;
#endif
  }
  // Snapshots go to {path}.tmp and are renamed only after a successful write and close,
  // so a failed write leaves no partial file.
  static std::FILE* openSnapshot(const std::string& path) {
    return openFile(path + ".tmp", "wb");
  }
  static bool finishSnapshot(std::FILE* f, const std::string& path, int& err) {
    err = 0;
    bool ok = (std::ferror(f) == 0);
    if (!ok) {
      err = errno ? errno : EIO;
    }
    if (std::fflush(f) != 0 && ok) {
      ok = false;
      err = errno;
    }
    // fsync before the rename: on parallel file systems a crash could otherwise leave an empty file under the name.
    if (ok && syncFile(f) != 0) {
      ok = false;
      err = errno;
    }
    if (std::fclose(f) != 0 && ok) {
      ok = false;
      err = errno;
    }
    const std::string tmp = path + ".tmp";
    if (ok && replaceFile(tmp, path) != 0) {
      ok = false;
      err = errno;
    }
    if (!ok) {
      removeFile(tmp);
    }
    return ok;
  }

  // ================ CZAR z-kernel file ================
  // Step-stamped z-kernel snapshot; the header holds all czar_integrate needs.
  // czarWrittenN_ is set only on success, so a failed end-of-run snapshot is retried.
  void writeCZARFile(long long step) {
    if (czarFile_.empty() || nZKernels_ == 0) {
      return;
    }
    std::string msg;
    int ok = 1;
    if (writer_) {
      ok = writeCZARSnapshot(msg, step) ? 1 : 0;  // one rank writes; the pools are identical
    }
    if (multiRank_) {
      comm.Bcast(ok, 0);
    }
    printWriterLog(msg);
    if (ok) {
      czarWrittenN_ = zTotalN_;
    }
  }
  bool writeCZARSnapshot(std::string& msg, long long step) {
    std::string path = stampedPath(czarFile_, step);
    std::FILE* f = openSnapshot(path);
    if (!f) {
      appendLog(msg, "  [FKERNELABF] WARNING: cannot open CZAR file '%s.tmp' (errno=%d: %s); "
                "skipping this snapshot.\n", path.c_str(), errno, std::strerror(errno));
      return false;
    }

    std::fprintf(f, "# CZAR z-kernel file -- ForceKernelABF\n");
    std::fprintf(f, "# Generated at step %lld\n", step);
    std::fprintf(f, "#\n");
    std::fprintf(f, "# KEY METADATA\n");
    // kernel_form: the kernel shape, which czar_integrate checks.
    std::fprintf(f, "kernel_form standard_gauss\n");
    std::fprintf(f, "dim %u\n", dim_);
    std::fprintf(f, "kT %.15g\n", kT_);
    // Every axis is a restrained extended coordinate; without this line czar_integrate decides from kappa.
    std::fprintf(f, "axis_estimator");
    for (unsigned i = 0; i < dim_; ++i) {
      std::fprintf(f, " czar");
    }
    std::fprintf(f, "\n");
    std::fprintf(f, "kappa");
    for (unsigned i = 0; i < dim_; ++i) {
      std::fprintf(f, " %.15g", kappa_[i]);
    }
    std::fprintf(f, "\n");
    std::fprintf(f, "periodic");
    for (unsigned i = 0; i < dim_; ++i) {
      std::fprintf(f, " %d", (int)periodic_[i]);
    }
    std::fprintf(f, "\n");
    std::fprintf(f, "domMin");
    for (unsigned i = 0; i < dim_; ++i) {
      std::fprintf(f, " %.15g", domMin_[i]);
    }
    std::fprintf(f, "\n");
    std::fprintf(f, "domMax");
    for (unsigned i = 0; i < dim_; ++i) {
      std::fprintf(f, " %.15g", domMax_[i]);
    }
    std::fprintf(f, "\n");
    // sigma0: the anchor, the scale of alpha.
    std::fprintf(f, "sigma0");
    for (unsigned i = 0; i < dim_; ++i) {
      const double s = (sigma0_anchor_.size() == dim_) ? sigma0_anchor_[i]
                       : sigma0_[i];
      std::fprintf(f, " %.15g", s);
    }
    std::fprintf(f, "\n");
    // sigma_min: SIGMA_MIN, else the narrowest z kernel; czar_integrate sizes its grid from it.
    std::fprintf(f, "sigma_min_mode %s\n", sigmaMinSet_ ? "user" : "none");
    std::fprintf(f, "sigma_min");
    for (unsigned i = 0; i < dim_; ++i) {
      double s = sigmaMin_[i];
      if (!sigmaMinSet_) {
        s = (sigma0_anchor_.size() == dim_) ? sigma0_anchor_[i] : sigma0_[i];
        for (unsigned k = 0; k < nZKernels_; ++k) {
          s = std::min(s, zKernels_[k].sigma[i]);
        }
      }
      std::fprintf(f, " %.15g", s);
    }
    std::fprintf(f, "\n");
    std::fprintf(f, "nkernels %u\n", nZKernels_);
    std::fprintf(f, "#\n");
    std::fprintf(f, "# COLUMNS: Nk");
    for (unsigned i = 0; i < dim_; ++i) {
      std::fprintf(f, " center_%u", i);
    }
    for (unsigned i = 0; i < dim_; ++i) {
      std::fprintf(f, " mu_%u", i);
    }
    for (unsigned i = 0; i < dim_; ++i) {
      std::fprintf(f, " sigma_k_%u", i);
    }
    std::fprintf(f, "\n");
    std::fprintf(f, "# NOTE: mu stores kappa*(z - lambda) [unclamped, z-side exact mean].\n");
    std::fprintf(f, "# Gaussian convention: kernel = (prod sigma0_i/sigma_k_i) * exp(-0.5*sum (d_i/sigma_k_i)^2).\n");
    std::fprintf(f, "# CZAR gradient: dA/dz_i = -mu_NW_i(z) - kT * d/dz_i ln ptilde(z)\n");
    std::fprintf(f, "# (minus kT: derives from rho_tilde = C*exp(-beta*A)*Q(z), see DRR CZAR::getGradient)\n");
    std::fprintf(f, "#\n");
    for (unsigned k = 0; k < nZKernels_; ++k) {
      // Full precision: fixed decimals would round small widths to zero.
      std::fprintf(f, "%.6f", zKernels_[k].Nk);
      for (unsigned i = 0; i < dim_; ++i) {
        std::fprintf(f, " %.17g", zKernels_[k].center[i]);
      }
      for (unsigned i = 0; i < dim_; ++i) {
        std::fprintf(f, " %.17g", zKernels_[k].mu[i]);
      }
      for (unsigned i = 0; i < dim_; ++i) {
        std::fprintf(f, " %.17g", zKernels_[k].sigma[i]);
      }
      std::fprintf(f, "\n");
    }
    int err = 0;
    if (!finishSnapshot(f, path, err)) {
      appendLog(msg, "  [FKERNELABF] WARNING: CZAR file '%s' could not be written (errno=%d: %s); "
                "skipping this snapshot.\n", path.c_str(), err, std::strerror(err));
      return false;
    }
    appendLog(msg, "  [FKERNELABF] CZAR file written: %s  (%u z-kernels, step %lld)\n",
              path.c_str(), nZKernels_, step);
    return true;
  }

  // ================ restart state I/O ================

  // dst as a hard link to src, or a copy where links fail, made through dst.tmp and a rename; false with errno in err.
  static bool linkOrCopy(const std::string& src, const std::string& dst, int& err) {
    const std::string tmp = dst + ".tmp";
    removeFile(tmp);
    err = 0;
    bool ok = false;
#ifndef _WIN32
    ok = (::linkat(AT_FDCWD, src.c_str(), AT_FDCWD, tmp.c_str(), AT_SYMLINK_FOLLOW) == 0);
#endif
    if (!ok) {
      std::FILE* in = openFile(src, "rb");
      if (!in) {
        err = errno;
      }
      std::FILE* out = in ? openFile(tmp, "wb") : nullptr;
      if (in && !out) {
        err = errno;
      }
      if (in && out) {
        char buf[65536];
        size_t r;
        ok = true;
        while (ok && (r = std::fread(buf, 1, sizeof(buf), in)) > 0) {
          ok = (std::fwrite(buf, 1, r, out) == r);
        }
        if (std::ferror(in)) {
          ok = false;
        }
        if (ok && (std::fflush(out) != 0 || syncFile(out) != 0)) {
          ok = false;
        }
        if (!ok) {
          err = errno;
        }
      }
      if (out && std::fclose(out) != 0 && ok) {
        ok = false;
        err = errno;
      }
      if (in) {
        std::fclose(in);
      }
    }
    if (ok) {
      // A rename onto another link of the same file does nothing, so tmp is removed in any case.
      ok = (replaceFile(tmp, dst) == 0);
      if (!ok) {
        err = errno;
      }
    }
    removeFile(tmp);
    return ok;
  }
  // The loaded state, kept as bck.last.<state file> until the next restart (writer only; a failure is only noted).
  void keepLoadedState(const std::string& readPath, std::string& msg) {
    const std::string kept = "bck.last." + stateFile_;
    int err = 0;
    if (linkOrCopy(readPath, kept, err)) {
      appendLog(msg, "  [FKERNELABF] The loaded state is kept as %s\n", kept.c_str());
    } else
      appendLog(msg, "  [FKERNELABF] NOTE: could not keep the loaded state as %s (errno=%d: %s).\n",
                kept.c_str(), err, std::strerror(err));
  }

  // A number exactly as the stream prints it (%.17g, integers in decimal).  to_chars does
  // not depend on LC_NUMERIC; only inf and nan go through snprintf.
  static void appendNum(std::string& out, double v) {
    char b[64];
#if defined(FK_STATE_TO_CHARS)
    if (std::isfinite(v)) {
      const std::to_chars_result r = std::to_chars(b, b + sizeof(b), v, std::chars_format::general, 17);
      if (r.ec == std::errc()) {
        out.append(b, r.ptr);
        return;
      }
    }
#endif
    const int n = std::snprintf(b, sizeof(b), "%.17g", v);
    if (n > 0) {
      out.append(b, (size_t)std::min(n, (int)sizeof(b) - 1));
    }
  }
  static void appendNum(std::string& out, uint64_t v) {
    char b[24];
    char* p = b + sizeof(b);
    do {
      *--p = (char)('0' + (int)(v % 10));
      v /= 10;
    } while (v != 0);
    out.append(p, b + sizeof(b));
  }
  // Pass head, K rows, zHead, Z rows, fHead, FROZEN rows and tail to put in ~1 MB chunks; false
  // as soon as put fails.  Outside the "C" locale the rows go through the stream.
  using StateSink = std::function<bool(const std::string&)>;
  bool writeStateBody(const StateSink& put, const std::string& head, const std::string& zHead,
                      const std::string& fHead, const std::string& tail) const {
#if defined(FK_STATE_TO_CHARS)
    const bool plain = (std::locale().name() == "C");
#else
    const bool plain = false;
#endif
    // Rows are built in buf and passed to put at 1 MB and at each section end; doubles are
    // written with max_digits10 digits, so that they read back exactly.
    std::string buf;
    std::ostringstream os;
    os << std::setprecision(std::numeric_limits<double>::max_digits10);
    buf.reserve(1u << 21);
    auto num = [&](double v) {
      if (plain) {
        appendNum(buf, v);
        return;
      }
      os.str(std::string());
      os.clear();
      os << v;
      buf += os.str();
    };
    auto unum = [&](uint64_t v) {
      if (plain) {
        appendNum(buf, v);
        return;
      }
      os.str(std::string());
      os.clear();
      os << v;
      buf += os.str();
    };
    auto flushIfFull = [&]() -> bool {
      if (buf.size() < (1u << 20)) {
        return true;
      }
      const bool ok = put(buf);
      buf.clear();
      return ok;
    };
    // Lambda kernels: K Nk center mu id M2_force (one value per CV for center, mu and M2_force).
    if (!put(head)) {
      return false;
    }
    for (unsigned k = 0; k < nKernels_; ++k) {
      const Kernel& K = kernels_[k];
      buf += "K ";
      num(K.Nk);
      for (unsigned i = 0; i < dim_; ++i) {
        buf += ' ';
        num(K.center[i]);
      }
      for (unsigned i = 0; i < dim_; ++i) {
        buf += ' ';
        num(K.mu[i]);
      }
      buf += ' ';
      unum(K.id);
      for (unsigned i = 0; i < dim_; ++i) {
        buf += ' ';
        num(K.M2_force[i]);
      }
      buf += '\n';
      if (!flushIfFull()) {
        return false;
      }
    }
    if (!put(buf)) {
      return false;
    }
    buf.clear();
    // z kernels (CZAR): Z Nk center mu id sigma.
    if (!put(zHead)) {
      return false;
    }
    for (unsigned k = 0; k < nZKernels_; ++k) {
      const ZKernel& Z = zKernels_[k];
      buf += "Z ";
      num(Z.Nk);
      for (unsigned i = 0; i < dim_; ++i) {
        buf += ' ';
        num(Z.center[i]);
      }
      for (unsigned i = 0; i < dim_; ++i) {
        buf += ' ';
        num(Z.mu[i]);
      }
      buf += ' ';
      unum(Z.id);
      for (unsigned i = 0; i < dim_; ++i) {
        buf += ' ';
        num(Z.sigma[i]);
      }
      buf += '\n';
      if (!flushIfFull()) {
        return false;
      }
    }
    if (!put(buf)) {
      return false;
    }
    buf.clear();
    // Frozen applied field: FROZEN Nk center inv_sigma2 mu alpha id.
    if (!put(fHead)) {
      return false;
    }
    for (size_t k = 0; k < frozenCount_; ++k) {
      buf += "FROZEN ";
      num(fNk_[k]);
      for (unsigned i = 0; i < dim_; ++i) {
        buf += ' ';
        num(fCenter_[k*dim_ + i]);
      }
      for (unsigned i = 0; i < dim_; ++i) {
        buf += ' ';
        num(fInvSig2_[k*dim_ + i]);
      }
      for (unsigned i = 0; i < dim_; ++i) {
        buf += ' ';
        num(fMu_[k*dim_ + i]);
      }
      buf += ' ';
      num(fAlpha_[k]);
      buf += ' ';
      unum(fId_[k]);
      buf += '\n';
      if (!flushIfFull()) {
        return false;
      }
    }
    if (!put(buf)) {
      return false;
    }
    return put(tail);
  }

  // Write the state by tmp + rename; cptStep >= 0: also keep it as the state of the engine checkpoint of that step.
  void writeState(long long cptStep = -1) {
    if (stateFile_.empty()) {
      return;
    }

    refreshAllSigmas();
    // Collective: the writer writes and broadcasts the outcome (bit 1 state, bit 2
    // checkpoint state), which counts only on success, so a failed write is retried.
    std::string msg;
    int ok = 1;
    if (writer_) {
      ok = writeStateFile(msg) ? 1 : 0;
      if (ok && cptStep >= 0 && linkCheckpointState(msg)) {
        ok |= 2;
      }
    }
    if (multiRank_) {
      comm.Bcast(ok, 0);
    }
    printWriterLog(msg);
    if (ok & 1) {
      stateWrittenStep_ = lastStep_;
    }
    if (ok & 2) {
      cptLinkedStep_ = cptStep;
    }
  }
  // The checkpoint state for a step already written by STATESTRIDE (collective).
  void keepCheckpointState(long long cptStep) {
    std::string msg;
    int ok = 1;
    if (writer_) {
      ok = linkCheckpointState(msg) ? 1 : 0;
    }
    if (multiRank_) {
      comm.Bcast(ok, 0);
    }
    printWriterLog(msg);
    if (ok) {
      cptLinkedStep_ = cptStep;
    }
  }

  // The checkpoint state becomes the previous one, and the state file just written is linked (else copied) in its place.
  bool linkCheckpointState(std::string& msg) {
    int err = 0;
    if (replaceFile(stateCptFile_[0], stateCptFile_[1]) != 0 && errno != ENOENT) {
      appendLog(msg, "  [FKERNELABF] Cannot preserve the previous checkpoint: %s\n", std::strerror(errno));
      return false;
    }
    if (linkOrCopy(stateFile_, stateCptFile_[0], err)) {
      return true;
    }
    appendLog(msg, "  [FKERNELABF] NOTE: could not update the checkpoint state '%s' (errno=%d: %s); a crash restart "
              "from this checkpoint will not find it.\n", stateCptFile_[0].c_str(), err, std::strerror(err));
    return false;
  }

  // The keywords a restart must match, in the order of the state file's fingerprint block: the line fp_<name> holds
  // this run's values, or text.  need: 1, always present; 0, present exactly when this run gives the keyword (value
  // not empty); -1, absent from states of format 11.
  struct FpEntry {
    const char* key;
    const char* keyword;           // named in a mismatch
    std::vector<double> value;
    std::string text;              // compared in place of value
    bool exact;                    // integers and flags; numbers to 1e-9
    int need;
    FpEntry(const char* k, const char* kw, std::vector<double> v, std::string t, bool e, int n)
      : key(k), keyword(kw), value(std::move(v)), text(std::move(t)), exact(e), need(n) {}
  };
  std::vector<FpEntry> fingerprint() {
    std::vector<double> tau(dim_), per(dim_);
    std::string args;
    for (unsigned i = 0; i < dim_; ++i) {
      tau[i] = std::sqrt(mass_[i] * 4.0 * sq(PLMD::pi) / kappa_[i]);
      per[i] = periodic_[i] ? 1.0 : 0.0;
      args += (i ? " " : "") + getPntrToArgument(i)->getName();
    }
    const std::vector<double> none;
    return {
      {"fp_kappa", "KAPPA", kappa_, "", false, 1},
      {"fp_tau", "TAU", tau, "", false, 1},
      {"fp_friction", "FRICTION", friction_, "", false, 1},
      {"fp_biasfactor", "BIASFACTOR", {biasFactor_}, "", false, 1},
      {"fp_thresh", "THRESH", {thresh_}, "", false, 1},
      {"fp_nsigmacut", "NSIGMACUT", {nsigmaCut_}, "", false, 1},
      {"fp_pace", "PACE", {(double)pace_}, "", true, 1},
      {"fp_z0_mode", "the Z0 mode", none, "space", true, 1},
      {"fp_refresh_stride", "REFRESH_STRIDE", {(double)gridPace_}, "", true, 1},
      {"fp_z0_sample_cap", "Z0_SAMPLE_CAP", {(double)z0SampleCap_}, "", true, 1},
      {"fp_no_silverman", "NO_SILVERMAN", {fixedSigma_ ? 1.0 : 0.0}, "", true, 1},
      {"fp_sigma_mode", "the SIGMA mode", none, adaptiveSigma_ ? "adaptive" : "explicit", true, 1},
      {"fp_sigma", "SIGMA", adaptiveSigma_ ? none : sigma0_, "", false, 0},
      {"fp_adaptive_stride", "ADAPTIVE_SIGMA_STRIDE", {(double)adaptiveSigmaStride_}, "", true, 1},
      {"fp_sigma_min", "SIGMA_MIN", sigmaMinSet_ ? sigmaMin_ : none, "", false, 0},
      {"fp_sigma_max_factor", "SIGMA_MAX_FACTOR", {sigmaMaxFactor_}, "", false, 1},
      {"fp_muxclamp", "MUXCLAMP", {muxClamp_}, "", false, 1},
      {"fp_maxforce", "MAXFORCE", {maxForce_}, "", false, 1},
      {"fp_lambda_min", "LAMBDA_MIN", gridMin_, "", false, 1},
      {"fp_lambda_max", "LAMBDA_MAX", gridMax_, "", false, 1},
      {"fp_periodic", "the periodicity", per, "", true, 1},
      {"fp_dom_min", "the domain minimum", domMin_, "", false, 1},
      {"fp_dom_max", "the domain maximum", domMax_, "", false, 1},
      {"fp_zeromean", "the zero-mean gauge (NOZEROMEAN/ZEROMEAN)", {zeroMeanPeriodic_ ? 1.0 : 0.0}, "", true, -1},
      {"fp_args", "ARG", none, args, true, -1},
    };
  }
  // One fingerprint line of a state file, against this run's entry.
  void checkFingerprint(const FpEntry& e, std::istringstream& iss) {
    const std::string fix = ".  Use a matching input or start a fresh run.";
    if (e.need == 0 && e.value.empty())
      error(std::string("state file fingerprint mismatch: the state was written with ") + e.keyword +
            " given and this run has none" + fix);
    if (std::string(e.key) == "fp_args") {
      // The same CVs in another order would be read on the wrong axes: refused.  Other renames are only
      // reported (PLUMED has renamed components between versions, such as coord.morethan to coord_morethan).
      std::vector<std::string> fileArgs, curArgs;
      std::string a, was, now;
      while (iss >> a) {
        fileArgs.push_back(a);
      }
      for (unsigned i = 0; i < dim_; ++i) {
        curArgs.push_back(getPntrToArgument(i)->getName());
      }
      if (fileArgs == curArgs) {
        return;
      }
      for (const std::string& n : fileArgs) {
        was += (was.empty() ? "" : ",") + n;
      }
      for (const std::string& n : curArgs) {
        now += (now.empty() ? "" : ",") + n;
      }
      std::sort(fileArgs.begin(), fileArgs.end());
      std::sort(curArgs.begin(), curArgs.end());
      if (fileArgs == curArgs)
        error("state file fingerprint mismatch: the state was written with ARG=" + was + " and is now read with "
              "ARG=" + now + ", the same CVs in another order, so its kernels would be read on the wrong axes.  "
              "Restore the order of ARG.");
      log.printf("  [FKERNELABF] NOTE: the state was written with ARG=%s and is read with ARG=%s; the axes are "
                 "taken in order.\n", was.c_str(), now.c_str());
      return;
    }
    if (!e.text.empty()) {
      std::string t;
      iss >> t;
      if (t != e.text)
        error(std::string("state file fingerprint mismatch: ") + e.keyword + " was '" + t + "' in the state file "
              "and is '" + e.text + "' now" + fix);
      return;
    }
    if (std::string(e.key) == "fp_zeromean" && !anyPeriodicAxis()) {
      return;  // no effect without a periodic CV
    }
    for (size_t i = 0; i < e.value.size(); ++i) {
      double v;
      if (!(iss >> v)) {
        error(std::string("state file: parse '") + e.key + "' failed");
      }
      const double c = e.value[i], diff = std::abs(v - c);
      const double tol = e.exact ? 0.0 : std::max(1e-12, 1e-9 * std::max(std::abs(v), std::abs(c)));
      if (diff <= tol) {
        continue;
      }
      char b[96];
      std::snprintf(b, sizeof(b), " was %.10g in the state file and is %.10g now", v, c);
      error(std::string("state file fingerprint mismatch: ") + e.keyword +
            (e.value.size() > 1 ? "[" + std::to_string(i) + "]" : std::string()) + b + fix);
    }
  }

  // FNV-1a hash of a string, continued from h.
  static unsigned long long fnv1a(const std::string& s, unsigned long long h = 14695981039346656037ULL) {
    for (unsigned char c : s) {
      h ^= c;
      h *= 1099511628211ULL;
    }
    return h;
  }
  // A 64-bit hash as two 32-bit words: the Communicator takes no unsigned long long, and unsigned long
  // is 32-bit on Windows.
  static std::vector<unsigned> hashWords(unsigned long long h) {
    return {unsigned(h & 0xffffffffULL), unsigned(h >> 32)};
  }
  // The values of every walker, in walker order.  multi_sim_comm joins the first rank of each replica, which sends
  // the result to its other ranks.
  template <typename T> std::vector<T> allWalkers(const std::vector<T>& mine) {
    std::vector<T> all((size_t)walkers_ * mine.size(), T());
    if (writer_) {
      multi_sim_comm.Allgather(mine, all);
    }
    if (multiRank_) {
      comm.Bcast(all, 0);
    }
    return all;
  }
  // The first walker whose n values differ from walker 0's, or 0.
  unsigned firstDifferentWalker(const std::vector<unsigned>& all, unsigned n) const {
    for (unsigned w = 1; w < walkers_; ++w)
      for (unsigned j = 0; j < n; ++j)
        if (all[(size_t)w * n + j] != all[j]) {
          return w;
        }
    return 0;
  }
  // WALKERS_MPI: the walkers deposit each other's samples, so they need SIGMA and the same settings (those a restart
  // checks, and the temperature); they should not share a SEED.
  void setupWalkers() {
    unsigned n = 1, rank = 0;
    if (writer_) {
      n = multi_sim_comm.Get_size();
      rank = multi_sim_comm.Get_rank();
    }
    if (multiRank_) {
      comm.Bcast(n, 0);
      comm.Bcast(rank, 0);
    }
    walkers_ = n;
    walkerRank_ = rank;
    if (walkers_ > 1) {
      std::ostringstream oss;
      oss << std::setprecision(std::numeric_limits<double>::max_digits10) << dim_ << ' ' << kT_;
      for (const FpEntry& e : fingerprint()) {
        oss << ' ' << e.key << ' ' << e.text;
        for (double v : e.value) {
          oss << ' ' << v;
        }
      }
      if (const unsigned w = firstDifferentWalker(allWalkers(hashWords(fnv1a(oss.str()))), 2))
        error("WALKERS_MPI: walker " + std::to_string(w) + " has other settings than walker 0.  The walkers deposit "
              "each other's samples, so the temperature and the keywords a restart checks (KAPPA, TAU, FRICTION, "
              "SIGMA, PACE, REFRESH_STRIDE and the others) must be the same in all of them.");
      std::vector<unsigned> seeds = allWalkers(std::vector<unsigned> {seed_});
      std::sort(seeds.begin(), seeds.end());
      if (std::adjacent_find(seeds.begin(), seeds.end()) != seeds.end())
        log.printf("  [FKERNELABF] WARNING: some walkers have the same SEED, so their lambda noise is one stream; "
                   "give each its own (SEED=@replicas:...).\n");
    }
    if (adaptiveSigma_)
      error("WALKERS_MPI requires SIGMA: the walkers share their kernels from the first step, so the width cannot "
            "be measured in each of them.");
    if (walkers_ > 1)
      log.printf("  [FKERNELABF] WALKERS_MPI: %u walkers share their samples; this is walker %u\n", walkers_,
                 walkerRank_);
    else {
      log.printf("  [FKERNELABF] WALKERS_MPI: this run has one replica, so there are no other walkers\n");
    }
  }
  // The walkers start from the same kernels: all afresh, or all from states of the same step.  Compared through a
  // hash of the state without the walker's own lambda dynamics.
  void checkWalkersAgree() {
    static const char* const own[] = {"s_fict", "v_fict", "kick_pending", "kick_half_dt", "fict_ext_force",
                                      "last_lambda", "last_outputs", "last_z", "RNG"
                                     };
    std::string text;
    serializeState([&text](const std::string& piece) {
      text += piece;
      return true;
    });
    unsigned long long h = fnv1a("");
    std::istringstream iss(text);
    std::string line;
    while (std::getline(iss, line)) {
      const std::string key = line.substr(0, line.find(' '));
      if (std::none_of(std::begin(own), std::end(own), [&key](const char* k) {
      return key == k;
    }))
      h = fnv1a(line + '\n', h);
    }
    if (const unsigned w = firstDifferentWalker(allWalkers(hashWords(h)), 2))
      error("WALKERS_MPI: walker " + std::to_string(w) + " does not start from the kernels of walker 0.  Restart "
            "all walkers from states of the same step (each its own state file, with the replica suffix), or all "
            "from one state file without the suffix, or start them all afresh.");
  }
  // Every walker's sample, deposited by all walkers in walker order, so that all build the same kernels.
  void depositAllWalkers() {
    const unsigned n = 2 + 3 * dim_;
    const unsigned long long step = (unsigned long long)getStep();
    std::vector<double> mine(n);
    mine[0] = double(step & 0xffffffffULL);
    mine[1] = double(step >> 32);
    for (unsigned i = 0; i < dim_; ++i) {
      mine[2 + i] = sampleSnap_s_[i];
      mine[2 + dim_ + i] = sampleSnap_z_[i];
      mine[2 + 2 * dim_ + i] = sampleSnap_f_[i];
    }
    const std::vector<double> all = allWalkers(mine);
    std::vector<double> s(dim_), z(dim_), f(dim_);
    for (unsigned w = 0; w < walkers_; ++w) {
      const double* p = &all[(size_t)w * n];
      const unsigned long long pstep = (unsigned long long)p[0] | ((unsigned long long)p[1] << 32);
      if (pstep != step)
        error("WALKERS_MPI: walker " + std::to_string(w) + " deposits at another step than this walker's " +
              std::to_string((long long)getStep()) + "; the walkers must run the same steps.");
      for (unsigned i = 0; i < dim_; ++i) {
        s[i] = p[2 + i];
        z[i] = p[2 + dim_ + i];
        f[i] = p[2 + 2 * dim_ + i];
      }
      addSample(s, f);
      addZSample(z, f);
    }
  }

  // The step a state file was written at (its "# Written at step" line), or -1.
  static long long stateFileStep(const std::string& path) {
    std::FILE* f = openFile(path, "r");
    if (!f) {
      return -1;
    }
    long long step = -1;
    char line[256];
    for (int n = 0; n < 8 && std::fgets(line, sizeof(line), f); ++n)
      if (std::sscanf(line, "# Written at step %lld", &step) == 1) {
        break;
      }
    std::fclose(f);
    return step;
  }
  // The state after step lastStep_ as text, passed to put in pieces; false as soon as put fails.
  bool serializeState(const StateSink& put) {
    std::ostringstream oss;
    oss << std::setprecision(std::numeric_limits<double>::max_digits10);

    // The state after step lastStep_, the step named here.
    oss << "# FKERNELABF state file\n";
    oss << "# Written at step " << lastStep_ << "\n";
    oss << "#\n";
    // Formats 11-14 are read.  v12: replay record (last_step, last_lambda, last_outputs).
    // v13: deferred closing half-kick (kick_pending) and last_z.  v14: kick_half_dt.
    oss << "format_version 14\n";
    oss << "dim " << dim_ << "\n";
    oss << "kT " << kT_ << "\n";

    // Keyword fingerprint: a restart refuses a change of any of these (output keywords are free).
    oss << "fingerprint_begin\n";
    for (const FpEntry& e : fingerprint()) {
      if (e.need == 0 && e.value.empty()) {
        continue;
      }
      oss << e.key;
      if (!e.text.empty()) {
        oss << " " << e.text;
      }
      for (double v : e.value) {
        oss << " " << v;
      }
      oss << "\n";
    }
    oss << "fingerprint_end\n";

    oss << "s_fict";
    for (unsigned i = 0; i < dim_; ++i) {
      oss << " " << s_fict_[i];
    }
    oss << "\n";
    oss << "v_fict";
    for (unsigned i = 0; i < dim_; ++i) {
      oss << " " << v_fict_[i];
    }
    oss << "\n";
    oss << "kick_pending";
    for (unsigned i = 0; i < dim_; ++i) {
      oss << " " << (kickPending_[i] ? 1 : 0);
    }
    oss << "\n";
    oss << "kick_half_dt " << kickHalfDt_ << "\n";
    oss << "fict_ext_force";
    for (unsigned i = 0; i < dim_; ++i) {
      oss << " " << fictExtForce_[i];
    }
    oss << "\n";
    if (lastStep_ >= 0 && lastLambda_.size() == dim_) {
      oss << "last_step " << lastStep_ << "\n";
      oss << "last_lambda";
      for (unsigned i = 0; i < dim_; ++i) {
        oss << " " << lastLambda_[i];
      }
      oss << "\n";
      oss << "last_outputs " << lastVex_ << " " << lastForce2_ << "\n";
      if (lastZ_.size() == dim_) {
        oss << "last_z";
        for (unsigned i = 0; i < dim_; ++i) {
          oss << " " << lastZ_[i];
        }
        oss << "\n";
      }
    }
    oss << "sigma0";
    for (unsigned i = 0; i < dim_; ++i) {
      oss << " " << sigma0_[i];
    }
    oss << "\n";
    oss << "sigma0_anchor";
    for (unsigned i = 0; i < dim_; ++i) {
      oss << " " << (sigma0_anchor_.size() == dim_ ? sigma0_anchor_[i] : sigma0_[i]);
    }
    oss << "\n";
    oss << "sigma_merge_snapshot";
    for (unsigned i = 0; i < dim_; ++i) {
      oss << " " << (sigma_merge_snapshot_.size() == dim_ ? sigma_merge_snapshot_[i] : sigma0_[i]);
    }
    oss << "\n";
    oss << "sigma_z_merge_snapshot";
    for (unsigned i = 0; i < dim_; ++i) {
      oss << " " << (sigma_z_merge_snapshot_.size() == dim_ ? sigma_z_merge_snapshot_[i] : sigma0_[i]);
    }
    oss << "\n";
    const bool warmup_complete = !adaptiveSigma_
                                 || (adaptiveCounter_ >= adaptiveSigmaStride_);
    oss << "adaptive_warmup_complete " << (warmup_complete ? 1 : 0) << "\n";
    oss << "adaptive_counter " << adaptiveCounter_ << "\n";
    oss << "adaptive_stride "  << adaptiveSigmaStride_ << "\n";
    oss << "av_cv";
    for (unsigned i = 0; i < dim_; ++i) {
      oss << " " << (av_cv_.size() == dim_ ? av_cv_[i] : 0.0);
    }
    oss << "\n";
    oss << "av_M2";
    for (unsigned i = 0; i < dim_; ++i) {
      oss << " " << (av_M2_.size() == dim_ ? av_M2_[i] : 0.0);
    }
    oss << "\n";
    oss << "Z0_mode space\n";
    oss << "Z0_density " << Z0_density_ << "\n";
    oss << "Z0_ready " << (z0Ready_ ? 1 : 0) << "\n";
    oss << "freezeCount " << freezeCount_ << "\n";

    oss << "M " << nKernels_ << "\n";
    oss << "totalN " << totalN_ << "\n";
    oss << "sumNk2 " << sumNk2_ << "\n";
    oss << "nextKernelId " << nextKernelId_ << "\n";
    oss << "# K: Nk center[0..d-1] mu[0..d-1] id M2_force[0..d-1]  (sigma re-derived on load)\n";
    // The kernel rows are formatted by writeStateBody, in chunks, to bound memory.
    const std::string head = oss.str();
    oss.str(std::string());
    oss.clear();
    oss << "zM " << nZKernels_ << "\n";
    oss << "zTotalN " << zTotalN_ << "\n";
    oss << "zSumNk2 " << zSumNk2_ << "\n";
    oss << "nextZKernelId " << nextZKernelId_ << "\n";
    oss << "# Z: Nk center[0..d-1] mu[0..d-1] id sigma[0..d-1]\n";
    const std::string zHead = oss.str();
    // The frozen field is saved exactly: a mid-window restart must not see the deposits
    // made since the last freeze.
    oss.str(std::string());
    oss.clear();
    oss << "frozenM " << frozenCount_ << "\n";
    oss << "# FROZEN: Nk center[0..d-1] inv_sig2[0..d-1] mu[0..d-1] alpha id\n";
    const std::string fHead = oss.str();
    oss.str(std::string());
    oss.clear();
    oss << "RNG ";
    rng_.write(oss);
    oss << "\n";
    oss << "END\n";
    return writeStateBody(put, head, zHead, fHead, oss.str());
  }
  bool writeStateFile(std::string& msg) {
    auto writeContentTo = [&](const std::string& path) -> bool {
      FILE* fp = openFile(path, "wb");
      if (!fp) {
        return false;
      }
      errno = 0;
      const bool written = serializeState([fp](const std::string& s) {
        return s.empty() || std::fwrite(s.data(), 1, s.size(), fp) == s.size();
      });
      if (!written) {
        int e = errno ? errno : EIO;
        std::fclose(fp);
        errno = e;
        return false;
      }
      // fsync, checked: on parallel file systems a rename can otherwise leave an empty file.
      if (std::fflush(fp) != 0 || syncFile(fp) != 0) {
        int e = errno;
        std::fclose(fp);
        errno = e;
        return false;
      }
      return (std::fclose(fp) == 0);
    };

    const std::string tmpFile = stateFile_ + ".tmp";
    if (writeContentTo(tmpFile) && replaceFile(tmpFile, stateFile_) == 0) {
#ifndef _WIN32
      // fsync the directory too, or a crash can lose the rename.
      const size_t slash = stateFile_.find_last_of('/');
      const std::string dir = (slash == std::string::npos) ? "." : stateFile_.substr(0, slash);
      const int dfd = ::open(dir.c_str(), O_DIRECTORY | O_RDONLY);
      if (dfd >= 0) {
        (void)::fsync(dfd);
        ::close(dfd);
      }
#endif
      appendLog(msg, "  [FKERNELABF] State written: %s  (M=%u, zM=%u, step %lld)\n",
                stateFile_.c_str(), nKernels_, nZKernels_, lastStep_);
      return true;
    }
    const int err = errno;   // before remove() can overwrite it
    removeFile(tmpFile);
    appendLog(msg, "  [FKERNELABF] WARNING: state write to '%s' failed (errno=%d: %s); the file keeps the state it "
              "had, and the write is retried at the next STATESTRIDE, checkpoint or end of run.\n",
              stateFile_.c_str(), err, std::strerror(err));
    return false;
  }

  // A run without a state first moves an earlier run's raw files (this label and replica) aside with OFile's
  // backups, as bck.<N>.<name> (at most PLUMED_MAXBACKUP).  Collective.
  void backupOldOutputs(const std::string& lbl) {
    std::string msg;
    int ok = 1;
    if (writer_) {
      ok = backupOldOutputsWriter(lbl, msg) ? 1 : 0;
    }
    if (multiRank_) {
      comm.Bcast(ok, 0);
    }
    printWriterLog(msg);
    if (!ok)
      error("could not back up the FK files of an earlier run (see the log); move "
            "them away, or add RESTART to continue that run.");
  }
  bool backupOldOutputsWriter(const std::string& lbl, std::string& msg) {
    auto startsWith = [](const std::string& n, const std::string& p) {
      return n.size() >= p.size() && n.compare(0, p.size(), p) == 0;
    };
    auto endsWith = [](const std::string& n, const std::string& t) {
      return n.size() >= t.size() && n.compare(n.size() - t.size(), t.size(), t) == 0;
    };
    const std::string& sfx = suffix_;
    auto isSnapshot = [&](std::string n, const std::string& stem) {
      if (endsWith(n, ".tmp")) {
        n.resize(n.size() - 4);
      }
      const std::string pre = lbl + stem + "_", tail = sfx + ".dat";
      if (!startsWith(n, pre) || !endsWith(n, tail) || n.size() <= pre.size() + tail.size()) {
        return false;
      }
      for (size_t i = pre.size(); i < n.size() - tail.size(); ++i)
        if (n[i] < '0' || n[i] > '9') {
          return false;
        }
      return true;
    };
    const std::string kept = "bck.last." + stateFile_;
    std::vector<std::string> names;
    size_t moved = 0;
    try {
      for (const std::string& n : Tools::ls(".")) {
        if (n == stateFile_ || n == stateFile_ + ".tmp" || n == stateCptFile_[0] || n == stateCptFile_[0] + ".tmp" ||
            n == stateCptFile_[1] || n == kept || isSnapshot(n, ".czar_kernels") || isSnapshot(n, ".kernels")) {
          names.push_back(n);
        }
      }
      std::sort(names.begin(), names.end());
      OFile backup;   // not linked, as this rank alone renames
      for (const std::string& n : names) {
        backup.backupFile("bck", n);
        if (fileSize(n) < 0) {
          ++moved;
        }
      }
    } catch (const std::exception& e) {
      appendLog(msg, "  [FKERNELABF] ERROR: %s\n", e.what());
      return false;
    }
    // With PLUMED_MAXBACKUP=0 nothing is moved, but an earlier checkpoint state must not be taken for this run's.
    for (const std::string& c : stateCptFile_) {
      removeFile(c);
    }
    if (moved > 0)
      appendLog(msg, "  [FKERNELABF] %zu FK file(s) of an earlier run with label '%s' moved to bck.<N>.<name> "
                "(e.g. %s).\n", moved, lbl.c_str(), names.front().c_str());
    return true;
  }

  template<typename T> void readInteger(std::istream& is, const std::string& key, T& v) {
    if (!(is >> v)) {
      error("state file: '" + key + "' malformed or truncated");
    }
  }
  // True if a state was loaded; false means set up as for a fresh run.  The state is that of the file base
  // or, if given, text (the content of a state file, held in a PLUMED checkpoint).
  bool readState(const std::string& base, const std::string* text = nullptr) {
    if (stateFile_.empty()) {
      return false;
    }
    IFile f;
    f.link(*this);
    std::istringstream textLines;
    std::string readPath;   // with the replica suffix if that file exists
    if (text) {
      textLines.str(*text);
    } else {
      if (!f.FileExist(base)) {
        if (restartAllowFresh_) {
          log.printf("  [FKERNELABF] WARNING: RESTART requested but state file '%s' not found "
                     "(RESTART_ALLOW_FRESH set). Starting from scratch.\n", stateFile_.c_str());
          return false;
        }
        error("RESTART requested but state file '" + stateFile_ + "' not found.  Remove RESTART for a fresh run, or "
              "set RESTART_ALLOW_FRESH to start afresh when the state is missing.");
      }
      f.open(base);
      readPath = f.getPath();
    }

    kernels_.clear();
    nKernels_ = 0;
    totalN_ = 0;
    sumNk2_ = 0;
    kernelCache_.clear();
    zKernels_.clear();
    nZKernels_ = 0;
    zTotalN_ = 0;
    zSumNk2_ = 0;
    mergeIndex_.clear();
    zMergeIndex_.clear();
    frozenClear();

    // Strict parse: every required field and the END marker (truncation).
    const std::vector<FpEntry> fp = fingerprint();
    std::unordered_set<std::string> seen;
    long long fileStep = -1;        // from the "# Written at step N" header
    unsigned fileFormatVer = 0;
    long long fileLastStep = -1;    // replay record (v12): step, lambda, z (v13), outputs
    std::vector<double> fileLastLambda, fileLastZ;
    std::vector<char> fileKickPending;
    double fileKickHalfDt = 0.0;    // v14; 0 before (the current timestep closes the kick)
    double fileLastOutputs[2] = {0.0, 0.0};   // Vex, force2
    size_t expectedFrozenM = 0;
    bool inFingerprint = false;
    // n values into v, each finite and, for minimum 'p' or 'n', positive or non-negative.
    auto readValues = [this](std::istream& is, const std::string& key, double* v, unsigned n, char minimum) {
      for (unsigned i = 0; i < n; ++i)
        if (!(is >> v[i]) || !std::isfinite(v[i]) || (minimum == 'p' && !(v[i] > 0.0)) ||
            (minimum == 'n' && v[i] < 0.0)) {
          error("state file: '" + key + "' malformed, truncated or out of range");
        }
    };
    auto perCV = [&](std::istream& is, const std::string& key, std::vector<double>& v, char minimum) {
      v.assign(dim_, 0.0);
      readValues(is, key, v.data(), dim_, minimum);
    };

    std::string line;
    while (text ? static_cast<bool>(std::getline(textLines, line)) : static_cast<bool>(f.getline(line))) {
      if (line.empty()) {
        continue;
      }
      if (line[0] == '#') {
        const std::string head = "# Written at step ";
        if (line.compare(0, head.size(), head) == 0) {
          std::istringstream(line.substr(head.size())) >> fileStep;
        }
        continue;
      }
      std::istringstream iss(line);
      std::string key;
      iss >> key;
      // The kernel rows: K Nk center mu id M2_force, Z Nk center mu id sigma, FROZEN Nk center inv_sig2 mu alpha id.
      if (key == "K") {
        Kernel nk;
        readValues(iss, key, &nk.Nk, 1, 'p');
        readValues(iss, key, nk.center.data(), dim_, 0);
        readValues(iss, key, nk.mu.data(), dim_, 0);
        readInteger(iss, key, nk.id);
        readValues(iss, key, nk.M2_force.data(), dim_, 'n');
        if (nk.id == 0) {
          error("state file: K id 0");
        }
        for (unsigned i = 0; i < dim_; ++i) {
          nk.sigma[i] = sigma0_[i];  // re-derived below
        }
        kernels_.push_back(nk);
        continue;
      }
      if (key == "Z") {
        ZKernel nk;
        readValues(iss, key, &nk.Nk, 1, 'p');
        readValues(iss, key, nk.center.data(), dim_, 0);
        readValues(iss, key, nk.mu.data(), dim_, 0);
        readInteger(iss, key, nk.id);
        readValues(iss, key, nk.sigma.data(), dim_, 'p');
        if (nk.id == 0) {
          error("state file: Z id 0");
        }
        zKernels_.push_back(nk);
        continue;
      }
      if (key == "FROZEN") {
        double fNk, fAlpha, fc[MAX_DIM], fi[MAX_DIM], fm[MAX_DIM];
        uint64_t fid = 0;
        readValues(iss, key, &fNk, 1, 'p');
        readValues(iss, key, fc, dim_, 0);
        readValues(iss, key, fi, dim_, 'p');
        readValues(iss, key, fm, dim_, 0);
        readValues(iss, key, &fAlpha, 1, 'p');
        readInteger(iss, key, fid);
        if (fid == 0) {
          error("state file: FROZEN id 0");
        }
        frozenPush(fc, fi, fm, fAlpha, fNk, fid);
        continue;
      }
      seen.insert(key);
      if (key == "format_version") {
        readInteger(iss, key, fileFormatVer);
        if (fileFormatVer < 11 || fileFormatVer > 14) {
          error("state file format_version " + std::to_string(fileFormatVer) + ": formats 11 to 14 are read.");
        }
      } else if (key == "fingerprint_begin") {
        inFingerprint = true;
      } else if (key == "fingerprint_end") {
        inFingerprint = false;
      } else if (inFingerprint) {
        for (const FpEntry& e : fp)
          if (key == e.key) {
            checkFingerprint(e, iss);
          }
        // Unknown fp_* keys are skipped.
      } else if (key == "dim") {
        unsigned d = 0;
        readInteger(iss, key, d);
        if (d != dim_) {
          error("state file dim=" + std::to_string(d) + " != input " + std::to_string(dim_));
        }
      } else if (key == "kT") {
        double t;
        readValues(iss, key, &t, 1, 'p');
        if (std::abs(t - kT_) / kT_ > 1e-6) {
          error("state file kT=" + std::to_string(t) + " != input " + std::to_string(kT_));
        }
      } else if (key == "s_fict") {
        readValues(iss, key, s_fict_.data(), dim_, 0);
      } else if (key == "v_fict") {
        readValues(iss, key, v_fict_.data(), dim_, 0);
      } else if (key == "fict_ext_force") {
        readValues(iss, key, fictExtForce_.data(), dim_, 0);
      } else if (key == "last_step") {
        readInteger(iss, key, fileLastStep);
        if (fileLastStep < 0) {
          error("state file: 'last_step' negative");
        }
      } else if (key == "last_lambda") {
        perCV(iss, key, fileLastLambda, 0);
      } else if (key == "last_z") {
        perCV(iss, key, fileLastZ, 0);
      } else if (key == "last_outputs") {
        readValues(iss, key, fileLastOutputs, 2, 0);
      } else if (key == "kick_half_dt") {
        readValues(iss, key, &fileKickHalfDt, 1, 'n');
      } else if (key == "kick_pending") {
        fileKickPending.assign(dim_, 0);
        for (unsigned i = 0; i < dim_; ++i) {
          int kp = 0;
          if (!(iss >> kp) || (kp != 0 && kp != 1)) {
            error("state file: 'kick_pending' malformed or truncated");
          }
          fileKickPending[i] = (char)kp;
        }
      } else if (key == "sigma0") {
        readValues(iss, key, sigma0_.data(), dim_, 'p');
      } else if (key == "sigma0_anchor") {
        perCV(iss, key, sigma0_anchor_, 'p');
      } else if (key == "sigma_merge_snapshot") {
        perCV(iss, key, sigma_merge_snapshot_, 'p');
      } else if (key == "sigma_z_merge_snapshot") {
        perCV(iss, key, sigma_z_merge_snapshot_, 'p');
      } else if (key == "adaptive_counter") {
        readInteger(iss, key, adaptiveCounter_);
      } else if (key == "av_cv") {
        perCV(iss, key, av_cv_, 0);
      } else if (key == "av_M2") {
        perCV(iss, key, av_M2_, 'n');
      } else if (key == "Z0_density") {
        readValues(iss, key, &Z0_density_, 1, 'p');
      } else if (key == "Z0_ready") {
        int r = 0;
        if (!(iss >> r) || (r != 0 && r != 1)) {
          error("state file: 'Z0_ready' malformed or truncated");
        }
        z0Ready_ = (r != 0);
      } else if (key == "freezeCount") {
        readInteger(iss, key, freezeCount_);
      } else if (key == "frozenM") {
        readInteger(iss, key, expectedFrozenM);
        // Only sizes a capped reservation; the rows are counted below.
        frozenClear();
        frozenReserve(std::min(expectedFrozenM, (size_t)1 << 22));
      } else if (key == "M") {
        readInteger(iss, key, nKernels_);
      } else if (key == "zM") {
        readInteger(iss, key, nZKernels_);
      } else if (key == "nextKernelId") {
        readInteger(iss, key, nextKernelId_);
      } else if (key == "nextZKernelId") {
        readInteger(iss, key, nextZKernelId_);
      } else if (key == "RNG") {
        if (!rng_.read(iss))
          error("state file: parse 'RNG' failed (line malformed or truncated, or written by another C++ library). "
                "Restart RNG state is required for bit-exact restart.");
      } else if (key == "END") {
        break;
      }
      // Other keys are skipped (totalN and the like are recomputed from the kernels).
    }

    for (const char* k : {
           "format_version", "dim", "kT", "s_fict", "v_fict", "fict_ext_force", "sigma0",
           "sigma0_anchor", "sigma_merge_snapshot", "sigma_z_merge_snapshot", "adaptive_counter",
           "av_cv", "av_M2", "Z0_density", "Z0_ready", "freezeCount", "frozenM", "M", "zM",
           "nextKernelId", "nextZKernelId", "RNG", "END"
         })
      if (!seen.count(k)) {
        error(std::string("state file missing '") + k + "'");
      }
    for (const FpEntry& e : fp) {
      if (seen.count(e.key) || e.need < 0) {
        continue;
      }
      if (e.need > 0) {
        error(std::string("state file missing '") + e.key + "'");
      }
      if (!e.value.empty())
        error(std::string("state file fingerprint mismatch: this run gives ") + e.keyword + " and the state was "
              "written without it.  Use a matching input or start a fresh run.");
    }
    if (fileLastStep >= 0 && !(seen.count("last_lambda") && seen.count("last_outputs"))) {
      error("state file: 'last_step' needs 'last_lambda' and 'last_outputs' as well");
    }
    // last_z is optional: a state rewritten from one of an earlier format has none.
    if (fileFormatVer >= 13 && fileKickPending.size() != dim_) {
      error("state file missing 'kick_pending'");
    }
    if (fileFormatVer >= 14 && !seen.count("kick_half_dt")) {
      error("state file missing 'kick_half_dt'");
    }
    if (kernels_.size() != nKernels_ || zKernels_.size() != nZKernels_ || frozenSize() != expectedFrozenM)
      error("state file: " + std::to_string(kernels_.size()) + " K, " + std::to_string(zKernels_.size()) + " Z and " +
            std::to_string(frozenSize()) + " FROZEN rows, but M=" + std::to_string(nKernels_) + ", zM=" +
            std::to_string(nZKernels_) + " and frozenM=" + std::to_string(expectedFrozenM));

    // ids: below the next id, and unique (the id maps would lose a duplicate).
    idMap_.clear();
    for (unsigned k = 0; k < nKernels_; ++k) {
      if (kernels_[k].id >= nextKernelId_) {
        error("state file: nextKernelId <= loaded id");
      }
      idMap_[kernels_[k].id] = k;
    }
    zIdMap_.clear();
    for (unsigned k = 0; k < nZKernels_; ++k) {
      if (zKernels_[k].id >= nextZKernelId_) {
        error("state file: nextZKernelId <= loaded id");
      }
      zIdMap_[zKernels_[k].id] = k;
    }
    std::vector<uint64_t> fids(fId_);
    std::sort(fids.begin(), fids.end());
    if (idMap_.size() != nKernels_ || zIdMap_.size() != nZKernels_ ||
        std::adjacent_find(fids.begin(), fids.end()) != fids.end()) {
      error("state file: duplicate kernel id");
    }

    // Totals recomputed from the kernels.
    totalN_ = 0;
    sumNk2_ = 0;
    for (unsigned k = 0; k < nKernels_; ++k) {
      totalN_ += kernels_[k].Nk;
      sumNk2_ += kernels_[k].Nk * kernels_[k].Nk;
    }
    zTotalN_ = 0;
    zSumNk2_ = 0;
    for (unsigned k = 0; k < nZKernels_; ++k) {
      zTotalN_ += zKernels_[k].Nk;
      zSumNk2_ += zKernels_[k].Nk * zKernels_[k].Nk;
    }

    // Seed nlist with all restored kernels.
    if (nlist_) {
      nlistIdx_.clear();
      for (unsigned k = 0; k < nKernels_; ++k) {
        nlistIdx_.push_back(k);
      }
      nlistUpdate_ = true;
      znlistIdx_.clear();
      for (unsigned k = 0; k < nZKernels_; ++k) {
        znlistIdx_.push_back(k);
      }
      znlistUpdate_ = true;
    }
    // In an adaptive state from an earlier version of the FK-eABF plugin the base width can have
    // drifted after the warmup; it is reset to the warmup estimate.
    if (adaptiveSigma_ && adaptiveCounter_ >= adaptiveSigmaStride_ && sigma0_ != sigma0_anchor_) {
      log.printf("  [FKERNELABF] base width reset to the warmup estimate sigma_init (the state's had drifted).\n");
      sigma0_ = sigma0_anchor_;
    }
    // Static bounds anchored to sigma_init.  A mid-warmup adaptive state defers them to
    // the warmup end in calculate(), where the anchor is the measured estimate.
    const bool mid_warmup_adaptive = adaptiveSigma_ &&
                                     (adaptiveCounter_ < adaptiveSigmaStride_);
    if (!mid_warmup_adaptive) {
      finalizeStaticBounds();
      clampRestoredPeriodicWidths();
    }

    // Re-derive sigma_k from sigma_merge snapshot; refresh caches (LIVE lambda-pool).
    for (unsigned k = 0; k < nKernels_; ++k) {
      recomputeSigmaForKernel(k);
    }
    refreshAllKernelCaches();

    // The applied field must be the writer's, not a fresh freeze, which would expose the
    // deposits made since the last freeze.
    frozenNlistUpdate_ = true;             // rebuild the (acceleration) nlist
    // Rebuild the cell list unconditionally, as a continuous run holds one: a full scan
    // would sum the same kernels in another order.
    rebuildFrozenCellList();
    // Recompute the gauge from the restored frozen field.
    refreshGaugeShift();
    // Keep the saved readiness: the boost is armed only at a real refresh event.  If
    // it was ready, Z0 is recomputed (no gate) to match the restored field.
    const bool loadedReady = z0Ready_;
    if (explorationActive() && loadedReady) {
      double z0 = 0.0;
      if (computeZ0FromFrozenCenters(z0, /*enforceGate=*/false)) {
        Z0_density_ = z0;
      }
    }
    z0Ready_ = loadedReady;

    firstStep_ = false;

    // sigma0_ may have changed, also with fixedSigma_: both width caches are marked for recomputation.
    sigDirty_ = true;
    zSigDirty_ = true;

    postRestartLogPending_ = true;
    restartFileStep_ = fileStep;
    // Replay record; lastStep_ stays -1 for a file without one.  The file on disk is
    // the state after that step, so it counts as already written.
    lastStep_ = (fileLastStep >= 0) ? fileLastStep : -1;
    lastLambda_ = fileLastLambda;
    lastZ_ = fileLastZ;   // empty before format 13
    // Format 13+ saves v_fict before the deferred closing half-kick; older files after
    // it, so no kick is owed.
    if (fileFormatVer >= 13) {
      kickPending_ = fileKickPending;
      kickHalfDt_ = fileKickHalfDt;
    } else {
      kickPending_.assign(dim_, 0);
      log.printf("  [FKERNELABF] NOTE: state format %u saved lambda's velocity after the "
                 "previous integrator's closing half-kick; it continues with the current "
                 "integrator (closing kick deferred to the next step), owing no kick.\n",
                 fileFormatVer);
    }
    lastVex_ = fileLastOutputs[0];
    lastForce2_ = fileLastOutputs[1];
    stateWrittenStep_ = lastStep_;
    // A replica that read a shared unsuffixed state restarts its noise from its SEED, so
    // that the replicas do not share one stream.
    if (!text && !suffix_.empty() && readPath != withSuffix(base)) {
      rng_.seed(seed_);
      log.printf("  [FKERNELABF] NOTE: '%s' is shared with the other replicas; this "
                 "replica's lambda noise restarts from SEED=%u.\n", readPath.c_str(), seed_);
    }
    // The end-of-run CZAR snapshot is due only for this run's samples.
    czarWrittenN_ = zTotalN_;

    std::string lam;
    for (unsigned i = 0; i < dim_; ++i) {
      lam += (i ? ", " : "") + std::to_string(s_fict_[i]);
    }
    log.printf("  [FKERNELABF] RESTART: the state of step %lld (format %u) read from %s: %u lambda kernels, "
               "%u z-kernels, %zu frozen kernels, lambda = (%s)", fileStep, fileFormatVer,
               text ? "the PLUMED checkpoint" : ("'" + readPath + "'").c_str(),
               nKernels_, nZKernels_, frozenSize(), lam.c_str());
    if (biasFactor_ > 1.0) {
      log.printf(", Z0 = %.4g", Z0_density_);
    }
    if (mid_warmup_adaptive) {
      log.printf(", width warmup at %u of %u steps", adaptiveCounter_, adaptiveSigmaStride_);
    }
    log.printf("\n");

    // A checkpoint state loaded in its place leaves the backup of the state file, which the next write replaces.
    if (base == stateBase_) {
      std::string msg;
      if (writer_) {
        keepLoadedState(readPath, msg);
      }
      printWriterLog(msg);
    }
    return true;
  }

public:
  static void registerKeywords(Keywords& keys) {
    bias::Bias::registerKeywords(keys);
    FK_ADD_DOI(keys, "10.1021/acs.jctc.6c00879");
    // Numerical derivatives would run calculate() again with shifted arguments, moving lambda and depositing.
    keys.remove("NUMERICAL_DERIVATIVES");

    // PLUMED's manual shows a description up to its first period, so the first sentence has no other dot.
    keys.add("compulsory", "KAPPA",
             "Spring constant of the coupling KAPPA*(z-lambda)^2/2 in energy/CV^2 units, one value or one per CV "
             "(required).");
    keys.add("compulsory", "TAU", "0.5",
             "Oscillation period of lambda in the spring, in time units, one value or one per CV.  It sets lambda's "
             "mass, KAPPA*TAU^2/(4pi^2).");
    keys.add("compulsory", "FRICTION", "8.0", "Langevin friction on lambda in 1/time units, one value or one per CV.");
    keys.add("compulsory", "SEED", "123456789",
             "Seed of the noise of lambda's thermostat; give each replica its own.  A restart continues the saved "
             "stream, except for a replica that reads a state shared by all replicas.");
    keys.add("compulsory", "TEMP", "-1", "Temperature in K, or -1 for the MD engine's.");
    keys.add("optional", "SIGMA",
             "Base kernel width, a standard deviation as in METAD and OPES, one value or one per CV.  Production "
             "runs should set it, close to the typical fluctuation of the CV; if omitted, it is measured over the "
             "first ADAPTIVE_SIGMA_STRIDE steps, which is meant for tests.  On a periodic CV it may not exceed a "
             "quarter of the period.");
    keys.add("optional", "ADAPTIVE_SIGMA_STRIDE",
             "Steps over which the base width is measured when SIGMA is omitted (default 500).  The action applies "
             "no force during them.  A restart requires the same value, also when SIGMA is given.");
    keys.add("optional", "SIGMA_MIN",
             "Smallest kernel width, one value or one per CV.  The widths shrink by Silverman's rule as the samples "
             "spread, down to SIGMA_MIN, as in OPES.  Setting it is recommended: without it the widths have no lower "
             "bound, and with three or more CVs the kernel pools keep growing and slow the run.  On a periodic CV it "
             "may not exceed the width cap given under NSIGMACUT.");
    keys.addFlag("NO_SILVERMAN", false,
                 "Keep the merge width at SIGMA instead of shrinking it as the samples spread.  The lambda kernels then "
                 "keep that width, and the CZAR kernels start from it and widen with the spread of the samples they "
                 "absorb.  It is meant for tests; for a constant width of the lambda kernels, set SIGMA_MIN equal to "
                 "SIGMA.");
    keys.add("compulsory", "PACE", "5", "Steps between force samples.");
    keys.add("compulsory", "THRESH", "1.0",
             "Merge distance in kernel widths: a sample is merged into the nearest kernel within it, which then "
             "absorbs any other kernel within the same distance.  The default should not normally be changed.");
    keys.add("compulsory", "NSIGMACUT", "4.0",
             "Kernel cutoff in kernel widths, where the value and slope of a kernel go to zero.  On a periodic CV the "
             "widths are also capped at the smaller of a sixth of the period and the period divided by 2*NSIGMACUT, "
             "so that no kernel reaches past the point opposite its center.");
    keys.add("compulsory", "BIASFACTOR", "1.0",
             "Exploration factor gamma, at least 1: above 1 the force -kT(gamma-1) grad Z/(Z0+Z) pushes lambda out of "
             "sampled regions.  Z is the density of the frozen lambda kernels and Z0 its median over their centers, "
             "or over a sample of them (Z0_SAMPLE_CAP).  "
             "The force starts at the first refresh with at least 64 samples and 8 frozen kernels of positive "
             "density.  Values of 5 to 20 are typical.");
    keys.add("compulsory", "MUXCLAMP", "500.0",
             "Bound on each component of a lambda-side force sample, in energy/CV units.  The samples of the CZAR "
             "estimator are not bounded.  A warning is printed when more than 1% of the sample components have been "
             "bounded.  The bound must lie well above the thermal spread of the spring force, sqrt(KAPPA*kT).");
    keys.add("compulsory", "MAXFORCE", "500.0",
             "Bound on each component of the biasing force on lambda (mean force and exploration), in energy/CV "
             "units.  A warning is printed when it acts on more than 1% of the components.  The samples are not "
             "affected.");
    keys.add("compulsory", "SIGMA_MAX_FACTOR", "4.0",
             "Cap on the kernel widths, in units of the base width.  On a periodic CV they are also capped as "
             "NSIGMACUT says.");
    keys.add("compulsory", "REFRESH_STRIDE", "500",
             "Steps between refreshes of the frozen field from which the biasing force is read.  It sets how fast the "
             "bias follows the estimate.  No biasing force is applied before the first refresh.");
    keys.add("compulsory", "Z0_SAMPLE_CAP", "256",
             "Number of frozen kernel centers over which the median Z0 is taken, 0 for all, else at least 8.");
    keys.add("optional", "LAMBDA_MIN",
             "Lower reflecting bounds of lambda, one entry per argument, required for non-periodic CVs (periodic "
             "entries are ignored).  They also bound the domain of the CZAR files.");
    keys.add("optional", "LAMBDA_MAX",
             "Upper reflecting bounds of lambda, one entry per argument, required for non-periodic CVs (periodic "
             "entries are ignored).  They also bound the domain of the CZAR files.");
    keys.addFlag("NONLIST", false, "Disable the neighbor lists, which give the same results faster (for debugging).");
    keys.add("optional", "NLIST_PARAMETERS",
             "Cutoff and skin factors of the neighbor lists (defaults 3 and 1/2).  They change the speed only.");
    keys.add("optional", "KERNELSTRIDE",
             "Steps between dumps of the lambda kernels.  The files are {label}.kernels_{step}.dat.");
    keys.add("optional", "CZARSTRIDE",
             "Steps between CZAR kernel files, from which czar_integrate computes the free energy.  The files are "
             "{label}.czar_kernels_{step}.dat; one is also written at the end of the run.");
    keys.add("optional", "STATESTRIDE",
             "Steps between writes of the restart state (default CZARSTRIDE, else 10*REFRESH_STRIDE).  The state, "
             "{label}.state.dat, is also written at engine checkpoints, kept as {label}.state.cpt.dat (the one before "
             "as {label}.state.cpt_prev.dat), and at the end of the run; on RESTART the loaded state is kept as "
             "bck.last.{label}.state.dat.");
    keys.addFlag("RESTART_ALLOW_FRESH", false, "With RESTART and no state file, start afresh instead of stopping.");
    keys.add("optional", "KERNELINFOSTRIDE",
             "Steps between lines of the kernel diagnostics (default REFRESH_STRIDE).  The file is "
             "{label}.kernelinfo.dat.");
    keys.addFlag("NOZEROMEAN", false,
                 "Do not subtract from the mean-force estimate its mean around each periodic CV (the zero-mean "
                 "gauge).");
    keys.addFlag("ZEROMEAN", false,
                 "Subtract from the mean-force estimate its mean around each periodic CV also with more than two CVs.");
    keys.addFlag("NOKERNELINFO", false, "Do not write the kernel diagnostics.");
    keys.addFlag("WALKERS_MPI", false,
                 "Share the samples between the replicas of a multi-replica run, as multiple walkers (requires SIGMA).");

    // Output components (fk.bias itself is the spring energy).
    FK_ADD_COMPONENT(keys, "force2", "squared norm of the biasing force on lambda, after MAXFORCE");
    // PLUMED reserves "_" as a suffix marker in component names, hence "Vex".
    FK_ADD_COMPONENT(keys, "Vex", "exploration potential kT(gamma-1)ln(1+Z/Z0) of lambda, not included in bias");
    FK_ADD_COMPONENT(keys, "_fict", "the fictitious coordinate lambda of each CV after this step, on which walls on lambda act.");
    FK_ADD_COMPONENT(keys, "_springforce", "the spring force kappa(z-lambda) on lambda of each CV, from the z and lambda of bias.");
  }

  explicit ForceKernelABF(const ActionOptions& ao)
    : PLUMED_BIAS_INIT(ao),
      dim_(0),
      kT_(0.0),
      firstStep_(true),
      adaptiveSigma_(false), adaptiveSigmaStride_(0), adaptiveCounter_(0),
      // Seeded from SEED below; the host MD seed does not reach this stream.
      rng_(123456789u),
      pace_(5), thresh_(1.0), nsigmaCut_(4.0),
      biasFactor_(1.0), Z0_density_(1.0),
      muxClamp_(500), maxForce_(500),
      // Pre-parse value only: parse() sets fixedSigma_ (Silverman shrinkage
      // sigma_merge = sigma0 * (neff (d+2)/4)^(-1/(d+4)) is on unless NO_SILVERMAN).
      fixedSigma_(true),
      nKernels_(0), totalN_(0), sumNk2_(0.0),
      nZKernels_(0), zTotalN_(0.0), zSumNk2_(0.0),
      nextKernelId_(1), nextZKernelId_(1),
      nlist_(true), nlistCutFactor_(3.0), nlistSkinFactor_(0.5),
      nlistUpdate_(true),
      znlistUpdate_(true),
      gridPace_(500),
      kernelStride_(0),
      czarStride_(0),
      stateStride_(0),
      restartAllowFresh_(false),
      postRestartLogPending_(false),
      kernelInfoStride_(0),
      kernelInfoFileOpen_(false),
      sigDirty_(true), zSigDirty_(true),
      baoabReady_(false) {

    dim_ = getNumberOfArguments();
    if (dim_ < 1 || dim_ > MAX_DIM)
      error("FKERNELABF supports 1 to " + std::to_string(MAX_DIM) +
            " CVs; cell-list acceleration is used for 1-3 CVs.");

    // STRIDE (a hidden Bias keyword) must be 1: the lambda dynamics and every cadence run
    // at the MD timestep.
    if (getStride() != 1)
      error("FKERNELABF requires STRIDE=1 (got STRIDE=" +
            std::to_string(getStride()) + "): the extended-Lagrangian lambda dynamics "
            "and deposition/refresh cadences are integrated at the MD timestep and "
            "are not stride-aware.  Remove STRIDE or set STRIDE=1.");

    cachedSig_.resize(dim_, 0.0);
    cachedZSig_.resize(dim_, 0.0);
    work_cv_.resize(dim_);
    work_springF_.resize(dim_);
    work_s_.resize(dim_);
    work_f_.resize(dim_);
    work_z_.resize(dim_);
    work_gf_.resize(dim_);
    work_gf2_.resize(dim_);
    sampleSnap_s_.resize(dim_);
    sampleSnap_z_.resize(dim_);
    sampleSnap_f_.resize(dim_);

    // TEMP=-1 (default): kbT from the host MD engine; an explicit TEMP overrides it.
    double temp = -1.0;
    parse("TEMP", temp);
    const double kB = getKBoltzmann();
    if (temp == -1.0) {
      kT_ = engineKbT();
      if (kT_ <= 0.0)
        error("TEMP=-1 (auto) but host MD engine did not provide kbT.  "
              "Set TEMP=<temperature in K> explicitly in plumed.dat.");
      temp = kT_ / kB;     // back-compute for the log line
      log.printf("  [FKERNELABF] TEMP auto from host MD: kT=%.4f -> T=%.2f K.\n",
                 kT_, temp);
    } else if (!(temp > 0.0)) {
      error("TEMP must be > 0 (or -1 for auto from host MD engine).");
    } else {
      kT_ = kB * temp;
      // Warn if it disagrees with the host kbT.
      double host_kT = engineKbT();
      if (host_kT > 0.0 && std::abs(host_kT - kT_) / kT_ > 1e-3) {
        log.printf("  [FKERNELABF] WARNING: plumed.dat TEMP=%.2f K (kT=%.4f) "
                   "disagrees with host MD kbT=%.4f (T=%.2f K).  Using "
                   "plumed.dat value; verify this is intentional.\n",
                   temp, kT_, host_kT, host_kT / kB);
      }
    }
    if (!(kT_ > 0.0) || !std::isfinite(kT_)) {
      error("TEMP must be a finite number > 0 (or -1 for the MD engine's).");
    }

    // A restart replaces the generator state with the saved one.
    unsigned seed = 123456789u;
    parse("SEED", seed);
    seed_ = seed;
    rng_.seed(seed);
    log.printf("  [FKERNELABF] lambda thermostat SEED=%u%s\n", seed,
               getRestart() ? " (a loaded state replaces it with its saved stream)" : "");

    kappa_ = parsePerCV("KAPPA", false, true);
    const std::vector<double> tau = parsePerCV("TAU", false, true);
    friction_ = parsePerCV("FRICTION", true, true);
    mass_.resize(dim_);
    for (unsigned i = 0; i < dim_; ++i) {
      mass_[i] = kappa_[i] * sq(tau[i]) / (4.0*sq(PLMD::pi));
      if (!(mass_[i] > 0.0) || !std::isfinite(mass_[i])) {
        error("KAPPA and TAU give a mass that is not a finite number > 0.");
      }
    }

    s_fict_.assign(dim_, 0.0);
    kickPending_.assign(dim_, 0);
    v_fict_.assign(dim_, 0.0);

    bool no_silverman = false;
    parseFlag("NO_SILVERMAN", no_silverman);
    fixedSigma_ = no_silverman;
    pace_ = parseCount("PACE", pace_);
    if (pace_ == 0) {
      error("PACE must be >= 1.");
    }
    thresh_ = parseFinite("THRESH", thresh_, 0.0, true);
    nsigmaCut_ = parseFinite("NSIGMACUT", nsigmaCut_, 0.0, true);
    valAtCutoff_ = std::exp(-0.5 * nsigmaCut_ * nsigmaCut_);

    sigma0_ = parsePerCV("SIGMA", false);
    adaptiveSigma_ = sigma0_.empty();
    if (adaptiveSigma_) {
      sigma0_.assign(dim_, 1.0);  // placeholder; overwritten after warmup
    } else {
      sigma0_anchor_ = sigma0_;  // set before readState(), which reads the anchor
    }
    adaptiveSigmaStride_ = parseCount("ADAPTIVE_SIGMA_STRIDE", 0);
    if (adaptiveSigma_ && adaptiveSigmaStride_ == 0) {
      adaptiveSigmaStride_ = 500;
    }
    if (!adaptiveSigma_ && adaptiveSigmaStride_ > 0) {
      warning("ADAPTIVE_SIGMA_STRIDE ignored because SIGMA was provided explicitly.");
    }

    sigmaMin_ = parsePerCV("SIGMA_MIN", false);
    sigmaMinSet_ = !sigmaMin_.empty();
    if (!sigmaMinSet_) {
      sigmaMin_.assign(dim_, 0.0);
    }
    if (!sigmaMinSet_ && !fixedSigma_ && dim_ >= 3)
      log.printf("  [FKERNELABF] WARNING: no SIGMA_MIN with %u CVs: the kernel widths keep shrinking, so the kernel "
                 "pools keep growing and the run slows down; set SIGMA_MIN.\n", dim_);
    // finalizeStaticBounds() sets the other bounds at the warmup end or end of init.

    biasFactor_ = parseFinite("BIASFACTOR", biasFactor_, 1.0, false);
    muxClamp_ = parseFinite("MUXCLAMP", muxClamp_, 0.0, true);
    maxForce_ = parseFinite("MAXFORCE", maxForce_, 0.0, true);
    sigmaMaxFactor_ = parseFinite("SIGMA_MAX_FACTOR", sigmaMaxFactor_, 1.0, false);

    gridPace_ = parseCount("REFRESH_STRIDE", gridPace_);
    z0SampleCap_ = parseCount("Z0_SAMPLE_CAP", 256);
    if (z0SampleCap_ > 0 && z0SampleCap_ < Z0_MIN_CENTERS_)
      error("Z0_SAMPLE_CAP=" + std::to_string(z0SampleCap_) + " is below the " +
            std::to_string(Z0_MIN_CENTERS_) + " center densities Z0 needs, so the "
            "exploration force could never start.  Use 0 (all centers) or at least " +
            std::to_string(Z0_MIN_CENTERS_) + ".");
    if (gridPace_ == 0)
      error("REFRESH_STRIDE must be >= 1 (0 disables Z0/sigma refresh and "
            "eval-nlist rebuild, leaving state stale).");

    bool noNlist = false;
    // The gauge is on by default for one or two arguments; NOZEROMEAN / ZEROMEAN override.
    bool noZeroMean = false;
    parseFlag("NOZEROMEAN", noZeroMean);
    bool forceZeroMean = false;
    parseFlag("ZEROMEAN", forceZeroMean);
    if (noZeroMean && forceZeroMean) {
      error("NOZEROMEAN and ZEROMEAN cannot both be given.");
    }
    zeroMeanPeriodic_ = forceZeroMean || (!noZeroMean && dim_ <= 2);
    gaugeShift_.assign(dim_, 0.0);
    gaugeMin_.assign(dim_, 0.0);
    gaugeMax_.assign(dim_, 0.0);
    gaugeRms_.assign(dim_, 0.0);
    gaugeN_.assign(dim_, 1);
    sliceGauge_.assign(dim_, {});
    sliceOk_.assign(dim_, {});
    parseFlag("NONLIST", noNlist);
    nlist_ = !noNlist;
    std::vector<double> nlistParam;
    parseVector("NLIST_PARAMETERS", nlistParam);
    if (nlistParam.size() >= 2) {
      nlistCutFactor_ = nlistParam[0];
      nlistSkinFactor_ = nlistParam[1];
    } else if (nlistParam.size() == 1) {
      error("NLIST_PARAMETERS requires two values: cutoff_factor, skin_factor");
    }
    // As in OPES: the broadphase must contain the NW cutoff and the skin obey the OPES
    // bound; also, the merge broadphase must cover the survivor of a merge (2*THRESH).
    if (!std::isfinite(nlistCutFactor_) || !std::isfinite(nlistSkinFactor_)) {
      error("NLIST_PARAMETERS must be finite numbers.");
    }
    if (nlistCutFactor_ <= 1.0)
      error("NLIST_PARAMETERS cutoff_factor must be > 1 (got "
            + std::to_string(nlistCutFactor_) + "; broadphase must be a "
            "superset of the NW eval cutoff = NSIGMACUT^2).");
    // Bounded so the cell stencil, (2*ceil(sqrt(cutFactor))+1)^3, stays small.
    if (nlistCutFactor_ > 1024.0)
      error("NLIST_PARAMETERS cutoff_factor (" + std::to_string(nlistCutFactor_) +
            ") is implausibly large (>1024); the derived cell reach would overflow. "
            "Use a value near 2-9 (a skin superset of the NW cutoff).");
    if (nlistSkinFactor_ < 0.0)
      error("NLIST_PARAMETERS skin_factor must be >= 0 (got "
            + std::to_string(nlistSkinFactor_) + ").");
    {
      const double skin_max = 1.16 - 1.0 / std::sqrt(nlistCutFactor_);
      if (nlistSkinFactor_ > skin_max)
        error("NLIST_PARAMETERS skin_factor (" + std::to_string(nlistSkinFactor_) +
              ") exceeds OPES-style safety bound 1.16 - 1/sqrt(cutoff_factor) = "
              + std::to_string(skin_max) + "; lower skin_factor or raise cutoff_factor.");
    }
    {
      const double merge_req = 4.0 * sq(thresh_) / sq(nsigmaCut_);
      if (nlistCutFactor_ < merge_req)
        error("NLIST_PARAMETERS cutoff_factor (" + std::to_string(nlistCutFactor_) +
              ") < 4*(THRESH/NSIGMACUT)^2 = " + std::to_string(merge_req) +
              "; merge nlist could miss valid mergeable kernels for the "
              "post-merge survivor center (which drifts up to THRESH*sigma from "
              "s_in).  Raise cutoff_factor or lower THRESH.");
    }
    nlistBroadphaseCutoff2_ = nlistCutFactor_ * sq(nsigmaCut_);
    // Rebuild margins: broadphase radius minus the reach of a relevant kernel (NSIGMACUT
    // for the frozen list, 2*THRESH for the merge lists); 0 rebuilds at every step.
    {
      const double broadR = std::sqrt(nlistCutFactor_) * nsigmaCut_;
      const double fm = broadR - nsigmaCut_;
      const double mm = broadR - 2.0 * thresh_;
      frozenNlistMargin2_ = (fm > 0.0) ? fm * fm : 0.0;
      mergeNlistMargin2_  = (mm > 0.0) ? mm * mm : 0.0;
    }

    czarStride_ = parseCount("CZARSTRIDE", 0);

    // Domain: getDomain() asserts isPeriodic, so guard first.
    periodic_.assign(dim_, false);
    domMin_.assign(dim_, 0);
    domMax_.assign(dim_, 0);
    domLen_.assign(dim_, 0);
    for (unsigned i = 0; i < dim_; ++i) {
      if (getPntrToArgument(i)->isPeriodic()) {
        double mn, mx;
        getPntrToArgument(i)->getDomain(mn, mx);
        domMin_[i] = mn;
        domMax_[i] = mx;
        domLen_[i] = mx - mn;
        periodic_[i] = (domLen_[i] > 0);
      }
    }
    // A SIGMA_MIN above the periodic width limit can never fit: reject it now, not at
    // the end of the warmup.
    if (adaptiveSigma_) {
      for (unsigned i = 0; i < dim_; ++i)
        if (periodic_[i] && sigmaMin_[i] > periodicWidthCap(i))
          error("SIGMA_MIN[" + std::to_string(i) + "]=" + std::to_string(sigmaMin_[i]) +
                " exceeds the periodic width limit min(domLen/6, domLen/(2*NSIGMACUT))=" +
                std::to_string(periodicWidthCap(i)) + "; lower SIGMA_MIN (or NSIGMACUT), or "
                "use a non-periodic CV.");
    }

    std::vector<double> userMin, userMax;
    parseVector("LAMBDA_MIN", userMin);
    parseVector("LAMBDA_MAX", userMax);
    gridMin_.resize(dim_);
    gridMax_.resize(dim_);
    for (unsigned i = 0; i < dim_; ++i) {
      if (periodic_[i]) {
        gridMin_[i] = domMin_[i];
        gridMax_[i] = domMax_[i];
      } else {
        if (userMin.empty() || userMax.empty())
          error("LAMBDA_MIN and LAMBDA_MAX are required for non-periodic CV '"
                + getPntrToArgument(i)->getName() + "'.");
        if (userMin.size() != dim_ || userMax.size() != dim_) {
          error("LAMBDA_MIN and LAMBDA_MAX must have one value per CV dimension.");
        }
        gridMin_[i] = userMin[i];
        gridMax_[i] = userMax[i];
        // Parsed after the finiteness checks above; LAMBDA_MAX=1/0 would put inf in the CZAR files.
        if (!std::isfinite(gridMin_[i]) || !std::isfinite(gridMax_[i])) {
          error("LAMBDA_MIN and LAMBDA_MAX must be finite numbers (dim " + std::to_string(i) + ").");
        }
        if (gridMax_[i] <= gridMin_[i]) {
          error("LAMBDA_MAX must be > LAMBDA_MIN for dim " + std::to_string(i));
        }
        domMin_[i] = userMin[i];
        domMax_[i] = userMax[i];
        domLen_[i] = userMax[i] - userMin[i];
      }
    }

    // File names derive from the label.  The raw files carry the replica suffix as
    // PLUMED's own files do, so replicas never share one.
    std::string lbl = getLabel();

    kernelFile_ = "";
    kernelStride_ = parseCount("KERNELSTRIDE", 0);
    if (kernelStride_ > 0) {
      kernelFile_ = lbl + ".kernels.dat";
    }

    kernelInfoFile_ = lbl + ".kernelinfo.dat";
    kernelInfoStride_ = parseCount("KERNELINFOSTRIDE", 0);
    bool noKernelInfo = false;
    parseFlag("NOKERNELINFO", noKernelInfo);
    if (noKernelInfo) {
      kernelInfoStride_ = 0;
      kernelInfoFile_.clear();   // suppresses file open + writes
    } else if (kernelInfoStride_ == 0) {
      kernelInfoStride_ = gridPace_;
    }

    suffix_ = plumed.getSuffix();
    czarFile_ = lbl + ".czar_kernels.dat";  // base; stamped (and suffixed) on each write
    stateBase_ = lbl + ".state.dat";        // overwritten at STATESTRIDE interval
    stateFile_ = withSuffix(stateBase_);
    stateCptBase_[0] = lbl + ".state.cpt.dat";       // the state at the last checkpoint
    stateCptBase_[1] = lbl + ".state.cpt_prev.dat";  // and at the one before
    for (unsigned j = 0; j < 2; ++j) {
      stateCptFile_[j] = withSuffix(stateCptBase_[j]);
    }
    writer_ = (comm.Get_rank() == 0);
    multiRank_ = (comm.Get_size() > 1);

    stateStride_ = parseCount("STATESTRIDE", 0);
    if (stateStride_ == 0) {
      stateStride_ = (czarStride_ > 0) ? czarStride_
                     : (unsigned)std::min<unsigned long long>(10ULL * gridPace_,
                         std::numeric_limits<unsigned>::max());
    }
    parseFlag("RESTART_ALLOW_FRESH", restartAllowFresh_);

    nlistCenter_.assign(dim_, 0.0);
    znlistCenter_.assign(dim_, 0.0);

    addComponent("force2");
    componentIsNotPeriodic("force2");
    addComponent("Vex");
    componentIsNotPeriodic("Vex");

    fictNames_.resize(dim_);
    fictExtForce_.assign(dim_, 0.0);
    for (unsigned i = 0; i < dim_; ++i) {
      fictNames_[i] = getPntrToArgument(i)->getName() + "_fict";
      addComponentWithDerivatives(fictNames_[i]);
      // The CV's periodicity, so walls or biases on fk.*_fict handle the seam.
      if (getPntrToArgument(i)->isPeriodic()) {
        std::string a, b;
        getPntrToArgument(i)->getDomain(a, b);
        componentIsPeriodic(fictNames_[i], a, b);
      } else {
        componentIsNotPeriodic(fictNames_[i]);
      }
    }
    for (unsigned i = 0; i < dim_; ++i) {
      const std::string name = getPntrToArgument(i)->getName() + "_springforce";
      addComponent(name);
      componentIsNotPeriodic(name);
      valueSpringForce_.push_back(getPntrToComponent(name));
    }

    valueVex_ = getPntrToComponent("Vex");
    valueForce2_ = getPntrToComponent("force2");
    for (unsigned i = 0; i < dim_; ++i) {
      valueFict_.push_back(getPntrToComponent(fictNames_[i]));
    }

    auto perCV = [this](const char* name, const std::vector<double>& v, int digits) {
      std::string t = std::string(" ") + name + "=";
      char b[64];
      for (unsigned i = 0; i < dim_; ++i) {
        std::snprintf(b, sizeof(b), "%s%.*f", i ? "," : "", digits, v[i]);
        t += b;
      }
      log.printf("%s", t.c_str());
    };
    log.printf("  [FKERNELABF] CVs:");
    for (unsigned i = 0; i < dim_; ++i)
      log.printf(" %s (%s, [%.4f, %.4f])", getPntrToArgument(i)->getName().c_str(),
                 periodic_[i] ? "periodic" : "lambda reflected at", gridMin_[i], gridMax_[i]);
    log.printf("\n  [FKERNELABF]");
    perCV("KAPPA", kappa_, 1);
    perCV("mass", mass_, 6);
    perCV("FRICTION", friction_, 2);
    log.printf("  kT=%.4f (%.1f K)\n  [FKERNELABF]", kT_, temp);
    if (adaptiveSigma_) {
      log.printf(" SIGMA from the first %u steps (no bias until then)", adaptiveSigmaStride_);
    } else {
      perCV("SIGMA", sigma0_, 4);
    }
    if (sigmaMinSet_) {
      perCV("SIGMA_MIN", sigmaMin_, 4);
    }
    log.printf("%s\n", fixedSigma_ ? "  NO_SILVERMAN" : "");
    log.printf("  [FKERNELABF] PACE=%u THRESH=%.2f NSIGMACUT=%.1f REFRESH_STRIDE=%u MUXCLAMP=%.0f MAXFORCE=%.0f\n",
               pace_, thresh_, nsigmaCut_, gridPace_, muxClamp_, maxForce_);
    if (biasFactor_ > 1.0)
      log.printf("  [FKERNELABF] BIASFACTOR=%.2f: exploration force with c=kT(gamma-1)=%.4f, Z0 from %s frozen centers\n",
                 biasFactor_, kT_ * (biasFactor_ - 1.0), z0SampleCap_ ? ("at most " + std::to_string(z0SampleCap_)).c_str() : "all");
    else {
      log.printf("  [FKERNELABF] BIASFACTOR=1: no exploration force\n");
    }
    if (anyPeriodicAxis())
      log.printf("  [FKERNELABF] zero-mean gauge on the periodic CVs: %s\n",
                 zeroMeanPeriodic_ ? "on" : (noZeroMean ? "off (NOZEROMEAN)" : "off (default above two CVs; ZEROMEAN turns it on)"));
    auto every = [](unsigned n) {
      return n ? "every " + std::to_string(n) + " steps" : std::string("off");
    };
    log.printf("  [FKERNELABF] CZAR kernels %s, lambda kernels %s, state %s every %u steps, kernel info %s\n",
               every(czarStride_).c_str(), every(kernelStride_).c_str(), stateFile_.c_str(), stateStride_,
               every(kernelInfoFile_.empty() ? 0 : kernelInfoStride_).c_str());
    if (nlist_) {
      log.printf("  [FKERNELABF] neighbor list: cutoff_factor=%.1f skin_factor=%.2f\n", nlistCutFactor_, nlistSkinFactor_);
    } else {
      log.printf("  [FKERNELABF] neighbor list: off (NONLIST)\n");
    }
    bool walkersMpi = false;
    parseFlag("WALKERS_MPI", walkersMpi);
    if (walkersMpi) {
      setupWalkers();
    }
    log.printf("  Bibliography: ");
    log << plumed.cite("C. Kang, R. Verma, A. Sonpal, A. Shoji, C. Chipot and J. Pfaendtner, "
                       "J. Chem. Theory Comput. 22, 7313 (2026)");
    log.printf("\n");
    // The bias moves with lambda and its work is not computed: an MD code that asks for the work is warned.
    plumed.workNotComputedBy(*this);

    checkRead();

    bool stateLoaded = false;
    // A restart from a PLUMED checkpoint takes the state from it, in readCheckpoint().
    const bool fromCheckpoint = getRestart() && plumed.checkpointing.isRestartingFromCheckpoint();
    if (fromCheckpoint)
      log.printf("  [FKERNELABF] RESTART: the state comes from the PLUMED checkpoint; '%s' is not read.\n",
                 stateFile_.c_str());
    if (getRestart() && !fromCheckpoint) {
      stateLoaded = readState(stateBase_);
      // The checkpoint states, if from another step; calculate() decides whether to use
      // one.  Sent as step + 1 (0 for none) in two 32-bit words: Communicator has no signed
      // 64-bit type, and not every MPI has the unsigned one.
      for (unsigned j = 0; j < 2 && stateLoaded; ++j) {
        unsigned long long cptStep1 = 0;
        if (writer_) {
          const long long s = stateFileStep(stateCptFile_[j]);
          if (s >= 0) {
            cptStep1 = (unsigned long long)s + 1;
          }
        }
        if (multiRank_) {
          std::vector<unsigned> w{unsigned(cptStep1 & 0xffffffffULL), unsigned(cptStep1 >> 32)};
          comm.Bcast(w, 0);
          cptStep1 = (unsigned long long)w[0] | ((unsigned long long)w[1] << 32);
        }
        const long long cptStep = (long long)cptStep1 - 1;
        if (cptStep >= 0 && cptStep != restartFileStep_) {
          cptAltStep_[j] = cptStep;
        }
        // If the newest checkpoint state is already that of the loaded step, a run that ends on it keeps both.
        if (cptStep >= 0 && cptStep == restartFileStep_ && j == 0) {
          cptLinkedStep_ = lastStep_;
        }
      }
    }
    // A run without a state (fresh, or RESTART_ALLOW_FRESH) first moves the raw files of an earlier run with this
    // label aside.
    if (!stateLoaded && !fromCheckpoint) {
      backupOldOutputs(lbl);
    }

    // Kernel-info file.  On RESTART it is appended to.
    if (!kernelInfoFile_.empty() && kernelInfoStride_ > 0) {
      kernelInfoOFile_.link(*this);
      kernelInfoOFile_.open(kernelInfoFile_);
      kernelInfoFileOpen_ = true;
    }

    // Fresh explicit-SIGMA run (or RESTART_ALLOW_FRESH without a state file).
    if (!adaptiveSigma_ && !stateLoaded) {
      sigma0_anchor_ = sigma0_;
      finalizeStaticBounds();
      snapshotSigmaMerge();
    }
  }

  // lambda moves and samples are deposited in calculate() at every step, but update() reads
  // the force of walls on lambda, and PLUMED skips it inside a false UPDATE_IF block.  This
  // runs on every step, after the enclosing UPDATE_IF has set the flag that decides.
  void beforeUpdate() override {
    if (!plumed.updateFlagsTop())
      error("FKERNELABF cannot be inside an UPDATE_IF ... END block: it moves lambda and deposits "
            "samples at every step, and the update that UPDATE_IF skips reads the force of walls "
            "on lambda.  Move the FKERNELABF line before the UPDATE_IF line or after its END.");
  }

  // External force on lambda (e.g. walls on fk.*_fict), read after apply() and used
  // in the next step's kicks.
  void update() override {
    for (unsigned i = 0; i < dim_; ++i) {
      fictExtForce_[i] = valueFict_[i]->getForce();
    }

    // A replayed step leaves the state as the restart file holds it.
    if (replayStep_) {
      return;
    }

    // STATESTRIDE writes come here, after the external force is read, so all saved
    // quantities share one end-of-step phase.  Step 0 is skipped.
    if (stateStride_ > 0 && getStep() > 0 && getStep() % stateStride_ == 0
        && stateWrittenStep_ != lastStep_) {
      writeState();
    }
    stepOpen_ = false;
  }

  // End of run: the state of the last processed step and, if samples were deposited
  // since the last snapshot, a CZAR snapshot.  GROMACS 2025 does not call
  // runFinalJobs(), so the destructor does it too.  Nothing is written during exception
  // unwinding, or when the last step stopped between calculate() and update().
  void runFinalJobs() override {
    writeFinalState();
  }
  ~ForceKernelABF() override {
    if (std::uncaught_exceptions() > 0) {
      return;
    }
    // Nothing can be written or broadcast after MPI_Finalize; PLUMED's own end-of-run write checks the same.
    if (Communicator::initialized() && Communicator::finalized()) {
      return;
    }
    try {
      writeFinalState();
    } catch (...) {}
  }
  // The CHECKPOINT action stores the text of the state file in PLUMED's checkpoint (empty before the
  // first step) and, in a restart from one, gives it back before the first step.
  bool hasCheckpointState() const override {
    return true;
  }
  void writeCheckpoint(CheckpointWriter& w) override {
    std::string text;
    if (!firstStep_) {
      adoptCheckpointState();   // PLUMED writes the checkpoint of a step before calculate()
      refreshAllSigmas();   // on every rank, as in writeState()
      if (writer_)
        serializeState([&text](const std::string& s) {
        text += s;
        return true;
      });
    }
    w.write("state", text);
    writeComponentValues(w);
  }
  void readCheckpoint(CheckpointReader& r) override {
    const std::string text = r.get<std::string>("state");
    readComponentValues(r);
    if (text.empty()) {
      return;
    }
    readState(std::string(), &text);
    stateWrittenStep_ = -1;   // the state file on disk is not this state
  }
  bool finalCzarPending() const {
    return !czarFile_.empty() && nZKernels_ > 0 && zTotalN_ > czarWrittenN_;
  }
  void writeFinalState() {
    if (lastStep_ < 0) {
      return;
    }
    if (postRestartLogPending_) {
      return;  // no step since the state was loaded: the files stay as they are
    }
    const bool needState = (stateWrittenStep_ != lastStep_);
    const bool needCzar  = finalCzarPending();
    const bool needCpt   = (cptLinkedStep_ != lastStep_);   // false after a checkpoint at the last step
    if (!needState && !needCzar && !needCpt) {
      return;
    }
    if (stepOpen_) {
      if (!openStepLogged_)
        log.printf("  [FKERNELABF] NOTE: the update of step %lld did not run, so no end-of-run "
                   "state or CZAR snapshot is written; %s keeps the state of step %lld.\n",
                   lastStep_, stateFile_.c_str(), stateWrittenStep_);
      openStepLogged_ = true;
      return;
    }
    if (needState) {
      writeState(needCpt ? lastStep_ : -1);
    } else if (needCpt) {
      keepCheckpointState(lastStep_);
    }
    if (needCzar) {
      writeCZARFile(lastStep_);
    }
  }

  // After a crash the state file is usually ahead of the engine's checkpoint; the state
  // kept at that checkpoint continues the run exactly, so it is loaded instead.  Acts on
  // the first step after a restart only.
  void adoptCheckpointState() {
    for (unsigned j = 0; j < 2 && postRestartLogPending_ && restartFileStep_ > (long long)getStep(); ++j) {
      const long long s = cptAltStep_[j];
      if (s < 0 || ((long long)getStep() != s && (long long)getStep() != s + 1)) {
        continue;
      }
      log.printf("  [FKERNELABF]  RESTART: the state file is from step %lld, after the MD's "
                 "resume step %lld; the state saved at the checkpoint of step %lld matches "
                 "it and is loaded instead.\n", restartFileStep_, (long long)getStep(), s);
      readState(stateCptBase_[j]);
      stateWrittenStep_ = -1;   // the state file on disk still holds the later state
      // The newer checkpoint state is of steps the MD did not keep.
      if (j == 1) {
        if (multiRank_) {
          comm.Barrier();  // every rank has read the file before the writer renames it
        }
        int err = 0;
        if (writer_ && replaceFile(stateCptFile_[1], stateCptFile_[0]) != 0) {
          err = errno;
        }
        if (multiRank_) {
          comm.Bcast(err, 0);
        }
        if (err) {
          error("Cannot restore the previous checkpoint: " + std::string(std::strerror(err)));
        }
      }
    }
  }

  // Replay of step lastStep_, computed again after a restart: the same spring force and
  // outputs, and nothing else changes.
  void replayLastStep() {
    replayStep_ = true;
    const bool warmup = adaptiveSigma_ && adaptiveCounter_ < adaptiveSigmaStride_;
    double V_spring = 0.0;
    for (unsigned i = 0; i < dim_; ++i) {
      if (warmup) {
        setOutputForce(i, 0.0);  // the warmup step applied none
        valueSpringForce_[i]->set(0.0);
        continue;
      }
      const double d = periodicDelta(i, lastLambda_[i], work_cv_[i]);
      setOutputForce(i, -kappa_[i] * d);
      valueSpringForce_[i]->set(kappa_[i] * d);
      V_spring += 0.5 * kappa_[i] * d * d;
    }
    setBias(V_spring);
    valueVex_->set(lastVex_);
    valueForce2_->set(lastForce2_);
    for (unsigned i = 0; i < dim_; ++i) {
      valueFict_[i]->set(s_fict_[i]);
    }
  }

  void calculate() override {
    double dt = getTimeStep();
    for (unsigned i = 0; i < dim_; ++i) {
      work_cv_[i] = getArgument(i);
    }

    // Checkpoint write, before this step changes anything, so the state is that after
    // the last processed step.  GROMACS raises the flag on its main rank only and the
    // write is collective, so the flag is summed over ranks.
    bool cptNow = getCPT();
    if (multiRank_) {
      int anyCpt = cptNow ? 1 : 0;
      comm.Sum(anyCpt);
      cptNow = (anyCpt != 0);
    }
    if (cptNow && lastStep_ >= 0 && (long long)getStep() > lastStep_) {
      if (stateWrittenStep_ != lastStep_) {
        writeState(getStep());
      } else {
        keepCheckpointState(getStep());  // already written by STATESTRIDE
      }
    }

    // A non-finite CV stops the run: its samples would poison the unclamped CZAR means.
    for (unsigned i = 0; i < dim_; ++i)
      if (!std::isfinite(work_cv_[i]))
        error("the argument " + getPntrToArgument(i)->getName() + " is not finite at step " +
              std::to_string((long long)getStep()) + ".");

    // The step never decreases within a run, except with GROMACS's built-in interface
    // and shells or flexible constraints (step 1 at every relaxation iteration).
    if (lastStep_ >= 0 && !postRestartLogPending_ && (long long)getStep() < lastStep_)
      error("the MD step went back from " + std::to_string(lastStep_) + " to " +
            std::to_string((long long)getStep()) + " within the run.  FKERNELABF needs one "
            "call per MD step; GROMACS's built-in PLUMED interface calls PLUMED at step 1 for "
            "each shell or flexible-constraint relaxation iteration, which is not supported.");

    adoptCheckpointState();

    // The walkers start from the same kernels (checked once, at their first step).
    if (walkers_ > 1 && !walkersChecked_) {
      walkersChecked_ = true;
      checkWalkersAgree();
    }

    // The engine computes the last processed step again: replay it.
    bool replay = (lastStep_ >= 0 && (long long)getStep() == lastStep_
                   && lastLambda_.size() == dim_);

    // First step after a restart (z is only available in calculate()).
    if (postRestartLogPending_) {
      log.printf("  [FKERNELABF] First step after the restart, %lld: |z - lambda| =", (long long)getStep());
      for (unsigned i = 0; i < dim_; ++i) {
        log.printf("%s %.4e", i ? "," : "", std::abs(periodicDelta(i, s_fict_[i], work_cv_[i])));
      }
      log.printf("\n");
      // The restart is exact when the run resumes at the saved step (replayed) or the
      // next one.  A replay requires the MD to reproduce the saved z to REPLAY_Z_TOL
      // thermal widths (format 13+); older files fall back to the STALE_LAMBDA_TOL test.
      bool replayDropped = false, zMismatch = false;
      if (replay && lastZ_.size() == dim_) {
        for (unsigned i = 0; i < dim_; ++i) {
          const double sig_th = std::sqrt(kT_ / std::max(kappa_[i], 1e-30));
          if (!(std::abs(periodicDelta(i, lastZ_[i], work_cv_[i])) <= REPLAY_Z_TOL * sig_th)) {
            replay = false;
          }
        }
        replayDropped = !replay;
        zMismatch = replayDropped;
        if (replayDropped)
          log.printf("  [FKERNELABF]    WARNING: z from the MD differs from the z saved for "
                     "step %lld, so the MD checkpoint is not the configuration the state was "
                     "written with; the step is processed normally rather than replayed.\n",
                     lastStep_);
      } else if (replay) {
        for (unsigned i = 0; i < dim_; ++i) {
          const double sig_th = std::sqrt(kT_ / std::max(kappa_[i], 1e-30));
          if (std::abs(periodicDelta(i, lastLambda_[i], work_cv_[i]))
              > STALE_LAMBDA_TOL * sig_th) {
            replay = false;
          }
        }
        replayDropped = !replay;
        if (replayDropped)
          log.printf("  [FKERNELABF]    WARNING: the lambda saved for step %lld does not "
                     "match z from the MD; the step is processed normally rather than "
                     "replayed.\n", lastStep_);
      }
      // A state ahead of the resume step, or one whose z the MD does not reproduce, would
      // count samples twice, so it is refused.
      const bool stateAhead = restartFileStep_ >= 0 && (long long)getStep() < restartFileStep_;
      if (stateAhead || zMismatch) {
        std::string hint;
        for (unsigned j = 0; j < 2; ++j)
          if (cptAltStep_[j] >= 0)
            hint += "  (The checkpoint state " + stateCptFile_[j] + " is from step " +
                    std::to_string(cptAltStep_[j]) + " and does not match either.)";
        if (getStep() == 0)
          hint += "  The MD step count started again from 0: continue the engine's own run so that the count "
                  "carries on (GROMACS: gmx convert-tpr -extend with mdrun -cpi, or init-step in the mdp; plumed "
                  "driver: --initial-step).";
        if (stateAhead)
          error("RESTART: the FK state file was written at step " + std::to_string(restartFileStep_) +
                ", after the step the MD resumes from (" + std::to_string((long long)getStep()) +
                "), so it already holds the samples of steps " + std::to_string((long long)getStep()) +
                "-" + std::to_string(restartFileStep_) + " that this run would deposit again.  Resume from "
                "an MD checkpoint at or after step " + std::to_string(restartFileStep_) + ", or start the "
                "estimator afresh (no RESTART, or move the state file away)." + hint);
        else
          error("RESTART: the MD resumes at step " + std::to_string((long long)getStep()) + ", the FK "
                "state's last step, but its z does not reproduce the z saved for that step, so the MD "
                "checkpoint is not the configuration the state was written with.  Use the matching MD "
                "checkpoint, or start the estimator afresh (no RESTART, or move the state file away).");
      }
      // PLUMED trims the kernel-info file at the engine's restart step; the row of a replayed step
      // is the earlier run's and is kept.
      if (kernelInfoFileOpen_ && writer_ && plumed.checkpointing.trimsAtRestart() && !getNoTrim()) {
        plumed.checkpointing.trimAtRestart(kernelInfoOFile_.getPath(), replay);
      }
      if (replay) {
        log.printf("  [FKERNELABF]    Step %lld is the last step in the state file; it is "
                   "replayed with its saved lambda and integration resumes at the next "
                   "step.\n", lastStep_);
      } else if (restartFileStep_ >= 0 && (long long)getStep() == restartFileStep_) {
        if (replayDropped)
          log.printf("  [FKERNELABF]    WARNING: resuming at step %lld, which the state "
                     "file already contains; with the replay dropped, the step is "
                     "processed a second time.\n", restartFileStep_);
        else
          log.printf("  [FKERNELABF]    WARNING: resuming at step %lld, which the state "
                     "file already contains, but the file has no replay record (files "
                     "before format 12 have none); the step is processed a second "
                     "time.\n", restartFileStep_);
      } else if (restartFileStep_ >= 0 && (long long)getStep() != restartFileStep_ + 1) {
        log.printf("  [FKERNELABF]    WARNING: FK state step %lld does not match resume "
                   "step %lld; the state was written at a different time from the MD "
                   "checkpoint.  Align STATESTRIDE with the checkpoint interval, or rely "
                   "on the checkpoint and end-of-run writes, for bit-exact restart.\n",
                   restartFileStep_, (long long)getStep());
      }

      // Stale-lambda guard: MAXFORCE does not bound the spring kappa*(z-lambda).  With
      // format 13+ it acts only when state and MD are evidently from different times;
      // for older files whenever the step is not replayed.
      const bool alignedResume = replay ||
                                 (lastZ_.size() == dim_ && !replayDropped && restartFileStep_ >= 0 &&
                                  (long long)getStep() == restartFileStep_ + 1);
      if (!alignedResume) {
        bool anyReset = false;
        for (unsigned i = 0; i < dim_; ++i) {
          const double sig_th = std::sqrt(kT_ / std::max(kappa_[i], 1e-30));
          const double d      = std::abs(periodicDelta(i, s_fict_[i], work_cv_[i]));
          if (d <= STALE_LAMBDA_TOL * sig_th) {
            continue;
          }
          const double lam_old = s_fict_[i];
          s_fict_[i] = wrapToDomain(i, insideWalls(i, work_cv_[i]));
          v_fict_[i] = std::sqrt(kT_ / mass_[i]) * rng_.normal();
          kickPending_[i] = 0;   // a fresh velocity owes no deferred half-kick
          anyReset = true;
          log.printf("  [FKERNELABF]    STALE LAMBDA on CV %u: |z-lambda| = %.4g = %.1f "
                     "thermal sigma (tol %.1f).  Spring would have applied %.4g "
                     "energy/unit.  Reset lambda %.6f -> %.6f, velocity redrawn.\n",
                     i, d, d / sig_th, STALE_LAMBDA_TOL, kappa_[i] * d,
                     lam_old, s_fict_[i]);
        }
        if (anyReset) {
          eval_cache_valid_ = false;
          log.printf("  [FKERNELABF]    The accumulated kernel pool is UNAFFECTED - only "
                     "lambda was discarded, and it decorrelates in ~TAU.  To avoid this, "
                     "align STATESTRIDE with the MD checkpoint interval.\n");
        }
      }
      postRestartLogPending_ = false;
    }

    if (replay) {
      replayLastStep();
      return;
    }
    replayStep_ = false;
    stepOpen_ = true;   // cleared at the end of update()

    if (firstStep_) {
      for (unsigned i = 0; i < dim_; ++i) {
        s_fict_[i] = insideWalls(i, work_cv_[i]);
        v_fict_[i] = std::sqrt(kT_ / mass_[i]) * rng_.normal();
        kickPending_[i] = 0;
      }
      if (adaptiveSigma_) {
        av_cv_.assign(dim_, 0.0);
        av_M2_.assign(dim_, 0.0);
      }
      firstStep_ = false;
    }

    // Adaptive sigma: Welford mean and variance of z over the unbiased warmup only; the
    // base width is set once at its end (under bias it would measure travel, not width).
    bool warmupEnd = false;
    if (adaptiveSigma_ && adaptiveCounter_ < adaptiveSigmaStride_) {
      adaptiveCounter_++;
      const double tau = (double)adaptiveCounter_;
      for (unsigned i = 0; i < dim_; ++i) {
        const double diff = periodicDelta(i, av_cv_[i], work_cv_[i]);
        av_cv_[i] += diff / tau;
        av_M2_[i] += diff * periodicDelta(i, av_cv_[i], work_cv_[i]);
      }

      // Warmup: no spring, bias or deposition.
      if (adaptiveCounter_ < adaptiveSigmaStride_) {
        for (unsigned i = 0; i < dim_; ++i) {
          setOutputForce(i, 0.0);
        }
        setBias(0.0);
        valueVex_->set(0.0);
        valueForce2_->set(0.0);
        for (unsigned i = 0; i < dim_; ++i) {
          s_fict_[i] = insideWalls(i, work_cv_[i]);
          valueFict_[i]->set(s_fict_[i]);
          valueSpringForce_[i]->set(0.0);
        }
        lastLambda_.assign(s_fict_.begin(), s_fict_.begin() + dim_);
        lastZ_.assign(work_cv_.begin(), work_cv_.begin() + dim_);
        lastVex_ = 0.0;
        lastForce2_ = 0.0;
        lastStep_ = getStep();
        return;
      }

      // End of the warmup (once): fix sigma_init, set the bounds, and start lambda on z with a new
      // velocity, as at the first step of a run with SIGMA.  Nothing is deposited on this step.
      if (adaptiveCounter_ == adaptiveSigmaStride_) {
        warmupEnd = true;
        // A degenerate spread falls back to the thermal width sqrt(kT/kappa).
        for (unsigned i = 0; i < dim_; ++i) {
          const double floor_i = std::sqrt(kT_ / std::max(kappa_[i], 1e-30));
          double std_i = (adaptiveSigmaStride_ > 1)
                         ? std::sqrt(av_M2_[i] / (double)(adaptiveSigmaStride_ - 1))
                         : floor_i;
          if (std_i < 0.01 * floor_i) {
            log.printf("  [FKERNELABF] WARNING: adaptive sigma[%u]~=0 (%.2e); "
                       "using the thermal width sqrt(kT/kappa)=%.4g.\n", i, std_i, floor_i);
            std_i = floor_i;
          }
          sigma0_[i] = std_i;
        }
        clampPeriodicSigma0();
        sigma0_anchor_ = sigma0_;
        log.printf("  [FKERNELABF] Adaptive sigma window finalized after %u steps: sigma_init=(",
                   adaptiveSigmaStride_);
        for (unsigned i = 0; i < dim_; ++i) {
          log.printf("%s%.6g", i?",":"", sigma0_anchor_[i]);
        }
        log.printf("), kept as the base width for the rest of the run\n");
        finalizeStaticBounds();
        snapshotSigmaMerge();   // seed the first snapshot from sigma_init
        for (unsigned i = 0; i < dim_; ++i) {
          s_fict_[i] = insideWalls(i, work_cv_[i]);
          v_fict_[i] = std::sqrt(kT_ / mass_[i]) * rng_.normal();
          kickPending_[i] = 0;
        }
        sigDirty_ = zSigDirty_ = true;
        refreshAllKernelCaches();
        freezeAppliedField();   // the field of the first interval (empty if no kernels yet)
        if (explorationActive()) {
          refreshZ0FromFrozenCenters();  // no-op if empty
        }
      }
    }

    // Spring force kappa(z-lambda) on lambda_n; its opposite acts on z.
    double V_spring_preBAOAB = 0.0;
    lastLambda_.assign(s_fict_.begin(), s_fict_.begin() + dim_);   // for a replay
    lastZ_.assign(work_cv_.begin(), work_cv_.begin() + dim_);        // to confirm one
    for (unsigned i = 0; i < dim_; ++i) {
      double d = periodicDelta(i, s_fict_[i], work_cv_[i]);  // = z - lambda
      work_springF_[i] = kappa_[i] * d;
      valueSpringForce_[i]->set(work_springF_[i]);
      setOutputForce(i, -kappa_[i] * d);  // force on z = kappa(lambda - z)
      V_spring_preBAOAB += 0.5 * kappa_[i] * d * d;
    }

    // The sample is taken here and deposited after the force evaluation, so a
    // new kernel cannot cancel its own spring force.
    const bool will_deposit = (getStep() > 0 && getStep() % pace_ == 0 && !warmupEnd);
    if (will_deposit) {
      sampleSnap_s_.assign(s_fict_.begin(),       s_fict_.begin()       + dim_);
      sampleSnap_z_.assign(work_cv_.begin(),      work_cv_.begin()      + dim_);
      sampleSnap_f_.assign(work_springF_.begin(), work_springF_.begin() + dim_);
    }

    // Refresh, in this order: sigma snapshot -> per-kernel sigma_k -> freeze the
    // applied field -> Z0 (reads the new frozen field).  The merge lists are rebuilt
    // once, as the new sigma_merge may have outgrown their coverage.
    if (gridPace_ > 0 && nKernels_ > 0 && getStep() > 0 && getStep() % gridPace_ == 0) {
      snapshotSigmaMerge();
      nlistUpdate_  = true;
      znlistUpdate_ = true;
      refreshAllSigmas();
      freezeAppliedField();
      if (explorationActive()) {
        refreshZ0FromFrozenCenters();
      }
      if (freezeCount_ == 1 || freezeCount_ % 200 == 0)
        log.printf("  [FKERNELABF] freeze #%llu @ step %lld: %u kernels frozen, Z0=%.4g\n",
                   freezeCount_, (long long)getStep(), (unsigned)frozenSize(), Z0_density_);
    }

    // NW force evaluation. ABF: F_abf = -ghat(lambda).
    // Exploration (bias factor > 1): F_ex = -c_ex*grad Z/(Z0+Z), c_ex = kT(gamma-1).
    double Z_pre = 0.0;
    std::array<double,MAX_DIM> dZ_pre{};
    const bool exploreOn = (biasFactor_ > 1.0);
    const double c_ex = exploreOn ? kT_ * (biasFactor_ - 1.0) : 0.0;
    if (eval_cache_valid_) {
      // The previous step's post-drift eval, at the same lambda and frozen field.
      for (unsigned i = 0; i < dim_; ++i) {
        work_gf_[i] = work_gf2_[i];
      }
      Z_pre = eval_cache_Z_;
      for (unsigned i = 0; i < dim_; ++i) {
        dZ_pre[i] = eval_cache_dZ_[i];
      }
    } else if (exploreOn) {
      evaluateFrozenNWForce(s_fict_, work_gf_, &Z_pre, &dZ_pre);
    } else {
      evaluateFrozenNWForce(s_fict_, work_gf_);
    }

    double F_explore[MAX_DIM] = {};
    if (exploreOn && z0Ready_) {
      const double denom = Z0_density_ + Z_pre;
      for (unsigned i = 0; i < dim_; ++i) {
        F_explore[i] = -c_ex * dZ_pre[i] / (denom + 1e-300);
      }
    }

    // Langevin dynamics of lambda: BAOA with the closing B deferred to the next step
    // (as in Colvars' extended Lagrangian).  All forces on lambda are evaluated once, at
    // (z_n, lambda_n), and give the previous step's closing half-kick and this step's
    // opening one; the closing kick needs z_{n+1}, so it cannot be made at the end of the
    // step without lambda seeing z late.  Between steps v_fict_ lacks that half-kick
    // (kickPending_).  The OU coefficients are recomputed if dt changes.
    if (!baoabReady_ || std::abs(dt - last_dt_) > 1e-12 * std::max(1.0, std::abs(dt))) {
      baoab_c1_.resize(dim_);
      baoab_c2_.resize(dim_);
      for (unsigned i = 0; i < dim_; ++i) {
        baoab_c1_[i] = std::exp(-friction_[i] * dt);
        baoab_c2_[i] = std::sqrt(kT_ / mass_[i] * (1.0 - baoab_c1_[i]*baoab_c1_[i]));
      }
      if (baoabReady_ && std::abs(dt - last_dt_) > 1e-12 * std::max(1.0, std::abs(dt)))
        log.printf("  [FKERNELABF] NOTE: BAOAB dt changed (%.6f -> %.6f); "
                   "recomputing thermostat constants.\n", last_dt_, dt);
      last_dt_ = dt;
      baoabReady_ = true;
    }
    const double halfdt = 0.5 * dt;
    // The external force read in the previous update() acts at lambda_n, where both kicks
    // below act.
    double F_ext_fict[MAX_DIM] = {};
    for (unsigned i = 0; i < dim_; ++i) {
      F_ext_fict[i] = fictExtForce_[i];
    }
    double fmag2 = 0;

    // ---- B (deferred from the previous step) + B; MAXFORCE caps the non-spring force ----
    for (unsigned i = 0; i < dim_; ++i) {
      double F_abf      = -(work_gf_[i] - sliceGaugeAt(i, s_fict_));
      double F_nonspring = F_abf + F_explore[i];
      if (!std::isfinite(F_nonspring))
        error("the biasing force on lambda (ABF or exploration) is not finite at step " +
              std::to_string((long long)getStep()) + ".");
      ++maxForceTotalCount_;
      if (std::abs(F_nonspring) > maxForce_) {
        ++maxForceHitCount_;
      }
      F_nonspring = std::max(-maxForce_, std::min(maxForce_, F_nonspring));
      double F_total = work_springF_[i] + F_nonspring + F_ext_fict[i];
      fmag2 += sq(F_nonspring);
      // The previous step's closing half-kick uses that step's half timestep (this one's
      // if unknown).
      const double closeHalf = (kickHalfDt_ > 0.0) ? kickHalfDt_ : halfdt;
      if (kickPending_[i]) {
        v_fict_[i] += closeHalf * F_total / mass_[i];  // previous step's
      }
      v_fict_[i] += halfdt * F_total / mass_[i];                        // this step's
    }

    // ---- A: half drift ----
    for (unsigned i = 0; i < dim_; ++i) {
      s_fict_[i] += halfdt * v_fict_[i];
    }

    // ---- O: Ornstein-Uhlenbeck thermostat (full dt) ----
    for (unsigned i = 0; i < dim_; ++i) {
      v_fict_[i] = baoab_c1_[i] * v_fict_[i] + baoab_c2_[i] * rng_.normal();
    }

    // ---- A: half drift ----
    kickHalfDt_ = halfdt;    // the half timestep this step's pending closing kick will use
    for (unsigned i = 0; i < dim_; ++i) {
      s_fict_[i] += halfdt * v_fict_[i];
      kickPending_[i] = 1;   // this step's closing half-kick waits for z_{n+1}
      if (!std::isfinite(s_fict_[i]))
        error("lambda of " + getPntrToArgument(i)->getName() + " is not finite at step " +
              std::to_string((long long)getStep()) + ".");
      if (periodic_[i]) {
        s_fict_[i] = wrapToDomain(i, s_fict_[i]);
      } else {
        // Reflect off whichever wall is violated, re-checking both; a sane step needs one fold.
        constexpr int MAX_REFLECT = 100;
        int it = 0;
        while ((s_fict_[i] < gridMin_[i] || s_fict_[i] > gridMax_[i]) && it < MAX_REFLECT) {
          if (s_fict_[i] < gridMin_[i]) {
            s_fict_[i] = 2.0*gridMin_[i] - s_fict_[i];
          } else {
            s_fict_[i] = 2.0*gridMax_[i] - s_fict_[i];
          }
          v_fict_[i] = -v_fict_[i];
          ++it;
        }
        if (s_fict_[i] < gridMin_[i] || s_fict_[i] > gridMax_[i])
          error("lambda of " + getPntrToArgument(i)->getName() + " moved more than 100 domain lengths at step " +
                std::to_string((long long)getStep()) + ": check KAPPA, TAU and MAXFORCE.");
      }
    }

    // ---- frozen field at lambda_{n+1}: V_ex now, and cached for the next step's kicks ----
    double Z_post = 0.0;
    {
      std::array<double,MAX_DIM> dZ_post{};
      if (exploreOn) {
        evaluateFrozenNWForce(s_fict_, work_gf2_, &Z_post, &dZ_post);
      } else {
        evaluateFrozenNWForce(s_fict_, work_gf2_);
      }
      eval_cache_Z_ = Z_post;
      for (unsigned i = 0; i < dim_; ++i) {
        eval_cache_dZ_[i] = dZ_post[i];
      }
      eval_cache_valid_ = true;
    }

    // V_ex at lambda_{n+1}, gated on z0Ready_ like F_explore.
    double V_ex = 0.0;
    if (exploreOn && z0Ready_) {
      V_ex = c_ex * std::log(1.0 + Z_post / (Z0_density_ + 1e-300));
    }

    // fk.bias = V_spring only (the conjugate of the force on z); V_ex is fk.Vex.
    setBias(V_spring_preBAOAB);
    valueVex_->set(V_ex);
    valueForce2_->set(fmag2);
    lastVex_ = V_ex;
    lastForce2_ = fmag2;
    for (unsigned i = 0; i < dim_; ++i) {
      valueFict_[i]->set(s_fict_[i]);
    }

    // Deposit the pre-drift sample (finite: z and lambda are checked); with WALKERS_MPI, every walker's.
    if (will_deposit) {
      if (walkers_ > 1) {
        depositAllWalkers();
      } else {
        addSample (sampleSnap_s_, sampleSnap_f_);
        addZSample(sampleSnap_z_, sampleSnap_f_);
      }
    }

    dumpKernelsIfNeeded();
    if (!czarFile_.empty() && czarStride_ > 0 && nZKernels_ > 0 && getStep() % czarStride_ == 0) {
      writeCZARFile(getStep());
    }

    if (kernelInfoStride_ > 0 && getStep() % kernelInfoStride_ == 0) {
      writeKernelInfo();
    }
    checkSaturationWarnings();
    lastStep_ = getStep();
  }
};

PLUMED_REGISTER_ACTION(ForceKernelABF,"FKERNELABF")

}
}
