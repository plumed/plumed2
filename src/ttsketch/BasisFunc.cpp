/* +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
Copyright (c) 2026, Nils E. Strand, Siyao Yang, Yuehaw Khoo, and Aaron R. Dinner

This software is provided 'as-is', without any express or implied
warranty. In no event will the authors be held liable for any damages
arising from the use of this software.

Permission is granted to anyone to use this software for any purpose,
including commercial applications, and to alter it and redistribute it
freely, subject to the following restrictions:

1. The origin of this software must not be misrepresented; you must not
   claim that you wrote the original software. If you use this software
   in a product, an acknowledgment in the product documentation would be
   appreciated but is not required.
2. Altered source versions must be plainly marked as such, and must not be
   misrepresented as being the original software.
3. This notice may not be removed or altered from any source distribution.
+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++ */
#include "BasisFunc.h"
#include "tools/Exception.h"
#include "tools/Tools.h"
#include <limits>

namespace PLMD {
namespace ttsketch {

BasisFunc::BasisFunc()
  : dom_(std::make_pair(0.0, 0.0)), nbasis_(0), L_(0.0), shift_(0.0), inv_L_(0.0), sqrt_inv_L_(0.0), inv_sqrt_2L_(0.0), w_(0.0), kernel_(false), dx_(0.0),
    gramCondition_(1.0), gramDropped_(0) {}

BasisFunc::BasisFunc(std::pair<double, double> dom, int nbasis, double w, bool kernel, double dx)
  : dom_(dom), nbasis_(nbasis), L_((dom.second - dom.first) * 0.5), shift_((dom.second + dom.first) * 0.5),
    inv_L_(2.0 / (dom.second - dom.first)), sqrt_inv_L_(sqrt(2.0 / (dom.second - dom.first))),
    inv_sqrt_2L_(sqrt(1.0 / (dom.second - dom.first))),
    w_(w), kernel_(kernel), dx_(dx), gramCondition_(1.0), gramDropped_(0) {
  if(kernel) {
    double spacing = (dom.second - dom.first) / (nbasis - 1);
    if(dx == 0) {
      // default kernel width equals the grid spacing
      this->dx_ = spacing;
    }
    // nbasis-1 kernel centers, uniformly spaced starting at dom.first
    this->centers_ = std::vector<double>(nbasis - 1);
    for(int i = 0; i < nbasis - 1; ++i) {
      this->centers_[i] = dom.first + i * spacing;
    }
    // Compute the Gram matrix G where G(i,j) = int phi_i(x)*phi_j(x) dx,
    // integrating the periodized Gaussian kernels analytically over the domain.
    // phi_1 = 1 (constant), phi_{i+1} = sum_{k=-1,0,1} exp(-(x-c_i+2kL)^2/(2*dx^2)).
    // The pseudo-inverse of G is stored in ginv_ and applied after sketching to
    // recover dual basis coefficients from the Gram representation.
    this->gram_ = Matrix<double>(nbasis, nbasis);
    // G(0,0) = int 1*1 dx = domain length
    this->gram_(0, 0) = this->dom_.second - this->dom_.first;
    for(int i = 1; i < nbasis; ++i) {
      // G(0,i) = G(i,0) = int phi_{i+1}(x) dx (integral of a periodized Gaussian)
      this->gram_(i, 0) = this->gram_(0, i) = this->dx_ * sqrt(pi * 0.5) *
                                              (erf((this->dom_.second -
                                                  2 * this->dom_.first + this->centers_[i - 1]) /
                                                  (sqrt(2) * this->dx_)) -
                                                  erf((this->dom_.first - 2 * this->dom_.second +
                                                      this->centers_[i - 1]) /
                                                      (sqrt(2) * this->dx_)));
      // G(i,j) = int phi_{i+1}(x)*phi_{j+1}(x) dx; the double sum over k,l
      // accounts for cross-terms between periodic images of each kernel.
      for(int j = i; j < nbasis; ++j) {
        double result = 0.0;
        for(int k = -1; k <= 1; ++k) {
          for(int l = -1; l <= 1; ++l) {
            result += this->dx_ * 0.5 * exp(-pow((this->dom_.first -
                                                  this->dom_.second) * (k - l) + this->centers_[i - 1] -
                                                 this->centers_[j - 1], 2) / (4 * pow(this->dx_, 2))) *
                      sqrt(pi) * (erf((this->dom_.first * (k + l - 2) -
                                       this->dom_.second * (k + l) + this->centers_[i - 1] +
                                       this->centers_[j - 1]) / (2 * this->dx_)) -
                                  erf((this->dom_.first * (k + l) - this->dom_.second *
                                       (k + l + 2) + this->centers_[i - 1] +
                                       this->centers_[j - 1]) / (2 * this->dx_)));
          }
        }
        this->gram_(i, j) = this->gram_(j, i) = result;
      }
    }
    // Pseudo-inverse of the (symmetric, positive semi-definite) Gram matrix from its
    // eigen-decomposition, ginv = sum_k v_k v_k^T / lambda_k over the eigenvalues
    // lambda_k > gramTolerance() * lambda_max. The kernel basis is nearly linearly
    // dependent when the kernels are wide compared with their spacing: the constant
    // function is then almost a combination of the periodized Gaussians, and the
    // Gram matrix has an eigenvalue at the level of the rounding errors (e.g. 1e-14
    // relative for dx equal to the spacing). Inverting it would divide by a number
    // that is mostly rounding error and amplify it into the dual coefficients, making
    // the bias depend on the machine at the percent level.
    std::vector<double> eval;
    Matrix<double> evec; // eigenvectors are the rows
    if(diagMat(this->gram_, eval, evec) != 0) {
      plumed_merror("diagonalization of the Gram matrix of the kernel basis failed");
    }
    const double lmax = eval[nbasis - 1];
    const double lmin = eval[0];
    this->gramCondition_ = lmin > 0.0 ? lmax / lmin : std::numeric_limits<double>::infinity();
    this->ginv_ = Matrix<double>(nbasis, nbasis);
    this->ginv_ = 0.0;
    for(int k = 0; k < nbasis; ++k) {
      if(!(eval[k] > gramTolerance() * lmax)) {
        ++this->gramDropped_;
        continue;
      }
      const double inv = 1.0 / eval[k];
      for(int i = 0; i < nbasis; ++i) {
        for(int j = 0; j < nbasis; ++j) {
          this->ginv_(i, j) += inv * evec(k, i) * evec(k, j);
        }
      }
    }
  } else {
    // damping factors of the harmonics in conv mode (see operator())
    this->damp_.resize(nbasis / 2 + 1);
    for(unsigned k = 0; k < this->damp_.size(); ++k) {
      this->damp_[k] = exp(-0.5 * pow(pi * this->w_ * k * this->inv_L_, 2));
    }
  }
}

void BasisFunc::evalAll(double x, bool conv, double* phi, double* dphi) const {
  if(this->kernel_) {
    // constant function, then the periodized Gaussians (widened by w_ in conv mode)
    phi[0] = 1.0;
    dphi[0] = 0.0;
    const double s2 = conv ? this->dx_ * this->dx_ + this->w_ * this->w_ : this->dx_ * this->dx_;
    const double pref = conv ? this->dx_ / sqrt(s2) : 1.0;
    const double inv_s2 = 1.0 / s2;
    for(int pos = 2; pos <= this->nbasis_; ++pos) {
      double v = 0.0, g = 0.0;
      for(int k = -1; k <= 1; ++k) {
        const double u = x - this->centers_[pos - 2] + 2 * k * this->L_;
        const double e = pref * exp(-0.5 * u * u * inv_s2);
        v += e;
        g -= u * inv_s2 * e;
      }
      phi[pos - 1] = v;
      dphi[pos - 1] = g;
    }
  } else {
    // Fourier: phi_{2k} ~ cos(k*theta), phi_{2k+1} ~ sin(k*theta), theta = pi*(x-shift)/L
    phi[0] = this->inv_sqrt_2L_;
    dphi[0] = 0.0;
    const double theta = pi * this->inv_L_ * (x - this->shift_);
    const double c1 = cos(theta), s1 = sin(theta);
    const double dtheta = pi * this->inv_L_;
    double ck = c1, sk = s1;
    for(int pos = 2; pos <= this->nbasis_; ++pos) {
      const int k = pos / 2;
      if(pos > 2 && pos % 2 == 0) {
        // cos(k*theta), sin(k*theta) from k-1
        const double cn = ck * c1 - sk * s1;
        sk = sk * c1 + ck * s1;
        ck = cn;
      }
      const double a = conv ? this->sqrt_inv_L_ * this->damp_[k] : this->sqrt_inv_L_;
      if(pos % 2 == 0) {
        phi[pos - 1] = a * ck;
        dphi[pos - 1] = -a * k * dtheta * sk;
      } else {
        phi[pos - 1] = a * sk;
        dphi[pos - 1] = a * k * dtheta * ck;
      }
    }
  }
}

// Orthonormal Fourier basis (not convolved):
//   pos=1: phi_1(x) = 1/sqrt(2L)
//   pos even: phi_pos(x) = 1/sqrt(L) * cos(pi*(x-shift)*k/L),  k = pos/2
//   pos odd:  phi_pos(x) = 1/sqrt(L) * sin(pi*(x-shift)*k/L),  k = pos/2
// k = floor(0.5*pos) intentionally pairs even and odd indices to the same harmonic:
// phi_2 and phi_3 both use k=1, phi_4 and phi_5 use k=2, etc.
double BasisFunc::fourier(double x, int pos) const {
  if(pos == 1) {
    return this->inv_sqrt_2L_;
  }
  double k = floor(0.5 * pos);
  double phase = pi * k * this->inv_L_ * (x - this->shift_);
  if(pos % 2 == 0) {
    return this->sqrt_inv_L_ * cos(phase);
  } else {
    return this->sqrt_inv_L_ * sin(phase);
  }
}

// Periodized Gaussian kernel basis:
//   pos=1: phi_1(x) = 1 (constant)
//   pos>1: phi_pos(x) = sum_{k=-1,0,1} exp(-(x - c_{pos-1} + 2kL)^2 / (2*dx^2))
// The k=-1,0,1 sum enforces periodicity across domain boundaries.
double BasisFunc::gaussian(double x, int pos) const {
  if(pos == 1) {
    return 1.0;
  } else {
    double result = 0.0;
    for(int k = -1; k <= 1; ++k) {
      result += exp(-pow(x - this->centers_[pos - 2] + 2 * k * this->L_, 2) / (2 * pow(this->dx_, 2)));
    }
    return result;
  }
}

double BasisFunc::fourierd(double x, int pos) const {
  if(pos == 1) {
    return 0.0;
  }
  // k is the same harmonic index as in fourier()
  double k = floor(0.5 * pos);
  // pi*k/L^(3/2) = pi*k * inv_L_ * sqrt_inv_L_, precomputed to avoid pow()
  double coeff = pi * k * this->inv_L_ * this->sqrt_inv_L_;
  double phase = pi * k * this->inv_L_ * (x - this->shift_);
  if(pos % 2 == 0) {
    return -coeff * sin(phase);
  } else {
    return  coeff * cos(phase);
  }
}

double BasisFunc::gaussiand(double x, int pos) const {
  if(pos == 1) {
    return 0.0;
  } else {
    double result = 0.0;
    for(int k = -1; k <= 1; ++k) {
      result += (this->centers_[pos - 2] - x - 2 * k * this->L_) /
                pow(this->dx_, 2) * exp(-pow(x - this->centers_[pos - 2] +
                                             2 * k * this->L_, 2) / (2 * pow(this->dx_, 2)));
    }
    return result;
  }
}

// Evaluate basis function phi_pos(x), optionally in convolution (conv) mode.
// Conv mode for Fourier: multiplies each harmonic by exp(-(pi*w*k)^2/(2L^2)),
//   which is equivalent to convolving the basis function with a Gaussian of width w.
// Conv mode for kernel: widens each kernel analytically to std dev sqrt(dx^2+w^2),
//   equivalent to convolving the Gaussian kernel with a Gaussian of width w.
// In both cases the constant basis function (pos=1) is unchanged by convolution.
double BasisFunc::operator()(double x, int pos, bool conv) const {
  if(this->kernel_) {
    if(conv) {
      if(pos == 1) {
        return 1.0;
      } else {
        // Gaussian kernel convolved with Gaussian of width w_: std dev becomes sqrt(dx^2+w^2)
        double result = 0.0;
        for(int k = -1; k <= 1; ++k) {
          result += exp(-pow(x - this->centers_[pos - 2] +
                             2 * k * this->L_, 2) / (2 * (pow(this->dx_, 2) +
                                 pow(this->w_, 2)))) / (sqrt(1 / pow(this->dx_, 2) + 1 /
                                     pow(this->w_, 2)) * this->w_);
        }
        return result;
      }
    } else {
      return gaussian(x, pos);
    }
  } else {
    if(conv) {
      if(pos == 1) {
        return this->inv_sqrt_2L_;  // constant, unaffected by convolution
      } else {
        // Fourier convolution theorem: multiplying by exp(-(pi*w*k)^2/(2L^2))
        // is equivalent to convolving phi_pos with a Gaussian of width w_
        double k = floor(0.5 * pos);
        return exp(-0.5 * pow(pi * this->w_ * k * this->inv_L_, 2)) * fourier(x, pos);
      }
    } else {
      return fourier(x, pos);
    }
  }
}

double BasisFunc::grad(double x, int pos, bool conv) const {
  if(this->kernel_) {
    if(conv) {
      if(pos == 1) {
        return 0.0;
      } else {
        double result = 0.0;
        for(int k = -1; k <= 1; ++k) {
          result += pow(this->dx_, 2) * exp(-pow(x - this->centers_[pos - 2] +
                                                 2 * k * this->L_, 2) / (2 * (pow(this->dx_, 2) +
                                                     pow(this->w_, 2)))) * (this->centers_[pos - 2] -
                                                         2 * k * this->L_ - x) * sqrt(1 / pow(this->dx_, 2) +
                                                             1 / pow(this->w_, 2)) * this->w_ / pow(pow(this->dx_, 2) +
                                                                 pow(this->w_, 2), 2);
        }
        return result;
      }
    } else {
      return gaussiand(x, pos);
    }
  } else {
    if(conv) {
      if(pos == 1) {
        return 0.0;
      } else {
        double k = floor(0.5 * pos);
        return exp(-0.5 * pow(pi * this->w_ * k * this->inv_L_, 2)) * fourierd(x, pos);
      }
    } else {
      return fourierd(x, pos);
    }
  }
}

// Compute int_a^b phi_pos(x) dx analytically.
// Used by covMat() to evaluate the partition function Z = <1> under the TT distribution.
double BasisFunc::int0(int pos) const {
  if(this->kernel_) {
    if(pos == 1) {
      return this->dom_.second - this->dom_.first;
    } else {
      return -this->dx_ * sqrt(pi * 0.5) * (erf((2 * this->dom_.first -
                                            this->dom_.second - this->centers_[pos - 2]) /
                                            (sqrt(2) * this->dx_)) + erf((this->dom_.first -
                                                2 * this->dom_.second + this->centers_[pos - 2]) /
                                                (sqrt(2) * this->dx_)));
    }
  } else {
    if(pos == 1) {
      return sqrt(2 * this->L_);
    } else if(pos % 2 == 0) {
      double k = floor(0.5 * pos);
      return 2 * sqrt(this->L_) / (pi * k) * sin(pi * k);
    } else {
      return 0.0;
    }
  }
}

// Compute int_a^b x*phi_pos(x) dx analytically.
// Used by covMat() to evaluate E[x] = (1/Z) * <x> under the TT distribution.
double BasisFunc::int1(int pos) const {
  if(this->kernel_) {
    if(pos == 1) {
      return (pow(this->dom_.second, 2) - pow(this->dom_.first, 2)) * 0.5;
    } else {
      double a = this->dom_.first;
      double b = this->dom_.second;
      double c = this->centers_[pos - 2];
      double dx_sq = pow(this->dx_, 2);
      double sqrt2pi = sqrt(2 * pi);
      double term1 = exp(-pow(b - 2 * a + c, 2) / (2 * dx_sq)) -
                     exp(-pow(a - 2 * b + c, 2) / (2 * dx_sq));
      double term2 = (b - a + c) * sqrt2pi * erf((a - c) / (sqrt(2) * this->dx_));
      double term3 = (a - b - c) * sqrt2pi * erf((2 * a - b - c) / (sqrt(2) * this->dx_));
      double term4 = sqrt2pi * (c * erf((-a + c) / (sqrt(2) * this->dx_)) -
                                (a - b + c) * erf((a - 2 * b + c) / (sqrt(2) * this->dx_)) +
                                (a - b) * erf((-b + c) / (sqrt(2) * this->dx_)));
      return this->dx_ * 0.5 * (2 * this->dx_ * term1 + term2 + term3 + term4);
    }
  } else {
    if(pos == 1) {
      return this->shift_ * sqrt(2 * this->L_);
    } else if(pos % 2 == 0) {
      double k = floor(0.5 * pos);
      return 2 * this->shift_ * sqrt(this->L_) / (pi * k) * sin(pi * k);
    } else {
      double k = floor(0.5 * pos);
      return 2 * pow(this->L_, 1.5) / pow(pi * k, 2) * (sin(pi * k) - pi * k * cos(pi * k));
    }
  }
}

// Compute int_a^b x^2*phi_pos(x) dx analytically.
// Used by covMat() to evaluate E[x^2] for variance: Var[x] = E[x^2] - E[x]^2.
double BasisFunc::int2(int pos) const {
  if(this->kernel_) {
    if(pos == 1) {
      return (pow(this->dom_.second, 3) - pow(this->dom_.first, 3)) / 3;
    } else {
      double a = this->dom_.first;
      double b = this->dom_.second;
      double c = this->centers_[pos - 2];
      double dx_sq = pow(this->dx_, 2);
      double sqrt2pi = sqrt(2 * pi);
      double sqrt2_dx = sqrt(2) * this->dx_;
      double exp1 = exp(-pow(a - c, 2) / (2 * dx_sq));
      double exp2 = exp(-pow(b - c, 2) / (2 * dx_sq));
      double exp3 = exp(-pow(a - 2 * b + c, 2) / (2 * dx_sq));
      double exp4 = exp(-pow(b - 2 * a + c, 2) / (2 * dx_sq));
      double term1 = 2 * this->dx_ * (
                       a * (2 * exp1 + 2 * exp2 - exp3) +
                       b * (exp4 - 2 * exp1 - 2 * exp2) +
                       c * (exp4 - exp3)
                     );
      double diff1_sq = pow(b - a + c, 2) + dx_sq;
      double diff2_sq = pow(a - b + c, 2) + dx_sq;
      double c_sq = pow(c, 2) + dx_sq;
      double erf1 = erf((a - c) / sqrt2_dx);
      double erf2 = erf((2 * a - b - c) / sqrt2_dx);
      double erf3 = erf((c - a) / sqrt2_dx);
      double erf4 = erf((a - 2 * b + c) / sqrt2_dx);
      double erf5 = erf((c - b) / sqrt2_dx);
      double term2 = diff1_sq * sqrt2pi * erf1 - diff1_sq * sqrt2pi * erf2;
      double term3 = sqrt2pi * (
                       c_sq * erf3 - diff2_sq * erf4 +
                       (a - b) * (a - b + 2 * c) * erf5
                     );
      return this->dx_ * 0.5 * (term1 + term2 + term3);
    }
  } else {
    if(pos == 1) {
      return sqrt(2 * this->L_) / 3 * (3 * pow(this->shift_, 2) + pow(this->L_, 2));
    } else if(pos % 2 == 0) {
      double k = floor(0.5 * pos);
      return 2 * sqrt(this->L_) / pow(pi * k, 3) *
             (2 * pow(this->L_, 2) * pi * k * cos(pi * k) +
              (pow(pi * k, 2) * (pow(this->shift_, 2) +
                                 pow(this->L_, 2)) - 2 * pow(this->L_, 2)) * sin(pi * k));
    } else {
      double k = floor(0.5 * pos);
      return 4 * this->shift_ * pow(this->L_, 1.5) / pow(pi * k, 2) * (sin(pi * k) - pi * k * cos(pi * k));
    }
  }
}

}
}
