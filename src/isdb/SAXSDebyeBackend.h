/* +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
   Copyright (c) 2026 The plumed team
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
#ifndef __PLUMED_isdb_SAXSDebyeBackend_h
#define __PLUMED_isdb_SAXSDebyeBackend_h

// PLUMED_HEADER_ONLY

#include "core/GpuBackend.h"
#include "tools/Vector.h"

#include <vector>

namespace PLMD {

namespace isdb {

/// Interface of an accelerated (e.g. GPU) implementation of the Debye sum of SAXS/SANS.
///
/// The backends live in other modules (see src/gpu_openacc and src/gpu_cuda_hip) and are selected
/// with the USEGPU keyword of SAXS/SANS. All the rest of the calculation
/// (form factors, self term, resolution function, metainference) stays in SAXS.
///
/// For n particles at positions r_i, with form factors f_i(q_k), a backend computes
/// \f[
///   I_k = \sum_{i} \sum_{j\neq i} f_i(q_k) f_j(q_k) \frac{\sin(q_k r_{ij})}{q_k r_{ij}}
/// \f]
/// (the self term \f$\sum_i f_i^2\f$ is added by SAXS) and its derivatives with
/// respect to the positions. The work is split over the ranks: each rank computes
/// the contributions of the rows i = first, first+stride, ... and SAXS sums the
/// results of all the ranks.
///
/// If one of the functions below throws an exception, SAXS stops with an error on all the ranks. The next
/// call, if there is one (after an error in launch(), or if the caller goes on), is start().
class SAXSDebyeBackend :
  public GpuBackend {
public:
  static constexpr const char* actions="SAXS/SANS";
  static constexpr const char* backends="OPENACC CUDA";
  /// Queues (e.g. on a GPU) the contributions of the rows i = first, first+stride, ... < pos.size(),
  /// without waiting for them (see Action::launch()). ff[i*q.size()+k] is the form factor of particle i
  /// at q[k]. pos must not change until finish(). The derivatives are kept for the next call to contract().
  virtual void start(const std::vector<Vector>& pos,
                     const std::vector<double>& ff,
                     const std::vector<double>& q,
                     unsigned first, unsigned stride,
                     bool deriv) = 0;
  /// Waits for the work queued by start() and adds the partial intensities to sum (q.size() elements)
  /// and, if start() was asked for them and deriv is not null, the derivatives of I_k with respect
  /// to r_i to (*deriv)[k*pos.size()+i] (q.size()*pos.size() elements).
  virtual void finish(std::vector<double>& sum, std::vector<Vector>* deriv) = 0;
  /// Adds to forces[i] (pos.size() elements) the derivatives of the last start()
  /// contracted with the weights w (q.size() elements): sum_k w[k] dI_k/dr_i.
  virtual void contract(const std::vector<double>& w,
                        std::vector<Vector>& forces) = 0;
};

}
}

#endif
