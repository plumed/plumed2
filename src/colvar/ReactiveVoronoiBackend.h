/* +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
   Copyright (c) 2026 Reactive Voronoi contributors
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
#ifndef __PLUMED_colvar_ReactiveVoronoiBackend_h
#define __PLUMED_colvar_ReactiveVoronoiBackend_h

#include "core/RegisterBase.h"
#include "tools/Vector.h"
#include "tools/Tensor.h"

#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

namespace PLMD {
class Pbc;
namespace colvar {

/// The fast kernels store just three lengths. Even small tilt terms must
/// not be discarded. Generic host distances use PLUMED's Pbc instead.
inline bool voronoiDiagonalBox(const Tensor& box) {
  for(unsigned i=0; i<3; ++i) {
    if(!(box(i,i)>0.0)) {
      return false;
    }
    for(unsigned j=0; j<3; ++j) {
      if(i!=j && box(i,j)!=0.0) {
        return false;
      }
    }
  }
  return true;
}

/// Optional backend for the soft assignment and its contracted derivatives.
class ReactiveVoronoiBackend {
public:
  /// Indices refer to the center and assigned selections of this context.
  struct InvalidPair : std::runtime_error {
    unsigned center;
    unsigned assigned;
    InvalidPair(unsigned c, unsigned a, const char* message):
      std::runtime_error(message), center(c), assigned(a) {}
  };
  virtual ~ReactiveVoronoiBackend() = default;
  virtual int device() const = 0;
  /// Queues the soft assignment (e.g. on a GPU) without waiting for it, see Action::launch().
  /// The positions can be reused as soon as this returns. finishForward() gives the occupancy.
  virtual void forward(const double* positions, const Pbc& box, bool pbc, double kappa) = 0;
  /// The same with a candidate list. The backend can reuse the uploaded candidate list for the same version.
  virtual void forwardNeighbors(const double* positions, const Pbc& box, bool pbc, double kappa,
                                double cutoff, const std::vector<int>& offsets,
                                const std::vector<int>& centers, unsigned long version) = 0;
  /// Waits for the last forward() or forwardNeighbors() and writes the occupancy of each center.
  /// Invalid geometry is reported here (InvalidPair) or by the forward call.
  virtual void finishForward(double* occupancy) = 0;
  virtual void backward(const double* sensitivity, double* derivatives, double* virial) = 0;
};

/// Optional contraction directly into the action's existing atom gradients.
/// The nine box components are output, not accumulated. Older plugins keep
/// their original backward() ABI and return a dense array.
class ReactiveVoronoiAccumulatingBackend : public ReactiveVoronoiBackend {
public:
  virtual void addAtomGradients(const double* sensitivity, std::vector<Vector>& gradients,
                                double* virial) = 0;
};

/// Optional independent rows of the same assignment Jacobian. Each input row
/// contains numCenters sensitivities. The output holds all Cartesian rows
/// (centers then assigned atoms), followed by nine virial entries per row.
/// A separate capability preserves the ABI of single-row plugins.
class ReactiveVoronoiBatchBackend {
public:
  virtual ~ReactiveVoronoiBatchBackend() = default;
  virtual unsigned batchCapacity() = 0;
  virtual void backwardBatch(unsigned rows, const double* sensitivities, double* output) = 0;
};

/// Optional exact Entmax15 capability. Epoch topology is host-built; assignment,
/// support and contracted derivatives run on the device.
class ReactiveVoronoiEntmaxBackend {
public:
  virtual ~ReactiveVoronoiEntmaxBackend() = default;
  virtual void forwardEntmax(const double*, const Pbc&, bool, double,
                             double skin, double radius, double blockLength, bool events, bool deviceMonitor) = 0;
  virtual void activeCenters(std::vector<unsigned>&) const = 0;
  virtual std::string statistics() const = 0;
};

/// activeCenters() includes every member of every non-singleton support,
/// including a dominant positive weight that rounded to one in FP64.
/// A separate type allows older Entmax extensions to use the full pair fallback.
class ReactiveVoronoiExactSupportBackend : public ReactiveVoronoiEntmaxBackend {};

/// Optional capability of an assignment backend. The two selections are stored
/// consecutively; firstSize == selection.size() requests unique within-group pairs.
class ReactiveVoronoiDistanceBackend {
public:
  struct Row {
    double sensitivity, gradient[3], value, virial[9];
  };
  virtual ~ReactiveVoronoiDistanceBackend() = default;
  virtual void distanceRows(const std::vector<unsigned>& selection, unsigned firstSize,
                            const std::vector<double>& defects, std::vector<Row>& rows) = 0;
};

/// An optional extension. Older distance backends retain their existing
/// vtable and use the host chord sum with their own assignment derivatives.
class ReactiveVoronoiChordBackend : public ReactiveVoronoiDistanceBackend {
public:
  virtual void chordRows(const std::vector<unsigned>& selection, unsigned firstSize,
                         const std::vector<double>& defects, double epsilon, std::vector<Row>& rows) = 0;
};

/// Optional readout using the same ordered pairs as the derivative path.
/// Zero epsilon selects the radial metric, positive epsilon the chord.
/// Older extensions continue to return complete rows.
class ReactiveVoronoiReadoutBackend : public ReactiveVoronoiChordBackend {
public:
  virtual double distanceValue(const std::vector<unsigned>& selection, unsigned firstSize,
                               const std::vector<double>& defects, double epsilon) = 0;
};

using ReactiveVoronoiBackendFactory = std::unique_ptr<ReactiveVoronoiBackend>(*)(int centers,
                                      int assigned, int device);
using ReactiveVoronoiBackendRegister = RegisterBase<ReactiveVoronoiBackendFactory>;

ReactiveVoronoiBackendRegister& reactiveVoronoiBackendRegister();

template<class Backend>
class ReactiveVoronoiBackendRegistration {
  static std::unique_ptr<ReactiveVoronoiBackend> create(int centers, int assigned, int device) {
    return std::make_unique<Backend>(centers,assigned,device);
  }
  ReactiveVoronoiBackendRegister::ID id;
public:
  explicit ReactiveVoronoiBackendRegistration(const std::string& name):
    // this object, not create: create can be a weak definition shared with another library (see ActionRegistration)
    id(reactiveVoronoiBackendRegister().add(name,create,this)) {}
  ~ReactiveVoronoiBackendRegistration() {
    reactiveVoronoiBackendRegister().remove(id);
  }
  ReactiveVoronoiBackendRegistration(const ReactiveVoronoiBackendRegistration&) = delete;
  ReactiveVoronoiBackendRegistration& operator=(const ReactiveVoronoiBackendRegistration&) = delete;
};

}
}

#endif
