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
#ifndef __PLUMED_gpu_voronoi_EntmaxGeometry_h
#define __PLUMED_gpu_voronoi_EntmaxGeometry_h

#include "tools/Tools.h"
#include <cmath>
#include <exception>
#include <vector>

namespace PLMD {
namespace gpu_voronoi {

/// Host view of one orthorhombic or nonperiodic Entmax configuration.
struct EntmaxGeometry {
  bool pbc=false;
  const double* box=nullptr;
  const double* inverseBox=nullptr;
  double kappa=0;
  int nc=0;

  struct Column {
    std::vector<int> candidates;
    std::exception_ptr error;
    int owner=0;
    double first=0, second=0;
    bool local=false;
  };

  double distance(const double* x, int i, const double* y, int j) const {
    double r2=0;
    for(int k=0; k<3; ++k) {
      double dx=y[3*j+k]-x[3*i+k];
      if(pbc) {
        dx=Tools::pbc(dx*inverseBox[k])*box[k];
      }
      r2+=dx*dx;
    }
    return std::sqrt(r2);
  }

  // Each worker owns a column. The caller publishes results and errors in order.
  void refine(const double* x,double skin,double radius,double guard,int lo,int count,Column* rows) const;
};

}
}

#endif
