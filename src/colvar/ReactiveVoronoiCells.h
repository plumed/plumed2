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
#ifndef __PLUMED_colvar_ReactiveVoronoiCells_h
#define __PLUMED_colvar_ReactiveVoronoiCells_h

// PLUMED_HEADER_ONLY

#include "tools/LinkCells.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <vector>

namespace PLMD {
namespace colvar {

/// Broad phase for linear Entmax. Never use the cell membership alone to
/// decide support: each caller proves its own distance gap or scans all sites.
class ReactiveVoronoiCells {
  LinkCells cells;
  std::vector<unsigned> required, indices;
  std::vector<std::vector<unsigned>> neighborhoods;
public:
  void build(View<const Vector> centers, const Pbc& box, bool pbc, double radius, double guard, double scale) {
    const double cutoff=radius+guard;
    // LinkCells wraps scaled positions through Tools::pbc, even for its
    // auxiliary NOPBC box. Keep that conversion within the integer range
    // and leave headroom for the determinant of the auxiliary box.
    const double width=pbc ? std::min({box.getBox()(0,0),box.getBox()(1,1),box.getBox()(2,2)}) : cutoff;
    if(radius<=guard || !std::isfinite(cutoff) || scale/width>std::numeric_limits<int>::max()/4. ||
        (!pbc && (cutoff<1.e-4 || std::max(scale,cutoff)>1.e100))) {
      return;
    }
    indices.resize(centers.size());
    std::iota(indices.begin(),indices.end(),0U);
    cells.setLimitCellsByAtoms(true);
    cells.setCutoff(cutoff);
    if(pbc) {
      cells.buildCellLists(centers,make_const_view(indices),box);
    } else {
      cells.buildCellLists(centers,make_const_view(indices),Pbc());
    }
    neighborhoods.resize(cells.getNumberOfCells());
  }

  bool enabled() const {
    return !neighborhoods.empty();
  }

  const std::vector<unsigned>& candidates(const Vector& position) {
    auto& list=neighborhoods[cells.findCell(position)];
    if(list.empty()) {
      unsigned count=0;
      cells.retrieveNeighboringAtoms(position,required,count,indices);
      list.assign(indices.begin(),indices.begin()+count);
      // Match the order of the complete reference regardless of binning.
      std::sort(list.begin(),list.end());
    }
    return list;
  }
};

}
}
#endif
