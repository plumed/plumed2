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
#include "EntmaxGeometry.h"
#include "colvar/ReactiveVoronoiBackend.h"
#include "tools/OpenMP.h"
#include <algorithm>
#include <cfloat>
#include <numeric>

namespace PLMD {
namespace gpu_voronoi {

// Keep OpenMP regions in host C++ files. hipcc and the host compiler
// can use different OpenMP runtimes.
void EntmaxGeometry::refine(const double* x,double skin,double radius,double guard,int lo,int count,Column* rows) const {
  const bool local=radius>0;
  OpenMP::parallelFor(count,OpenMP::getNumThreads(),[&](std::size_t k) {
    auto& row=rows[k];
    if(row.error) {
      return;
    }
    const int a=lo+static_cast<int>(k);
    try {
      auto& candidates=row.candidates;
      std::vector<double> candidateDistances;
      double first=INFINITY,second=INFINITY;
      int owner=0;
      const auto inspect=[&]() {
        first=second=INFINITY;
        candidateDistances.clear();
        candidateDistances.reserve(candidates.size());
        for(const int c:candidates) {
          const double r=distance(x,c,x,nc+a);
          candidateDistances.push_back(r);
          if(!std::isfinite(r) || r<=DBL_EPSILON || !std::isfinite(kappa*r)) {
            throw colvar::ReactiveVoronoiBackend::InvalidPair(c,a,"invalid Entmax epoch separation or score");
          }
          if(r<first) {
            second=first;
            first=r;
            owner=c;
          } else {
            second=std::min(second,r);
          }
        }
      };
      inspect();
      // Omitted centers are at least radius away at the epoch. Relative motion
      // can reduce an omitted-vs-nearest distance gap by at most 4*skin.
      row.local=local && first+2/kappa+4*skin+guard<radius;
      if(row.local) {
        second=std::min(second,radius);
      } else {
        candidates.resize(nc);
        std::iota(candidates.begin(),candidates.end(),0);
        inspect();
      }
      if(local) {
        // Each distance can change by 2*skin before the epoch expires.
        // A gap above 2/kappa + 4*skin excludes this site throughout
        // the epoch, even if finding the nearest site took a full scan.
        const double limit=first+2/kappa+4*skin+guard;
        size_t kept=0;
        for(size_t p=0; p<candidates.size(); ++p) {
          if(candidateDistances[p]<=limit) {
            candidates[kept++]=candidates[p];
          }
        }
        candidates.resize(kept);
      }
      row.owner=owner;
      row.first=first;
      row.second=second;
    } catch(...) {
      row.error=std::current_exception();
    }
  });
}

}
}
