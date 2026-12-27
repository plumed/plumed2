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
#ifndef __PLUMED_colvar_ReactiveVoronoiCertificateEvents_h
#define __PLUMED_colvar_ReactiveVoronoiCertificateEvents_h

// PLUMED_HEADER_ONLY

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <vector>

namespace PLMD {
namespace colvar {

/// Exact events indexed by observed displacement, never by future MD time.
/// If every atom moved at most M since the epoch, every gap changed by at most
/// 4*M and every owner separation by at most 2*M. Expired groups remain dirty
/// until a new epoch. Backward coordinate motion cannot re-certify stale data.
class ReactiveVoronoiCertificateEvents {
  struct Event {
    double budget=0;
    std::vector<unsigned> columns;
  };
  std::vector<Event> events_;
  std::vector<int> active_;
  std::vector<bool> dirty_;
  size_t next_=0;
  double maximum_=0;
  unsigned long expired_=0;
public:
  void reset(const std::vector<double>& margins, const std::vector<double>& separation,
             const std::vector<std::vector<unsigned>>& blocks, double guard) {
    events_.clear();
    active_.clear();
    dirty_.assign(margins.size(),false);
    next_=0;
    maximum_=0;
    const auto budget=[&](unsigned j) {
      return std::min((margins[j]-guard)/4,
                      (separation[j]-guard-std::numeric_limits<double>::epsilon())/2);
    };
    std::vector<bool> grouped(margins.size(),false);
    for(const auto& block:blocks) {
      double limit=std::numeric_limits<double>::infinity();
      for(const auto j:block) {
        limit=std::min(limit,budget(j));
      }
      // Mixed/active blocks descend to individual certificates at the epoch.
      if(limit>0) {
        events_.push_back({limit,block});
        for(const auto j:block) {
          grouped[j]=true;
        }
      }
    }
    for(unsigned j=0; j<margins.size(); ++j) {
      if(!grouped[j]) {
        events_.push_back({budget(j),{j}});
      }
    }
    std::stable_sort(events_.begin(),events_.end(),[](const Event& a,const Event& b) {
      return a.budget<b.budget;
    });
  }

  bool advance(double maximumDisplacement) {
    maximum_=std::max(maximum_,maximumDisplacement);
    const auto before=active_.size();
    while(next_<events_.size() && events_[next_].budget<=maximum_) {
      for(const auto j:events_[next_].columns) {
        dirty_[j]=true;
        active_.push_back(static_cast<int>(j));
      }
      ++next_;
      ++expired_;
    }
    return active_.size()!=before;
  }
  bool dirty(unsigned column) const {
    return dirty_[column];
  }
  const std::vector<int>& active() const {
    return active_;
  }
  unsigned long expired() const {
    return expired_;
  }
};
}
}
#endif
