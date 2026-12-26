/* +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
   Copyright (c) 2011-2026 The plumed team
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
#ifndef __PLUMED_tools_NeighborList_h //{
#define __PLUMED_tools_NeighborList_h

#include "Vector.h"
#include "AtomNumber.h"
#include "NeighborListSkin.h"

#include <vector>
#include <tuple>
#include <cstdint>

namespace PLMD {

class Pbc;
class Communicator;
class Colvar;

/// \ingroup TOOLBOX
/// A class that implements neighbor lists from two lists or a single list of atoms
class NeighborList {
public:
  using pairIDs=std::pair<unsigned,unsigned>;
/// Default limit for an explicit array of pair indices (10 GB with 32-bit indices).
  static constexpr std::size_t defaultMaxPairs=1250000000;
  using pairAtomNumbers=std::pair<PLMD::AtomNumber,PLMD::AtomNumber>;
private:
  enum class NNStyle {Pair,TwoList,SingleList};
  bool reduced=false;
/// Has the reduced list been requested to the action since the last update of the list
  bool reducedRequested=false;
/// Dependency preparation may be repeated before any forward evaluation.
  Colvar* preparedAction_=nullptr;
  long long preparedStep_=-1;
  std::uint64_t preparedEvaluation_=0;
  bool preparedAuxiliary_=false;
  std::tuple<bool,bool> preparedStatus_{};
  bool listBuilded=false;
  bool serial_;
  bool do_pbc_;
  bool useCellList_=false;
/// With two lists, the cells are used only if both have more atoms than this
  static constexpr std::size_t cellsMinimumGroup=8;
  NNStyle style_;
  const PLMD::Pbc* pbc_;
  Communicator& comm;
  std::vector<PLMD::AtomNumber> fullatomlist_{};
  std::vector<PLMD::AtomNumber> requestlist_{};
/// Position in requestlist_ of each element of fullatomlist_ (only for the atoms in the list of pairs)
  std::vector<unsigned> fullToRequest_{};
  //The size of this vectior is nallpairs_ if stride==0 (aka the NL is deactivated) or if the size is relatively small
  //In case neighbors_.size() != nallpairs_,
  std::vector<pairIDs > neighbors_{};
  double distance_;
  size_t nlist0_=0;
  size_t nlist1_=0;
  size_t nallpairs_;
  unsigned stride_=0;
  unsigned lastupdate_=0;
/// With a skin, the list is rebuilt when an atom moved more than half the skin (and all the atoms are always requested)
  bool useSkin_=false;
  NeighborListSkin skin_;
/// Initialize the neighbor list with all possible pairs
  void initialize();
/// Return the pair of indexes in the positions array
/// of the two atoms forming the i-th pair among all possible pairs
  pairIDs getIndexPair(unsigned i) const;
/// Extract the list of atoms from the current list of close pairs
  void setRequestList();
public:
  NeighborList(const std::vector<PLMD::AtomNumber>& list0,
               const std::vector<PLMD::AtomNumber>& list1,
               bool serial,
               bool do_pair,
               bool do_pbc,
               const PLMD::Pbc& pbc,
               Communicator &cm,
               double distance=1.0e+30,
               unsigned stride=0,
               bool doCells=false);
  NeighborList(const std::vector<PLMD::AtomNumber>& list0,
               bool serial,
               bool do_pbc,
               const PLMD::Pbc& pbc,
               Communicator &cm,
               double distance=1.0e+30,
               unsigned stride=0,
               bool doCells=false);
  ~NeighborList();
/// Return the list of all atoms. These are needed to rebuild the neighbor list.
/// Please use the `prepare()` method instead of directly calling this outside the constructor of your action
  std::vector<PLMD::AtomNumber>& getFullAtomList();
/// Update the indexes in the neighbor list to match the
/// ordering in the new positions array
/// and return the new list of atoms that must be requested to the main code
///
/// Please prefer calling the `prepare()` method
/// this is kept public for backward compatibility
  std::vector<PLMD::AtomNumber>& getReducedAtomList();
/// Update the neighbor list and prepare the new
/// list of atoms that will be requested to the main code
  void update(const std::vector<PLMD::Vector>& positions);
/// Rebuild with the PBC of the action requesting this update.
  void update(const std::vector<PLMD::Vector>& positions, const PLMD::Pbc& pbc);
/// Get the update stride of the neighbor list
  unsigned getStride() const;
/// Rebuild the list when an atom moved more than half the skin (the difference between the cutoff
/// of the list and the cutoff of the interactions), instead of every stride steps.
/// All the atoms are then requested at every step: request them in the constructor of the action.
  void setSkin(double skin);
/// True if the list was set with a skin
  bool usesSkin() const {
    return useSkin_;
  }
/// With a skin, true if an atom moved more than half the skin since the last update (always false without a skin)
  bool needsUpdate(const std::vector<PLMD::Vector>& positions, const PLMD::Pbc& pbc) const;
/// Get the last step in which the neighbor list was updated
  unsigned getLastUpdate() const;
/// Get the size of the neighbor list
  unsigned size() const;
/// Get the distance used to create the neighbor list
  double distance() const;
/// Get the i-th pair of the neighbor list
  pairIDs getClosePair(unsigned i) const;
/// Get the i-th pair of the neighbor list **THIS ASSUMES THAT THE NL HAS BEEN BUILT** otherwise is UB
  pairIDs getUpdatedPair(unsigned i) const;
/// Returns true if it is safe to use getUpdatedPair
  bool ready() const;
/// Get the list of neighbors of the i-th atom
  std::vector<unsigned> getNeighbors(unsigned i) const;
/// Get the i-th pair of AtomNumbers from the neighbor list
  pairAtomNumbers getClosePairAtomNumber(unsigned i) const;
  struct preparestatus {
    bool firsttime;
    bool invalidateList;
    // this little method makes possible to write
    // std::tie(firsttime,invalidateList) = nl->prepare(this,firsttime).get();
    // and keep the named nature of this "return struct"
    std::tuple<bool,bool>get() const {
      return {firsttime,invalidateList};
    }
  };
/// Returns if the neighborlist is invalidated for this step
  preparestatus prepare(Colvar*,bool firsttime, bool invalidateList);
};

} // namespace PLMD

#endif //__PLUMED_tools_NeighborList_h }
