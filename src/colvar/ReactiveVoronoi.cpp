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
#include "Colvar.h"
#include "ReactiveVoronoiBackend.h"
#include "ReactiveVoronoiCells.h"
#include "core/ActionRegister.h"
#include "core/ActionSet.h"
#include "core/PlumedMain.h"
#include "tools/Communicator.h"
#include "tools/NeighborList.h"
#include "tools/OpenMP.h"
#include "tools/SwitchingFunction.h"

#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <iomanip>
#include <limits>
#include <cstdint>
#include <memory>
#include <numeric>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <tuple>
#include <type_traits>
#include <utility>
#include <vector>

namespace PLMD {
namespace colvar {

namespace {

template<typename KeywordsType>
auto setScalarDescriptionImpl(KeywordsType& keys,
                              const std::string& description, int)
-> decltype(std::declval<KeywordsType&>().setValueDescription(
              std::declval<const std::string&>(),
              std::declval<const std::string&>())) {
  keys.setValueDescription("scalar",description);
}

template<typename KeywordsType>
auto setScalarDescriptionImpl(KeywordsType& keys,
                              const std::string& description, long)
-> decltype(std::declval<KeywordsType&>().setValueDescription(
              std::declval<const std::string&>())) {
  keys.setValueDescription(description);
}

template<typename KeywordsType>
void setScalarDescriptionImpl(KeywordsType&, const std::string&, ...) {}

template<typename NeighborListType>
std::unique_ptr<NeighborListType> makeCandidateNeighborListImpl(
  const std::vector<AtomNumber>& centers,
  const std::vector<AtomNumber>& assigned,
  const bool serial, const bool pbc, const Pbc& pbcObject,
  Communicator& communicator, const double cutoff, const unsigned stride,
  const bool requestCellList, bool& usingCellList, std::true_type) {
  usingCellList=requestCellList;
  return Tools::make_unique<NeighborListType>(
           centers,assigned,serial,false,pbc,pbcObject,communicator,
           cutoff,stride,requestCellList);
}

template<typename NeighborListType>
std::unique_ptr<NeighborListType> makeCandidateNeighborListImpl(
  const std::vector<AtomNumber>& centers,
  const std::vector<AtomNumber>& assigned,
  const bool serial, const bool pbc, const Pbc& pbcObject,
  Communicator& communicator, const double cutoff, const unsigned stride,
  const bool requestCellList, bool& usingCellList, std::false_type) {
  (void) requestCellList;
  usingCellList=false;
  return Tools::make_unique<NeighborListType>(
           centers,assigned,serial,false,pbc,pbcObject,communicator,
           cutoff,stride);
}

template<typename NeighborListType>
std::unique_ptr<NeighborListType> makeCandidateNeighborList(
  const std::vector<AtomNumber>& centers,
  const std::vector<AtomNumber>& assigned,
  const bool serial, const bool pbc, const Pbc& pbcObject,
  Communicator& communicator, const double cutoff, const unsigned stride,
  const bool requestCellList, bool& usingCellList) {
  typedef typename std::is_constructible<
  NeighborListType,
  const std::vector<AtomNumber>&, const std::vector<AtomNumber>&,
  bool, bool, bool, const Pbc&, Communicator&, double, unsigned, bool
  >::type CellListConstructor;
  return makeCandidateNeighborListImpl<NeighborListType>(
           centers,assigned,serial,pbc,pbcObject,communicator,cutoff,stride,
           requestCellList,usingCellList,CellListConstructor());
}

}

class SoftVoronoiBase : public Colvar {
protected:
  enum InvalidPairKind {
    InvalidPairNone=0,
    InvalidPairMapping,
    InvalidCenterCoordinate,
    InvalidAssignedCoordinate,
    InvalidPbcBoxNonFinite,
    InvalidPbcBoxDegenerate,
    InvalidDisplacement,
    InvalidLength,
    InvalidSeparation,
    InvalidScore
  };

  struct InvalidPairRecord {
    InvalidPairKind kind;
    unsigned pairIndex;
    unsigned firstNeighborIndex;
    unsigned secondNeighborIndex;
    unsigned centerAtomSerial;
    unsigned assignedAtomSerial;
    unsigned rank;
    unsigned thread;
    bool pbc;
    Vector centerPosition;
    Vector assignedPosition;
    Vector displacement;
    double length;
    Tensor box;

    InvalidPairRecord():
      kind(InvalidPairNone),
      pairIndex(std::numeric_limits<unsigned>::max()),
      firstNeighborIndex(std::numeric_limits<unsigned>::max()),
      secondNeighborIndex(std::numeric_limits<unsigned>::max()),
      centerAtomSerial(0),
      assignedAtomSerial(0),
      rank(0),
      thread(0),
      pbc(false),
      centerPosition(std::numeric_limits<double>::quiet_NaN(),
                     std::numeric_limits<double>::quiet_NaN(),
                     std::numeric_limits<double>::quiet_NaN()),
      assignedPosition(std::numeric_limits<double>::quiet_NaN(),
                       std::numeric_limits<double>::quiet_NaN(),
                       std::numeric_limits<double>::quiet_NaN()),
      displacement(std::numeric_limits<double>::quiet_NaN(),
                   std::numeric_limits<double>::quiet_NaN(),
                   std::numeric_limits<double>::quiet_NaN()),
      length(std::numeric_limits<double>::quiet_NaN()) {}
  };

  struct PairData {
    unsigned center{0};
    unsigned assigned{0};
    Vector distance;
    double length{0.0};
    double score{0.0};
    double weight{0.0};
  };

  struct Assignment {
    std::vector<PairData> pairs;
    std::vector<double> occupancy;
    std::shared_ptr<ReactiveVoronoiBackend> cuda;
    // the backend was asked for the occupancy, and finishAssignment() has not waited for it yet
    bool pending=false;
  };

  struct CudaNeighbors {
    // The offsets index centers grouped by assigned atom.
    std::vector<int> offsets;
    std::vector<int> centers;
    unsigned long version=0;
  };

  struct SharedEvaluation {
    unsigned consumers=1;
    double firstKappa=0;
    bool mixedKappa=false;
    bool valid=false;
    // Survives snapshot changes until the first ordinary list rebuild.
    bool trialList=false;
    long long step=0;
    std::uint64_t evaluation=0;
    std::vector<Vector> positions;
    Tensor box;
    std::vector<PairData> geometry;
    std::map<double,Assignment> assignments;
    std::map<double,std::shared_ptr<ReactiveVoronoiBackend>> cuda;
    CudaNeighbors cudaNeighbors;
  };
  std::shared_ptr<SharedEvaluation> shared_;
  bool noShare_=false;
  unsigned long evaluations_=0, hits_=0, geometryHits_=0;
  Assignment independent_;
  std::shared_ptr<ReactiveVoronoiBackend> independentCuda_;
  CudaNeighbors independentCudaNeighbors_;
  std::string backend_="CPU";
  std::string autoCudaFailure_;
  std::string lastBackendMessage_;
  void logBackend(const std::string&, const std::string&);
  std::shared_ptr<ReactiveVoronoiBackend> cudaContext();
  bool sharedCoordinatesMatch() const;
  void resetSharedEvaluation();
  // with wait false only the work of the backend is started (nothing on the CPU)
  Assignment computeAssignment(bool wait=true);
  void finishAssignment(Assignment&);
  // calls the backend, with the error messages of the action
  template<typename Call> void callBackend(Call call) {
    // Calculation failures propagate for both CUDA and AUTO. Invalid geometry
    // must remain an error after a backend has been successfully initialized.
    try {
      call();
    } catch(const ReactiveVoronoiBackend::InvalidPair& failure) {
      std::ostringstream message;
      message << failure.what() << " step=" << getStep()
              << " center_atom=" << centers_.at(failure.center).serial()
              << " assigned_atom=" << assigned_.at(failure.assigned).serial();
      error(message.str());
    } catch(const std::exception& failure) {
      error(std::string(failure.what())+" step="+std::to_string(getStep()));
    }
  }
  void packCudaNeighbors(CudaNeighbors&);

  bool pbc_;
  bool serial_;
  bool invalidateList_;
  bool firstTime_;
  bool filterCandidatePairs_;
  bool useCellList_;
  bool entmax_=false;
  Assignment computeEntmax();
  double kappa_;
  double neighborCutoff_;
  double neighborSkin_;
  std::shared_ptr<NeighborList> neighborList_;
  std::vector<AtomNumber> centers_;
  std::vector<AtomNumber> assigned_;
  std::vector<double> reference_;

  static void registerCommonKeywords(Keywords&);
  static void setScalarDescription(Keywords&, const std::string&);
  static bool finiteVector(const Vector&);
  static bool finiteTensor(const Tensor&);
  static const char* invalidPairKindName(InvalidPairKind);
  std::string invalidPairMessage(const InvalidPairRecord&) const;
  void broadcastOrCheck(std::vector<double>&, unsigned, const std::string&) const;
  std::string normalizedSign(std::string) const;
  std::vector<unsigned> mapSelection(const std::vector<AtomNumber>&,
                                     const std::string&, bool) const;
  std::vector<AtomNumber> additionalAtoms_;
  std::size_t assignmentAtomCount() const {
    return centers_.size()+assigned_.size();
  }
  const std::vector<Vector>& assignmentPositions(std::vector<Vector>&) const;
  const Assignment& calculateAssignment();
  std::vector<double> defects(const Assignment&) const;
  void addAssignmentDerivatives(const Assignment&, const std::vector<double>&,
                                std::vector<Vector>&, Tensor&);
  void finishSetup(const std::string&);
  void finalize(double, std::vector<Vector>&, Tensor&);
  bool ownsDirectDerivatives() const;

public:
  explicit SoftVoronoiBase(const ActionOptions&);
  void prepare() override;
  // the assignment on the GPU is started here, see Action::launch()
  void launch() override;
  void cancelLaunch() override;
  ~SoftVoronoiBase() override;
};

void SoftVoronoiBase::registerCommonKeywords(Keywords& keys) {
  keys.add("atoms","CENTERS","Atoms that receive the smooth assignment");
  keys.add("atoms","ASSIGNED","Atoms that are distributed over CENTERS");
  keys.add("compulsory","KAPPA","Positive soft-assignment sharpness in inverse PLUMED length units");
  keys.add("compulsory","ASSIGNMENT","SOFTMAX","Normalization of distance scores, SOFTMAX or sparse ENTMAX15 (CPU)");
  keys.add("compulsory","REFERENCE",
           "One intended occupancy broadcast to all CENTERS, or one value per CENTER in CENTERS order");
  keys.add("compulsory","BACKEND","CPU","Assignment backend: CPU, CUDA, or opt-in AUTO detection");
  keys.addFlag("NO_SHARE",false,"Disable instance-local reuse of compatible assignment calculations");
  keys.addFlag("SERIAL",false,"Perform the calculation redundantly on each rank for debugging");
  keys.addFlag("NLIST",false,"Use an approximate neighbor-list truncation of the assignment candidates");
  keys.add("optional","NL_CUTOFF","Candidate cutoff in PLUMED length units; every ASSIGNED atom must retain at least one CENTER");
  keys.add("optional","NL_STRIDE","Number of steps between neighbor-list updates");
  keys.add("optional","NL_SKIN","Nonnegative Verlet buffer in PLUMED length units; requires NL_STRIDE greater than one");
}

void SoftVoronoiBase::setScalarDescription(
  Keywords& keys, const std::string& description) {
  setScalarDescriptionImpl(keys,description,0);
}

bool SoftVoronoiBase::finiteVector(const Vector& value) {
  for(unsigned i=0; i<3; ++i) {
    if(!std::isfinite(value[i])) {
      return false;
    }
  }
  return true;
}

bool SoftVoronoiBase::finiteTensor(const Tensor& value) {
  for(unsigned i=0; i<3; ++i) {
    for(unsigned j=0; j<3; ++j) {
      if(!std::isfinite(value(i,j))) {
        return false;
      }
    }
  }
  return true;
}

const char* SoftVoronoiBase::invalidPairKindName(
  const InvalidPairKind kind) {
  switch(kind) {
  case InvalidPairMapping:
    return "neighbor-list-mapping";
  case InvalidCenterCoordinate:
    return "center-coordinate-non-finite";
  case InvalidAssignedCoordinate:
    return "assigned-coordinate-non-finite";
  case InvalidPbcBoxNonFinite:
    return "pbc-box-non-finite";
  case InvalidPbcBoxDegenerate:
    return "pbc-box-degenerate";
  case InvalidDisplacement:
    return "minimum-image-displacement-non-finite";
  case InvalidLength:
    return "distance-non-finite";
  case InvalidSeparation:
    return "distance-zero-or-near-zero";
  case InvalidScore:
    return "kappa-times-distance-non-finite";
  case InvalidPairNone:
    return "none";
  }
  return "unknown";
}

std::string SoftVoronoiBase::invalidPairMessage(
  const InvalidPairRecord& record) const {
  std::ostringstream message;
  message << std::setprecision(17);
  if(record.kind==InvalidPairMapping) {
    message << "internal neighbor-list index does not map to CENTERS and ASSIGNED; ";
  } else if(record.kind==InvalidScore) {
    message << "KAPPA times a CENTER-ASSIGNED distance is too large; ";
  } else {
    message << "a CENTER-ASSIGNED distance is zero or non-finite; ";
  }
  message << "reactive Voronoi pair validation failed: category="
          << invalidPairKindName(record.kind)
          << " step=" << getStep()
          << " action=" << getLabel()
          << " pair_index=" << record.pairIndex << "(zero-based)"
          << " center_atom=";
  if(record.centerAtomSerial>0) {
    message << record.centerAtomSerial;
  } else {
    message << "unavailable";
  }
  message << " assigned_atom=";
  if(record.assignedAtomSerial>0) {
    message << record.assignedAtomSerial;
  } else {
    message << "unavailable";
  }
  message << " neighbor_indices=(" << record.firstNeighborIndex
          << "," << record.secondNeighborIndex << ")"
          << " rank=" << record.rank
          << " thread=" << record.thread
          << " coordinate_units=PLUMED-internal"
          << " center_position=(" << record.centerPosition[0]
          << "," << record.centerPosition[1]
          << "," << record.centerPosition[2] << ")"
          << " assigned_position=(" << record.assignedPosition[0]
          << "," << record.assignedPosition[1]
          << "," << record.assignedPosition[2] << ")"
          << " minimum_image_displacement=(" << record.displacement[0]
          << "," << record.displacement[1]
          << "," << record.displacement[2] << ")"
          << " length=" << record.length
          << " threshold=" << std::numeric_limits<double>::epsilon()
          << " pbc=" << (record.pbc ? "on" : "off")
          << " box_determinant=" << record.box.determinant()
          << " box=[";
  for(unsigned i=0; i<3; ++i) {
    if(i>0) {
      message << ";";
    }
    for(unsigned j=0; j<3; ++j) {
      if(j>0) {
        message << ",";
      }
      message << record.box(i,j);
    }
  }
  message << "]";
  return message.str();
}

void SoftVoronoiBase::broadcastOrCheck(std::vector<double>& keywordValues,
                                       const unsigned size,
                                       const std::string& keyword) const {
  if(keywordValues.size()==1 && size>1) {
    const double value=keywordValues[0];
    keywordValues.assign(size,value);
  }
  if(keywordValues.size()!=size) {
    error(keyword+" must contain one value or exactly "+
          std::to_string(size)+" values");
  }
  for(unsigned i=0; i<keywordValues.size(); ++i) {
    if(!std::isfinite(keywordValues[i])) {
      error(keyword+" contains a non-finite value at position "+
            std::to_string(i+1));
    }
  }
}

std::string SoftVoronoiBase::normalizedSign(std::string sign) const {
  std::transform(sign.begin(),sign.end(),sign.begin(),
  [](const char value) {
    return static_cast<char>(std::toupper(static_cast<unsigned char>(value)));
  });
  if(sign!="ALL" && sign!="POSITIVE" && sign!="NEGATIVE") {
    error("SIGN must be ALL, POSITIVE, or NEGATIVE");
  }
  return sign;
}

SoftVoronoiBase::SoftVoronoiBase(const ActionOptions& ao):
  PLUMED_COLVAR_INIT(ao),
  pbc_(true),
  serial_(false),
  invalidateList_(true),
  firstTime_(true),
  filterCandidatePairs_(false),
  useCellList_(false),
  kappa_(0.0),
  neighborCutoff_(0.0),
  neighborSkin_(0.0) {

  // Constructor responsibilities:
  // 1) Parse all user-provided keywords and atom lists.
  // 2) Normalize/validate options and numerical parameters.
  // 3) Initialize data structures used during per-step evaluation.
  // Defaults in the initializer list are conservative and are tightened
  // below once all user input has been read and checked.

  // Parse the two atom groups defining Voronoi centers and assigned atoms.
  // Validation of compatibility/cardinality is handled in subsequent checks.
  parseAtomList("CENTERS",centers_);
  parseAtomList("ASSIGNED",assigned_);
  if(centers_.empty()) {
    error("CENTERS must contain at least one atom");
  }
  if(assigned_.empty()) {
    error("ASSIGNED must contain at least one atom");
  }

  std::set<unsigned> centerIds;
  for(unsigned i=0; i<centers_.size(); ++i) {
    if(!centerIds.insert(centers_[i].index()).second) {
      error("CENTERS contains duplicate atoms");
    }
  }
  std::set<unsigned> assignedIds;
  for(unsigned i=0; i<assigned_.size(); ++i) {
    if(!assignedIds.insert(assigned_[i].index()).second) {
      error("ASSIGNED contains duplicate atoms");
    }
    if(centerIds.count(assigned_[i].index())>0) {
      error("CENTERS and ASSIGNED must be disjoint");
    }
  }

  parse("KAPPA",kappa_);
  if(!std::isfinite(kappa_) || kappa_<=0.0) {
    error("KAPPA must be finite and positive");
  }
  parseVector("REFERENCE",reference_);
  broadcastOrCheck(reference_,centers_.size(),"REFERENCE");

  parse("BACKEND",backend_);
  std::transform(backend_.begin(),backend_.end(),backend_.begin(),
  [](const char value) {
    return static_cast<char>(std::toupper(static_cast<unsigned char>(value)));
  });
  if(backend_!="CPU" && backend_!="CUDA" && backend_!="AUTO") {
    error("BACKEND must be CPU, CUDA or AUTO");
  }
  if(backend_=="CUDA" && comm.Get_size()!=1) {
    error("CUDA prototype requires a single MPI rank");
  }
  parseFlag("NO_SHARE",noShare_);
  parseFlag("SERIAL",serial_);
  bool noPbc=false;
  parseFlag("NOPBC",noPbc);
  pbc_=!noPbc;

  bool useNeighborList=false;
  double neighborCutoff=0.0;
  double neighborSkin=0.0;
  int neighborStride=0;
  parseFlag("NLIST",useNeighborList);
  std::string method;
  parse("ASSIGNMENT",method);
  if(method!="SOFTMAX" && method!="ENTMAX15") {
    error("ASSIGNMENT must be SOFTMAX or ENTMAX15");
  }
  entmax_=method=="ENTMAX15";
  if(entmax_) {
    if(backend_=="CUDA") {
      error("ENTMAX15 requires the CPU backend");
    }
    // Each rank evaluates complete columns. Do not sum replicated derivatives.
    serial_=true;
    if(useNeighborList) {
      error("ENTMAX15 selects its own exact search and cannot use NLIST");
    }
  }
  if(useNeighborList) {
    parse("NL_CUTOFF",neighborCutoff);
    parse("NL_STRIDE",neighborStride);
    parse("NL_SKIN",neighborSkin);
    if(!std::isfinite(neighborCutoff) || neighborCutoff<=0.0) {
      error("NL_CUTOFF must be finite and positive");
    }
    if(neighborStride<=0) {
      error("NL_STRIDE must be positive");
    }
    if(!std::isfinite(neighborSkin) || neighborSkin<0.0) {
      error("NL_SKIN must be finite and nonnegative");
    }
    if(neighborSkin>0.0 && neighborStride==1) {
      error("NL_SKIN requires NL_STRIDE greater than one");
    }
  } else {
    for(const std::string key : {
          "NL_CUTOFF","NL_STRIDE","NL_SKIN"
        }) {
      if(!getKeyword(key).empty()) {
        error(key+" requires NLIST");
      }
    }
  }

  if(useNeighborList) {
    neighborCutoff_=neighborCutoff;
    neighborSkin_=neighborSkin;
    filterCandidatePairs_=neighborSkin_>0.0 || neighborStride>1;
    const double candidateCutoff=neighborCutoff_+neighborSkin_;
    if(!std::isfinite(candidateCutoff)) {
      error("NL_CUTOFF plus NL_SKIN must be finite");
    }
    const unsigned neighborThreads=serial_ ? 1 :
                                   std::max(1U,OpenMP::getNumThreads());
    const unsigned long long fullPairCount=
      static_cast<unsigned long long>(centers_.size())*assigned_.size();
    const bool requestCellList=pbc_ &&
                               fullPairCount>=32768ULL*neighborThreads;
    neighborList_=makeCandidateNeighborList<NeighborList>(
                    centers_,assigned_,serial_,pbc_,getPbc(),comm,
                    candidateCutoff,neighborStride,requestCellList,
                    useCellList_);
    if(neighborSkin_>0.0) {
      // the list is also updated when an atom moves by more than half the skin
      neighborList_->setSkin(neighborSkin_);
    }
    filterCandidatePairs_=filterCandidatePairs_ || useCellList_;
  } else if(!entmax_) {
    neighborList_=Tools::make_unique<NeighborList>(
                    centers_,assigned_,serial_,false,pbc_,getPbc(),comm);
  }
}

std::vector<unsigned> SoftVoronoiBase::mapSelection(
  const std::vector<AtomNumber>& atoms, const std::string& keyword,
  const bool defaultAll) const {
  std::vector<unsigned> mapped;
  if(atoms.empty()) {
    if(!defaultAll) {
      error(keyword+" must contain at least one atom");
    }
    mapped.resize(centers_.size());
    for(unsigned i=0; i<centers_.size(); ++i) {
      mapped[i]=i;
    }
    return mapped;
  }

  std::set<unsigned> ids;
  for(unsigned i=0; i<atoms.size(); ++i) {
    if(!ids.insert(atoms[i].index()).second) {
      error(keyword+" contains duplicate atoms");
    }
    const std::vector<AtomNumber>::const_iterator found=
      std::find(centers_.begin(),centers_.end(),atoms[i]);
    if(found==centers_.end()) {
      error("every atom in "+keyword+" must also be present in CENTERS");
    }
    mapped.push_back(static_cast<unsigned>(found-centers_.begin()));
  }
  return mapped;
}

void SoftVoronoiBase::finishSetup(const std::string& displayName) {
  checkRead();
  // Compatible actions share the candidate-list history as well as each evaluation.
  // The cutoff and skin are exact cache keys: even a small change can select a different pair.
  if(!noShare_) {
    for(auto* other: plumed.getActionSet().select<SoftVoronoiBase*>()) {
      if(other->shared_ && other->centers_==centers_ &&
          other->assigned_==assigned_ && other->pbc_==pbc_ &&
          other->serial_==serial_ && other->backend_==backend_ &&
          std::tie(other->neighborCutoff_,other->neighborSkin_)==
          std::tie(neighborCutoff_,neighborSkin_) &&
          other->entmax_==entmax_ &&
          (entmax_ || other->neighborList_->getStride()==neighborList_->getStride()) &&
          other->useCellList_==useCellList_) {
        shared_=other->shared_;
        ++shared_->consumers;
        // Use the same ordering as the assignment cache for exact KAPPA keys.
        const auto less=shared_->assignments.key_comp();
        shared_->mixedKappa=shared_->mixedKappa ||
                            less(shared_->firstKappa,kappa_) ||
                            less(kappa_,shared_->firstKappa);
        neighborList_=other->neighborList_;
        log.printf("  sharing reactive Voronoi geometry with %s\n",other->getLabel().c_str());
        break;
      }
    }
    if(!shared_) {
      shared_=std::make_shared<SharedEvaluation>();
      shared_->firstKappa=kappa_;
    }
  }
  addValueWithDerivatives();
  setNotPeriodic();
  if(!entmax_ && backend_!="CPU") {
    // the assignment on the GPU is started as soon as the atoms are available
    setLaunchable();
  }
  auto atoms=centers_;
  atoms.insert(atoms.end(),assigned_.begin(),assigned_.end());
  if(entmax_) {
    logBackend("CPU","Entmax15 with automatic support search");
  }
  atoms.insert(atoms.end(),additionalAtoms_.begin(),additionalAtoms_.end());
  if(atoms.size()>(std::numeric_limits<int>::max()-10)/3) {
    error("Reactive Voronoi exceeds the atom derivative index range");
  }
  requestAtoms(atoms);
  log.printf("  %s assigns %u atoms over %u centers with kappa %g\n",
             displayName.c_str(),static_cast<unsigned>(assigned_.size()),
             static_cast<unsigned>(centers_.size()),kappa_);
  if(neighborList_ && neighborList_->getStride()>0) {
    log.printf("  neighbor cutoff %g skin %g stride %u using %s\n",
               neighborCutoff_,neighborSkin_,neighborList_->getStride(),
               useCellList_ ? "link cells" : "a pair scan");
  }
}

void SoftVoronoiBase::prepare() {
  if(neighborList_ && neighborList_->getStride()>0) {
    // The complete atom request, including external anchors, is fixed at setup.
    invalidateList_=firstTime_ || getExchangeStep() ||
                    getStep()%neighborList_->getStride()==0;
    // Keep firstTime_ until a list has actually been used by calculate().
    // Repeated preparation must not cancel a pending post-trial rebuild.
  }
}

// NeighborList requires exactly its requested positions. Reuse the original
// vector unless a reduction appended geometry-only atoms after ASSIGNED.
const std::vector<Vector>& SoftVoronoiBase::assignmentPositions(std::vector<Vector>& prefix) const {
  const auto& positions=getPositions();
  if(additionalAtoms_.empty()) {
    return positions;
  }
  prefix.assign(positions.begin(),positions.begin()+assignmentAtomCount());
  return prefix;
}

SoftVoronoiBase::~SoftVoronoiBase() {
  log.printf("  reactive Voronoi %s: assignments=%lu cache_hits=%lu geometry_hits=%lu\n",
             getLabel().c_str(),evaluations_,hits_,geometryHits_);
}

bool SoftVoronoiBase::sharedCoordinatesMatch() const {
  if(!shared_->valid || shared_->step!=getStep() ||
      shared_->evaluation!=getEvaluationId() ||
      shared_->positions.size()!=assignmentAtomCount()) {
    return false;
  }
  const auto& positions=getPositions();
  for(unsigned i=0; i<shared_->positions.size(); ++i) {
    for(unsigned k=0; k<3; ++k) {
      if(positions[i][k]!=shared_->positions[i][k]) {
        return false;
      }
    }
  }
  const Tensor& box=getPbc().getBox();
  for(unsigned i=0; i<3; ++i) {
    for(unsigned j=0; j<3; ++j) {
      if(box(i,j)!=shared_->box(i,j)) {
        return false;
      }
    }
  }
  return true;
}

void SoftVoronoiBase::finishAssignment(Assignment& assignment) {
  if(assignment.pending) {
    assignment.pending=false;
    callBackend([&]() {
      assignment.cuda->finishForward(assignment.occupancy.data());
    });
  }
}

// The cache of the shared evaluation is emptied when the positions or the box change
void SoftVoronoiBase::resetSharedEvaluation() {
  shared_->valid=false;
  shared_->geometry.clear();
  shared_->assignments.clear();
  shared_->positions.assign(getPositions().begin(),getPositions().begin()+assignmentAtomCount());
  shared_->box=getPbc().getBox();
  shared_->step=getStep();
  shared_->evaluation=getEvaluationId();
}

void SoftVoronoiBase::launch() {
  // only the assignment is started: its derivatives need the value of the action
  if(!shared_ || shared_->consumers==1) {
    independent_=computeAssignment(false);
    evaluations_+=independent_.pending ? 1 : 0;
    return;
  }
  if(!sharedCoordinatesMatch()) {
    resetSharedEvaluation();
  } else if(shared_->assignments.count(kappa_)) {
    // started (or computed) by another action
    return;
  }
  Assignment result=computeAssignment(false);
  if(result.pending) {
    ++evaluations_;
    shared_->assignments.emplace(kappa_,std::move(result));
    shared_->valid=true;
  }
}

void SoftVoronoiBase::cancelLaunch() {
  // the atoms have been moved after launch(): the assignment is computed again (the work queued
  // by launch() comes first on the same stream). A shared one is discarded when the positions differ
  if(!shared_ || shared_->consumers==1) {
    independent_.pending=false;
  }
}

const SoftVoronoiBase::Assignment& SoftVoronoiBase::calculateAssignment() {
  if(!shared_ || shared_->consumers==1) {
    // launch() started it, if it is pending
    if(!independent_.pending) {
      ++evaluations_;
      independent_=computeAssignment();
    }
    finishAssignment(independent_);
    firstTime_=isGeometryTrial();
    return independent_;
  }
  if(!sharedCoordinatesMatch()) {
    resetSharedEvaluation();
  } else {
    const auto found=shared_->assignments.find(kappa_);
    if(found!=shared_->assignments.end()) {
      if(found->second.pending) {
        finishAssignment(found->second);
      } else {
        ++hits_;
      }
      firstTime_=false;
      return found->second;
    }
  }
  ++evaluations_;
  Assignment result=computeAssignment();
  auto inserted=shared_->assignments.emplace(kappa_,std::move(result));
  shared_->valid=true;
  firstTime_=false;
  return inserted.first->second;
}

void SoftVoronoiBase::logBackend(const std::string& selected,
                                 const std::string& reason) {
  const std::string message=selected+" ("+reason+")";
  if(message!=lastBackendMessage_) {
    log.printf("  reactive Voronoi %s requested %s; selected %s\n",
               getLabel().c_str(),backend_.c_str(),message.c_str());
    lastBackendMessage_=message;
  }
}

std::shared_ptr<ReactiveVoronoiBackend> SoftVoronoiBase::cudaContext() {
  if(backend_=="CPU") {
    logBackend("CPU","shared evaluation enabled unless NO_SHARE is set");
    return nullptr;
  }
  std::string unsupported;
  if(comm.Get_size()!=1) {
    unsupported="multiple MPI ranks";
  } else if(pbc_) {
    const Tensor& box=getPbc().getBox();
    const double determinant=box.determinant();
    if(!getPbc().isSet() || !std::isfinite(determinant) || std::fabs(determinant)<=1.0e-14) {
      error("non-finite or degenerate periodic box at step="+std::to_string(getStep()));
    }
    for(unsigned i=0; i<3; ++i) {
      if(!std::isfinite(box(i,i)) || box(i,i)<=0) {
        unsupported="PBC requires a finite positive orthorhombic box";
      }
      for(unsigned j=0; j<3; ++j) {
        if(i!=j && box(i,j)!=0) {
          unsupported="triclinic PBC requires the CPU backend";
        }
      }
    }
  }
  if(!unsupported.empty()) {
    if(backend_=="CUDA") {
      error("CUDA backend does not support "+unsupported);
    }
    logBackend("CPU",unsupported);
    return nullptr;
  }
  if(!autoCudaFailure_.empty()) {
    logBackend("CPU",autoCudaFailure_);
    return nullptr;
  }
  auto& context=shared_ ? shared_->cuda[kappa_] : independentCuda_;
  if(!context) {
    try {
      const auto& images=plumed.getLoadedLibraryHandles();
      const auto& registry=reactiveVoronoiBackendRegister();
      if(!registry.check(images,"CUDA")) {
        throw std::runtime_error("No CUDA Voronoi backend is available: it is in the gpu_voronoi module (--enable-modules=+gpu_voronoi, or the extension).");
      }
      const auto create=registry.get(images,"CUDA");
      context=create(centers_.size(),assigned_.size(),plumed.getGpuDeviceId());
    } catch(const std::exception& failure) {
      if(backend_=="CUDA") {
        error(std::string("CUDA initialization failed: ")+failure.what());
      }
      autoCudaFailure_=std::string("AUTO initialization fallback: ")+failure.what();
      logBackend("CPU",autoCudaFailure_);
      return nullptr;
    }
  }
  const std::string device="device "+std::to_string(context->device());
  logBackend("CUDA",device+(neighborCutoff_>0 ? "; NLIST assignment and assignment derivatives" :
                            "; assignment and assignment derivatives"));
  return context;
}

void SoftVoronoiBase::packCudaNeighbors(CudaNeighbors& neighbors) {
  const auto count=neighborList_->size();
  if(count>static_cast<unsigned>(std::numeric_limits<int>::max())) {
    error("CUDA NLIST exceeds the supported number of candidate pairs");
  }
  neighbors.offsets.assign(assigned_.size()+1,0);
  for(unsigned p=0; p<count; ++p) {
    const auto pair=neighborList_->getClosePair(p);
    if(pair.first>=centers_.size() || pair.second<centers_.size() ||
        pair.second-centers_.size()>=assigned_.size()) {
      error("internal CUDA NLIST pair mapping is invalid");
    }
    ++neighbors.offsets[pair.second-centers_.size()+1];
  }
  std::partial_sum(neighbors.offsets.begin(),neighbors.offsets.end(),neighbors.offsets.begin());
  auto cursor=neighbors.offsets;
  neighbors.centers.resize(count);
  for(unsigned p=0; p<count; ++p) {
    const auto pair=neighborList_->getClosePair(p);
    neighbors.centers[cursor[pair.second-centers_.size()]++]=pair.first;
  }
}

// Both CPU paths use the same shifted scores and summation order. A term
// with score <= -2 vanishes throughout the bracket, including its endpoints.
template<class Column, class Score>
static double entmaxThreshold(const Column& column, Score score) {
  if(column.size()==1) {
    return -2.0;
  }
  double lower=-2.0, upper=0.0;
  for(unsigned iteration=0; iteration<64; ++iteration) {
    const double threshold=0.5*(lower+upper);
    double total=0.0;
    for(const auto& entry: column) {
      const double root=std::max(0.0,0.5*(score(entry)-threshold));
      total+=root*root;
    }
    if(total>1.0) {
      lower=threshold;
    } else {
      upper=threshold;
    }
  }
  return 0.5*(lower+upper);
}

static bool voronoiDiagonalBox(const Tensor& box) {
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

SoftVoronoiBase::Assignment SoftVoronoiBase::computeEntmax() {
  const auto& positions=getPositions();
  const Tensor box=getPbc().getBox();
  double numericalScale=std::max(1.0,1.0/kappa_);
  for(const auto& position: positions) {
    if(!finiteVector(position)) {
      error("ENTMAX15 encountered non-finite coordinates");
    }
    for(unsigned axis=0; axis<3; ++axis) {
      numericalScale=std::max(numericalScale,std::fabs(position[axis]));
    }
  }
  if(pbc_) {
    if(!getPbc().isSet() || !finiteTensor(box)) {
      error("ENTMAX15 requires a finite periodic box");
    }
    const double volume=box.determinant();
    if(!std::isfinite(volume) || std::fabs(volume)<=1.e-14) {
      error("ENTMAX15 requires a nondegenerate periodic box");
    }
    for(unsigned axis=0; axis<3; ++axis) {
      numericalScale=std::max(numericalScale,box(axis,axis));
    }
  }
  const double guard=128*std::numeric_limits<double>::epsilon()*numericalScale;
  const auto displacement=[&](const Vector& first, const Vector& second) {
    return pbc_ ? pbcDistance(first,second) : delta(first,second);
  };
  const auto pairGeometry=[&](const unsigned i, const unsigned j) {
    PairData pair= {};
    pair.center=i;
    pair.assigned=j;
    pair.distance=displacement(positions[i],positions[centers_.size()+j]);
    pair.length=pair.distance.modulo();
    if(!finiteVector(pair.distance) || !std::isfinite(pair.length) ||
        pair.length<=std::numeric_limits<double>::epsilon()) {
      error("ENTMAX15 encountered invalid CENTER/ASSIGNED separation");
    }
    pair.score=-kappa_*pair.length;
    if(!std::isfinite(pair.score)) {
      error("ENTMAX15 encountered non-finite score");
    }
    return pair;
  };
  Assignment result;
  result.occupancy.assign(centers_.size(),0.0);
  const auto accumulateColumn=[&](std::vector<PairData> column) {
    double maximum=-std::numeric_limits<double>::infinity();
    for(const auto& pair: column) {
      maximum=std::max(maximum,pair.score);
    }
    // A shifted score <= -2 cannot enter Entmax15 support. This is an exact
    // mathematical support test, not a numerical small-weight threshold.
    column.erase(std::remove_if(column.begin(),column.end(),[&](const PairData& pair) {
      return pair.score-maximum<=-2.0;
    }),column.end());
    if(column.size()==1) {
      // All other shifted scores are <= -2, so this column is exactly one-hot.
      // The assignment Jacobian vanishes for a one-hot column.
      result.occupancy[column.front().center]+=1.0;
      return;
    }
    const double threshold=entmaxThreshold(column,[maximum](const PairData& pair) {
      return pair.score-maximum;
    });
    for(auto& pair: column) {
      const double root=std::max(0.0,0.5*(pair.score-maximum-threshold));
      pair.weight=root*root;
      result.occupancy[pair.center]+=pair.weight;
      if(pair.weight>0.0) {
        result.pairs.push_back(pair);
      }
    }
  };
  // The radius affects the work only. In a periodic box try at least
  // the mean site spacing. Strains can make an initially diagonal box
  // triclinic, in which case we deliberately use the complete scan.
  ReactiveVoronoiCells cells;
  double radius=4.0/kappa_;
  if(!pbc_ || voronoiDiagonalBox(box)) {
    if(pbc_) {
      radius=std::max(radius,std::cbrt(box.determinant()/centers_.size()));
    }
    cells.build({positions.data(),centers_.size()},getPbc(),pbc_,radius,guard,numericalScale);
  }
  for(unsigned j=0; j<assigned_.size(); ++j) {
    std::vector<PairData> column;
    if(cells.enabled()) {
      const auto& candidates=cells.candidates(positions[centers_.size()+j]);
      double nearest=std::numeric_limits<double>::infinity();
      column.reserve(candidates.size());
      for(const unsigned i: candidates) {
        column.push_back(pairGeometry(i,j));
        nearest=std::min(nearest,column.back().length);
      }
      // Any omitted center is at least radius away. A gap of 2/kappa
      // proves both its weight and its first derivatives are zero.
      if(nearest+2.0/kappa_+guard<radius) {
        accumulateColumn(std::move(column));
        continue;
      }
      column.clear();
    }
    column.reserve(centers_.size());
    for(unsigned i=0; i<centers_.size(); ++i) {
      column.push_back(pairGeometry(i,j));
    }
    accumulateColumn(std::move(column));
  }
  return result;
}

SoftVoronoiBase::Assignment SoftVoronoiBase::computeAssignment(const bool wait) {
  if(entmax_) {
    return computeEntmax();
  }
  const auto context=cudaContext();
  if(!context && !wait) {
    return Assignment();
  }
  auto& neighbors=shared_ ? shared_->cudaNeighbors : independentCudaNeighbors_;
  // CPU and CUDA use the same rebuild and safe-skin criteria.
  if(neighborList_->getStride()>0 && !(shared_ && shared_->valid)) {
    std::vector<Vector> prefix;
    const auto& positions=assignmentPositions(prefix);
    // The first consumer after a trial may have been inactive during it.
    if(invalidateList_ || (shared_ && shared_->trialList) || isGeometryTrial() ||
        (neighborSkin_>0.0 && neighborList_->needsUpdate(positions,getPbc()))) {
      neighborList_->update(positions,getPbc());
      if(shared_) {
        shared_->trialList=isGeometryTrial();
      }
      ++neighbors.version;
      neighbors.offsets.clear();
    }
  }
  if(context) {
    Assignment result;
    result.cuda=context;
    result.occupancy.resize(centers_.size());
    std::vector<double> positions(3*assignmentAtomCount());
    for(unsigned atom=0; atom<assignmentAtomCount(); ++atom) {
      for(unsigned axis=0; axis<3; ++axis) {
        positions[3*atom+axis]=getPosition(atom)[axis];
      }
    }
    if(neighborCutoff_>0 && neighbors.offsets.empty()) {
      packCudaNeighbors(neighbors);
    }
    callBackend([&]() {
      if(neighborCutoff_>0) {
        const double cutoff=filterCandidatePairs_ ? neighborCutoff_ :
                            std::numeric_limits<double>::infinity();
        context->forwardNeighbors(positions.data(),getPbc(),pbc_,kappa_,
                                  cutoff,neighbors.offsets,neighbors.centers,neighbors.version);
      } else {
        context->forward(positions.data(),getPbc(),pbc_,kappa_);
      }
    });
    result.pending=true;
    if(wait) {
      finishAssignment(result);
    }
    return result;
  }
  // Split candidate pairs into contiguous MPI-owned ranges.
  const unsigned numberOfPairs=neighborList_->size();
  const unsigned stride=serial_ ? 1 : comm.Get_size();
  const unsigned rank=serial_ ? 0 : comm.Get_rank();
  const unsigned communicatorRank=comm.Get_rank();
  const unsigned pairsPerRank=(numberOfPairs+stride-1)/stride;
  const unsigned start=std::min(rank*pairsPerRank,numberOfPairs);
  const unsigned end=std::min(start+pairsPerRank,numberOfPairs);
  const unsigned localPairCount=end-start;
  const double negativeInfinity=-std::numeric_limits<double>::infinity();

  Assignment result;
  const bool reuseGeometry=shared_ && shared_->valid &&
                           shared_->geometry.size()==localPairCount;
  if(reuseGeometry) {
    ++geometryHits_;
  }
  unsigned numberOfThreads=1;
#ifdef _OPENMP
  numberOfThreads=OpenMP::getGoodNumThreads(
                    static_cast<PairData*>(nullptr),localPairCount);
#endif
  std::vector<double> maximumScore(
    numberOfThreads*assigned_.size(),negativeInfinity);
  std::vector<InvalidPairRecord> threadFailures(numberOfThreads);
  const Tensor currentBox=getPbc().getBox();
  const double currentBoxDeterminant=currentBox.determinant();
  InvalidPairKind boxFailure=InvalidPairNone;
  if(pbc_) {
    if(!finiteTensor(currentBox) ||
        !std::isfinite(currentBoxDeterminant)) {
      boxFailure=InvalidPbcBoxNonFinite;
    } else if(!getPbc().isSet() ||
              std::fabs(currentBoxDeterminant)<=1.0e-14) {
      boxFailure=InvalidPbcBoxDegenerate;
    }
  }

  // Evaluate retained pairs and collect per-thread shifted-softmax maxima.
  const auto evaluatePair=[&](const unsigned pairIndex,
  const unsigned thread, PairData& pair) {
    const std::pair<unsigned,unsigned> pairIndexes=
      neighborList_->getClosePair(pairIndex);
    bool mappingValid=false;
    bool positionsAvailable=false;
    bool displacementAvailable=false;
    bool lengthAvailable=false;
    Vector centerPosition;
    Vector assignedPosition;
    const auto recordFailure=[&](const InvalidPairKind kind) {
      InvalidPairRecord failure;
      failure.kind=kind;
      failure.pairIndex=pairIndex;
      failure.firstNeighborIndex=pairIndexes.first;
      failure.secondNeighborIndex=pairIndexes.second;
      failure.rank=communicatorRank;
      failure.thread=thread;
      failure.pbc=pbc_;
      failure.box=currentBox;
      if(mappingValid) {
        failure.centerAtomSerial=centers_[pair.center].serial();
        failure.assignedAtomSerial=assigned_[pair.assigned].serial();
      }
      if(positionsAvailable) {
        failure.centerPosition=centerPosition;
        failure.assignedPosition=assignedPosition;
      }
      if(displacementAvailable) {
        failure.displacement=pair.distance;
      }
      if(lengthAvailable) {
        failure.length=pair.length;
      }
      if(failure.pairIndex<threadFailures[thread].pairIndex) {
        threadFailures[thread]=failure;
      }
    };
    if(pairIndexes.first>=centers_.size() ||
        pairIndexes.second<centers_.size()) {
      recordFailure(InvalidPairMapping);
      return;
    }
    pair.center=pairIndexes.first;
    pair.assigned=pairIndexes.second-centers_.size();
    if(pair.assigned>=assigned_.size()) {
      recordFailure(InvalidPairMapping);
      return;
    }
    mappingValid=true;
    centerPosition=getPosition(pairIndexes.first);
    assignedPosition=getPosition(pairIndexes.second);
    positionsAvailable=true;
    if(!finiteVector(centerPosition)) {
      recordFailure(InvalidCenterCoordinate);
      return;
    }
    if(!finiteVector(assignedPosition)) {
      recordFailure(InvalidAssignedCoordinate);
      return;
    }
    if(boxFailure!=InvalidPairNone) {
      recordFailure(boxFailure);
      return;
    }
    pair.distance=reuseGeometry ? shared_->geometry[pairIndex-start].distance :
                  (pbc_ ? pbcDistance(centerPosition,assignedPosition) :
                   delta(centerPosition,assignedPosition));
    displacementAvailable=true;
    if(!finiteVector(pair.distance)) {
      recordFailure(InvalidDisplacement);
      return;
    }
    pair.length=reuseGeometry ? shared_->geometry[pairIndex-start].length :
                pair.distance.modulo();
    lengthAvailable=true;
    if(!std::isfinite(pair.length)) {
      recordFailure(InvalidLength);
      return;
    }
    if(pair.length<=std::numeric_limits<double>::epsilon()) {
      recordFailure(InvalidSeparation);
      return;
    }
    if(filterCandidatePairs_ && pair.length>neighborCutoff_) {
      pair.score=std::numeric_limits<double>::quiet_NaN();
      return;
    }
    pair.score=-kappa_*pair.length;
    if(!std::isfinite(pair.score)) {
      recordFailure(InvalidScore);
      return;
    }
    pair.weight=0.0;
    const unsigned maximumIndex=thread*assigned_.size()+pair.assigned;
    maximumScore[maximumIndex]=
      std::max(maximumScore[maximumIndex],pair.score);
  };

  if(numberOfThreads==1) {
    result.pairs.reserve(localPairCount);
    for(unsigned pairIndex=start; pairIndex<end; ++pairIndex) {
      PairData pair= {};
      evaluatePair(pairIndex,0,pair);
      result.pairs.push_back(pair);
    }
  } else {
    result.pairs.resize(localPairCount);
    #pragma omp parallel for num_threads(numberOfThreads)
    for(unsigned pairIndex=start; pairIndex<end; ++pairIndex) {
      evaluatePair(pairIndex,OpenMP::getThreadNum(),
                   result.pairs[pairIndex-start]);
    }
  }

  // Reduce thread-local failures and maxima before the MPI maximum reduction.
  InvalidPairRecord localFailure;
  for(unsigned thread=0; thread<numberOfThreads; ++thread) {
    if(threadFailures[thread].pairIndex<localFailure.pairIndex) {
      localFailure=threadFailures[thread];
    }
    if(thread>0) {
      for(unsigned j=0; j<assigned_.size(); ++j) {
        maximumScore[j]=
          std::max(maximumScore[j],maximumScore[thread*assigned_.size()+j]);
      }
    }
  }

  // Reuse the existing maximum collective to select the globally first bad
  // pair.  A zero key means success; larger keys correspond to smaller pair
  // indices, so MPI_MAX selects the same pair independently of rank layout.
  std::vector<double> rankMaximum(assigned_.size()+1,negativeInfinity);
  for(unsigned j=0; j<assigned_.size(); ++j) {
    rankMaximum[j]=maximumScore[j];
  }
  rankMaximum.back()=localFailure.kind==InvalidPairNone ? 0.0 :
                     static_cast<double>(numberOfPairs-localFailure.pairIndex);
  if(!serial_ && comm.Get_size()>1) {
    comm.Max(&rankMaximum[0],static_cast<int>(rankMaximum.size()));
  }
  for(unsigned j=0; j<assigned_.size(); ++j) {
    maximumScore[j]=rankMaximum[j];
  }

  if(rankMaximum.back()>0.0) {
    const unsigned errorKey=static_cast<unsigned>(rankMaximum.back());
    const unsigned globalPairIndex=numberOfPairs-errorKey;
    const unsigned reportingRank=(!serial_ && comm.Get_size()>1) ?
                                 globalPairIndex/pairsPerRank : communicatorRank;
    InvalidPairRecord selectedFailure;
    if(communicatorRank==reportingRank) {
      for(unsigned thread=0; thread<numberOfThreads; ++thread) {
        if(threadFailures[thread].pairIndex==globalPairIndex) {
          selectedFailure=threadFailures[thread];
          break;
        }
      }
    }

    unsigned metadata[9]= {0,0,0,0,0,0,0,0,0};
    double details[19]= {0.0};
    if(communicatorRank==reportingRank &&
        selectedFailure.kind!=InvalidPairNone) {
      metadata[0]=static_cast<unsigned>(selectedFailure.kind);
      metadata[1]=selectedFailure.pairIndex;
      metadata[2]=selectedFailure.firstNeighborIndex;
      metadata[3]=selectedFailure.secondNeighborIndex;
      metadata[4]=selectedFailure.centerAtomSerial;
      metadata[5]=selectedFailure.assignedAtomSerial;
      metadata[6]=selectedFailure.rank;
      metadata[7]=selectedFailure.thread;
      metadata[8]=selectedFailure.pbc ? 1U : 0U;
      for(unsigned i=0; i<3; ++i) {
        details[i]=selectedFailure.centerPosition[i];
        details[3+i]=selectedFailure.assignedPosition[i];
        details[6+i]=selectedFailure.displacement[i];
      }
      details[9]=selectedFailure.length;
      for(unsigned i=0; i<3; ++i) {
        for(unsigned j=0; j<3; ++j) {
          details[10+3*i+j]=selectedFailure.box(i,j);
        }
      }
    }
    if(!serial_ && comm.Get_size()>1) {
      comm.Bcast(metadata,9,static_cast<int>(reportingRank));
      comm.Bcast(details,19,static_cast<int>(reportingRank));
    }
    selectedFailure.kind=static_cast<InvalidPairKind>(metadata[0]);
    selectedFailure.pairIndex=metadata[1];
    selectedFailure.firstNeighborIndex=metadata[2];
    selectedFailure.secondNeighborIndex=metadata[3];
    selectedFailure.centerAtomSerial=metadata[4];
    selectedFailure.assignedAtomSerial=metadata[5];
    selectedFailure.rank=metadata[6];
    selectedFailure.thread=metadata[7];
    selectedFailure.pbc=metadata[8]!=0;
    for(unsigned i=0; i<3; ++i) {
      selectedFailure.centerPosition[i]=details[i];
      selectedFailure.assignedPosition[i]=details[3+i];
      selectedFailure.displacement[i]=details[6+i];
    }
    selectedFailure.length=details[9];
    for(unsigned i=0; i<3; ++i) {
      for(unsigned j=0; j<3; ++j) {
        selectedFailure.box(i,j)=details[10+3*i+j];
      }
    }
    if(selectedFailure.kind==InvalidPairNone ||
        selectedFailure.pairIndex!=globalPairIndex) {
      error("internal error while selecting the first invalid reactive Voronoi pair");
    }
    error(invalidPairMessage(selectedFailure));
  }

  if(shared_ && shared_->mixedKappa && !reuseGeometry) {
    shared_->geometry=result.pairs;
  }
  if(filterCandidatePairs_) {
    result.pairs.erase(
      std::remove_if(result.pairs.begin(),result.pairs.end(),
    [](const PairData& pair) {
      return std::isnan(pair.score);
    }),result.pairs.end());
  }
  for(unsigned j=0; j<assigned_.size(); ++j) {
    if(!std::isfinite(maximumScore[j])) {
      error("an ASSIGNED atom has no CENTER inside the candidate list");
    }
  }

  // Form stable exponential weights and normalize each assigned atom.
  std::vector<double> normalization(assigned_.size(),0.0);
  if(numberOfThreads==1) {
    for(unsigned p=0; p<result.pairs.size(); ++p) {
      PairData& pair=result.pairs[p];
      pair.weight=std::exp(pair.score-maximumScore[pair.assigned]);
      normalization[pair.assigned]+=pair.weight;
    }
  } else {
    std::vector<double> threadNormalization(
      numberOfThreads*assigned_.size(),0.0);
    #pragma omp parallel for num_threads(numberOfThreads)
    for(unsigned p=0; p<result.pairs.size(); ++p) {
      const unsigned thread=OpenMP::getThreadNum();
      PairData& pair=result.pairs[p];
      pair.weight=std::exp(pair.score-maximumScore[pair.assigned]);
      threadNormalization[thread*assigned_.size()+pair.assigned]+=
        pair.weight;
    }
    for(unsigned thread=0; thread<numberOfThreads; ++thread) {
      for(unsigned j=0; j<assigned_.size(); ++j) {
        normalization[j]+=
          threadNormalization[thread*assigned_.size()+j];
      }
    }
  }
  if(!serial_ && comm.Get_size()>1) {
    comm.Sum(&normalization[0],static_cast<int>(normalization.size()));
  }
  for(unsigned j=0; j<normalization.size(); ++j) {
    if(!std::isfinite(normalization[j]) || normalization[j]<=0.0) {
      error("soft-assignment normalization is zero or non-finite");
    }
  }

  // Reduce normalized weights into center occupancies.
  result.occupancy.assign(centers_.size(),0.0);
  if(numberOfThreads==1) {
    for(unsigned p=0; p<result.pairs.size(); ++p) {
      PairData& pair=result.pairs[p];
      pair.weight/=normalization[pair.assigned];
      result.occupancy[pair.center]+=pair.weight;
    }
  } else {
    std::vector<double> threadOccupancy(
      numberOfThreads*centers_.size(),0.0);
    #pragma omp parallel for num_threads(numberOfThreads)
    for(unsigned p=0; p<result.pairs.size(); ++p) {
      const unsigned thread=OpenMP::getThreadNum();
      PairData& pair=result.pairs[p];
      pair.weight/=normalization[pair.assigned];
      threadOccupancy[thread*centers_.size()+pair.center]+=
        pair.weight;
    }
    for(unsigned thread=0; thread<numberOfThreads; ++thread) {
      for(unsigned i=0; i<centers_.size(); ++i) {
        result.occupancy[i]+=
          threadOccupancy[thread*centers_.size()+i];
      }
    }
  }
  if(!serial_ && comm.Get_size()>1) {
    comm.Sum(&result.occupancy[0],
             static_cast<int>(result.occupancy.size()));
  }
  return result;
}

std::vector<double> SoftVoronoiBase::defects(
  const Assignment& assignment) const {
  std::vector<double> result(centers_.size(),0.0);
  for(unsigned i=0; i<centers_.size(); ++i) {
    result[i]=assignment.occupancy[i]-reference_[i];
  }
  return result;
}

void SoftVoronoiBase::addAssignmentDerivatives(
  const Assignment& assignment,
  const std::vector<double>& derivativeByDefect,
  std::vector<Vector>& derivatives, Tensor& virial) {
  if(derivativeByDefect.size()!=centers_.size()) {
    error("internal defect derivative has the wrong size");
  }

  if(assignment.cuda) {
    std::vector<double> gradient(3*assignmentAtomCount());
    double boxGradient[9];
    try {
      assignment.cuda->backward(derivativeByDefect.data(),gradient.data(),boxGradient);
    } catch(const std::exception& failure) {
      error(std::string(failure.what())+" step="+std::to_string(getStep()));
    }
    for(unsigned i=0; i<assignmentAtomCount(); ++i)
      for(unsigned k=0; k<3; ++k) {
        derivatives[i][k]+=gradient[3*i+k];
      }
    for(unsigned i=0; i<3; ++i)
      for(unsigned j=0; j<3; ++j) {
        virial(i,j)+=boxGradient[3*i+j];
      }
    return;
  }
  if(entmax_) {
    std::vector<double> totalRoot(assigned_.size(),0.0), weighted(assigned_.size(),0.0);
    for(const auto& pair: assignment.pairs) {
      const double root=std::sqrt(pair.weight);
      totalRoot[pair.assigned]+=root;
      weighted[pair.assigned]+=root*derivativeByDefect[pair.center];
    }
    for(const auto& pair: assignment.pairs) {
      const double radial=-kappa_*std::sqrt(pair.weight)*
                          (derivativeByDefect[pair.center]-weighted[pair.assigned]/totalRoot[pair.assigned]);
      const Vector gradient=(radial/pair.length)*pair.distance;
      derivatives[pair.center]-=gradient;
      derivatives[centers_.size()+pair.assigned]+=gradient;
      virial-=Tensor(gradient,pair.distance);
    }
    return;
  }
  unsigned numberOfThreads=1;
#ifdef _OPENMP
  numberOfThreads=OpenMP::getGoodNumThreads(assignment.pairs);
#endif
  std::vector<double> meanDerivative(assigned_.size(),0.0);
  if(numberOfThreads==1) {
    for(unsigned p=0; p<assignment.pairs.size(); ++p) {
      const PairData& pair=assignment.pairs[p];
      meanDerivative[pair.assigned]+=
        derivativeByDefect[pair.center]*pair.weight;
    }
  } else {
    std::vector<double> threadMeanDerivative(
      numberOfThreads*assigned_.size(),0.0);
    #pragma omp parallel for num_threads(numberOfThreads)
    for(unsigned p=0; p<assignment.pairs.size(); ++p) {
      const unsigned thread=OpenMP::getThreadNum();
      const PairData& pair=assignment.pairs[p];
      threadMeanDerivative[thread*assigned_.size()+pair.assigned]+=
        derivativeByDefect[pair.center]*pair.weight;
    }
    for(unsigned thread=0; thread<numberOfThreads; ++thread) {
      for(unsigned j=0; j<assigned_.size(); ++j) {
        meanDerivative[j]+=
          threadMeanDerivative[thread*assigned_.size()+j];
      }
    }
  }
  if(!serial_ && comm.Get_size()>1) {
    comm.Sum(&meanDerivative[0],static_cast<int>(meanDerivative.size()));
  }
  if(numberOfThreads==1) {
    for(unsigned p=0; p<assignment.pairs.size(); ++p) {
      const PairData& pair=assignment.pairs[p];
      const double radialDerivative=
        -kappa_*pair.weight*
        (derivativeByDefect[pair.center]-meanDerivative[pair.assigned]);
      const Vector pairDerivative=
        (radialDerivative/pair.length)*pair.distance;
      const unsigned assignedIndex=pair.assigned+centers_.size();
      derivatives[pair.center]-=pairDerivative;
      derivatives[assignedIndex]+=pairDerivative;
      virial-=Tensor(pairDerivative,pair.distance);
    }
  } else {
    std::vector<std::vector<Vector>> threadDerivatives(
                                    numberOfThreads,std::vector<Vector>(derivatives.size()));
    std::vector<Tensor> threadVirials(numberOfThreads);
    #pragma omp parallel for num_threads(numberOfThreads)
    for(unsigned p=0; p<assignment.pairs.size(); ++p) {
      const unsigned thread=OpenMP::getThreadNum();
      const PairData& pair=assignment.pairs[p];
      const double radialDerivative=
        -kappa_*pair.weight*
        (derivativeByDefect[pair.center]-meanDerivative[pair.assigned]);
      const Vector pairDerivative=
        (radialDerivative/pair.length)*pair.distance;
      const unsigned assignedIndex=pair.assigned+centers_.size();
      threadDerivatives[thread][pair.center]-=pairDerivative;
      threadDerivatives[thread][assignedIndex]+=pairDerivative;
      threadVirials[thread]-=Tensor(pairDerivative,pair.distance);
    }
    for(unsigned thread=0; thread<numberOfThreads; ++thread) {
      for(unsigned i=0; i<derivatives.size(); ++i) {
        derivatives[i]+=threadDerivatives[thread][i];
      }
      virial+=threadVirials[thread];
    }
  }
}

bool SoftVoronoiBase::ownsDirectDerivatives() const {
  return serial_ || comm.Get_rank()==0;
}

void SoftVoronoiBase::finalize(const double value,
                               std::vector<Vector>& derivatives,
                               Tensor& virial) {
  if(!serial_ && comm.Get_size()>1) {
    if(!derivatives.empty()) {
      comm.Sum(&derivatives[0][0],
               static_cast<int>(3*derivatives.size()));
    }
    comm.Sum(virial);
  }

  if(!std::isfinite(value)) {
    error("reactive Voronoi value is non-finite");
  }
  if(getPntrToValue()->getNumberOfDerivatives()!=3*derivatives.size()+9) {
    error("internal derivative storage does not match the requested atom count");
  }
  for(unsigned i=0; i<derivatives.size(); ++i) {
    for(unsigned k=0; k<3; ++k) {
      if(!std::isfinite(derivatives[i][k])) {
        error("reactive Voronoi coordinate derivative is non-finite");
      }
    }
    setAtomsDerivatives(i,derivatives[i]);
  }
  for(unsigned i=0; i<3; ++i) {
    for(unsigned j=0; j<3; ++j) {
      if(!std::isfinite(virial(i,j))) {
        error("reactive Voronoi box derivative is non-finite");
      }
    }
  }
  setBoxDerivatives(virial);
  setValue(value);
}

//+PLUMEDOC COLVAR VORONOI_COORDINATION
/*
Calculate a scalar reduction of smooth Voronoi coordination defects.

Reactive processes such as proton transfer are difficult to describe with a
fixed molecular identity because the atom that carries the proton can change.
This Action assigns every atom in ASSIGNED continuously to the atoms in
CENTERS and reduces the resulting coordination defects to one scalar.  The
same assignment is shared by [VORONOI_DISTANCE](VORONOI_DISTANCE.md) and
[VORONOI_POSITION](VORONOI_POSITION.md).  Together the three Actions describe
the amount, separation, and location of coordination defects without
hard-coding water, glycine, a catalyst, or an atom-list position.

The soft-assignment construction follows
[Grifoni et al. (2019)](https://doi.org/10.1073/pnas.1819771116) for acid-base
equilibria and
[Grifoni et al. (2020)](https://doi.org/10.1021/acs.jctc.0c00519) for
condensed-phase tautomerism.
[Zhang et al. (2024)](https://doi.org/10.1021/acs.jcim.4c00273) applied a
signed coordination defect to protonation in solvated glycine.

The examples below use the keywords of the PLUMED Actions. When translating
a published input, match the center order, reference occupancies, units and
pair selections, then compare values and derivatives on the same coordinates.

All three Actions are in the default `colvar` module and can run on the
CPU with no additional library.  For CUDA, follow the
[backend setup](#shared-and-cuda-assignment-backends).  Bias examples using
[OPES_METAD](OPES_METAD.md) require the `opes` module.

## Soft assignment and coordination defects

For a center $i$ and an assigned atom $j$, let $d_{ij}$ be their
minimum-image distance.  The default SOFTMAX assignment weight is

$$
 w_{ij}=\frac{\exp(-\kappa d_{ij})}
 {\sum_k\exp(-\kappa d_{kj})}.
$$

By default, $d_{ij}$ is evaluated with the minimum-image convention.
NOPBC instead uses the direct coordinate difference, so the input coordinates
must already follow a consistent unwrapped image convention.

In the full-pair calculation, the denominator contains all CENTERS for the
same assigned atom, so $\sum_i w_{ij}=1$.  KAPPA is positive and has inverse
units of the length set by [UNITS](UNITS.md).  Increasing KAPPA sharpens the assignment toward the
nearest center; reducing it spreads an assigned atom over more centers.  The
implementation uses a shifted softmax, which improves numerical stability
without changing the mathematical value.

Use ASSIGNMENT=ENTMAX15 when distant centers should have exactly zero
weight. With $s_{ij}=-\kappa d_{ij}$ it uses
$w_{ij}=[\max(0,(s_{ij}-\tau_j)/2)]^2$, choosing $\tau_j$ so that
$\sum_i w_{ij}=1$. A gap of $2/\kappa$ between the two nearest distances
gives a single owner and zero assignment forces. Choose KAPPA with care
if the bias should act outside the sharing region.

The search is automatic. It checks all centers if a local search cannot
prove the support or if the cell is tilted or left-handed. Use CPU or AUTO
and omit NLIST. Each MPI rank evaluates the whole assignment independently.
This example monitors the sum of squared
defects on two sites with one atom expected at each site. Compare the two
normalizations on the same frames before choosing KAPPA.

```plumed
s: VORONOI_COORDINATION CENTERS=1,2 ASSIGNED=3,4 REFERENCE=1 POWER=2 KAPPA=20
e: VORONOI_COORDINATION CENTERS=1,2 ASSIGNED=3,4 REFERENCE=1 POWER=2 KAPPA=20 ASSIGNMENT=ENTMAX15
PRINT ARG=s,e FILE=COLVAR
```

For monitoring or structural diagnosis, a larger KAPPA can provide sharper
state labels once the relevant basins are already known.  For biased sampling,
a smaller KAPPA usually gives smoother assignment and force changes when an
assigned atom switches between nearby centers, although a value that is too
small can blur distinct chemical basins.  Scan KAPPA on representative
reactant, transition, product, and host-switching frames before applying a
bias.  Values such as 5 for smoother sampling or 100 for sharper diagnosis are
application examples, not transferable defaults.

The smooth occupancy and coordination defect of center $i$ are

$$
 n_i=\sum_j w_{ij}, \qquad q_i=n_i-\nu_i .
$$

REFERENCE supplies $\nu_i$.  A single value is broadcast to all CENTERS;
otherwise provide exactly one value per center in the same order as CENTERS.
For example, `REFERENCE=2` with two water O centers is the vector `(2,2)`, not
a one-center calculation.  Fractional entries are valid when the model
deliberately shares one reference occupancy over symmetry-related centers;
they should not be introduced by averaging chemically nonequivalent sites.
The identities

$$
 \sum_i n_i=N_{\mathrm{assigned}}, \qquad
 \sum_i q_i=N_{\mathrm{assigned}}-\sum_i\nu_i
$$

provide useful checks on a new chemical mapping.  The Action does not infer
elements, molecules, water, or a special reactive site from atom order.
CENTERS and ASSIGNED must be nonempty, internally unique, and disjoint.

VORONOI_COORDINATION returns

$$
 Q_p=\sum_{i\in S} a_i q_i^p ,
$$

where SELECT defines $S$ and COEFFICIENTS supplies $a_i$.  SELECT
defaults to all CENTERS and COEFFICIENTS defaults to one.  SIGN restricts the
sum to $q_i>0$ or $q_i<0$ when POSITIVE or NEGATIVE is selected.

- POWER=1 preserves the signed defect.  With sign filtering it is
  non-differentiable exactly at $q_i=0$.
- POWER=2 measures defect activity without cancellation.  With sign
  filtering its value and first derivative are continuous at $q_i=0$,
  but its second derivative has a cusp there.
- COEFFICIENTS can distinguish chemically different selected centers or
  reproduce a published scalar.  Coefficients do not change the assignment.

Analytical coordinate and box derivatives are provided.  The derivative with
respect to a defect is $a_i$ for POWER=1 and $2a_iq_i$ for POWER=2
inside the selected sign branch, and zero outside it.  These derivatives are
propagated through every assignment weight.  A CV intended for biasing should
avoid a POWER=1 sign boundary, a neighbor-list membership change, or another
non-smooth surface discussed below.

The geometric defects are not formal electronic charges.  Their physical
meaning comes from the chosen atom sets and reference occupancies and should
always be checked for the system of interest.

## Translating chemistry into keywords

Build the input from chemistry rather than from atom-list positions:

1. Put atoms that can receive an assigned atom in CENTERS.  For proton
   transfer these are commonly O and N atoms.
2. Put only the transferable atoms in ASSIGNED.  Hydrogen atoms that cannot
   participate in the process need not be included.
3. Give every center its neutral or intended occupancy in REFERENCE.  Typical
   examples are 2 for a water O and a model-dependent value for a reactive O
   or N.
4. Start with the exact full-pair calculation.  Inspect representative
   neutral, product, transition, and multi-defect configurations before
   choosing SELECT, POWER, SIGN, or COEFFICIENTS.
5. Add [VORONOI_DISTANCE](VORONOI_DISTANCE.md) only when separation is needed,
   and [VORONOI_POSITION](VORONOI_POSITION.md) only when a fixed spatial frame
   is physically meaningful.

REFERENCE follows CENTERS order.  COEFFICIENTS follows SELECT order.  If the
centers are reordered, reorder the corresponding numeric vector as well.
Atom-valued lists such as SELECT, GROUP1, and GROUP2 use absolute atom
numbers.  [GROUP](GROUP.md) can name reusable atom lists.

## Exact and neighbor-list calculations

Without NLIST, every CENTER-ASSIGNED pair is included and the finite-system
definition above is exact.  NLIST truncates the candidate centers and
renormalizes the weights over the retained candidates, so it is an
approximation rather than an algebraically exact acceleration.  Every
ASSIGNED atom must retain at least one CENTER or the calculation stops with an
error.

Omitting NLIST therefore has no hidden cutoff.  When NLIST is enabled,
NL_CUTOFF is an absolute CENTER-ASSIGNED distance in the active PLUMED length
units, not a bond cutoff or a water-specific constant.  If $d_{\min}$ is
the nearest-center distance and $R$ is a trial cutoff, the screening
relation

$$
 \exp[-\kappa(R-d_{\min})] \le \epsilon
$$

can provide an initial estimate for making a single omitted score small.
Smaller KAPPA generally requires a larger cutoff.  This estimate does not
replace convergence because omitted scores, normalization errors, and force
derivatives can accumulate over many centers.

NL_CUTOFF and NL_STRIDE are required whenever NLIST is present.  NL_STRIDE
sets the scheduled rebuild interval in steps.  NL_SKIN defaults to zero.
Use a positive NL_SKIN with NL_STRIDE greater than one.

Before using NLIST in production:

1. evaluate representative configurations with the exact full-pair form;
2. increase NL_CUTOFF until values and forces agree within the required
   tolerance;
3. start with NL_STRIDE=1, then increase it only after checking consecutive
   MD steps.  With NL_STRIDE greater than one, NL_SKIN can add a Verlet buffer.
   The list is rebuilt early if any requested atom moves by more than half the
   skin or if the periodic box changes, while the evaluated pairs are still
   filtered at the true NL_CUTOFF on every step.

Auxiliary replica-exchange and no-force evaluations refresh the candidate list
for their coordinates, including off NL_STRIDE. The first ordinary evaluation
after a trial also rebuilds its list, even if a different action uses the
shared list first. Repeated dependency preparation preserves that pending
rebuild. Compatible actions can reuse the geometry and candidate
list in the same evaluation. They reuse assignment weights and occupancies when
KAPPA also matches.

For a fixed box, the half-skin displacement check ensures that a pair cannot
cross NL_CUTOFF before it was present in the buffered candidate list.  A
larger skin reduces rebuilds but retains more candidate pairs, so both the
skin and stride should be benchmarked.  On PLUMED 2.11 and later, sufficiently
large periodic candidate lists use the built-in link-cell broad phase;
smaller lists retain the threaded pair scan because it is faster there.
Runtime plugins built against older PLUMED versions keep the compatible pair
scan, but can still amortize its rebuild cost with NL_SKIN.

A cutoff copied from another system is not a convergence test.  Pair-list
changes can introduce small discontinuities because the retained weights are
renormalized.  Prefer exact mode for derivative validation and for small or
moderate systems.  Use NLIST only after a value-and-force convergence scan
demonstrates a useful speed/accuracy tradeoff for the target system.

## Shared and CUDA assignment backends

BACKEND=CPU is the default. Compatible actions in one PLUMED instance share
geometry and, for equal KAPPA, weights and occupancies.  Use NO_SHARE with
BACKEND=CPU to obtain an independent CPU reference.

The CUDA backend (for NVIDIA GPUs, and for AMD GPUs through HIP) is in the optional
[gpu_voronoi](module_gpu_voronoi.md) module.
BACKEND=CUDA explicitly requests CUDA. BACKEND=AUTO selects CUDA if the
backend is available and supports the calculation, and otherwise uses CPU. The log shows the
selected backend. CUDA supports one MPI rank per PLUMED instance with
axis-aligned orthorhombic PBC or NOPBC. CUDA NLIST reuses the CPU-built candidate list and
applies the same cutoff at each evaluation. Large VORONOI_DISTANCE pair sums and their direct derivatives use the GPU.
Small pair sums, other scalar reductions and OPES run on the CPU. The CUDA sums are done in a fixed order,
so the results are the same at every run, but they can differ from the CPU ones
in the last digits. When CUDA is selected, PLUMED can start the assignment as soon
as its dependencies are ready. Set `PLUMED_LAUNCH=no` to start it when the action
is reached. Its derivatives are evaluated when the action is reached in either case
(see [the page on actions](actions.md)).

The page of the module describes compilation and device selection.
Choose a backend using matched numerical checks and workload timings.

## CPU parallelism and practical scaling

The exact calculation evaluates $N_{\mathrm{centers}}
N_{\mathrm{assigned}}$ pairs per step.  For water with every O in CENTERS
and every H in ASSIGNED, this is $2N_{\mathrm{water}}^2$.  Exact mode
therefore remains quadratic even when it is parallel: additional CPU workers
reduce elapsed time but do not change the asymptotic cost.

The pair, normalization, occupancy, and derivative loops use OpenMP when it is
available.  Set the PLUMED and OpenMP thread counts to the CPU cores allocated
to each molecular-dynamics rank, for example:

```bash
export PLUMED_NUM_THREADS=4
export OMP_NUM_THREADS=4
plumed driver --plumed plumed.dat --ixyz trajectory.xyz --box 3.0,3.0,3.0
```

Benchmark 1, 2, 4, and 8 threads on the same frames because small candidate
lists can spend more time entering parallel regions than doing pair work, and
large lists can become limited by memory bandwidth.  Avoid CPU
oversubscription.  With BACKEND=CPU, the CV runs on the CPU even if the MD
force field runs on the GPU.  For CPU Softmax, MPI partitions pairs by
default.  SERIAL is a debugging flag that repeats the calculation on each
rank.

For Softmax, a converged NLIST is the only option here that reduces the
number of retained assignment pairs.  NL_CUTOFF controls truncation accuracy,
whereas NL_STRIDE controls how often membership is rebuilt.  Start with
NL_STRIDE=1, converge NL_CUTOFF against exact values and derivatives, and only
then test a larger stride against the maximum atomic displacement between
updates.  Report CV time per call as well as whole-simulation throughput so
that GPU force-model time and output time are not mistaken for CV cost.

## Worked example 1: water autoionization

For water, oxygen atoms can be used as CENTERS, hydrogen atoms as ASSIGNED,
and the neutral reference occupancy is two.  For a hydronium-hydroxide pair,
the corresponding defects approach +1 and -1 respectively.
[Zhang and Xu (2025)](https://doi.org/10.1021/acs.langmuir.4c05004) used this
defect activity to follow water autoionization and recombination.

```plumed
UNITS LENGTH=A
WaterO: GROUP ATOMS=1-4
WaterH: GROUP ATOMS=5-12

ionization: VORONOI_COORDINATION CENTERS=WaterO ASSIGNED=WaterH KAPPA=5 REFERENCE=2 POWER=2
positive_amount: VORONOI_COORDINATION CENTERS=WaterO ASSIGNED=WaterH KAPPA=5 REFERENCE=2 POWER=2 SIGN=POSITIVE
negative_amount: VORONOI_COORDINATION CENTERS=WaterO ASSIGNED=WaterH KAPPA=5 REFERENCE=2 POWER=2 SIGN=NEGATIVE
positive_signed: VORONOI_COORDINATION CENTERS=WaterO ASSIGNED=WaterH KAPPA=5 REFERENCE=2 POWER=1 SIGN=POSITIVE
negative_signed: VORONOI_COORDINATION CENTERS=WaterO ASSIGNED=WaterH KAPPA=5 REFERENCE=2 POWER=1 SIGN=NEGATIVE

PRINT ARG=ionization,positive_amount,negative_amount,positive_signed,negative_signed FILE=COLVAR
```

For an isolated ion pair, `ionization` approaches 2, the two squared branches
approach 1, and the signed branches approach +1 and -1.  In a neutral frame
all five values approach zero.  Soft values between these limits are expected
during proton transfer.

## Worked example 2: exact-to-NLIST acceleration

The numeric cutoff, skin, and stride below are only input examples, not
transferable recommendations.  Use the three stages in order: establish an
exact reference, converge NL_CUTOFF while rebuilding every step, and only
then test whether a displacement-safe skin and a longer stride improve
performance.  Use [DUMPDERIVATIVES](DUMPDERIVATIVES.md) to compare the CV
derivatives.

```plumed
UNITS LENGTH=A
WaterO: GROUP ATOMS=1-4
WaterH: GROUP ATOMS=5-12

# 1. Exact full-pair reference
exact: VORONOI_COORDINATION CENTERS=WaterO ASSIGNED=WaterH KAPPA=5 REFERENCE=2 POWER=2

# 2. Converge NL_CUTOFF with a rebuild every step
trial: VORONOI_COORDINATION CENTERS=WaterO ASSIGNED=WaterH KAPPA=5 REFERENCE=2 POWER=2 NLIST NL_CUTOFF=8.0 NL_STRIDE=1

# 3. Only after stage 2, amortize rebuilds with a tested skin and stride
fast: VORONOI_COORDINATION CENTERS=WaterO ASSIGNED=WaterH KAPPA=5 REFERENCE=2 POWER=2 NLIST NL_CUTOFF=8.0 NL_SKIN=1.0 NL_STRIDE=10

PRINT ARG=exact,trial,fast FILE=COLVAR
DUMPDERIVATIVES ARG=exact,trial,fast FILE=DERIVATIVES STRIDE=1
```

## Worked example 3: applying a bias

First monitor the unbiased CV and check its scale.  The following compact
input then biases the total ionization activity with OPES.  PACE, BARRIER,
TEMP, and all production settings are system-dependent and must be justified
for the simulation being run.

```plumed
UNITS LENGTH=A ENERGY=kj/mol
WaterO: GROUP ATOMS=1-4
WaterH: GROUP ATOMS=5-12
ionization: VORONOI_COORDINATION CENTERS=WaterO ASSIGNED=WaterH KAPPA=5 REFERENCE=2 POWER=2
opes: OPES_METAD ARG=ionization PACE=500 BARRIER=40 TEMP=300
PRINT ARG=ionization,opes.bias FILE=COLVAR STRIDE=10
```

Passing a one-frame [driver](driver.md) test checks input parsing and local
evaluation.  Before production biasing, verify analytical derivatives,
energy/force units, restart behavior, the unbiased CV distribution, and a
short molecular-dynamics force-path run.

## Validation checklist

For every new chemical system:

1. Check CENTERS, ASSIGNED, REFERENCE, SELECT, and COEFFICIENTS against a
   labeled structure rather than a topology-order assumption.
2. Confirm the occupancy and defect conservation identities on neutral and
   reactive frames.
3. Compare analytical and numerical derivatives away from sign cusps,
   zero-distance configurations, and periodic branch cuts.
4. Translate the whole system by a lattice vector and verify the same value.
5. Reorder CENTERS and ASSIGNED, reorder numeric vectors consistently, and
   verify the same value and forces.
6. If NLIST is requested, converge both values and forces against exact mode.
7. Compare serial and intended MPI/OpenMP execution on the same frames.
8. Run a short, fixed-seed molecular-dynamics smoke test before enhanced
   sampling, then inspect finite COLVAR, bias, force, and restart output.

## Troubleshooting and production cautions

- `Action VORONOI_COORDINATION is not known`: use a PLUMED installation that
  contains these Actions and verify that the simulation is loading the same
  PLUMED kernel as `plumed driver`.
- `REFERENCE must contain ... values`: provide one value for broadcast or one
  value per CENTER, in CENTERS order.
- `every atom in SELECT must also be present in CENTERS`: SELECT is a subset,
  not an independent chemical group.
- `an ASSIGNED atom has no CENTER inside the candidate list`: NL_CUTOFF is too
  small for that configuration or the atom sets are wrong.  The calculation
  intentionally stops instead of returning a biased normalization.
- Large changes after enabling NLIST indicate an unconverged truncation, not a
  harmless implementation detail.
- Very large KAPPA makes the assignment nearly discrete and can produce sharp
  force changes near equidistant centers.  Choose it from physical and
  numerical validation, not only from endpoint values.
- POWER=1 sign filtering, ABSOLUTE positions, periodic position branch cuts,
  and neighbor-list membership changes are not globally smooth bias
  coordinates.  Choose a smooth path or constrain the sampled region when
  these features are unavoidable.
*/
//+ENDPLUMEDOC

class VoronoiCoordination : public SoftVoronoiBase {
  int power_;
  std::string sign_;
  std::vector<unsigned> selected_;
  std::vector<double> coefficients_;

public:
  explicit VoronoiCoordination(const ActionOptions&);
  static void registerKeywords(Keywords&);
  void calculate() override;
};

PLUMED_REGISTER_ACTION(VoronoiCoordination,"VORONOI_COORDINATION")

void VoronoiCoordination::registerKeywords(Keywords& keys) {
  Colvar::registerKeywords(keys);
  keys.addDOI("10.1073/pnas.1819771116");
  keys.addDOI("10.1021/acs.jctc.0c00519");
  keys.addDOI("10.1021/acs.jcim.4c00273");
  keys.addDOI("10.1021/acs.langmuir.4c05004");
  registerCommonKeywords(keys);
  keys.add("atoms","SELECT","Subset of CENTERS included in the scalar reduction; the default is all centers");
  keys.add("optional","COEFFICIENTS","One coefficient, or one value per atom in SELECT");
  keys.add("compulsory","POWER","1","Power of the selected occupancy defects; supported values are 1 and 2");
  keys.add("compulsory","SIGN","ALL","Use ALL, POSITIVE, or NEGATIVE defects");
  setScalarDescription(keys,"the selected reduction of the smooth occupancy defects");
}

VoronoiCoordination::VoronoiCoordination(const ActionOptions& ao):
  Action(ao),
  SoftVoronoiBase(ao),
  power_(1),
  sign_("ALL") {
  std::vector<AtomNumber> selectedAtoms;
  parseAtomList("SELECT",selectedAtoms);
  selected_=mapSelection(selectedAtoms,"SELECT",true);

  parseVector("COEFFICIENTS",coefficients_);
  if(coefficients_.empty()) {
    coefficients_.assign(selected_.size(),1.0);
  } else {
    broadcastOrCheck(coefficients_,selected_.size(),"COEFFICIENTS");
  }

  parse("POWER",power_);
  if(power_!=1 && power_!=2) {
    error("POWER must be 1 or 2");
  }
  parse("SIGN",sign_);
  sign_=normalizedSign(sign_);

  finishSetup("VORONOI_COORDINATION");
  log.printf("  reducing %u selected centers with POWER=%d SIGN=%s\n",
             static_cast<unsigned>(selected_.size()),power_,sign_.c_str());
}

void VoronoiCoordination::calculate() {
  const Assignment& assignment=calculateAssignment();
  const std::vector<double> defect=defects(assignment);
  std::vector<double> derivativeByDefect(centers_.size(),0.0);
  double value=0.0;
  for(unsigned s=0; s<selected_.size(); ++s) {
    const unsigned i=selected_[s];
    const double coefficient=coefficients_[s];
    const bool included=
      sign_=="ALL" ||
      (sign_=="POSITIVE" && defect[i]>0.0) ||
      (sign_=="NEGATIVE" && defect[i]<0.0);
    if(!included) {
      continue;
    }
    if(power_==2) {
      value+=coefficient*defect[i]*defect[i];
      derivativeByDefect[i]+=2.0*coefficient*defect[i];
    } else {
      value+=coefficient*defect[i];
      derivativeByDefect[i]+=coefficient;
    }
  }

  std::vector<Vector> derivatives(getNumberOfAtoms());
  Tensor virial;
  addAssignmentDerivatives(assignment,derivativeByDefect,
                           derivatives,virial);
  finalize(value,derivatives,virial);
}

//+PLUMEDOC COLVAR VORONOI_ROLE
/*
Calculate a smooth geometry-dependent role reduction of Voronoi occupancies.

For a center i and anchors a, let c_ia be the SWITCH contact of their distance.
COMPLEMENT=1 replaces that contact by 1-c_ia. The role membership is the
product m_i of these factors. This action returns

$$ Q_p=\sum_{i\in SELECT} b_i m_i (n_i-\nu_i)^p,\qquad p=0,1,2. $$

The occupancies n_i and references nu_i are defined by
[VORONOI_COORDINATION](VORONOI_COORDINATION.md). POWER=0 counts role membership
and does not use n_i or REFERENCE in its value. POWER=1 with REFERENCE=0
counts assigned atoms in a dynamic role. COEFFICIENTS defaults to one.
Use POWER=2 to measure defect activity regardless of sign. At exactly zero
defect this term and its slope vanish, so the contact calculation can be
skipped. POWER=1 retains the response of a neutral site to proton transfer.

ANCHORS can include atoms outside CENTERS and ASSIGNED. Their coordinates
affect membership but never change the set of assignment candidates.
Use SWITCH for a common contact function or SWITCH1, SWITCH2 and so on
in ANCHORS order. A single COMPLEMENT flag applies to all anchors.
The roles can overlap and are not normalized across centers.

The example counts assigned atoms on centers close to atom 7 and far from
atom 8. Both anchor motion and changing occupancies contribute to the forces.

```plumed
r: VORONOI_ROLE CENTERS=1-3 ASSIGNED=4-6 REFERENCE=0 KAPPA=10 ANCHORS=7,8 SWITCH={RATIONAL R_0=0.3} COMPLEMENT=0,1
PRINT ARG=r FILE=COLVAR
```
*/
//+ENDPLUMEDOC

class VoronoiRole : public SoftVoronoiBase {
  std::vector<unsigned> selected_, anchors_;
  std::vector<double> coefficients_;
  std::vector<int> complement_;
  std::vector<SwitchingFunction> switches_;
  int power_=1;
public:
  explicit VoronoiRole(const ActionOptions&);
  static void registerKeywords(Keywords&);
  void calculate() override;
};

PLUMED_REGISTER_ACTION(VoronoiRole,"VORONOI_ROLE")

void VoronoiRole::registerKeywords(Keywords& keys) {
  Colvar::registerKeywords(keys);
  registerCommonKeywords(keys);
  keys.add("atoms","SELECT","Optional static subset of CENTERS included in the role");
  keys.add("atoms","ANCHORS","Distinct geometry anchors; these do not enter the assignment pool");
  keys.add("numbered","SWITCH","Common anchor-center switching function, or one per anchor "
           "in ANCHORS order using SWITCH1, SWITCH2, etc.");
  keys.add("optional","COMPLEMENT","One 0/1 value or one per anchor; 1 uses one minus its contact");
  keys.add("optional","COEFFICIENTS","One coefficient or one per selected center");
  keys.add("compulsory","POWER","1","Occupancy-defect power 0, 1, or 2; zero counts role membership");
  setScalarDescription(keys,"the geometry-weighted reduction of Voronoi occupancies");
}

VoronoiRole::VoronoiRole(const ActionOptions& ao):
  Action(ao), SoftVoronoiBase(ao) {
  std::vector<AtomNumber> selectedAtoms, anchorAtoms;
  parseAtomList("SELECT",selectedAtoms);
  selected_=mapSelection(selectedAtoms,"SELECT",true);
  parseAtomList("ANCHORS",anchorAtoms);
  if(anchorAtoms.empty()) {
    error("ANCHORS must contain at least one atom");
  }
  std::set<unsigned> uniqueAnchors;
  auto requested=centers_;
  requested.insert(requested.end(),assigned_.begin(),assigned_.end());
  for(const auto atom: anchorAtoms) {
    if(!uniqueAnchors.insert(atom.index()).second) {
      error("ANCHORS contains duplicate atoms");
    }
    auto found=std::find(requested.begin(),requested.end(),atom);
    if(found==requested.end()) {
      anchors_.push_back(requested.size());
      additionalAtoms_.push_back(atom);
      requested.push_back(atom);
    } else {
      anchors_.push_back(found-requested.begin());
    }
  }
  parseVector("COMPLEMENT",complement_);
  if(complement_.empty()) {
    complement_.assign(anchors_.size(),0);
  } else if(complement_.size()==1) {
    complement_.resize(anchors_.size(),complement_[0]);
  }
  if(complement_.size()!=anchors_.size()) {
    error("COMPLEMENT must contain one value or one per anchor");
  }
  for(const int flag: complement_) {
    if(flag!=0 && flag!=1) {
      error("COMPLEMENT values must be 0 or 1");
    }
  }
  parseVector("COEFFICIENTS",coefficients_);
  if(coefficients_.empty()) {
    coefficients_.assign(selected_.size(),1.0);
  } else {
    broadcastOrCheck(coefficients_,selected_.size(),"COEFFICIENTS");
  }
  parse("POWER",power_);
  if(power_<0 || power_>2) {
    error("POWER must be 0, 1, or 2");
  }
  std::string common;
  parse("SWITCH",common);
  switches_.resize(common.empty() ? anchors_.size() : 1);
  for(unsigned a=0; a<anchors_.size(); ++a) {
    std::string spec;
    if(parseNumbered("SWITCH",a+1,spec)) {
      if(!common.empty()) {
        error("do not combine SWITCH with numbered switches");
      }
    } else if(common.empty()) {
      error("SWITCH is required unless all numbered switches are given, missing SWITCH"+std::to_string(a+1));
    } else if(a==0) {
      spec=common;
    } else {
      continue;
    }
    std::string message;
    switches_[a].set(spec,message);
    if(!message.empty()) {
      error("invalid SWITCH"+(common.empty() ? std::to_string(a+1) : std::string())+": "+message);
    }
  }
  finishSetup("VORONOI_ROLE");
  log.printf("  role uses %u anchors and %u selected centers, POWER=%d\n",
             unsigned(anchors_.size()),unsigned(selected_.size()),power_);
}

void VoronoiRole::calculate() {
  const auto& assignment=calculateAssignment();
  const bool direct=ownsDirectDerivatives();
  std::vector<Vector> derivatives(getNumberOfAtoms());
  std::vector<double> byDefect(centers_.size(),0.0);
  Tensor virial;
  double value=0.0;
  std::vector<double> factors(anchors_.size()), slopes(anchors_.size());
  std::vector<Vector> displacements(anchors_.size());
  for(const unsigned j: anchors_) {
    if(!finiteVector(getPosition(j))) {
      error("VORONOI_ROLE encountered a non-finite anchor coordinate");
    }
  }
  for(unsigned s=0; s<selected_.size(); ++s) {
    const unsigned i=selected_[s];
    const double q=assignment.occupancy[i]-reference_[i];
    // At exactly zero defect both q^2 and its derivative vanish. A linear
    // role can still respond to proton transfer and needs its membership.
    if(power_==2 && q==0.0) {
      continue;
    }
    double membership=1.0;
    for(unsigned a=0; a<anchors_.size(); ++a) {
      const unsigned j=anchors_[a];
      displacements[a]=pbc_ ? pbcDistance(getPosition(i),getPosition(j)) :
                       delta(getPosition(i),getPosition(j));
      const double contact=switches_[switches_.size()==1 ? 0 : a].calculateSqr(displacements[a].modulo2(),slopes[a]);
      if(displacements[a].modulo2()==0.0) {
        // an anchor that is the center itself: the distance is always zero, but the slope divided by it can be infinite
        slopes[a]=0.0;
      }
      factors[a]=complement_[a] ? 1.0-contact : contact;
      if(complement_[a]) {
        slopes[a]=-slopes[a];
      }
      membership*=factors[a];
    }
    const double reduction=power_==0 ? 1.0 : (power_==1 ? q : q*q);
    const double coefficient=coefficients_[s];
    value+=coefficient*membership*reduction;
    if(power_!=0) {
      byDefect[i]+=coefficient*membership*(power_==1 ? 1.0 : 2.0*q);
    }
    if(direct) {
      for(unsigned a=0; a<anchors_.size(); ++a) {
        double rest=coefficient*reduction;
        for(unsigned b=0; b<anchors_.size(); ++b) {
          if(b!=a) {
            rest*=factors[b];
          }
        }
        const Vector gradient=(rest*slopes[a])*displacements[a];
        derivatives[i]-=gradient;
        derivatives[anchors_[a]]+=gradient;
        virial-=Tensor(gradient,displacements[a]);
      }
    }
  }
  if(power_!=0) {
    addAssignmentDerivatives(assignment,byDefect,derivatives,virial);
  }
  finalize(value,derivatives,virial);
}

//+PLUMEDOC COLVAR VORONOI_DISTANCE
/*
Calculate a distance-weighted product of smooth coordination defects.

This Action combines the continuously changing identities defined by
[VORONOI_COORDINATION](VORONOI_COORDINATION.md) with physical center-center
distances.  It is useful when the progress of a reactive event depends not
only on whether defects exist, but also on how far apart the corresponding
sites are.  To locate a defect in a fixed frame, see
[VORONOI_POSITION](VORONOI_POSITION.md).

## Default pair reduction and group semantics

Let $q_i$ be the smooth coordination defect of center $i$.  When both
GROUP1 and GROUP2 are supplied, the Action returns

$$
 D(G_1,G_2)=-\sum_{i\in G_1}\sum_{k\in G_2}d_{ik}q_iq_k .
$$

GROUP1 and GROUP2 are explicit, nonempty, disjoint subsets of CENTERS.  When
GROUP2 is omitted, unique pairs within GROUP1 are used:

$$
 D(G_1)=-\sum_{\substack{i,k\in G_1\\i<k}}d_{ik}q_iq_k .
$$

The center-center distance $d_{ik}$ uses the minimum image unless NOPBC
is specified.  The coordination page explains the
[common assignment inputs](VORONOI_COORDINATION.md#soft-assignment-and-coordination-defects),
[neighbor-list options](VORONOI_COORDINATION.md#exact-and-neighbor-list-calculations),
and [CPU and CUDA backends](VORONOI_COORDINATION.md#shared-and-cuda-assignment-backends).
NLIST truncates the CENTER-ASSIGNED pairs used to compute defects.  The
distance reduction still includes all pairs selected by GROUP1 and GROUP2.

The product $q_iq_k$ emphasizes pairs of centers carrying correlated or
complementary defects without assigning a permanent ion identity.  For one
positive and one negative defect, the overall minus sign makes the leading
term positive and approximately equal to their separation when the defects
approach +1 and -1.  Multiple defects generate a sum over all requested
pairs; the output should not then be interpreted automatically as one unique
ion-ion distance.

## Other reductions

REDUCTION=PAIR is the default. The other options use the regularized
length $R_\epsilon(x)=\sqrt{x^2+\epsilon^2}-\epsilon$.
Write $u_{ia}$ for fractional coordinates and $L_a$ for cell vector lengths.

- CHORD_PAIR replaces each minimum-image distance in PAIR by
  $R_\epsilon(\sqrt{\sum_a [L_a\sin(\pi(u_{ia}-u_{ka}))/\pi]^2})$.
  Use it to avoid a slope change at the half box in the pair distance.
  In a tilted cell this measure omits the cross terms between cell
  vectors, so it can differ from the Euclidean distance even at short range.
- FOURIER measures the first periodic modes of the defect distribution.
  It returns $R_\epsilon(\sqrt{\sum_a (L_a/2\pi)^2|\sum_i q_i
  \exp(2\pi\mathrm{i}u_{ia})|^2})$. The reduction is linear in the number
  of centers. Different defect patterns can give the same amplitude.
- DIPOLE returns $R_\epsilon(|\sum_i q_i\mathbf r_i|)$. Use NOPBC with
  consistently unwrapped coordinates to bias it. Under orthorhombic PBC
  the images are chosen around the circular mean weighted by $|q_i|$.
  This requires a well-defined mean and can jump when a site changes
  image, so periodic DIPOLE is for observation only. Forces are rejected.

CHORD_PAIR and FOURIER require PBC. FOURIER and DIPOLE require the full
neutral pool in GROUP1 without GROUP2. CHORD_EPS and FOURIER_EPS default
to 0.01 and DIPOLE_EPS to 0.000001 in the chosen length units.
CHORD_EPS and FOURIER_EPS must have a finite, normal square in double precision.

```plumed
d: VORONOI_DISTANCE CENTERS=1-4 ASSIGNED=5-8 REFERENCE=1 GROUP1=1-4 KAPPA=20 REDUCTION=FOURIER
PRINT ARG=d FILE=COLVAR
```

## Derivatives, periodicity, and bias suitability

Both contributions to the derivative are included: the direct derivative of
$d_{ik}$ and the chain-rule derivative of every $q_i$ through the
soft assignment.  Analytical box derivatives are also provided using the
same minimum-image vectors.  The Action stops if a requested center-center
distance is zero or non-finite because its radial derivative is then
undefined.  With ASSIGNMENT=ENTMAX15 the centers of GROUP1 and GROUP2 that
have zero defect, and do not share any atom with another center, do not
contribute: they are skipped, and their distances are not checked.

The exact full-pair assignment is smooth away from coincident atoms and the
usual minimum-image branch surfaces.  NLIST uses the approximate truncated
normalization described on the VORONOI_COORDINATION page and may add
membership discontinuities.  Validate the exact Action with numerical
derivatives before biasing it, and converge values and forces separately if
NLIST is required.

VORONOI_DISTANCE is not normalized by the amount of defect.  It naturally
approaches zero in a neutral configuration, but its magnitude also changes as
defects form or disappear.  This coupling is often desired in a reaction
coordinate; if a pure conditional distance is intended, its low-defect limit
must be defined explicitly rather than obtained by dividing by a nearly zero
weight.

## Choosing GROUP1 and GROUP2

- Use GROUP1 without GROUP2 for separation among possible sites in one pool,
  such as water O atoms that can host a hydronium or hydroxide defect.
- Use both groups for cross separation between two chemical pools, such as
  water O atoms and one reactive N or O site.
- Combine multiple VORONOI_DISTANCE Actions with
  [COMBINE](COMBINE.md) when a published CV contains several physically
  distinct pair sets.  Keeping the pair sets explicit avoids hidden
  chemistry and atom-order rules.

## Worked example 1: water self-ion separation

For one hydronium-hydroxide pair distributed over water oxygen atoms, unique
pairs within WaterO describe the solution ion-ion separation.
[Zhang and Xu (2025)](https://doi.org/10.1021/acs.langmuir.4c05004) used this
separation together with defect activity to describe water autoionization.

```plumed
UNITS LENGTH=A
WaterO: GROUP ATOMS=1-4
WaterH: GROUP ATOMS=5-12

ionization: VORONOI_COORDINATION CENTERS=WaterO ASSIGNED=WaterH KAPPA=5 REFERENCE=2 POWER=2
solution_distance: VORONOI_DISTANCE CENTERS=WaterO ASSIGNED=WaterH KAPPA=5 REFERENCE=2 GROUP1=WaterO
PRINT ARG=ionization,solution_distance FILE=COLVAR
```

Check the CV on neutral water, a separated ion pair, and intermediate proton
transfer frames.  A near-zero value in neutral water is expected and does not
mean the distance calculation failed.

## Worked example 2: one reactive O and one reactive N

The following example shows that reactive sites are selected by atom number,
not by being the last atoms in CENTERS.  The reference values are illustrative
and must be replaced by the chemically intended occupancies.

```plumed
UNITS LENGTH=A
WaterO: GROUP ATOMS=1-3
ReactiveO: GROUP ATOMS=4
ReactiveN: GROUP ATOMS=5
TransferableH: GROUP ATOMS=6-13
Centers: GROUP ATOMS=ReactiveN,WaterO,ReactiveO

activity: VORONOI_COORDINATION CENTERS=Centers ASSIGNED=TransferableH KAPPA=5 REFERENCE=1,2,2,2,1 POWER=2
water_to_O: VORONOI_DISTANCE CENTERS=Centers ASSIGNED=TransferableH KAPPA=5 REFERENCE=1,2,2,2,1 GROUP1=WaterO GROUP2=ReactiveO
water_to_N: VORONOI_DISTANCE CENTERS=Centers ASSIGNED=TransferableH KAPPA=5 REFERENCE=1,2,2,2,1 GROUP1=WaterO GROUP2=ReactiveN
PRINT ARG=activity,water_to_O,water_to_N FILE=COLVAR
```

If only one site is present, remove the unused site and its matching
REFERENCE entry, then drop its distance Action and label from PRINT.

## Worked example 3: solvated glycine

The glycine distance used by
[Zhang et al. (2024)](https://doi.org/10.1021/acs.jcim.4c00273) has a
water-glycine cross term and an internal N-O term. The following XYZ frame
contains zwitterionic glycine and two waters. Save it as
`glycine-two-water.xyz` (coordinates in angstroms).

```text
16
Zwitterionic glycine plus two nearby waters; translated excerpt; source box 15.813 A
O 3.945000 2.472000 4.511000
H 3.345000 2.469000 3.734000
H 4.805000 2.138000 4.225000
O 7.315000 6.164000 8.804000
H 6.752000 6.903000 8.369000
H 7.769000 5.749000 8.066000
N 5.000000 5.000000 5.000000
H 4.729000 5.459000 4.128000
H 5.103000 3.991000 4.812000
H 4.277000 5.099000 5.704000
C 6.292000 5.507000 5.495000
H 6.878000 5.847000 4.638000
H 6.113000 6.345000 6.164000
C 7.053000 4.332000 6.192000
O 6.587000 3.199000 5.985000
O 8.155000 4.638000 6.756000
```

ASSIGNED includes the transferable hydrogens and excludes glycine C-H atoms.
Save the following input as `plumed.dat`.

```plumed
UNITS LENGTH=A
WaterO: GROUP ATOMS=1,4
WaterH: GROUP ATOMS=2,3,5,6
GlyN: GROUP ATOMS=7
GlyH: GROUP ATOMS=8,9,10
GlyO1: GROUP ATOMS=15
GlyO2: GROUP ATOMS=16
AllH: GROUP ATOMS=WaterH,GlyH
Centers: GROUP ATOMS=WaterO,GlyN,GlyO1,GlyO2

sp: VORONOI_COORDINATION CENTERS=Centers ASSIGNED=AllH KAPPA=5 REFERENCE=2,2,2,0.5,0.5 POWER=1 COEFFICIENTS=1,1,2,2,2
sd_water: VORONOI_DISTANCE CENTERS=Centers ASSIGNED=AllH KAPPA=5 REFERENCE=2,2,2,0.5,0.5 GROUP1=WaterO GROUP2=GlyN,GlyO1,GlyO2
sd_internal: VORONOI_DISTANCE CENTERS=Centers ASSIGNED=AllH KAPPA=5 REFERENCE=2,2,2,0.5,0.5 GROUP1=GlyN GROUP2=GlyO1,GlyO2
sd: COMBINE ARG=sd_water,sd_internal COEFFICIENTS=1,1 PERIODIC=NO

PRINT ARG=sp,sd_water,sd_internal,sd FILE=COLVAR
```

CENTERS expands to atoms `(1,4,7,15,16)`, so the five REFERENCE entries map to
two water O atoms, glycine N, and two symmetry-related glycine O atoms.  The
vector `(2,2,2,0.5,0.5)` declares the neutral [N] chemical origin even though
the fixture is [Z].  An ideal [Z] frame therefore has defects near
`(0,0,+1,-0.5,-0.5)`.  The five reference occupancies sum to the seven
atoms in AllH. Run [driver](driver.md) in the directory containing both files:

```bash
plumed driver --plumed plumed.dat --ixyz glycine-two-water.xyz --length-units A --box 15.813,15.813,15.813
```

The full-pair outputs are approximately `sp=0.01`, `sd_water=0.04` angstroms, `sd_internal=2.98`
angstroms, and `sd=3.01` angstroms.

An alternative reference partition can accidentally give the same linear
`sp` scalar when coefficients and total references cancel.  That does not
make it equivalent for VORONOI_DISTANCE, POWER=2, or sign filtering.  Use one
physically declared reference vector consistently across the coupled Actions.
For the effects of electric fields and interfaces on glycine tautomerism, see
[Zhang and Xu (2025)](https://doi.org/10.1021/acs.jctc.5c00705).

## Worked example 4: proton transfer between water and a reactive site

With three water oxygens and one nitrogen as centers, GROUP1 alone selects
the three water-water pairs. Adding the nitrogen as GROUP2 instead selects
the three water-nitrogen pairs. Both distances use the same four centers for
proton assignment.

```plumed
UNITS LENGTH=A
WaterO: GROUP ATOMS=1-3
ReactiveN: GROUP ATOMS=4
TransferableH: GROUP ATOMS=5-11
Centers: GROUP ATOMS=WaterO,ReactiveN

solvation: VORONOI_COORDINATION CENTERS=Centers ASSIGNED=TransferableH KAPPA=5 REFERENCE=2,2,2,1 POWER=1 COEFFICIENTS=1,1,1,2
solution_ion_distance: VORONOI_DISTANCE CENTERS=Centers ASSIGNED=TransferableH KAPPA=5 REFERENCE=2,2,2,1 GROUP1=WaterO
site_ion_distance: VORONOI_DISTANCE CENTERS=Centers ASSIGNED=TransferableH KAPPA=5 REFERENCE=2,2,2,1 GROUP1=WaterO GROUP2=ReactiveN
PRINT ARG=solvation,solution_ion_distance,site_ion_distance FILE=COLVAR
```

## Troubleshooting

- `GROUP1 must contain at least two atoms when GROUP2 is omitted`: a
  within-group distance requires at least one unique pair.  For a single
  reactive site, use a nonempty disjoint GROUP2.
- `GROUP1 and GROUP2 must be disjoint`: a self-pair has no valid radial
  derivative and is intentionally rejected.
- A distance is unexpectedly negative: same-sign defect pairs contribute
  negatively because of the leading minus sign.  Inspect the individual
  defects and pair-set definition before changing the sign convention.
- A value grows with the number of defects: the Action is a pair sum, not a
  normalized nearest-pair distance.  Reduce the groups or define a different
  mathematical observable if that behavior is not intended.
- A periodic trajectory jumps: inspect minimum-image branch crossings and
  whether an unwrapped or externally referenced coordinate is actually needed.
*/
//+ENDPLUMEDOC

class VoronoiDistance : public SoftVoronoiBase {
  std::string reduction_;
  double dipoleEpsilon_=1e-6;
  double fourierEpsilon_=1e-2;
  double chordEpsilon_=1e-2;
  void calculateChordPair(const Assignment&, const std::vector<double>&,
                          const std::vector<unsigned>&, unsigned);
  void calculateFourier(const Assignment&);
  void calculateDipole(const Assignment&);
  std::uint64_t pairCount_=0;
  std::vector<unsigned> selection_;
  unsigned firstSize_=0;
  std::vector<ReactiveVoronoiDistanceBackend::Row> rows_;

public:
  explicit VoronoiDistance(const ActionOptions&);
  static void registerKeywords(Keywords&);
  void calculate() override;
  void apply() override;
};

PLUMED_REGISTER_ACTION(VoronoiDistance,"VORONOI_DISTANCE")

void VoronoiDistance::registerKeywords(Keywords& keys) {
  Colvar::registerKeywords(keys);
  keys.addDOI("10.1021/acs.jcim.4c00273");
  keys.addDOI("10.1021/acs.langmuir.4c05004");
  keys.addDOI("10.1021/acs.jctc.5c00705");
  registerCommonKeywords(keys);
  keys.add("compulsory","REDUCTION","PAIR","PAIR, CHORD_PAIR, DIPOLE or FOURIER (complete neutral pool)");
  keys.add("optional","CHORD_EPS","Positive chord-distance regularizer in length units (default 0.01); CHORD_PAIR only");
  keys.add("optional","FOURIER_EPS","Positive norm regularizer in length units (default 0.01); FOURIER only");
  keys.add("optional","DIPOLE_EPS","Positive norm regularizer in length units (default 1e-6); DIPOLE only");
  keys.add("atoms","GROUP1","First explicit subset of CENTERS");
  keys.add("atoms","GROUP2","Optional disjoint second subset of CENTERS; if omitted, unique pairs within GROUP1 are used");
  setScalarDescription(keys,"the distance-weighted product of selected smooth occupancy defects");
}

VoronoiDistance::VoronoiDistance(const ActionOptions& ao):
  Action(ao),
  SoftVoronoiBase(ao) {
  parse("REDUCTION",reduction_);
  if(reduction_!="PAIR" && reduction_!="DIPOLE" && reduction_!="FOURIER" && reduction_!="CHORD_PAIR") {
    error("REDUCTION must be PAIR, CHORD_PAIR, DIPOLE or FOURIER");
  }
  const auto parseRegularizer=[this](const std::string& key,const std::string& method,double& epsilon) {
    if(reduction_!=method) {
      if(!getKeyword(key).empty()) {
        error(key+" requires REDUCTION="+method);
      }
      return;
    }
    parse(key,epsilon);
    if(!std::isfinite(epsilon) || epsilon<=0.0) {
      error(key+" must be finite and positive");
    }
    if(method!="DIPOLE" && (epsilon<std::sqrt(std::numeric_limits<double>::min()) ||
                            epsilon>std::sqrt(std::numeric_limits<double>::max()))) {
      error(key+" must have a finite, normal square in double precision");
    }
  };
  parseRegularizer("CHORD_EPS","CHORD_PAIR",chordEpsilon_);
  parseRegularizer("DIPOLE_EPS","DIPOLE",dipoleEpsilon_);
  parseRegularizer("FOURIER_EPS","FOURIER",fourierEpsilon_);
  if(!pbc_ && (reduction_=="CHORD_PAIR" || reduction_=="FOURIER")) {
    error("REDUCTION="+reduction_+" requires PBC");
  }
  std::vector<AtomNumber> group1Atoms;
  std::vector<AtomNumber> group2Atoms;
  parseAtomList("GROUP1",group1Atoms);
  parseAtomList("GROUP2",group2Atoms);
  selection_=mapSelection(group1Atoms,"GROUP1",false);
  firstSize_=selection_.size();
  if(group2Atoms.empty()) {
    if(firstSize_<2) {
      error("GROUP1 must contain at least two atoms when GROUP2 is omitted");
    }
    pairCount_=static_cast<std::uint64_t>(firstSize_)*(firstSize_-1)/2;
  } else {
    const auto group2=mapSelection(group2Atoms,"GROUP2",false);
    std::set<unsigned> group1Ids(selection_.begin(),selection_.end());
    for(unsigned center : group2) {
      if(group1Ids.count(center)>0) {
        error("GROUP1 and GROUP2 must be disjoint");
      }
    }
    selection_.insert(selection_.end(),group2.begin(),group2.end());
    pairCount_=static_cast<std::uint64_t>(firstSize_)*group2.size();
  }
  if(reduction_=="DIPOLE" || reduction_=="FOURIER") {
    if(!group2Atoms.empty() || selection_.size()!=centers_.size()) {
      error("REDUCTION="+reduction_+" requires GROUP1 to contain all CENTERS and no GROUP2");
    }
    // Neumaier summation of the residual keeps fractional and signed
    // references from losing small terms before the neutrality check.
    double residual=-static_cast<double>(assigned_.size());
    double correction=0.0;
    for(const double value : reference_) {
#if defined(__INTEL_LLVM_COMPILER)
      // Reassociation would cancel the rounding correction.
#pragma float_control(precise, on)
#endif
      const double next=residual+value;
      correction+=std::fabs(residual)>=std::fabs(value) ?
                  (residual-next)+value : (value-next)+residual;
      residual=next;
    }
    residual+=correction;
    if(!std::isfinite(residual) || std::fabs(residual)>1e-12) {
      error("REDUCTION="+reduction_+" requires a neutral pool: sum(REFERENCE)=number of ASSIGNED atoms");
    }
  }
  finishSetup("VORONOI_DISTANCE");
  if(reduction_=="DIPOLE" && pbc_) {
    warning("Periodic DIPOLE is a diagnostic: a charged center changing its minimum image can cause "
            "a finite jump, and a degenerate circular charge center is undefined. "
            "This observable cannot be biased under PBC.");
  }
  if(reduction_=="FOURIER" || reduction_=="DIPOLE") {
    log.printf("  %s reduction over %u centers\n",reduction_.c_str(),unsigned(centers_.size()));
  } else {
    log.printf("  reducing %llu explicit center pairs\n",static_cast<unsigned long long>(pairCount_));
  }
}

void VoronoiDistance::apply() {
  if(pbc_ && reduction_=="DIPOLE" && getPntrToComponent(0)->forcesWereAdded()) {
    error("periodic DIPOLE is observation-only because a charged center can change image");
  }
  Colvar::apply();
}

void VoronoiDistance::calculate() {
  const Assignment& assignment=calculateAssignment();
  if(reduction_=="FOURIER") {
    calculateFourier(assignment);
    return;
  }
  if(reduction_=="DIPOLE") {
    calculateDipole(assignment);
    return;
  }
  const std::vector<double> defect=defects(assignment);
  if(reduction_=="CHORD_PAIR") {
    calculateChordPair(assignment,defect,selection_,firstSize_);
    return;
  }
  std::vector<double> derivativeByDefect(centers_.size(),0.0);
  std::vector<Vector> derivatives(getNumberOfAtoms());
  Tensor virial;
  double value=0.0;

  auto* reducer=dynamic_cast<ReactiveVoronoiDistanceBackend*>(assignment.cuda.get());
  // Amortize the GPU launch and the partial results returned for each center.
  // A highly asymmetric cross group has little pair work per returned row.
  const auto minGpuPairs=1024ULL+4ULL*selection_.size();
  if(reducer && pairCount_>=minGpuPairs) {
    try {
      reducer->distanceRows(selection_,firstSize_,defect,rows_);
    } catch(const std::exception& failure) {
      error(std::string(failure.what())+" step="+std::to_string(getStep()));
    }
    for(unsigned row=0; row<selection_.size(); ++row) {
      const auto& partial=rows_[row];
      const unsigned center=selection_[row];
      value+=partial.value;
      derivativeByDefect[center]=partial.sensitivity;
      for(unsigned i=0; i<3; ++i) {
        derivatives[center][i]=partial.gradient[i];
        for(unsigned j=0; j<3; ++j) {
          virial(i,j)+=partial.virial[3*i+j];
        }
      }
    }
  } else {
    const bool directOwner=ownsDirectDerivatives();
    const bool within=(firstSize_==selection_.size());
    std::vector<unsigned> activeCenters;
    unsigned first=firstSize_;
    if(entmax_) {
      // A zero defect may still have a derivative. Retain every center
      // participating in a nontrivial assignment, including rounded ones.
      std::vector<bool> varies(centers_.size(),false);
      for(const auto& pair: assignment.pairs) {
        varies[pair.center]=true;
      }
      for(unsigned index=0; index<selection_.size(); ++index) {
        const unsigned i=selection_[index];
        if(varies[i] || defect[i]!=0.0) {
          activeCenters.push_back(i);
        }
        if(index+1==firstSize_) {
          first=activeCenters.size();
        }
      }
    }
    const auto& sites=entmax_ ? activeCenters : selection_;
    for(unsigned row=0; row<first; ++row) {
      const unsigned i=sites[row];
      for(unsigned col=within ? row+1 : first; col<sites.size(); ++col) {
        const unsigned k=sites[col];
        const Vector distance=pbc_ ?
                              pbcDistance(getPosition(i),getPosition(k)) :
                              delta(getPosition(i),getPosition(k));
        const double length=distance.modulo();
        if(!std::isfinite(length) ||
            length<=std::numeric_limits<double>::epsilon()) {
          error("a GROUP1-GROUP2 center distance is zero or non-finite");
        }

        value-=length*defect[i]*defect[k];
        derivativeByDefect[i]-=length*defect[k];
        derivativeByDefect[k]-=length*defect[i];
        if(directOwner) {
          const Vector pairDerivative=
            (-defect[i]*defect[k]/length)*distance;
          derivatives[i]-=pairDerivative;
          derivatives[k]+=pairDerivative;
          virial-=Tensor(pairDerivative,distance);
        }
      }
    }
  }

  addAssignmentDerivatives(assignment,derivativeByDefect,
                           derivatives,virial);
  finalize(value,derivatives,virial);
}

void VoronoiDistance::calculateChordPair(const Assignment& assignment,
    const std::vector<double>& defect,
    const std::vector<unsigned>& selected, unsigned first) {
  const auto& box=getPbc().getBox();
  const auto& inverse=getPbc().getInvBox();
  const double pi=std::acos(-1.0);
  std::array<Vector,3> cell;
  Vector lengthSquared;
  for(unsigned axis=0; axis<3; ++axis) {
    for(unsigned cart=0; cart<3; ++cart) {
      if(!std::isfinite(box(axis,cart)) || !std::isfinite(inverse(cart,axis))) {
        error("REDUCTION=CHORD_PAIR requires a finite nonsingular cell");
      }
      cell[axis][cart]=box(axis,cart);
    }
    lengthSquared[axis]=cell[axis].modulo2();
    if(lengthSquared[axis]<=0.0) {
      error("REDUCTION=CHORD_PAIR requires nonzero cell vectors");
    }
  }
  std::vector<double> sensitivity(centers_.size(),0.0);
  std::vector<Vector> derivatives(getNumberOfAtoms());
  Tensor virial;
  double value=0.0;
  const bool within=firstSize_==selection_.size();
  const bool directOwner=ownsDirectDerivatives();
  Vector cellWeights;
  for(unsigned row=0; row<first; ++row) {
    const unsigned i=selected[row];
    for(unsigned col=within ? row+1 : first; col<selected.size(); ++col) {
      const unsigned k=selected[col];
      Vector fractional=getPbc().realToScaled(getPosition(k)-getPosition(i));
      Vector sine, cosine;
      double squared=0.0;
      for(unsigned axis=0; axis<3; ++axis) {
        // Only trigonometric phases use the representative; sin^2 is periodic.
        fractional[axis]-=std::nearbyint(fractional[axis]);
        sine[axis]=std::sin(pi*fractional[axis]);
        if(directOwner) {
          cosine[axis]=std::cos(pi*fractional[axis]);
        }
        squared+=lengthSquared[axis]*sine[axis]*sine[axis]/(pi*pi);
      }
      const double norm=std::sqrt(squared+chordEpsilon_*chordEpsilon_);
      const double distance=squared/(norm+chordEpsilon_);
      const double product=defect[i]*defect[k];
      value-=product*distance;
      sensitivity[i]-=defect[k]*distance;
      sensitivity[k]-=defect[i]*distance;
      if(directOwner) {
        Vector gradient;
        for(unsigned axis=0; axis<3; ++axis) {
          const double phaseDerivative=lengthSquared[axis]*sine[axis]*cosine[axis]/pi/norm;
          for(unsigned cart=0; cart<3; ++cart) {
            gradient[cart]-=product*phaseDerivative*inverse(cart,axis);
          }
          // Fractional phases are fixed under affine strain; differentiate cell lengths.
          cellWeights[axis]+=product*sine[axis]*sine[axis]/(pi*pi)/norm;
        }
        derivatives[i]-=gradient;
        derivatives[k]+=gradient;
      }
    }
  }
  if(directOwner) {
    for(unsigned axis=0; axis<3; ++axis) {
      virial+=cellWeights[axis]*Tensor(cell[axis],cell[axis]);
    }
  }
  addAssignmentDerivatives(assignment,sensitivity,derivatives,virial);
  finalize(value,derivatives,virial);
}

void VoronoiDistance::calculateFourier(const Assignment& assignment) {
  const auto defect=defects(assignment);
  const auto& box=getPbc().getBox();
  const auto& inverse=getPbc().getInvBox();
  const double pi=std::acos(-1.0);
  // Keep the full pool's origin and accumulation order even if GROUP1
  // is permuted or the first center has no defect or derivative support.
  std::vector<Vector> cosine(centers_.size()), sine(centers_.size());
  Vector cosineSum, sineSum, prefactor;
  for(unsigned axis=0; axis<3; ++axis) {
    double lengthSquared=0.0;
    for(unsigned cart=0; cart<3; ++cart) {
      if(!std::isfinite(box(axis,cart)) || !std::isfinite(inverse(cart,axis))) {
        error("REDUCTION=FOURIER requires a finite nonsingular cell");
      }
      lengthSquared+=box(axis,cart)*box(axis,cart);
    }
    if(lengthSquared<=0.0) {
      error("REDUCTION=FOURIER requires nonzero cell vectors");
    }
    prefactor[axis]=lengthSquared/(4*pi*pi);
  }
  // The squared mode amplitude is invariant under a common phase rotation.
  const Vector origin=getPosition(0);
  for(unsigned i=0; i<centers_.size(); ++i) {
    const Vector fractional=getPbc().realToScaled(getPosition(i)-origin);
    for(unsigned axis=0; axis<3; ++axis) {
      // Reduce phases before trig evaluation; no discontinuous image enters the observable.
      const double angle=2*pi*(fractional[axis]-std::nearbyint(fractional[axis]));
      cosine[i][axis]=std::cos(angle);
      sine[i][axis]=std::sin(angle);
      cosineSum[axis]+=defect[i]*cosine[i][axis];
      sineSum[axis]+=defect[i]*sine[i][axis];
    }
  }
  double squared=0.0;
  for(unsigned axis=0; axis<3; ++axis) {
    squared+=prefactor[axis]*(cosineSum[axis]*cosineSum[axis]+sineSum[axis]*sineSum[axis]);
  }
  const double norm=std::sqrt(squared+fourierEpsilon_*fourierEpsilon_);
  std::vector<double> sensitivity(centers_.size(),0.0);
  std::vector<Vector> derivatives(getNumberOfAtoms());
  Tensor virial;
  const bool directOwner=ownsDirectDerivatives();
  for(unsigned i=0; i<centers_.size(); ++i) {
    for(unsigned axis=0; axis<3; ++axis) {
      sensitivity[i]+=prefactor[axis]*(cosineSum[axis]*cosine[i][axis]+sineSum[axis]*sine[i][axis])/norm;
      if(directOwner) {
        const double phaseDerivative=2*pi*defect[i]*prefactor[axis]*
                                     (-cosineSum[axis]*sine[i][axis]+sineSum[axis]*cosine[i][axis])/norm;
        for(unsigned cart=0; cart<3; ++cart) {
          derivatives[i][cart]+=phaseDerivative*inverse(cart,axis);
        }
      }
    }
  }
  if(directOwner) {
    // Under affine strain the fractional phases stay fixed. Only cell lengths
    // contribute directly; assignment virial is propagated separately below.
    for(unsigned axis=0; axis<3; ++axis) {
      Vector cellVector;
      for(unsigned cart=0; cart<3; ++cart) {
        cellVector[cart]=box(axis,cart);
      }
      const double modeSquared=cosineSum[axis]*cosineSum[axis]+sineSum[axis]*sineSum[axis];
      virial-=(modeSquared/(4*pi*pi)/norm)*Tensor(cellVector,cellVector);
    }
  }
  // Stable near zero, where subtracting epsilon from norm loses precision.
  const double value=squared/(norm+fourierEpsilon_);
  addAssignmentDerivatives(assignment,sensitivity,derivatives,virial);
  finalize(value,derivatives,virial);
}

void VoronoiDistance::calculateDipole(const Assignment& assignment) {
  const auto defect=defects(assignment);
  // In a neutral pool the origin drops out of the moment and its derivatives.
  const Vector origin=getPosition(0);
  std::vector<Vector> displacements(centers_.size());
  for(unsigned i=0; i<centers_.size(); ++i) {
    displacements[i]=getPosition(i)-origin;
  }
  if(pbc_) {
    const auto box=getPbc().getBox();
    const double weight=std::accumulate(defect.begin(),defect.end(),0.0,
    [](const double sum, const double value) {
      return sum+std::fabs(value);
    });
    const double pi=std::acos(-1.0);
    for(unsigned axis=0; axis<3; ++axis) {
      for(unsigned other=0; other<3; ++other) {
        // an orthorhombic box can have rounding errors out of the diagonal, e.g. if it is written with a finite number of digits
        if(axis!=other && std::fabs(box(axis,other))>1e-10*std::fabs(box(axis,axis))) {
          error("REDUCTION=DIPOLE currently requires orthorhombic PBC");
        }
      }
      const double length=box(axis,axis);
      if(!std::isfinite(length) || length<=0.0) {
        error("REDUCTION=DIPOLE requires positive finite box lengths");
      }
      // With no defects the regularized moment and its gradient vanish.
      if(weight==0.0) {
        continue;
      }
      double cosine=0.0, sine=0.0;
      for(unsigned i=0; i<centers_.size(); ++i) {
        const double phase=std::remainder(displacements[i][axis],length)/length;
        const double angle=2*pi*phase;
        cosine+=std::fabs(defect[i])*std::cos(angle);
        sine+=std::fabs(defect[i])*std::sin(angle);
      }
      if(std::hypot(cosine,sine)<=1e-12*weight) {
        error("REDUCTION=DIPOLE circular charge center is degenerate");
      }
      const double reference=length*std::atan2(sine,cosine)/(2*pi);
      // Reduce in length units. Rounding a near-half displacement to an
      // exact tie can shift the moment by a whole charge times the box length.
      for(auto& displacement: displacements) {
        const double d=std::remainder(displacement[axis]-reference,length);
        displacement[axis]=(d>=0.5*length ? -d : d);
      }
    }
  }
  Vector dipole;
  for(unsigned i=0; i<centers_.size(); ++i) {
    dipole+=defect[i]*displacements[i];
  }
  // Scale both the norm and the rationalized difference to avoid squaring
  // extreme regularizers or subtracting nearly equal lengths.
  const double magnitude=std::hypot(dipole[0],dipole[1],dipole[2]);
  const double norm=std::hypot(magnitude,dipoleEpsilon_);
  const double value=magnitude*(magnitude/norm)/(1.0+dipoleEpsilon_/norm);
  Vector direction;
  for(unsigned axis=0; axis<3; ++axis) {
    direction[axis]=dipole[axis]/norm;
  }
  std::vector<double> sensitivity(centers_.size());
  std::vector<Vector> derivatives(getNumberOfAtoms());
  Tensor virial;
  for(unsigned i=0; i<centers_.size(); ++i) {
    sensitivity[i]=dotProduct(direction,displacements[i]);
    if(ownsDirectDerivatives()) {
      const Vector direct=defect[i]*direction;
      derivatives[i]+=direct;
      virial-=Tensor(direct,displacements[i]);
    }
  }
  addAssignmentDerivatives(assignment,sensitivity,derivatives,virial);
  finalize(value,derivatives,virial);
}

//+PLUMEDOC COLVAR VORONOI_POSITION
/*
Calculate a defect-weighted Cartesian position relative to a fixed origin.

Molecular identity alone does not say where a hydronium, hydroxide, or another
coordination defect is located.  This Action weights the coordinates of the
possible host centers by the smooth defects defined in
[VORONOI_COORDINATION](VORONOI_COORDINATION.md).  It replaces atom-list-index
moments with a physical Cartesian coordinate and provides analytical
coordinate and box derivatives.  To measure the separation between two
defects, see [VORONOI_DISTANCE](VORONOI_DISTANCE.md).

Legacy index-weighted observables such as $\sum_i i q_i^2$ depend on the
order in which centers are listed: reordering chemically identical input can
change the value even when the configuration is unchanged.  Such an index is
useful at most as an internal diagnostic and is a poor general bias coordinate.
It is intentionally not reproduced here.  Use SELECT and a physical
VORONOI_POSITION coordinate when the spatial location of a defect is needed.

## Definition

SELECT defines the set of centers $S$.  AXIS gives the Cartesian component
$\alpha$, and ORIGIN gives its fixed reference coordinate $x_0$.  Let
$\mathbf{r}_i^{(0)}$ be the projection of center $i$ onto the origin plane,
with its other coordinates unchanged.  The periodic displacement is

$$
 u_i=\left[\operatorname{minimage}
 \left(\mathbf{r}_i-\mathbf{r}_i^{(0)}\right)\right]_\alpha ,
$$

where $\mathbf{r}_i$ is the center position.  With NOPBC, the displacement
is the direct difference $x_{i,\alpha}-x_0$.  The unnormalized Action is

$$
 P=\sum_{i\in S}g(q_i)f(u_i),
$$

where $g(q_i)=q_i^2$ for defects retained by SIGN and zero for excluded
defects.  The spatial function is $f(u)=u$ by default and
$f(u)=|u|$ with ABSOLUTE.  SELECT defaults to all CENTERS.

With NORMALIZE, the returned value is

$$
 \bar P=\frac{\sum_{i\in S} g(q_i)f(u_i)}{\sum_{i\in S} g(q_i)}.
$$

The unnormalized form naturally approaches zero in a neutral configuration
and measures position multiplied by defect activity.  The normalized form is
a defect-weighted mean position, but is defined only when a selected defect is
present.  If its denominator is no larger than TOLERANCE, the Action stops
instead of returning a NaN or an arbitrarily amplified coordinate.

## Selecting the observable

- SIGN=POSITIVE tracks over-coordinated centers; SIGN=NEGATIVE tracks
  under-coordinated centers; SIGN=ALL includes both.
- ABSOLUTE measures distance from the fixed origin.  Without ABSOLUTE, the
  sign of the selected Cartesian side is retained.
- NORMALIZE removes the magnitude of the total squared defect.  Use it only
  when the relevant defect is guaranteed to exist throughout the sampled
  region.
- SELECT restricts possible hosts, for example to water O atoms while leaving
  a reactive molecular site in CENTERS for the shared assignment.

The sign-gated squared weight has a continuous first derivative at
$q_i=0$ but a discontinuous second derivative.  ABSOLUTE is
non-differentiable at $u_i=0$.  Without ABSOLUTE, the direct Cartesian
derivative is smooth away from the periodic branch cut.

## Derivatives and bias suitability

The implementation differentiates both the defect weight and the selected
center coordinate.  With NORMALIZE, the quotient rule is evaluated
analytically.  Box derivatives use the same periodic images as the value.
This makes the Action usable as a bias coordinate within its declared smooth
region, but the following surfaces require special care:

1. a change of minimum image (at half a box length in an orthorhombic cell);
2. the ABSOLUTE cusp at ORIGIN;
3. the second-derivative cusp where a sign-selected defect changes sign;
4. an NLIST membership change;
5. the low-weight boundary of NORMALIZE.

A numerical derivative check must use a frame away from these surfaces.  A
successful check at one frame does not remove a branch cut elsewhere in the
sampled domain.

## Periodic boundaries and reference frames

ORIGIN is a fixed Cartesian coordinate, not an atom, a center of mass, or an
automatically detected interface.  With periodic boundaries, the displacement
is minimum-image and therefore has a branch cut.  This is appropriate only
when the cell and origin define a reproducible frame.

For a drifting slab, moving droplet, flexible pore, or fluctuating interface,
first construct a physically justified external reference and keep all
coordinates in one consistent image convention.  VORONOI_POSITION does not
unwrap trajectories or locate an instantaneous interface.  NOPBC removes the
minimum-image mapping but does not by itself make wrapped molecular-dynamics
coordinates continuous.

The coordination page explains the
[common assignment inputs](VORONOI_COORDINATION.md#soft-assignment-and-coordination-defects),
[neighbor-list options](VORONOI_COORDINATION.md#exact-and-neighbor-list-calculations),
and [CPU and CUDA backends](VORONOI_COORDINATION.md#shared-and-cuda-assignment-backends).
Position values can magnify small assignment errors through the distance
from ORIGIN.  Converge the CV and its derivatives against full-pair mode.

## Worked example 1: water self-ions at an interface

For a slab normal to $z$, positive and negative defects can be monitored
relative to a fixed plane.  [Zhang and Xu (2025)](https://doi.org/10.1021/acs.langmuir.4c05004)
used this approach to track water self-ions at interfaces.  The unnormalized
form below remains defined in neutral configurations.

```plumed
UNITS LENGTH=A
WaterO: GROUP ATOMS=1-4
WaterH: GROUP ATOMS=5-12

h3o_z: VORONOI_POSITION CENTERS=WaterO ASSIGNED=WaterH KAPPA=5 REFERENCE=2 AXIS=Z ORIGIN=5 SIGN=POSITIVE ABSOLUTE
oh_z: VORONOI_POSITION CENTERS=WaterO ASSIGNED=WaterH KAPPA=5 REFERENCE=2 AXIS=Z ORIGIN=5 SIGN=NEGATIVE ABSOLUTE
PRINT ARG=h3o_z,oh_z FILE=COLVAR
```

The two values combine defect amount and distance from the plane.  They are
well suited to monitoring neutral frames because both become zero as their
selected defect disappears.

## Worked example 2: normalized ion location

When a positive defect is known to remain present, NORMALIZE returns its
defect-weighted mean signed location.  This input intentionally omits ABSOLUTE
so the two sides of the reference plane remain distinguishable.

```plumed
UNITS LENGTH=A
WaterO: GROUP ATOMS=1-4
WaterH: GROUP ATOMS=5-12

h3o_signed_z: VORONOI_POSITION CENTERS=WaterO ASSIGNED=WaterH KAPPA=5 REFERENCE=2 AXIS=Z ORIGIN=5 SIGN=POSITIVE NORMALIZE TOLERANCE=1e-10
PRINT ARG=h3o_signed_z FILE=COLVAR
```

Use the unnormalized form when recombination is allowed.  Near a neutral
state the normalization denominator can become too small to give a stable
position.

## Worked example 3: restrict hosts while retaining a reactive site

All centers participate in assigning the transferable hydrogens, while SELECT
restricts the reported location to water oxygen atoms.  This is useful when a
reactive molecular or catalytic site must compete for protons but should not
be interpreted as an interfacial water ion.

```plumed
UNITS LENGTH=A
WaterO: GROUP ATOMS=1-3
ReactiveN: GROUP ATOMS=4
TransferableH: GROUP ATOMS=5-11
Centers: GROUP ATOMS=WaterO,ReactiveN

water_positive_z: VORONOI_POSITION CENTERS=Centers ASSIGNED=TransferableH SELECT=WaterO KAPPA=5 REFERENCE=2,2,2,1 AXIS=Z ORIGIN=5 SIGN=POSITIVE ABSOLUTE
PRINT ARG=water_positive_z FILE=COLVAR
```

Choose NL_CUTOFF, NL_STRIDE, and ORIGIN for the target system and validate
against the full-pair calculation in the intended reference frame.

## Validation checklist and troubleshooting

- Visualize the selected centers and ORIGIN in representative periodic frames.
- Translate the system by a lattice vector and verify the same minimum-image
  value.
- Place a test center on both sides of a boundary and map the expected branch
  explicitly.
- Compare analytical and numerical coordinate and box derivatives away from
  the branch cut, ABSOLUTE cusp, and sign boundary.
- Confirm that NORMALIZE remains safely above TOLERANCE over the intended
  trajectory.
- If the sign is reversed, inspect AXIS, ORIGIN, image convention, and whether
  ABSOLUTE was intended.
- If the value jumps by about a box length, the trajectory crossed the
  minimum-image branch; this is a coordinate-design problem, not a force
  precision problem.
- If a drifting interface is the true reference, define and validate that
  moving reference before applying a bias.  Changing ORIGIN to a guessed
  constant only hides the drift.
*/
//+ENDPLUMEDOC

class VoronoiPosition : public SoftVoronoiBase {
  unsigned axis_;
  double origin_;
  double tolerance_;
  bool absolute_;
  bool normalize_;
  std::string sign_;
  std::vector<unsigned> selected_;

public:
  explicit VoronoiPosition(const ActionOptions&);
  static void registerKeywords(Keywords&);
  void calculate() override;
};

PLUMED_REGISTER_ACTION(VoronoiPosition,"VORONOI_POSITION")

void VoronoiPosition::registerKeywords(Keywords& keys) {
  Colvar::registerKeywords(keys);
  keys.addDOI("10.1021/acs.langmuir.4c05004");
  registerCommonKeywords(keys);
  keys.add("atoms","SELECT","Subset of CENTERS included in the position; the default is all centers");
  keys.add("compulsory","AXIS","Cartesian axis X, Y, or Z");
  keys.add("compulsory","ORIGIN","Fixed Cartesian origin coordinate");
  keys.add("compulsory","SIGN","ALL","Use ALL, POSITIVE, or NEGATIVE defects");
  keys.add("compulsory","TOLERANCE","1e-12","Minimum total weight accepted by NORMALIZE");
  keys.addFlag("ABSOLUTE",false,"Use the absolute displacement from ORIGIN");
  keys.addFlag("NORMALIZE",false,"Divide by the total selected defect weight");
  setScalarDescription(keys,"the selected defect-weighted Cartesian position relative to ORIGIN");
}

VoronoiPosition::VoronoiPosition(const ActionOptions& ao):
  Action(ao),
  SoftVoronoiBase(ao),
  axis_(0),
  origin_(0.0),
  tolerance_(1e-12),
  absolute_(false),
  normalize_(false),
  sign_("ALL") {
  std::vector<AtomNumber> selectedAtoms;
  parseAtomList("SELECT",selectedAtoms);
  selected_=mapSelection(selectedAtoms,"SELECT",true);

  std::string axis;
  parse("AXIS",axis);
  std::transform(axis.begin(),axis.end(),axis.begin(),
  [](const char value) {
    return static_cast<char>(std::toupper(static_cast<unsigned char>(value)));
  });
  if(axis=="X") {
    axis_=0;
  } else if(axis=="Y") {
    axis_=1;
  } else if(axis=="Z") {
    axis_=2;
  } else {
    error("AXIS must be X, Y, or Z");
  }

  parse("ORIGIN",origin_);
  if(!std::isfinite(origin_)) {
    error("ORIGIN must be finite");
  }
  parse("SIGN",sign_);
  sign_=normalizedSign(sign_);
  parse("TOLERANCE",tolerance_);
  if(!std::isfinite(tolerance_) || tolerance_<=0.0) {
    error("TOLERANCE must be finite and positive");
  }
  parseFlag("ABSOLUTE",absolute_);
  parseFlag("NORMALIZE",normalize_);

  finishSetup("VORONOI_POSITION");
  log.printf("  reducing %u selected centers along axis %u from origin %g\n",
             static_cast<unsigned>(selected_.size()),axis_+1,origin_);
}

void VoronoiPosition::calculate() {
  const Assignment& assignment=calculateAssignment();
  const std::vector<double> defect=defects(assignment);
  std::vector<Vector> imagePositions(selected_.size());
  std::vector<double> function(selected_.size(),0.0);
  std::vector<double> weight(selected_.size(),0.0);
  std::vector<double> weightDerivative(selected_.size(),0.0);
  std::vector<double> functionDerivative(selected_.size(),0.0);

  double numerator=0.0;
  double denominator=0.0;
  for(unsigned s=0; s<selected_.size(); ++s) {
    const unsigned i=selected_[s];
    Vector reference=getPosition(i);
    reference[axis_]=origin_;
    const Vector relative=pbc_ ?
                          pbcDistance(reference,getPosition(i)) :
                          delta(reference,getPosition(i));
    const double displacement=relative[axis_];
    imagePositions[s]=pbc_ ? reference+relative : getPosition(i);
    if(!std::isfinite(displacement)) {
      error("VORONOI_POSITION displacement is non-finite");
    }
    function[s]=absolute_ ?
                std::fabs(displacement) : displacement;
    functionDerivative[s]=absolute_ ?
                          (displacement>0.0 ? 1.0 :
                           (displacement<0.0 ? -1.0 : 0.0)) : 1.0;

    const bool included=
      sign_=="ALL" ||
      (sign_=="POSITIVE" && defect[i]>0.0) ||
      (sign_=="NEGATIVE" && defect[i]<0.0);
    if(included) {
      weight[s]=defect[i]*defect[i];
      weightDerivative[s]=2.0*defect[i];
      numerator+=weight[s]*function[s];
      denominator+=weight[s];
    }
  }

  if(normalize_ && (!std::isfinite(denominator) ||
                    denominator<=tolerance_)) {
    error("VORONOI_POSITION total weight is below TOLERANCE");
  }
  const double value=normalize_ ? numerator/denominator : numerator;
  std::vector<double> derivativeByDefect(centers_.size(),0.0);
  std::vector<Vector> derivatives(getNumberOfAtoms());
  Tensor virial;
  const bool directOwner=ownsDirectDerivatives();
  for(unsigned s=0; s<selected_.size(); ++s) {
    const unsigned i=selected_[s];
    if(weight[s]==0.0 && weightDerivative[s]==0.0) {
      continue;
    }
    derivativeByDefect[i]+=
      normalize_ ?
      weightDerivative[s]*(function[s]-value)/denominator :
      weightDerivative[s]*function[s];

    if(directOwner) {
      const double directScalar=
        (normalize_ ? weight[s]/denominator : weight[s])*
        functionDerivative[s];
      Vector directDerivative;
      directDerivative[axis_]=directScalar;
      derivatives[i]+=directDerivative;
      // A triclinic lattice translation can change every Cartesian component.
      virial-=Tensor(imagePositions[s],directDerivative);
    }
  }

  addAssignmentDerivatives(assignment,derivativeByDefect,
                           derivatives,virial);
  finalize(value,derivatives,virial);
}

}
}
