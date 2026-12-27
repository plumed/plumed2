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
#include "ReactiveVoronoiCertificateEvents.h"
#include "core/ActionRegister.h"
#include "core/ActionSet.h"
#include "core/PlumedMain.h"
#include "tools/Communicator.h"
#include "tools/NeighborList.h"
#include "tools/OpenMP.h"
#include "tools/SwitchingFunction.h"

#include <algorithm>
#include <array>
#include <unordered_map>
#include <cctype>
#include <cmath>
#include <iomanip>
#include <limits>
#include <cstdint>
#include <memory>
#include <new>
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

class VoronoiRole;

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
    // Non-owning, only for actions launched on this exact snapshot and KAPPA.
    mutable std::vector<VoronoiRole*> roles;
  };

  struct CudaNeighbors {
    // Nonperiodic two-list searches retain the original pair scan order.
    std::vector<std::pair<unsigned,unsigned>> orderedPairs;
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
    std::uint64_t generation=0;
    std::vector<Vector> positions;
    Tensor box;
    std::vector<PairData> geometry;
    std::map<double,Assignment> assignments;
    std::map<double,std::shared_ptr<ReactiveVoronoiBackend>> cuda;
    CudaNeighbors cudaNeighbors;
  };
  std::shared_ptr<SharedEvaluation> shared_;
  std::uint64_t launchGeneration_=0;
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
  bool sharedCoordinatesMatch(bool fromLaunch=false) const;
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
  std::pair<unsigned,unsigned> candidatePair(unsigned index) const;

  bool pbc_;
  bool serial_;
  bool invalidateList_;
  bool firstTime_;
  bool filterCandidatePairs_;
  bool useCellList_;
  double kappa_;
  std::string score_="LINEAR", assignmentMethod_="SOFTMAX";
  double sigma_=0.0;
  bool ksvPreset_=false;
  bool certified_=false, certificateEvents_=false, certificateDevice_=false;
  ReactiveVoronoiCertificateEvents events_;
  double eventsGuard_=0;
  double certificateSkin_=0.0, certificateRadius_=0.0, certificateBlockLength_=0.0;
  struct CertificateBlock {
    std::vector<unsigned> columns;
    std::vector<std::pair<unsigned,unsigned>> owners;
    double margin=std::numeric_limits<double>::infinity();
    double separation=std::numeric_limits<double>::infinity();
  };
  std::vector<CertificateBlock> certificateBlocks_;
  std::vector<unsigned> certificateBlockIndex_;
  unsigned long blockChecks_=0, blockHits_=0, blockColumns_=0;

  unsigned long localColumns_=0, fullFallbacks_=0, certificatePairs_=0;
  std::vector<Vector> certificatePositions_;
  Tensor certificateBox_;
  std::vector<unsigned> certificateOwner_;
  std::vector<double> certificateMargin_;
  unsigned long certificateRebuilds_=0, certificateHits_=0;
  unsigned long certificateSingletons_=0, certificateNormalizations_=0;
  Assignment computeCertifiedAssignment();
  double neighborCutoff_;
  double neighborSkin_;
  std::shared_ptr<NeighborList> neighborList_;
  std::vector<AtomNumber> centers_;
  std::vector<AtomNumber> assigned_;
  // Geometry-only atoms used by derived reductions; never assignment candidates.
  std::vector<AtomNumber> additionalAtoms_;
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
  std::size_t assignmentAtomCount() const {
    return centers_.size()+assigned_.size();
  }
  const std::vector<Vector>& assignmentPositions(std::vector<Vector>&) const;
  const Assignment& calculateAssignment(bool fromLaunch);
  std::vector<double> defects(const Assignment&) const;
  void addAssignmentDerivatives(const Assignment&, const std::vector<double>&,
                                std::vector<Vector>&, Tensor&);
  void finishSetup(const std::string&);
  void finalize(double, std::vector<Vector>&, Tensor&);
  void finishReduction(double value, const Assignment& assignment,
                       const std::vector<double>& sensitivity,
                       std::vector<Vector>& derivatives, Tensor& virial) {
    if(!needsReductionDerivatives()) {
      setCheckedValue(value);
      return;
    }
    addAssignmentDerivatives(assignment,sensitivity,derivatives,virial);
    finalize(value,derivatives,virial);
  }
  bool needsReductionDerivatives() const {
    return !doNotCalculateDerivatives() || isOptionOn("GRADIENTS") || checkNumericalDerivatives();
  }
  void setCheckedValue(double value) {
    if(!std::isfinite(value)) {
      error("reactive Voronoi value is non-finite");
    }
    setValue(value);
  }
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
  keys.add("optional","KAPPA","Positive sharpness in inverse length units; required for SCORE=LINEAR unless KSV supplies the default");
  keys.add("compulsory","SCORE","LINEAR","Distance score: LINEAR or GAUSSIAN");
  keys.add("optional","ASSIGNMENT","Probability map: SOFTMAX (legacy default) or ENTMAX15 (KSV preset)");
  keys.addFlag("KSV",false,"Opt-in physical-unit-aware Entmax15 preset with exact spatial and temporal certificates; legacy defaults are unchanged without this flag");
  keys.add("optional","CERTIFICATE_BLOCK_LENGTH","Positive spatial block length for two-level saturation certificates; zero disables; requires CERTIFIED");
  keys.add("optional","CERTIFICATE_RADIUS","Initial local support radius in length units; zero (default without KSV) scans all centers; requires CERTIFIED");
  keys.addFlag("CERTIFICATE_EVENTS",false,"Use observed-displacement expiry events for exact certificates; requires CERTIFIED");
  keys.addFlag("CERTIFICATE_DEVICE",false,"Compute CUDA displacement monitoring on the device; requires CERTIFIED; CPU keeps its native monitor");
  keys.addFlag("CERTIFIED",false,"Use exact saturation certificates for LINEAR ENTMAX15 assignments");
  keys.add("optional","CERTIFICATE_SKIN","Positive displacement budget for certificate rebuilds, in length units; requires CERTIFIED");
  keys.add("optional","SIGMA","Positive Gaussian width in length units; required for SCORE=GAUSSIAN");
  keys.add("compulsory","REFERENCE",
           "One intended occupancy broadcast to all CENTERS, or one value per CENTER in CENTERS order");
  keys.add("optional","BACKEND","Assignment backend: CPU (legacy default), CUDA, or AUTO; KSV chooses CPU below 4096 centers and AUTO otherwise");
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

  parseFlag("KSV",ksvPreset_);
  if(ksvPreset_) {
    if(usingNaturalUnits()) {
      error("KSV preset requires physical length units; use explicit ENTMAX15 options for natural units");
    }
    assignmentMethod_="ENTMAX15";
    backend_=centers_.size()<4096 ? "CPU" : "AUTO";
    kappa_=30.0*getUnits().getLength();
  }
  parse("BACKEND",backend_);
  std::transform(backend_.begin(),backend_.end(),backend_.begin(),
  [](const char value) {
    return static_cast<char>(std::toupper(static_cast<unsigned char>(value)));
  });
  if(ksvPreset_) {
    const double nm=1.0/getUnits().getLength();
    const bool largeCuda=backend_!="CPU" && centers_.size()>=4096;
    certificateSkin_=(backend_=="CPU" ? 0.02 : largeCuda ? 0.1 : 0.035)*nm;
    certificateRadius_=(backend_=="CPU" ? 0.25 : largeCuda ? 0.6 : 0.35)*nm;
    certificateBlockLength_=0.3*nm;
  }
  parse("SCORE",score_);
  parse("ASSIGNMENT",assignmentMethod_);
  if(score_!="LINEAR" && score_!="GAUSSIAN") {
    error("SCORE must be LINEAR or GAUSSIAN");
  }
  if(assignmentMethod_!="SOFTMAX" && assignmentMethod_!="ENTMAX15") {
    error("ASSIGNMENT must be SOFTMAX or ENTMAX15");
  }
  if(ksvPreset_ && (assignmentMethod_!="ENTMAX15" || score_!="LINEAR")) {
    error("KSV requires ASSIGNMENT=ENTMAX15 SCORE=LINEAR");
  }
  parse("KAPPA",kappa_);
  parse("SIGMA",sigma_);
  parseFlag("CERTIFIED",certified_);
  parseFlag("CERTIFICATE_EVENTS",certificateEvents_);
  parseFlag("CERTIFICATE_DEVICE",certificateDevice_);
  if(ksvPreset_) {
    certified_=true;
    certificateEvents_=true;
    certificateDevice_=true;
  }
  if(certificateDevice_ && !certified_) {
    error("CERTIFICATE_DEVICE requires CERTIFIED");
  }
  if(certificateEvents_ && !certified_) {
    error("CERTIFICATE_EVENTS requires CERTIFIED");
  }
  parse("CERTIFICATE_SKIN",certificateSkin_);
  parse("CERTIFICATE_RADIUS",certificateRadius_);
  parse("CERTIFICATE_BLOCK_LENGTH",certificateBlockLength_);
  if(!std::isfinite(certificateBlockLength_) || certificateBlockLength_<0.0) {
    error("CERTIFICATE_BLOCK_LENGTH must be finite and nonnegative");
  }
  if(certificateBlockLength_>0.0 && !certified_) {
    error("CERTIFICATE_BLOCK_LENGTH requires CERTIFIED");
  }
  if(!std::isfinite(certificateRadius_) || certificateRadius_<0.0) {
    error("CERTIFICATE_RADIUS must be finite and nonnegative");
  }
  if(certificateRadius_>0.0 && !certified_) {
    error("CERTIFICATE_RADIUS requires CERTIFIED");
  }
  if(certified_) {
    if(assignmentMethod_!="ENTMAX15" || score_!="LINEAR") {
      error("CERTIFIED requires ASSIGNMENT=ENTMAX15 SCORE=LINEAR");
    }
    if(!std::isfinite(certificateSkin_) || certificateSkin_<=0.0) {
      error("CERTIFICATE_SKIN must be finite and positive with CERTIFIED");
    }
  } else if(certificateSkin_!=0.0) {
    error("CERTIFICATE_SKIN requires CERTIFIED");
  }
  if(score_=="LINEAR") {
    if(!std::isfinite(kappa_) || kappa_<=0.0) {
      error("KAPPA must be finite and positive");
    }
    if(sigma_!=0.0) {
      error("SIGMA requires SCORE=GAUSSIAN");
    }
  } else {
    if(!std::isfinite(sigma_) || sigma_<=0.0) {
      error("SIGMA must be finite and positive for SCORE=GAUSSIAN");
    }
    if(kappa_!=0.0) {
      error("KAPPA is not used with SCORE=GAUSSIAN; specify SIGMA instead");
    }
  }
  if(assignmentMethod_=="ENTMAX15" && comm.Get_size()!=1) {
    error("ASSIGNMENT=ENTMAX15 currently requires a single MPI rank");
  }
  parseVector("REFERENCE",reference_);
  broadcastOrCheck(reference_,centers_.size(),"REFERENCE");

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

  if(ksvPreset_) {
    log.printf("  KSV preset: kappa=%g skin=%g radius=%g block=%g backend=%s; exact certificate fallback enabled\n",
               kappa_,certificateSkin_,certificateRadius_,certificateBlockLength_,backend_.c_str());
  }
  bool useNeighborList=false;
  double neighborCutoff=0.0;
  double neighborSkin=0.0;
  int neighborStride=0;
  parseFlag("NLIST",useNeighborList);
  if(!useNeighborList) {
    for(const auto* key : {
          "NL_CUTOFF","NL_STRIDE","NL_SKIN"
        }) {
      if(!getKeyword(key).empty()) {
        error(std::string(key)+" requires NLIST");
      }
    }
  }
  if(useNeighborList) {
    if(assignmentMethod_=="ENTMAX15") {
      error("ASSIGNMENT=ENTMAX15 currently requires full candidates without NLIST");
    }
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
    const bool requestCellList=fullPairCount>=32768ULL*neighborThreads;
    neighborList_=makeCandidateNeighborList<NeighborList>(
                    centers_,assigned_,serial_,pbc_,getPbc(),comm,
                    candidateCutoff,neighborStride,requestCellList,
                    useCellList_);
    if(neighborSkin_>0.0) {
      // the list is also updated when an atom moves by more than half the skin
      neighborList_->setSkin(neighborSkin_);
    }
    filterCandidatePairs_=filterCandidatePairs_ || useCellList_;
  } else if(assignmentMethod_=="SOFTMAX") {
    // Dense CUDA uses no host pair indices. Preserve the full-list limit
    // before multiplying the sizes or narrowing the count for the CPU scan.
    static_assert(NeighborList::defaultMaxPairs<=std::numeric_limits<unsigned>::max());
    if(centers_.size()>NeighborList::defaultMaxPairs/assigned_.size()) {
      error("dense Softmax CENTERS times ASSIGNED exceeds the default NeighborList pair limit");
    }
  } else if(!certified_) {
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
          other->score_==score_ && other->assignmentMethod_==assignmentMethod_ &&
          other->sigma_==sigma_ && other->certified_==certified_ &&
          other->certificateSkin_==certificateSkin_ &&
          other->certificateRadius_==certificateRadius_ &&
          other->certificateBlockLength_==certificateBlockLength_ &&
          other->certificateEvents_==certificateEvents_ &&
          other->certificateDevice_==certificateDevice_ &&
          std::tie(other->neighborCutoff_,other->neighborSkin_)==
          std::tie(neighborCutoff_,neighborSkin_) &&
          (!neighborList_ || other->neighborList_->getStride()==neighborList_->getStride()) &&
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
  if(backend_!="CPU") {
    // the assignment on the GPU is started as soon as the atoms are available
    setLaunchable();
  }
  // PLUMED 2.8 needs the full atom list to preserve absolute-index mapping.
  // Value::resizeDerivatives takes an int and adds one for the value
  // to the three entries per atom and the nine box derivatives.
  constexpr std::size_t maxAtoms=(std::numeric_limits<int>::max()-10)/3;
  if(!neighborList_ && !certified_ && assignmentAtomCount()+additionalAtoms_.size()>maxAtoms) {
    error("dense Softmax exceeds the atom derivative index range");
  }
  auto atomList=centers_;
  atomList.insert(atomList.end(),assigned_.begin(),assigned_.end());
  if(neighborList_) {
    atomList=neighborList_->getFullAtomList();
  }
  atomList.insert(atomList.end(),additionalAtoms_.begin(),additionalAtoms_.end());
  requestAtoms(atomList);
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
    // finishSetup registers the immutable full list, including for trial evaluations.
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
  auto backend=independentCuda_;
  if(shared_) {
    const auto context=shared_->cuda.find(kappa_);
    if(context!=shared_->cuda.end()) {
      backend=context->second;
    }
  }
  if(auto* entmax=dynamic_cast<ReactiveVoronoiEntmaxBackend*>(backend.get())) {
    log.printf("  reactive Voronoi CUDA Entmax %s: %s\n",getLabel().c_str(),entmax->statistics().c_str());
  }
  if(certificateEvents_ && !backend) {
    log.printf("  reactive Voronoi displacement events %s: expired=%lu\n",getLabel().c_str(),events_.expired());
  }
  if(certified_ && !backend) {
    log.printf("  reactive Voronoi blocks %s: checks=%lu hits=%lu columns=%lu\n",
               getLabel().c_str(),blockChecks_,blockHits_,blockColumns_);
    log.printf("  reactive Voronoi certificates %s: rebuilds=%lu certified_columns=%lu singleton_columns=%lu normalized_columns=%lu\n",
               getLabel().c_str(),certificateRebuilds_,certificateHits_,certificateSingletons_,certificateNormalizations_);
    log.printf("  reactive Voronoi coverage %s: local_columns=%lu full_fallbacks=%lu geometry_pairs=%lu\n",
               getLabel().c_str(),localColumns_,fullFallbacks_,certificatePairs_);
  }
  log.printf("  reactive Voronoi %s: assignments=%lu cache_hits=%lu geometry_hits=%lu\n",
             getLabel().c_str(),evaluations_,hits_,geometryHits_);
}

bool SoftVoronoiBase::sharedCoordinatesMatch(bool fromLaunch) const {
  if(!shared_->valid || shared_->step!=getStep() ||
      shared_->evaluation!=getEvaluationId() ||
      shared_->positions.size()!=assignmentAtomCount()) {
    return false;
  }
  // launch() checked this snapshot. PLUMED cancels the launch if atoms
  // change, and the generation guards against a cache replacement by
  // another consumer before calculate() (e.g. numerical derivatives).
  if(fromLaunch && launchGeneration_==shared_->generation) {
    return true;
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
  ++shared_->generation;
  shared_->valid=false;
  shared_->geometry.clear();
  shared_->assignments.clear();
  // Role anchors do not change assignment weights. Share only the immutable
  // center/assigned prefix even when reductions request different extra atoms.
  shared_->positions.assign(getPositions().begin(),
                            getPositions().begin()+assignmentAtomCount());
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
  }
  launchGeneration_=shared_->generation;
  if(shared_->assignments.count(kappa_)) {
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

const SoftVoronoiBase::Assignment& SoftVoronoiBase::calculateAssignment(bool fromLaunch) {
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
  if(!sharedCoordinatesMatch(fromLaunch)) {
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
  if(score_!="LINEAR") {
    unsupported="SCORE/ASSIGNMENT combination; use BACKEND=CPU for the experimental definitions";
  } else if(comm.Get_size()!=1) {
    unsupported="multiple MPI ranks";
  } else if(pbc_) {
    const Tensor& box=getPbc().getBox();
    const double determinant=box.determinant();
    if(!getPbc().isSet() || !std::isfinite(determinant) || std::fabs(determinant)<=1.0e-14) {
      error("non-finite or degenerate periodic box at step="+std::to_string(getStep()));
    }
    if(!voronoiDiagonalBox(box)) {
      unsupported="triclinic PBC or nonpositive box lengths";
    }
  }
  // The host atom limit also covers Cartesian offsets on the device.
  // The dense backward kernel indexes nine virial entries per assigned atom.
  if(unsupported.empty() && !neighborList_ && !certified_ &&
      assigned_.size()>std::numeric_limits<int>::max()/9) {
    unsupported="dense Softmax indexing for these CENTERS and ASSIGNED sizes";
  }
  if(!unsupported.empty()) {
    if(backend_=="CUDA") {
      error("CUDA backend does not support "+unsupported+". Check BACKEND and the requested assignment settings.");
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
      if(!registry.check(images,assignmentMethod_=="ENTMAX15" ? "CUDA_ENTMAX15" : "CUDA")) {
        throw std::runtime_error("No CUDA Voronoi backend is available: it is in the gpu_voronoi module (--enable-modules=+gpu_voronoi, or the extension).");
      }
      const auto create=registry.get(images,assignmentMethod_=="ENTMAX15" ? "CUDA_ENTMAX15" : "CUDA");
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
  logBackend("CUDA",device+(assignmentMethod_=="ENTMAX15" ?
                            "; Entmax15 assignment and derivatives; host epoch topology; monitor reported in statistics" :
                            neighborCutoff_>0 ? "; NLIST assignment and assignment derivatives" :
                            "; assignment and assignment derivatives"));
  return context;
}

std::pair<unsigned,unsigned> SoftVoronoiBase::candidatePair(const unsigned index) const {
  if(!pbc_ && useCellList_) {
    const auto& neighbors=shared_ ? shared_->cudaNeighbors : independentCudaNeighbors_;
    return neighbors.orderedPairs[index];
  }
  if(!neighborList_) {
    // Same center-major order as NeighborList with two complete lists.
    const unsigned width=assigned_.size();
    return {index/width,static_cast<unsigned>(centers_.size())+index%width};
  }
  return neighborList_->getClosePair(index);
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
  if(!pbc_ && useCellList_) {
    // Match the center-first pair scan within each assigned atom's row.
    // No other ordering survives the transpose to GPU adjacency lists.
    for(unsigned j=0; j<assigned_.size(); ++j) {
      std::sort(neighbors.centers.begin()+neighbors.offsets[j],
                neighbors.centers.begin()+neighbors.offsets[j+1]);
    }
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

// Entmax15 has exactly one nonzero weight if the best score exceeds all
// others by at least two. Complete-pool nearest/second-nearest distances at
// an epoch prove this until relative motions can close that score gap.
SoftVoronoiBase::Assignment SoftVoronoiBase::computeCertifiedAssignment() {
  std::vector<Vector> prefix;
  const auto& positions=assignmentPositions(prefix);
  const Tensor box=getPbc().getBox();
  double numericalScale=std::max(1.0,1.0/kappa_);
  for(const auto& position: positions) {
    if(!finiteVector(position)) {
      error("CERTIFIED encountered non-finite coordinates");
    }
    for(unsigned axis=0; axis<3; ++axis) {
      numericalScale=std::max(numericalScale,std::fabs(position[axis]));
    }
  }
  if(pbc_) {
    if(!getPbc().isSet() || !finiteTensor(box)) {
      error("CERTIFIED requires a finite periodic box");
    }
    if(!voronoiDiagonalBox(box)) {
      error("CERTIFIED currently requires orthorhombic PBC or NOPBC on both CPU and CUDA");
    }
    for(unsigned axis=0; axis<3; ++axis) {
      numericalScale=std::max(numericalScale,box(axis,axis));
    }
  }
  const double guard=128*std::numeric_limits<double>::epsilon()*numericalScale;
  const auto displacement=[&](const Vector& first, const Vector& second) {
    return pbc_ ? pbcDistance(first,second) : delta(first,second);
  };
  bool rebuild=certificatePositions_.size()!=positions.size() ||
               (certificateEvents_ && guard>eventsGuard_);
  if(pbc_ && !rebuild) {
    for(unsigned axis=0; axis<3; ++axis) {
      for(unsigned other=0; other<3; ++other) {
        rebuild=rebuild || box(axis,other)!=certificateBox_(axis,other);
      }
    }
  }
  std::vector<double> movement(positions.size(),0.0);
  double maxCenterMovement=0.0;
  if(!rebuild) {
    for(unsigned atom=0; atom<positions.size(); ++atom) {
      movement[atom]=displacement(certificatePositions_[atom],positions[atom]).modulo();
      rebuild=rebuild || movement[atom]>certificateSkin_;
      if(atom<centers_.size()) {
        maxCenterMovement=std::max(maxCenterMovement,movement[atom]);
      }
    }
  }
  const auto pairGeometry=[&](const unsigned i, const unsigned j) {
    ++certificatePairs_;
    PairData pair= {};
    pair.center=i;
    pair.assigned=j;
    pair.distance=displacement(positions[i],positions[centers_.size()+j]);
    pair.length=pair.distance.modulo();
    if(!finiteVector(pair.distance) || !std::isfinite(pair.length) ||
        pair.length<=std::numeric_limits<double>::epsilon()) {
      error("CERTIFIED encountered invalid CENTER/ASSIGNED separation");
    }
    pair.score=-kappa_*pair.length;
    if(!std::isfinite(pair.score)) {
      error("CERTIFIED encountered non-finite score");
    }
    return pair;
  };
  // Rebuild the spatial index from current coordinates on every evaluation.
  // Its storage scales with centers, not box volume or the Cartesian product.
  using Cell=std::array<int,3>;
  struct CellHash {
    std::size_t operator()(const Cell& cell) const {
      std::size_t hash=0;
      for(const int index: cell) {
        hash^=std::hash<int> {}(index)+0x9e3779b9U+(hash<<6)+(hash>>2);
      }
      return hash;
    }
  };
  std::unordered_map<Cell,std::vector<unsigned>,CellHash> cells;
  const double queryRadius=certificateRadius_+guard;
  bool useLocal=certificateRadius_>0.0 && std::isfinite(queryRadius);
  Cell cellCounts= {{1,1,1}};
  Vector cellWidths(queryRadius,queryRadius,queryRadius);
  if(useLocal && pbc_) {
    for(unsigned axis=0; axis<3; ++axis) {
      // Capping the number of bins only increases their width; it cannot
      // omit candidates. Sparse storage avoids allocation for empty space.
      const double count=std::floor(box(axis,axis)/queryRadius);
      cellCounts[axis]=static_cast<int>(std::max(1.0,std::min(1000000.0,count)));
      cellWidths[axis]=box(axis,axis)/cellCounts[axis];
    }
  }
  const auto locate=[&](const Vector& position, Cell& cell) {
    for(unsigned axis=0; axis<3; ++axis) {
      double coordinate=position[axis];
      if(pbc_) {
        coordinate-=box(axis,axis)*std::floor(coordinate/box(axis,axis));
      }
      const double index=std::floor(coordinate/cellWidths[axis]);
      if(!std::isfinite(index) || std::fabs(index)>1000000000.0) {
        return false;
      }
      cell[axis]=static_cast<int>(index);
      if(pbc_) {
        cell[axis]=std::max(0,std::min(cellCounts[axis]-1,cell[axis]));
      }
    }
    return true;
  };
  // Ordinary dense liquids use contiguous head/next lists. Sparse boxes
  // retain hashed storage, so empty volume can never force a large allocation.
  const std::uint64_t numberOfCells=static_cast<std::uint64_t>(cellCounts[0])*
                                    cellCounts[1]*cellCounts[2];
  const bool useDense=useLocal && pbc_ && numberOfCells<=8ULL*centers_.size();
  const unsigned missing=std::numeric_limits<unsigned>::max();
  std::vector<unsigned> denseHeads, denseNext;
  const auto cellIndex=[&](const Cell& cell) {
    return (static_cast<std::size_t>(cell[0])*cellCounts[1]+cell[1])*cellCounts[2]+cell[2];
  };
  if(useLocal) {
    if(useDense) {
      denseHeads.assign(static_cast<std::size_t>(numberOfCells),missing);
      denseNext.resize(centers_.size());
    } else {
      cells.reserve(centers_.size());
    }
    for(unsigned i=0; i<centers_.size(); ++i) {
      Cell cell{};
      if(!locate(positions[i],cell)) {
        useLocal=false;
        cells.clear();
        break;
      }
      if(useDense) {
        const auto index=cellIndex(cell);
        denseNext[i]=denseHeads[index];
        denseHeads[index]=i;
      } else {
        cells[cell].push_back(i);
      }
    }
  }
  // Reuse sorted cell neighborhoods within this evaluation. Geometry and
  // support are still evaluated for each assigned atom at current positions.
  std::unordered_map<Cell,std::vector<unsigned>,CellHash> neighborhoods;
  neighborhoods.reserve(centers_.size());
  const auto getColumn=[&](const unsigned j, double& outsideLowerBound) {
    std::vector<PairData> column;
    outsideLowerBound=std::numeric_limits<double>::infinity();
    if(useLocal) {
      Cell home{};
      if(locate(positions[centers_.size()+j],home)) {
        std::vector<unsigned> candidates;
        candidates.reserve(64);
        const auto cached=neighborhoods.find(home);
        if(cached!=neighborhoods.end()) {
          candidates=cached->second;
        } else {
          std::array<std::array<int,3>,3> axisCells{};
          std::array<unsigned,3> axisCounts{};
          for(unsigned axis=0; axis<3; ++axis) {
            for(int offset=-1; offset<=1; ++offset) {
              int index=home[axis]+offset;
              if(pbc_) {
                index=(index+cellCounts[axis])%cellCounts[axis];
              }
              bool found=false;
              for(unsigned k=0; k<axisCounts[axis]; ++k) {
                found=found || axisCells[axis][k]==index;
              }
              if(!found) {
                axisCells[axis][axisCounts[axis]++]=index;
              }
            }
          }
          for(unsigned dx=0; dx<axisCounts[0]; ++dx) {
            for(unsigned dy=0; dy<axisCounts[1]; ++dy) {
              for(unsigned dz=0; dz<axisCounts[2]; ++dz) {
                const Cell cell= {{axisCells[0][dx],axisCells[1][dy],axisCells[2][dz]}};
                if(useDense) {
                  for(unsigned i=denseHeads[cellIndex(cell)]; i!=missing; i=denseNext[i]) {
                    candidates.push_back(i);
                  }
                } else {
                  const auto found=cells.find(cell);
                  if(found!=cells.end()) {
                    candidates.insert(candidates.end(),found->second.begin(),found->second.end());
                  }
                }
              }
            }
          }
          // Keep the complete-reference summation order, independent of cells.
          std::sort(candidates.begin(),candidates.end());
          neighborhoods.emplace(home,candidates);
        }
        double nearest=std::numeric_limits<double>::infinity();
        column.reserve(candidates.size());
        for(const unsigned i: candidates) {
          column.push_back(pairGeometry(i,j));
          nearest=std::min(nearest,column.back().length);
        }
        // Every omitted center is at least queryRadius away. If this strict
        // bound fails, the complete reference is used, never truncated weights.
        if(nearest+2.0/kappa_+guard<certificateRadius_) {
          outsideLowerBound=certificateRadius_;
          column.erase(std::remove_if(column.begin(),column.end(),[&](const PairData& pair) {
            return pair.length>=certificateRadius_;
          }),column.end());
          ++localColumns_;
          return column;
        }
      } else {
        // An unrepresentable bin disables the spatial index for the rest of this evaluation.
        useLocal=false;
      }
      column.clear();
      ++fullFallbacks_;
    }
    column.reserve(centers_.size());
    for(unsigned i=0; i<centers_.size(); ++i) {
      column.push_back(pairGeometry(i,j));
    }
    return column;
  };
  if(rebuild) {
    certificatePositions_=positions;
    certificateBox_=box;
    certificateOwner_.assign(assigned_.size(),0);
    certificateMargin_.resize(assigned_.size());
    std::vector<double> ownerSeparation(assigned_.size());
    for(unsigned j=0; j<assigned_.size(); ++j) {
      double first=std::numeric_limits<double>::infinity(), second=first;
      double outsideLowerBound;
      const auto column=getColumn(j,outsideLowerBound);
      for(const auto& pair: column) {
        const unsigned i=pair.center;
        const double length=pair.length;
        if(length<first) {
          second=first;
          first=length;
          certificateOwner_[j]=i;
        } else {
          second=std::min(second,length);
        }
      }
      certificateMargin_[j]=std::min(second,outsideLowerBound)-first-2.0/kappa_;
      ownerSeparation[j]=first;
    }
    certificateBlocks_.clear();
    certificateBlockIndex_.clear();
    if(certificateBlockLength_>0.0) {
      // Membership is fixed for an epoch. Boundary crossing does not invalidate
      // the proof: the displacement bound follows each member, not its current bin.
      std::map<std::array<double,3>,unsigned> bins;
      certificateBlockIndex_.resize(assigned_.size());
      for(unsigned j=0; j<assigned_.size(); ++j) {
        std::array<double,3> bin;
        for(unsigned axis=0; axis<3; ++axis) {
          double x=positions[centers_.size()+j][axis];
          if(pbc_) {
            x-=box(axis,axis)*std::floor(x/box(axis,axis));
          }
          bin[axis]=std::floor(x/certificateBlockLength_);
          if(!std::isfinite(bin[axis])) {
            error("CERTIFICATE_BLOCK_LENGTH is too small for these coordinates");
          }
        }
        const auto inserted=bins.emplace(bin,certificateBlocks_.size());
        if(inserted.second) {
          certificateBlocks_.emplace_back();
        }
        const unsigned index=inserted.first->second;
        certificateBlockIndex_[j]=index;
        auto& block=certificateBlocks_[index];
        block.columns.push_back(j);
        block.margin=std::min(block.margin,certificateMargin_[j]);
        block.separation=std::min(block.separation,ownerSeparation[j]);
      }
      for(auto& block: certificateBlocks_) {
        std::map<unsigned,unsigned> counts;
        for(const unsigned j: block.columns) {
          ++counts[certificateOwner_[j]];
        }
        block.owners.assign(counts.begin(),counts.end());
      }
    }
    if(certificateEvents_) {
      std::vector<std::vector<unsigned>> blocks;
      for(const auto& block:certificateBlocks_) {
        blocks.push_back(block.columns);
      }
      eventsGuard_=2*guard;
      events_.reset(certificateMargin_,ownerSeparation,blocks,eventsGuard_);
    }
    std::fill(movement.begin(),movement.end(),0.0);
    maxCenterMovement=0.0;
    ++certificateRebuilds_;
  }
  Assignment result;
  result.occupancy.assign(centers_.size(),0.0);
  if(certificateEvents_) {
    events_.advance(*std::max_element(movement.begin(),movement.end()));
  }
  std::vector<bool> acceptedBlocks(certificateBlocks_.size(),false);
  for(unsigned b=0; !certificateEvents_ && b<certificateBlocks_.size(); ++b) {
    const auto& block=certificateBlocks_[b];
    double maxAssignedMovement=0.0;
    for(const unsigned j: block.columns) {
      maxAssignedMovement=std::max(maxAssignedMovement,movement[centers_.size()+j]);
    }
    const double motion=maxCenterMovement+maxAssignedMovement;
    ++blockChecks_;
    // Both support saturation and noncoincident owner geometry are certified.
    if(block.margin>2*motion+guard &&
        block.separation>motion+guard+std::numeric_limits<double>::epsilon()) {
      acceptedBlocks[b]=true;
      for(const auto& owner: block.owners) {
        result.occupancy[owner.first]+=owner.second;
      }
      ++blockHits_;
      blockColumns_+=block.columns.size();
    }
  }
  for(unsigned j=0; j<assigned_.size(); ++j) {
    if(certificateEvents_ && !events_.dirty(j)) {
      result.occupancy[certificateOwner_[j]]+=1;
      ++certificateHits_;
      continue;
    }
    if(!acceptedBlocks.empty() && acceptedBlocks[certificateBlockIndex_[j]]) {
      continue;
    }
    const double bound=2*(maxCenterMovement+movement[centers_.size()+j])+guard;
    if(certificateMargin_[j]>bound) {
      // Still validate the owner separation. The derivative of this exactly
      // saturated column is zero; no stale pair distance is stored or reused.
      pairGeometry(certificateOwner_[j],j);
      result.occupancy[certificateOwner_[j]]+=1.0;
      ++certificateHits_;
      continue;
    }
    double outsideLowerBound;
    auto column=getColumn(j,outsideLowerBound);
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
      // The assignment Jacobian is zero; retain occupancy but no derivative pair.
      result.occupancy[column.front().center]+=1.0;
      ++certificateSingletons_;
      continue;
    }
    ++certificateNormalizations_;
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
  }
  return result;
}

SoftVoronoiBase::Assignment SoftVoronoiBase::computeAssignment(const bool wait) {
  const auto context=cudaContext();
  if(!context && !wait) {
    return Assignment();
  }
  if(certified_ && !context) {
    return computeCertifiedAssignment();
  }
  auto& neighbors=shared_ ? shared_->cudaNeighbors : independentCudaNeighbors_;
  // CPU and CUDA use the same rebuild and safe-skin criteria.
  if(neighborList_ && neighborList_->getStride()>0 && !(shared_ && shared_->valid)) {
    std::vector<Vector> prefix;
    const auto& positions=assignmentPositions(prefix);
    if(invalidateList_ || (shared_ && shared_->trialList) || isGeometryTrial() ||
        (neighborSkin_>0.0 && neighborList_->needsUpdate(positions,getPbc()))) {
      // The first consumer after a trial may have been inactive during it.
      neighborList_->update(positions,getPbc());
      if(shared_) {
        shared_->trialList=isGeometryTrial();
      }
      neighbors.orderedPairs.clear();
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
      if(assignmentMethod_=="ENTMAX15") {
        auto* entmax=dynamic_cast<ReactiveVoronoiEntmaxBackend*>(context.get());
        if(!entmax) {
          error("CUDA backend lacks the Entmax15 capability");
        }
        entmax->forwardEntmax(positions.data(),getPbc(),pbc_,kappa_,
                              certified_ ? certificateSkin_ : 0.0,
                              certificateRadius_,certificateBlockLength_,certificateEvents_,certificateDevice_);
      } else if(neighborCutoff_>0) {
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
  // Only the host scan needs the global pair order. Build it lazily so
  // AUTO can fall back to the CPU even after another consumer used CUDA.
  if(!pbc_ && useCellList_ && neighbors.orderedPairs.empty()) {
    auto& pairs=neighbors.orderedPairs;
    pairs.resize(neighborList_->size());
    for(unsigned i=0; i<pairs.size(); ++i) {
      pairs[i]=neighborList_->getClosePair(i);
    }
    std::sort(pairs.begin(),pairs.end());
  }
  // Split candidate pairs into contiguous MPI-owned ranges.
  const std::uint64_t numberOfPairs=neighborList_ ? neighborList_->size() : centers_.size()*assigned_.size();
  const unsigned stride=serial_ ? 1 : comm.Get_size();
  const unsigned rank=serial_ ? 0 : comm.Get_rank();
  const unsigned communicatorRank=comm.Get_rank();
  const auto pairsPerRank=(numberOfPairs+stride-1)/stride;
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
      candidatePair(pairIndex);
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
    pair.score=score_=="LINEAR" ? -kappa_*pair.length :
               -0.5*(pair.length/sigma_)*(pair.length/sigma_);
    if(!std::isfinite(pair.score)) {
      recordFailure(InvalidScore);
      return;
    }
    pair.weight=0.0;
    const std::size_t maximumIndex=thread*assigned_.size()+pair.assigned;
    maximumScore[maximumIndex]=
      std::max(maximumScore[maximumIndex],pair.score);
  };

  // Check the largest rank before allocation, also on an AUTO fallback.
  // Keep the MPI reduction buffer available if one rank runs out of memory.
  if(pairsPerRank>result.pairs.max_size()) {
    error("CENTERS and ASSIGNED exceed the per-rank assignment capacity");
  }
  std::vector<double> rankMaximum(assigned_.size()+1,negativeInfinity);
  bool allocationFailed=false;
  try {
    result.pairs.reserve(localPairCount);
    if(shared_ && shared_->mixedKappa && !reuseGeometry) {
      shared_->geometry.reserve(localPairCount);
    }
  } catch(const std::bad_alloc&) {
    allocationFailed=true;
  }
  if(!allocationFailed && numberOfThreads==1) {
    for(unsigned pairIndex=start; pairIndex<end; ++pairIndex) {
      PairData pair= {};
      evaluatePair(pairIndex,0,pair);
      result.pairs.push_back(pair);
    }
  } else if(!allocationFailed) {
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
  for(unsigned j=0; j<assigned_.size(); ++j) {
    rankMaximum[j]=maximumScore[j];
  }
  rankMaximum.back()=localFailure.kind==InvalidPairNone ? 0.0 :
                     static_cast<double>(numberOfPairs-localFailure.pairIndex);
  // A key above every pair key reports allocation failure on all ranks
  // without introducing another collective in the normal path.
  if(allocationFailed) {
    rankMaximum.back()=numberOfPairs+1.0;
  }
  if(!serial_ && comm.Get_size()>1) {
    comm.Max(&rankMaximum[0],static_cast<int>(rankMaximum.size()));
  }
  if(rankMaximum.back()>numberOfPairs) {
    error("cannot allocate CPU assignment records for CENTERS and ASSIGNED");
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

  // Full single-rank Entmax reference. Scores are shifted by their maximum.
  // The threshold is in [-2,0]; no numerical support-pruning tolerance is used.
  if(assignmentMethod_=="ENTMAX15") {
    // Validate all geometries and save any shared geometry before compacting.
    // Preserve the order of every term that can enter the normalization or its derivatives.
    result.pairs.erase(std::remove_if(result.pairs.begin(),result.pairs.end(),
    [&](const PairData& pair) {
      return pair.score-maximumScore[pair.assigned]<=-2.0;
    }),result.pairs.end());
    std::vector<std::vector<unsigned>> byAssigned(assigned_.size());
    for(unsigned p=0; p<result.pairs.size(); ++p) {
      byAssigned[result.pairs[p].assigned].push_back(p);
    }
    result.occupancy.assign(centers_.size(),0.0);
    for(unsigned j=0; j<assigned_.size(); ++j) {
      const double threshold=entmaxThreshold(byAssigned[j],[&](unsigned p) {
        return result.pairs[p].score-maximumScore[j];
      });
      for(const unsigned p: byAssigned[j]) {
        auto& pair=result.pairs[p];
        const double root=std::max(0.0,0.5*(pair.score-maximumScore[j]-threshold));
        pair.weight=root*root;
        result.occupancy[pair.center]+=pair.weight;
      }
    }
    return result;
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
    double boxGradient[9];
    try {
      if(auto* backend=dynamic_cast<ReactiveVoronoiAccumulatingBackend*>(assignment.cuda.get())) {
        backend->addAtomGradients(derivativeByDefect.data(),derivatives,boxGradient);
      } else {
        std::vector<double> gradient(3*derivatives.size());
        assignment.cuda->backward(derivativeByDefect.data(),gradient.data(),boxGradient);
        for(unsigned i=0; i<derivatives.size(); ++i)
          for(unsigned k=0; k<3; ++k) {
            derivatives[i][k]+=gradient[3*i+k];
          }
      }
    } catch(const std::exception& failure) {
      error(std::string(failure.what())+" step="+std::to_string(getStep()));
    }
    for(unsigned i=0; i<3; ++i)
      for(unsigned j=0; j<3; ++j) {
        virial(i,j)+=boxGradient[3*i+j];
      }
    return;
  }
  if(assignmentMethod_=="ENTMAX15") {
    std::vector<double> totalRoot(assigned_.size(),0.0), weighted(assigned_.size(),0.0);
    for(const auto& pair: assignment.pairs) {
      const double root=std::sqrt(pair.weight);
      totalRoot[pair.assigned]+=root;
      weighted[pair.assigned]+=root*derivativeByDefect[pair.center];
    }
    for(const auto& pair: assignment.pairs) {
      const double slope=score_=="LINEAR" ? -kappa_ : -pair.length/(sigma_*sigma_);
      const double radial=slope*std::sqrt(pair.weight)*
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
        (score_=="LINEAR" ? -kappa_ : -pair.length/(sigma_*sigma_))*pair.weight*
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
        (score_=="LINEAR" ? -kappa_ : -pair.length/(sigma_*sigma_))*pair.weight*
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
  setCheckedValue(value);
}

//+PLUMEDOC COLVAR VORONOI_COORDINATION
/*
Calculate a scalar reduction of smooth Voronoi coordination defects.

Reactive processes such as proton transfer are difficult to describe with a
fixed molecular identity because the atom that carries the proton can change.
This Action assigns every atom in ASSIGNED continuously to the atoms in
CENTERS and reduces the resulting coordination defects to one scalar.  The
same assignment is shared by [VORONOI_DISTANCE](VORONOI_DISTANCE.md) and
[VORONOI_POSITION](VORONOI_POSITION.md), and
[VORONOI_ROLE](VORONOI_ROLE.md). Together the four Actions describe
the amount, separation, location, and geometric environment of coordination defects without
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

All four Actions are in the default `colvar` module and can run on the
CPU with no additional library.  For CUDA, follow the
[backend setup](#shared-and-cuda-assignment-backends).  Bias examples using
[OPES_METAD](OPES_METAD.md) require the `opes` module.

## Soft assignment and coordination defects

For a center $i$ and an assigned atom $j$, let $d_{ij}$ be their
minimum-image distance.  The assignment weight is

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

Periodic and nonperiodic two-list searches can use link cells when the
candidate lists are large enough.  For nonperiodic systems the search uses
the coordinates of the supplied atoms to define its bounding box.  The
physical cutoff and the center/assigned ordering of the original
nonperiodic pair scan are preserved.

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

## Exact saturated-assignment certificates

`CERTIFIED CERTIFICATE_SKIN=...` is an experimental exact optimization for
`SCORE=LINEAR ASSIGNMENT=ENTMAX15`, with complete candidate coverage and a
single MPI rank. The skin is a positive length. Orthorhombic PBC and NOPBC
are supported; changing any box element rebuilds the certificate epoch.
Each assigned atom's epoch stores its nearest distance and a conservative
lower bound on the second-nearest distance. An exactly saturated weight may be reused only
while the original distance gap minus `2/KAPPA` exceeds twice the sum of
that atom's displacement and the largest center displacement, with a
floating-point guard. Other columns are normalized over a complete set of
possible competitors.
Coordinates are checked on every evaluation, including same-step trials and
rejected moves. Atom identities are the immutable action atom lists; atoms
can exchange chemical roles without changing the lists. This option does
not freeze centers, direct distance derivatives, or a molecular region.

These certificates optimize an existing CV definition; they do not change
its values or derivatives. `CERTIFICATE_SKIN` affects rebuild work only.
Certified mode does not allocate the full center/assigned neighbor list.
With `CERTIFICATE_RADIUS>0`, a sparse cell index proposes candidates. A
CPU query is accepted when the current nearest distance plus `2/KAPPA` and a
floating-point guard is strictly smaller than the radius. The CUDA epoch query
adds four times the skin to cover all steps before the next rebuild. The CPU
rebuilds when any atom moves farther than the skin. On CUDA, let the largest
displacements of centers and assigned atoms from the epoch be $d_C$ and
$d_A$. Any pair distance changes by at most $d_C+d_A$, so a distance gap
can shrink by at most $2(d_C+d_A)$. If one set exceeds the skin, CUDA can
still reuse the candidates when the sum plus a numerical guard is strictly
below twice the skin. The block and individual certificates use the current
displacement bounds.

Failed queries scan all centers. After either CUDA search with a positive radius,
only candidates within the certified epoch bound are retained. The radius controls work, not the mathematical CV;
omitted centers are proven outside Entmax support. Bins are rebuilt from
current coordinates and periodic duplicate bins are visited only once.
Certificate margins also account for the distance lower bound on omitted
centers. The default zero radius retains complete scans. This reduces setup
memory but does not make the PAIR reduction or fallback cost globally linear. Exact support pruning uses the Entmax
threshold bound, never a user-chosen charge tolerance.

### Two-level spatial certificates

Optional CERTIFICATE_BLOCK_LENGTH groups assigned atoms by their spatial bin
at each certificate epoch. The minimum saturation margin of a block is tested
against twice the maximum center plus member displacement. A second bound
ensures that every owner separation remains nonzero. Accepted blocks reuse
integer owner occupancies and zero assignment derivatives; failed blocks fall
back to the individual certificate and complete-reference paths.

This is an exact scheduling option, not a spatial mask or a changed CV.
Per-atom coordinate validity and displacement monitoring remain O(N) each
evaluation; there is no prediction of future steps or unsafe event scheduling.
Block membership stays fixed until the epoch is rebuilt, including when atoms
cross bin or periodic boundaries. A changed box invalidates the epoch.
Zero (the default) disables block grouping. Block length is in current units.

CERTIFICATE_EVENTS optionally schedules certificate expiry by the monotone
maximum observed displacement since the epoch. Blocks with a positive joint
budget expire together; mixed blocks use individual budgets. Expired columns
remain in the active list until rebuild. This is an exact observed-displacement
queue, not a future-time prediction. See the GPU module for its budget formula.
The option is supported by CPU and CUDA and is disabled by default.

## Experimental assignment definitions

The default `SCORE=LINEAR ASSIGNMENT=SOFTMAX` preserves the existing definition.
`SCORE=GAUSSIAN SIGMA=0.3` uses the dimensionless score `-r*r/(2*SIGMA*SIGMA)`;
omit KAPPA in this mode. SIGMA has the current PLUMED length unit. A score is
separate from the probability map. `ASSIGNMENT=ENTMAX15` uses
`w_i = max((z_i-tau)/2,0)^2`, where tau makes the weights sum to one for each
assigned atom. Its Jacobian uses `u_i=sqrt(w_i)` and
`J_ik=u_i*(delta_ik-u_k/sum(u))`. Single-center saturation has exactly zero
assignment derivative; this can create an unhelpful flat region for biasing.
A parameter scan and reaction-state validation are required before sampling.

Entmax requires a single MPI rank and complete candidate coverage (no NLIST).
LINEAR Entmax15 supports CPU and the optional CUDA backend; GAUSSIAN remains
CPU-only. For unsupported combinations, explicit CUDA reports an error and
AUTO reports its CPU fallback. Different score, width or probability settings
do not share cached assignments. See the [GPU module](module_gpu_voronoi.md)
for the certified CUDA epoch coverage proof and host/device work split.
These definitions change the CV; equality to the original Softmax is not an
acceptance requirement. Coordinate and box derivatives must agree with the
numerical derivative of the selected definition.

## Shared and CUDA assignment backends

Without KSV the default is BACKEND=CPU. KSV selects CPU below 4096 centers
and AUTO otherwise, unless BACKEND is explicit. To share weights and
occupancies, match the ordered atom lists, probability map, score parameters,
backend and search settings. REFERENCE can differ between actions.
Use NO_SHARE with BACKEND=CPU for an independent calculation.

The CUDA backend (for NVIDIA GPUs, and for AMD GPUs through HIP) is in the optional
[gpu_voronoi](module_gpu_voronoi.md) module.
BACKEND=CUDA explicitly requests CUDA. BACKEND=AUTO selects CUDA if the
backend is available and supports the calculation. CPU fallback requires a
valid CPU input. In particular, KSV uses CERTIFIED and requires one MPI
rank and axis-aligned orthorhombic PBC or NOPBC on either backend. CUDA supports one MPI rank per PLUMED instance with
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

The dense Softmax calculation evaluates $N_{\mathrm{centers}}
N_{\mathrm{assigned}}$ pairs per step.  For water with every O in CENTERS
and every H in ASSIGNED, this is $2N_{\mathrm{water}}^2$.  For LINEAR
Entmax15, CERTIFIED can instead prove zero support and skip candidates
without changing the assignment. A failed bound triggers a full search.
Worst-case work can still grow quadratically.

Without NLIST, dense Softmax enumerates the full product in center order.
It does not store a host table of index pairs. The default NeighborList
limit of 1,250,000,000 pairs still applies before backend selection.
The derivative array must fit the signed index range, including extra
geometry atoms and the nine box derivatives.
A CPU calculation, including an AUTO fallback on a later frame, still
stores one assignment record per local pair. These records are larger
than an index pair. Mixed KAPPA values can require additional storage.
Allow enough memory on each rank for the CPU calculation if AUTO is used.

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

For Softmax, NLIST can reduce the candidate count by truncating the assignment.
NL_CUTOFF controls truncation accuracy,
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
  const Assignment& assignment=calculateAssignment(takeLaunch());
  const bool derive=needsReductionDerivatives();
  std::vector<double> derivativeByDefect(derive ? centers_.size() : 0,0.0);
  double value=0.0;
  for(unsigned s=0; s<selected_.size(); ++s) {
    const unsigned i=selected_[s];
    const double coefficient=coefficients_[s];
    const double q=assignment.occupancy[i]-reference_[i];
    const bool included=
      sign_=="ALL" ||
      (sign_=="POSITIVE" && q>0.0) ||
      (sign_=="NEGATIVE" && q<0.0);
    if(!included) {
      continue;
    }
    if(power_==2) {
      value+=coefficient*q*q;
      if(derive) {
        derivativeByDefect[i]+=2.0*coefficient*q;
      }
    } else {
      value+=coefficient*q;
      if(derive) {
        derivativeByDefect[i]+=coefficient;
      }
    }
  }

  if(!derive) {
    setCheckedValue(value);
    return;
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

ANCHORS are distinct atoms, not necessarily in CENTERS or ASSIGNED. They
are geometry selectors, not extra assignment centers. SWITCH uses the same
length units as the supplied coordinates; KAPPA has inverse-length units for
LINEAR scores. GAUSSIAN uses a length-valued SIGMA instead of KAPPA.
Use SWITCH for a common contact function or provide SWITCH1 through SWITCHn
in ANCHORS order. Supply exactly one function per anchor in the numbered
form. COMPLEMENT accepts one 0/1 value or one per anchor in the same order.
SELECT is an optional static subset of CENTERS; the role weights still vary
continuously within that subset. The role is not normalized over centers.

Two anchors with COMPLEMENT=0,0 select a shared contact region, such as a
bridge oxygen between two heavy atoms. COMPLEMENT=0,1 selects contact with
the first anchor excluding contact with the second. These are overlapping
geometric roles, not an exclusive molecular partition, quantum bond order,
or a measure of one proton shared between distinct centers. Do not multiply
aggregate role populations and interpret the result as same-proton sharing.

Both terms in the derivative of m_i times (n_i-nu_i)^p are included, together
with their box derivatives. In particular, moving only an anchor changes
this action even though the underlying assignment can be reused. A zero
role factor is handled without division by the product. The smoothness of
the result depends on the selected switching function and assignment map.

The Softmax/Entmax assignment, backend selection and exact certificates are
shared with VORONOI_COORDINATION. These controls do not truncate role
contacts. A small or saturated role/assignment gradient can still be a poor
bias coordinate; inspect representative structures before sampling.

```plumed
UNITS LENGTH=A
# O centers 1-4, H atoms 5-12, and two heavy-atom anchors 13 and 14.
bridge: VORONOI_ROLE CENTERS=1-4 ASSIGNED=5-12 ANCHORS=13,14 SWITCH={RATIONAL R_0=2 NN=6 MM=12} KAPPA=3 REFERENCE=0 POWER=0
bridge_h: VORONOI_ROLE CENTERS=1-4 ASSIGNED=5-12 ANCHORS=13,14 SWITCH={RATIONAL R_0=2 NN=6 MM=12} KAPPA=3 REFERENCE=0 POWER=1
first_h: VORONOI_ROLE CENTERS=1-4 ASSIGNED=5-12 ANCHORS=13,14 COMPLEMENT=0,1 SWITCH={RATIONAL R_0=2 NN=6 MM=12} KAPPA=3 REFERENCE=0 POWER=1
PRINT ARG=bridge,bridge_h,first_h FILE=COLVAR
```

The radii and sharpness above illustrate syntax, not transferable chemical
parameters. Combine scalar populations with CUSTOM for symmetry-invariant
moments, keeping independent structural diagnostics for state assignment.

## Sharing an assignment with other observables

An anchor outside both atom lists contributes a direct contact force and a
box derivative. It is never added to the assignment pool. Changing just the
anchors, SWITCH or POWER allows reuse of the same assignment in the same
frame. Match the atom order, score, assignment, backend and search options
across actions. With dense Softmax on CUDA, compatible roles can also
evaluate their derivatives in batches. Each role keeps its own derivatives,
including the forces on its anchors. See [the GPU module](module_gpu_voronoi.md).

For example, monitor the defect on sites in contact with
either anchor alongside the total defect activity:

```plumed
UNITS LENGTH=A
activity: VORONOI_COORDINATION CENTERS=1-4 ASSIGNED=5-12 KSV BACKEND=CPU REFERENCE=2 POWER=2
outside: VORONOI_ROLE CENTERS=1-4 ASSIGNED=5-12 KSV BACKEND=CPU REFERENCE=2 POWER=2 ANCHORS=13,14 COMPLEMENT=1,1 SWITCH={RATIONAL R_0=2}
inside: CUSTOM ARG=activity,outside FUNC=x-y PERIODIC=NO
PRINT ARG=activity,inside,outside FILE=COLVAR
```

Subtracting the double complement counts the overlap once. For Softmax
replace KSV on both actions with ASSIGNMENT=SOFTMAX KAPPA=3 and revalidate
the observable. For GPU assignment load gpu_voronoi and select the same
supported backend on both actions. The contact product stays on the CPU.

## Choosing and composing roles

For one anchor, the contact and complement form an exact partition of unity.
With identical assignment, SELECT, COEFFICIENTS, REFERENCE, and POWER,
$Q_p(c)+Q_p(1-c)=\sum_i b_i(n_i-\nu_i)^p$.
For two anchors the four products $c_a c_b$, $c_a(1-c_b)$,
$(1-c_a)c_b$, and $(1-c_a)(1-c_b)$ similarly sum to one.
This is an algebraic identity; a contact role still has smooth tails and does
not count an integer chemical species. POWER=0 is a geometric contact
reduction, so it can be equivalent to a coordination number for one anchor.
The new information is obtained by coupling geometry to assignment defects,
not by renaming a contact count.

A useful minimal selection is:

- Protonation or ionization: VORONOI_COORDINATION and physically chosen
  reference occupancies.
- Defect separation or interface localization: VORONOI_DISTANCE or
  VORONOI_POSITION, with the documented PBC convention.
- Bridge formation: two-anchor VORONOI_ROLE with POWER=0; monitor POWER=1
  separately to distinguish protonated and deprotonated bridges.
- Hydrolysis or ligand exchange: combine a role population with a heavy-atom
  distance or contact count. A proton population alone cannot establish
  heavy-atom connectivity.
- Solute versus solvent response: one-anchor contact and complement with
  POWER=2; both must use the same reference vector to obey the partition
  identity. Neither quantity is an electronic charge.

## Different contact ranges and exact reductions

For a center bridging two different species, the product is taken on each
center before summation. Move each switch and complement flag with its
anchor when permuting ANCHORS. The example also computes the signed defect
on the union of the two contact regions by subtracting the outside role.
Here seven assigned atoms and four reference occupancies of two give
$Q_0=7-4\times 2=-1$.

```plumed
UNITS LENGTH=A
bridge: VORONOI_ROLE CENTERS=1-4 ASSIGNED=5-11 REFERENCE=2 KAPPA=3 ANCHORS=13,14 SWITCH1={RATIONAL R_0=2} SWITCH2={RATIONAL R_0=2.5} POWER=0
outside: VORONOI_ROLE CENTERS=1-4 ASSIGNED=5-11 REFERENCE=2 KAPPA=3 ANCHORS=13,14 SWITCH1={RATIONAL R_0=2} SWITCH2={RATIONAL R_0=2.5} COMPLEMENT=1,1 POWER=1
inside: CUSTOM ARG=outside FUNC=-1-x PERIODIC=NO
PRINT ARG=bridge,inside,outside FILE=COLVAR
```

The constant $Q_0=N_H-\sum_i\nu_i$ requires the complete center pool
with unit coefficients, POWER=1 and a normalized assignment. For a common
membership $m_i$, one can also evaluate $\sum_i m_i(q_i+q_i^2)$ with
POWER=2 and references $\nu_i-1/2$, subtracting one fourth of the POWER=0
role. Omitting this last term changes the force on the anchors. Keep
different assignment parameters separate and check cancellation errors.

Multiplying aggregate role totals includes cross terms between centers.
The same caution applies to identifying one shared proton: that observable
requires retaining assigned-atom identity and removing self-center terms;
this Action does not calculate it.

KAPPA, SIGMA, reference occupancies and SWITCH change the observable.
Exact certificate parameters change candidate-search work and fallback
frequency, not the observable. Approximate NLIST settings have a different
accuracy contract. ENTMAX15 and CUDA currently require one MPI rank;
Softmax CPU supports MPI. Check the backend compatibility table before
combining options.

Before biasing, verify values on independently labeled structures, Cartesian
and box derivatives, atom permutation/PBC behavior, and the intended
backend. After biasing, remove any geometry guide and test state persistence;
then assess repeated bidirectional transitions, statistical overlap and
reweighted uncertainty. A separated scatter plot, one forced crossing, or a
finite trajectory does not establish a reaction mechanism, a transition
state, or a converged free energy. Keep the full published CV set when
comparing a new representation with a literature projection.
*/
//+ENDPLUMEDOC

class VoronoiRole : public SoftVoronoiBase {
  std::vector<unsigned> selected_, anchors_;
  std::vector<double> coefficients_;
  std::vector<int> complement_;
  std::vector<SwitchingFunction> switches_;
  int power_=1;
  struct Reduction {
    double value=0.0;
    std::vector<Vector> derivatives;
    Tensor virial;
  };
  std::unique_ptr<Reduction> staged_;
  void reduce(const Assignment&, bool, double*, Reduction&);
  void prepareBatch(const Assignment&);
public:
  void launch() override;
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

void VoronoiRole::launch() {
  staged_.reset();
  SoftVoronoiBase::launch();
  if(shared_ && shared_->consumers>1 && assignmentMethod_=="SOFTMAX" &&
      neighborCutoff_==0 && power_!=0 && needsReductionDerivatives() && !isGeometryTrial()) {
    const auto it=shared_->assignments.find(kappa_);
    if(it!=shared_->assignments.end() && it->second.cuda) {
      it->second.roles.push_back(this);
    }
  }
}

// Compute only private intermediates of actions whose atoms are already
// available. Each action publishes its own derivatives in calculate(), and
// only if PLUMED confirms its launch was not cancelled by an atom change.
void VoronoiRole::prepareBatch(const Assignment& assignment) {
  auto& queue=assignment.roles;
  if(queue.size()<2) {
    return;
  }
  auto* backend=dynamic_cast<ReactiveVoronoiBatchBackend*>(assignment.cuda.get());
  if(!backend) {
    return;
  }
  const auto first=std::find(queue.begin(),queue.end(),this);
  if(first==queue.end()) {
    return;
  }
  const size_t start=first-queue.begin();
  const size_t rows=std::min<size_t>(queue.size()-start,backend->batchCapacity());
  if(rows<2) {
    return;
  }
  const size_t atoms=assignmentAtomCount();
  std::vector<double> sensitivities(rows*centers_.size(),0.0);
  std::vector<double> gradients(rows*(3*atoms+9));
  for(size_t row=0; row<rows; ++row) {
    auto* role=queue[start+row];
    role->staged_=std::make_unique<Reduction>();
    role->reduce(assignment,true,sensitivities.data()+row*centers_.size(),*role->staged_);
  }
  backend->backwardBatch(rows,sensitivities.data(),gradients.data());
  for(size_t row=0; row<rows; ++row) {
    auto& result=*queue[start+row]->staged_;
    for(size_t i=0; i<atoms; ++i) {
      for(unsigned k=0; k<3; ++k) {
        result.derivatives[i][k]+=gradients[3*(row*atoms+i)+k];
      }
    }
    for(unsigned i=0; i<3; ++i) {
      for(unsigned k=0; k<3; ++k) {
        result.virial(i,k)+=gradients[3*rows*atoms+9*row+3*i+k];
      }
    }
  }
  queue.erase(first,first+rows);
}

void VoronoiRole::reduce(const Assignment& assignment, bool derive, double* byDefect, Reduction& result) {
  const bool direct=derive && ownsDirectDerivatives();
  auto& derivatives=result.derivatives;
  derivatives.resize(derive ? getNumberOfAtoms() : 0);
  auto& virial=result.virial;
  auto& value=result.value;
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
      factors[a]=complement_[a] ? 1.0-contact : contact;
      if(complement_[a]) {
        slopes[a]=-slopes[a];
      }
      membership*=factors[a];
    }
    const double reduction=power_==0 ? 1.0 : (power_==1 ? q : q*q);
    const double coefficient=coefficients_[s];
    value+=coefficient*membership*reduction;
    if(derive && power_!=0) {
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
}

void VoronoiRole::calculate() {
  const bool fromLaunch=takeLaunch();
  const Assignment& assignment=calculateAssignment(fromLaunch);
  if(fromLaunch) {
    if(!staged_) {
      prepareBatch(assignment);
    }
    if(staged_) {
      auto result=std::move(staged_);
      finalize(result->value,result->derivatives,result->virial);
      return;
    }
  }
  const bool derive=needsReductionDerivatives();
  std::vector<double> byDefect(derive && power_!=0 ? centers_.size() : 0,0.0);
  Reduction result;
  reduce(assignment,derive,byDefect.data(),result);
  if(!derive) {
    setCheckedValue(result.value);
    return;
  }
  auto& derivatives=result.derivatives;
  auto& virial=result.virial;
  if(power_!=0) {
    // Contract in place on the assignment pool, including any anchors in
    // that pool. Only the appended geometry-only gradients need saving.
    const auto firstExtra=derivatives.begin()+assignmentAtomCount();
    const std::vector<Vector> extra(firstExtra,derivatives.end());
    derivatives.erase(firstExtra,derivatives.end());
    addAssignmentDerivatives(assignment,byDefect,derivatives,virial);
    derivatives.insert(derivatives.end(),extra.begin(),extra.end());
  }
  finalize(result.value,derivatives,virial);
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

## Definition and group semantics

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

## Derivatives, periodicity, and bias suitability

Both contributions to the derivative are included: the direct derivative of
$d_{ik}$ and the chain-rule derivative of every $q_i$ through the
soft assignment.  Analytical box derivatives are also provided using the
same minimum-image vectors.  The Action stops if a requested center-center
distance is zero or non-finite because its radial derivative is then
undefined.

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

## Monitoring a distance while biasing defect activity

In this short driver exercise four mobile atoms compete for two sites.
Bias the sum of squared occupancy deviations and record their separation
signal. Both actions use the same ordered lists and assignment parameters.
The restraint is a derivative probe. Replace it with a calibrated bias
only after checking that the measured coordinates resolve the states.

```plumed
UNITS LENGTH=A
a: VORONOI_COORDINATION CENTERS=1,4 ASSIGNED=2,3,5,6 REFERENCE=2 KSV POWER=2
d: VORONOI_DISTANCE CENTERS=1,4 ASSIGNED=2,3,5,6 REFERENCE=2 KSV GROUP1=1,4
probe: RESTRAINT ARG=a AT=0.5 KAPPA=1
PRINT ARG=a,d,probe.bias FILE=COLVAR STRIDE=1
```

Use the five frames in `regtest/opes/rt-voronoi-water/transfer.xyz`
with a cubic 20 angstrom box. At equal sharing, the two defects are
-0.5 and +0.5 and the signed distance sum is 1 angstrom. Change
`ARG=a` in the restraint to `ARG=d` to exercise distance derivatives
and choose a target and spring constant in the corresponding units.
Printing alone needs no distance derivatives. A bias or a derivative
consumer enables them automatically. For a device run load the module
and select the same supported backend on both actions. The pair sum
cannot by itself distinguish a return hop from a lasting transfer.

## Experimental distance reductions

`REDUCTION=PAIR` preserves the original distance sum. `SPARSE_PAIR` requires
ENTMAX15 and skips only centers with both zero defect and zero assignment
derivative support. It evaluates the same Entmax pair observable, not the
original Softmax observable. Compact active index lists preserve the original summation order while avoiding
inactive entries in the pair loop. The remaining pair cost is quadratic in the
number of active selected centers. With an older Entmax CUDA extension that
cannot report complete derivative support, SPARSE_PAIR evaluates all selected pairs.

`REDUCTION=DIPOLE` instead returns `sqrt(D.D+eps*eps)-eps`, with
`D=sum_i q_i mic(r_i-r_ref)` and `eps=DIPOLE_EPS` (default 1e-6 length units).
GROUP1 must contain every CENTER, GROUP2 must be absent and the pool must be
neutral by construction. Under orthorhombic PBC, r_ref is the circular mean
weighted by abs(q_i), as in arXiv:2610.13265, equations 10-11. A degenerate
circular mean is rejected, for example when a single equal and opposite pair
lies half a box length apart along one periodic axis. Without PBC the ordinary neutral dipole is used.
The derivatives of the common reference cancel by neutrality on a fixed
minimum-image branch. DIPOLE_EPS smooths the norm at D=0. When a center
changes its image along axis a, the moment changes by plus or minus q_i L_a.
Even one fractionally charged center can therefore cause a finite jump.
Contributions from multiple ion pairs can also cancel. Use periodic DIPOLE
for diagnostics. For a smooth periodic distance kernel with explicit groups,
see CHORD_PAIR below. Triclinic PBC is unsupported for DIPOLE.

For example (lengths must use a consistent unit):
```plumed
s: VORONOI_DISTANCE CENTERS=1,2 ASSIGNED=3,4,5,6 REFERENCE=2 KAPPA=3 GROUP1=1,2 ASSIGNMENT=ENTMAX15 REDUCTION=DIPOLE BACKEND=CPU
PRINT ARG=s FILE=COLVAR
```

## Periodic first-harmonic charge reduction

`REDUCTION=FOURIER` uses the complete neutral center pool and periodic boundary
conditions. With cell row vectors $\mathbf a_k$, fractional positions $s_{ik}$,
$C_k=\sum_i q_i\cos(2\pi s_{ik})$, $S_k=\sum_i q_i\sin(2\pi s_{ik})$, it returns

$$
 F=\sqrt{\epsilon^2+\sum_{k=1}^3
       \frac{|\mathbf a_k|^2}{4\pi^2}(C_k^2+S_k^2)}-\epsilon.
$$

FOURIER_EPS sets the positive regularizer in length units (default 0.01).
Unlike a minimum-image dipole, these periodic phases have no image branch jump.
The reduction is linear in the number of centers; this excludes assignment,
neighbor construction, and other MD costs. With Entmax, phase evaluation can
skip a center only if both its defect and its assignment derivative vanish.
This does not impose a spatial cutoff. Both coordinate derivatives and all
nine affine-cell derivatives include the explicit cell dependence of the formula.
For a triclinic cell this is a basis-dependent charge-mode norm, not a Euclidean
pair separation. It also depends on finite cell size; multiple defects can cancel.
For example, alternating +1 and -1 defects around an axis-aligned rectangle
cancel in all three axial harmonics for any side lengths. POWER=2 also stays
constant at four. A pair observable can resolve changes in these separations.
The regularized norm has zero slope at zero. Saturated Entmax assignments can
still produce flat neutral regions; periodic smoothness does not establish
sampling efficiency or reaction-coordinate quality. No legacy PAIR equivalence
is implied. FIRST harmonics only are implemented.

```plumed
f: VORONOI_DISTANCE CENTERS=1,2 ASSIGNED=3,4,5,6 REFERENCE=2 KAPPA=3 GROUP1=1,2 ASSIGNMENT=ENTMAX15 REDUCTION=FOURIER FOURIER_EPS=0.01 BACKEND=CPU
PRINT ARG=f FILE=COLVAR
```
## Periodic distances for selected groups

`REDUCTION=CHORD_PAIR` preserves GROUP1/GROUP2 and the signed defect product
of PAIR, but replaces each distance by a regularized periodic chord:

\f[
 d_{ik}=\sqrt{\epsilon^2+\sum_\alpha
 \frac{|\mathbf a_\alpha|^2}{\pi^2}
 \sin^2(\pi(s_{k\alpha}-s_{i\alpha}))}-\epsilon.
\f]

Here s are fractional coordinates and a are cell vectors. CHORD_EPS is positive
and defaults to 0.01 in the current length units. The reduction is smooth across
cell images and at coincident center positions. It has analytical atomic and
cell derivatives, requires PBC, and supports nonneutral pools and disjoint
groups. BACKEND=CUDA or BACKEND=AUTO can offload assignment and its
derivatives subject to the usual backend and cell restrictions. Large pair
sums can also run on the GPU in axis-aligned orthorhombic cells. Small sums
and extensions without chord support use the same chord metric on the CPU. The assignment itself must also be smooth along the sampled path. Entmax excludes sites with both zero defect and zero derivative
support. The pair loop remains quadratic in participating sites, unlike the full-pool FOURIER
reduction. For orthogonal cells and separations small relative to the cell,
the chord approaches Euclidean distance (apart from the regularizer).
For general cells it defines a basis-dependent periodic metric, not a minimum
Euclidean distance. Cancellation between signed group contributions is possible.

This is a distinct observable, not a correction that makes the circular-reference
DIPOLE equal to the original distance. DIPOLE can jump when a nonzero fractional
defect crosses an image boundary relative to its circular reference, even when
the total defect is zero. It remains a diagnostic with that explicit limitation.
Changing a reduction requires a new bias history and appropriate bias widths.

```plumed
c: VORONOI_DISTANCE CENTERS=1,2,3,4 ASSIGNED=5,6,7,8,9,10,11,12 REFERENCE=2 KAPPA=3 ASSIGNMENT=ENTMAX15 GROUP1=1,2 GROUP2=3,4 REDUCTION=CHORD_PAIR CHORD_EPS=0.01 BACKEND=CPU
```

*/
//+ENDPLUMEDOC

class VoronoiDistance : public SoftVoronoiBase {
  std::string reduction_="PAIR";
  double dipoleEpsilon_=1e-6;
  double fourierEpsilon_=1e-2;
  double chordEpsilon_=1e-2;
  std::vector<bool> activeSites(const Assignment&,const std::vector<double>&) const;
  // Keep the original group boundary even when filtering empties GROUP2.
  unsigned selectPairs(const Assignment&,const std::vector<double>&,std::vector<unsigned>&) const;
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
};

PLUMED_REGISTER_ACTION(VoronoiDistance,"VORONOI_DISTANCE")

void VoronoiDistance::registerKeywords(Keywords& keys) {
  Colvar::registerKeywords(keys);
  keys.addDOI("10.1021/acs.jcim.4c00273");
  keys.addDOI("10.1021/acs.langmuir.4c05004");
  keys.addDOI("10.1021/acs.jctc.5c00705");
  registerCommonKeywords(keys);
  keys.add("optional","REDUCTION","PAIR (legacy default), SPARSE_PAIR (KSV preset), CHORD_PAIR, DIPOLE or FOURIER (complete neutral pool)");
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
  if(ksvPreset_) {
    reduction_="SPARSE_PAIR";
  }
  parse("REDUCTION",reduction_);
  if(reduction_!="PAIR" && reduction_!="SPARSE_PAIR" && reduction_!="DIPOLE" && reduction_!="FOURIER" && reduction_!="CHORD_PAIR") {
    error("REDUCTION must be PAIR, SPARSE_PAIR, CHORD_PAIR, DIPOLE or FOURIER");
  }
  if(reduction_=="SPARSE_PAIR" && assignmentMethod_!="ENTMAX15") {
    error("REDUCTION=SPARSE_PAIR requires ASSIGNMENT=ENTMAX15");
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
            "Avoid biasing trajectories across these boundaries.");
  }
  if(reduction_=="FOURIER" || reduction_=="DIPOLE") {
    log.printf("  %s reduction over %u centers\n",reduction_.c_str(),unsigned(centers_.size()));
  } else {
    log.printf("  reducing %llu explicit center pairs\n",static_cast<unsigned long long>(pairCount_));
  }
}

// A neutral site can still have a nonzero assignment derivative. Retain
// the union of value and derivative support, including rounded unit weights.
std::vector<bool> VoronoiDistance::activeSites(const Assignment& assignment,
    const std::vector<double>& defect) const {
  std::vector<bool> activeCenters(centers_.size());
  for(unsigned i=0; i<activeCenters.size(); ++i) {
    activeCenters[i]=defect[i]!=0.0;
  }
  if(assignment.cuda) {
    if(auto* entmax=dynamic_cast<ReactiveVoronoiExactSupportBackend*>(assignment.cuda.get())) {
      std::vector<unsigned> support;
      entmax->activeCenters(support);
      for(const unsigned center: support) {
        activeCenters[center]=true;
      }
    } else {
      // Older extensions identify support by 0 < weight < 1.
      std::fill(activeCenters.begin(),activeCenters.end(),true);
    }
  } else if(!assignment.pairs.empty()) {
    const unsigned missing=centers_.size();
    std::vector<unsigned> firstCenter(assigned_.size(),missing);
    for(const auto& pair: assignment.pairs) {
      if(pair.weight>0.0) {
        unsigned& first=firstCenter[pair.assigned];
        if(first==missing) {
          first=pair.center;
        } else {
          // Both sites have a derivative even if the first weight rounded to one.
          activeCenters[first]=true;
          activeCenters[pair.center]=true;
        }
      }
    }
  }
  return activeCenters;
}

unsigned VoronoiDistance::selectPairs(const Assignment& assignment,
                                      const std::vector<double>& defect,
                                      std::vector<unsigned>& selected) const {
  if(reduction_=="PAIR" || assignmentMethod_!="ENTMAX15") {
    selected=selection_;
    return firstSize_;
  }
  const auto activeCenters=activeSites(assignment,defect);
  unsigned first=0;
  selected.clear();
  for(unsigned row=0; row<selection_.size(); ++row) {
    if(activeCenters[selection_[row]]) {
      selected.push_back(selection_[row]);
      if(row<firstSize_) {
        ++first;
      }
    }
  }
  return first;
}

void VoronoiDistance::calculate() {
  const Assignment& assignment=calculateAssignment(takeLaunch());
  if(reduction_=="FOURIER") {
    calculateFourier(assignment);
    return;
  }
  if(reduction_=="DIPOLE") {
    calculateDipole(assignment);
    return;
  }
  const std::vector<double> defect=defects(assignment);
  std::vector<unsigned> selected;
  const unsigned first=selectPairs(assignment,defect,selected);
  const bool within=firstSize_==selection_.size();
  const auto gpuPairs=within ? static_cast<unsigned long long>(first)*(first ? first-1 : 0)/2 :
                      static_cast<unsigned long long>(first)*(selected.size()-first);
  auto* reducer=dynamic_cast<ReactiveVoronoiDistanceBackend*>(assignment.cuda.get());
  // Amortize the GPU launch and the partial results returned for each center.
  // A highly asymmetric cross group has little pair work per returned row.
  const auto minGpuPairs=1024ULL+4ULL*selection_.size();
  const bool useDevice=reducer && gpuPairs>=minGpuPairs;
  ReactiveVoronoiChordBackend* chord=nullptr;
  if(reduction_=="CHORD_PAIR") {
    if(useDevice && chordEpsilon_>=std::sqrt(std::numeric_limits<double>::min()) &&
        chordEpsilon_<=std::sqrt(std::numeric_limits<double>::max())) {
      chord=dynamic_cast<ReactiveVoronoiChordBackend*>(reducer);
    }
    if(!chord) {
      calculateChordPair(assignment,defect,selected,first);
      return;
    }
  }
  const bool derive=needsReductionDerivatives();
  if(useDevice && !derive) {
    if(auto* readout=dynamic_cast<ReactiveVoronoiReadoutBackend*>(reducer)) {
      double result=0.0;
      try {
        result=readout->distanceValue(selected,first,defect,chord ? chordEpsilon_ : 0.0);
      } catch(const std::exception& failure) {
        error(std::string(failure.what())+" step="+std::to_string(getStep()));
      }
      setCheckedValue(result);
      return;
    }
  }
  std::vector<double> derivativeByDefect(derive ? centers_.size() : 0,0.0);
  std::vector<Vector> derivatives(derive ? getNumberOfAtoms() : 0);
  Tensor virial;
  double value=0.0;

  if(useDevice) {
    try {
      if(chord) {
        chord->chordRows(selected,first,defect,chordEpsilon_,rows_);
      } else {
        reducer->distanceRows(selected,first,defect,rows_);
      }
    } catch(const std::exception& failure) {
      error(std::string(failure.what())+" step="+std::to_string(getStep()));
    }
    for(unsigned row=0; row<selected.size(); ++row) {
      const auto& partial=rows_[row];
      const unsigned center=selected[row];
      value+=partial.value;
      if(!derive) {
        continue;
      }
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
    for(unsigned row=0; row<first; ++row) {
      const unsigned i=selected[row];
      for(unsigned col=within ? row+1 : first; col<selected.size(); ++col) {
        const unsigned k=selected[col];
        const Vector distance=pbc_ ?
                              pbcDistance(getPosition(i),getPosition(k)) :
                              delta(getPosition(i),getPosition(k));
        const double length=distance.modulo();
        if(!std::isfinite(length) ||
            length<=std::numeric_limits<double>::epsilon()) {
          error("a GROUP1-GROUP2 center distance is zero or non-finite");
        }

        value-=length*defect[i]*defect[k];
        if(!derive) {
          continue;
        }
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

  finishReduction(value,assignment,derivativeByDefect,derivatives,virial);
}

// Avoid squaring extreme regularizers. The usual range keeps the fast
// square root in the pair loop, including when the chord vanishes.
static double periodicNorm(double squared, double epsilon) {
  if(epsilon<std::sqrt(std::numeric_limits<double>::min()) ||
      epsilon>std::sqrt(std::numeric_limits<double>::max())) {
    return std::hypot(std::sqrt(squared),epsilon);
  }
  return std::sqrt(squared+epsilon*epsilon);
}

// For very large epsilon, even a representable virial can be lost when a
// subnormal reciprocal is flushed to zero before multiplying by the cell.
// Scale both denominators by the same power of two throughout the reduction.
static double periodicScale(double epsilon) {
  return epsilon>std::sqrt(std::numeric_limits<double>::max()) ? 0x1p-512 : 1.0;
}

static void restorePeriodicScale(double scale,double& value,std::vector<double>& sensitivity,
                                 std::vector<Vector>& derivatives,Tensor& virial) {
  if(scale==1.0) {
    return;
  }
  value*=scale;
  for(auto& entry:sensitivity) {
    entry*=scale;
  }
  for(auto& gradient:derivatives) {
    gradient*=scale;
  }
  virial*=scale;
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
  const bool derive=needsReductionDerivatives();
  std::vector<double> sensitivity(derive ? centers_.size() : 0,0.0);
  std::vector<Vector> derivatives(derive ? getNumberOfAtoms() : 0);
  Tensor virial;
  double value=0.0;
  const bool within=firstSize_==selection_.size();
  const bool directOwner=derive && ownsDirectDerivatives();
  Vector cellWeights;
  const double scale=periodicScale(chordEpsilon_);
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
      const double norm=periodicNorm(squared,chordEpsilon_)*scale;
      const double distance=squared/(norm+chordEpsilon_*scale);
      const double product=defect[i]*defect[k];
      value-=product*distance;
      if(!derive) {
        continue;
      }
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
  restorePeriodicScale(scale,value,sensitivity,derivatives,virial);
  finishReduction(value,assignment,sensitivity,derivatives,virial);
}

void VoronoiDistance::calculateFourier(const Assignment& assignment) {
  const auto defect=defects(assignment);
  const auto& box=getPbc().getBox();
  const auto& inverse=getPbc().getInvBox();
  const double pi=std::acos(-1.0);
  // Keep the full pool's origin and accumulation order even if GROUP1
  // is permuted or the first center has no defect or derivative support.
  const auto siteMask=assignmentMethod_=="ENTMAX15" ? activeSites(assignment,defect) : std::vector<bool>();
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
    if(!siteMask.empty() && !siteMask[i]) {
      continue;
    }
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
  const double scale=periodicScale(fourierEpsilon_);
  const double norm=periodicNorm(squared,fourierEpsilon_)*scale;
  std::vector<double> sensitivity(centers_.size(),0.0);
  std::vector<Vector> derivatives(getNumberOfAtoms());
  Tensor virial;
  const bool directOwner=ownsDirectDerivatives();
  for(unsigned i=0; i<centers_.size(); ++i) {
    if(!siteMask.empty() && !siteMask[i]) {
      continue;
    }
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
  double value=squared/(norm+fourierEpsilon_*scale);
  restorePeriodicScale(scale,value,sensitivity,derivatives,virial);
  finishReduction(value,assignment,sensitivity,derivatives,virial);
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
        if(axis!=other && box(axis,other)!=0.0) {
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
        displacement[axis]=(d==0.5*length ? -d : d);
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
  finishReduction(value,assignment,sensitivity,derivatives,virial);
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

Projection onto a fixed Cartesian plane precedes minimum imaging. A lattice
translation therefore need not leave this observable invariant in a tilted
cell. For example, take cell vectors (10,0,0), (2,10,0), (0,0,10) and
AXIS=X with ORIGIN=0. Translating all atoms by the second vector changes
a center's projected displacement from 1 to 3, even away from a branch cut.
The assignment itself is unchanged. The action warns once if the selected
axis couples to a different cell direction and retains the original
Cartesian definition. For periodic biasing use a cell with the selected
axis decoupled from the other two directions, or establish a consistent
unwrapped coordinate convention with NOPBC for the entire action.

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
- For periodic biasing, test translations by each lattice vector. Avoid
  using the coordinate across image changes if its value depends on the image.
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
  bool warnedImageDependence_=false;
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
  const Assignment& assignment=calculateAssignment(takeLaunch());
  if(pbc_ && !warnedImageDependence_) {
    const auto& box=getPbc().getBox();
    for(unsigned k=0; k<3; ++k) {
      if(k!=axis_ && (box(k,axis_)!=0.0 || box(axis_,k)!=0.0)) {
        warning("The selected axis is coupled to another cell direction. "
                "The fixed Cartesian projection can depend on the periodic image. "
                "Check lattice translations before biasing or use consistent unwrapped coordinates with NOPBC.");
        warnedImageDependence_=true;
        break;
      }
    }
  }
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

  finishReduction(value,assignment,derivativeByDefect,derivatives,virial);
}

}
}
