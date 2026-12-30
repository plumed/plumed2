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
#include "ReactiveVoronoiGroup.h"
#include "Colvar.h"
#include "ReactiveVoronoiOrderK.h"
#include "core/ActionRegister.h"
#include "core/ActionSet.h"
#include "tools/OpenMP.h"
#include <exception>
#include <cstring>
#include <cstdint>
#include <map>
#include <utility>
#include "core/PlumedMain.h"
#include <algorithm>
#include <limits>
#include <memory>
#include <stdexcept>
#include <numeric>
#include <set>

namespace PLMD {
namespace colvar {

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


//+PLUMEDOC COLVAR VORONOI_GROUP
/*
Monitor the distribution of mobile atoms among fixed, disjoint groups of centers.
By default these dimensionless outputs are monitors for PRINT. BIASABLE
instead returns one scalar, the sum of powered between probabilities, with
analytic derivatives. NUMERICAL_DERIVATIVES is available with BIASABLE for
validation on CPU. Use the label without a component suffix. Omit LOCAL,
CONTACT and DIRECTION. REFERENCE is validated but does not enter between.
At a periodic image switch the distance is continuous but its gradient
can jump. Check that these surfaces carry negligible weight before biasing.

For an axis-aligned periodic box, half-box ties use the negative image.
Angular signals can jump when a contact crosses an image boundary. Choose a
contact cutoff shorter than half the shortest lattice translation to avoid this.

For each assigned atom independently, give center i weight exp(-KAPPA r_i).
Normalize over the entire center pool and sum within groups to obtain p_g.
The output defect sums squared deviations of total group occupancy from REFERENCE.
Sharing sums powers of the probability that two independent draws give different
group labels. Between instead draws two independent sets of ORDER distinct centers.
A set has weight equal to the product of its center weights. Compare group
multiplicities, including repeated groups. Between and sharing agree at order one.

With LOCAL, defect remains a scalar. The other outputs are vectors in the
input order of ASSIGNED. Each entry is the contribution before summation,
including POWER where applicable. The additional environment vector gives
the expected occupancy defect in the query's group after removing that
query. Write p_gh for its group probability and n_g for the sum over all
queries. Entry h is the sum over g of p_gh (n_g - p_gh - REFERENCE_g).
This signed count describes the other assigned atoms. Its value depends
on the pool of queries, so keep the complete pool when tracking one atom.
No previous frame, selected donor or event identity is required.

An optional CONTACT defines a soft donor and a directed external partner.
Each radial weight is exp(rate (reference-r)) times a falling quintic from on to off.
Add an unassigned donor of weight one. For each possible donor exclude its entire
group and multiply partner weights by ((1-cos(angle))/2)^ANGULAR. The assigned atom
is the vertex. Sum by group and add a null partner of weight one. Loss includes
both missing donors and missing partners. Competition counts two different
non-null partner groups conditional on the same donor. DIRECTION projects
partner probabilities onto user labels. Zero projection can also mean missing
contact or contact with an untagged group.

External averages the distinct-label probability after excluding each possible
carrier group with probability p_g. Product multiplies this quantity by the null
weight for the same query before summation. Relative competition can remain high
at large distances. A high score does not establish a transfer or a shared bond.

The following example uses three groups and two mobile atoms. Choose ranges and
rates for the system of interest. All distances and rates use the current PLUMED
length unit and its inverse respectively.

```plumed
UNITS LENGTH=A
g: VORONOI_GROUP CENTERS=1-6 ASSIGNED=7,8 GROUPS=1,1,2,2,3,3 REFERENCE=1,1,0 KAPPA=8 POWER=4 CONTACT=1.5,1.35,1.75,16,2.15,3,3.6,8 ANGULAR=6 DIRECTION=0,-1,1
PRINT ARG=g.defect,g.sharing,g.loss,g.between,g.projection,g.mass FILE=COLVAR
```

To resolve two queries separately while retaining a common occupancy pool:

```plumed
UNITS LENGTH=A
v: VORONOI_GROUP CENTERS=1-6 ASSIGNED=7,8 GROUPS=1,1,2,2,3,3 REFERENCE=1,1,0 KAPPA=8 LOCAL
PRINT ARG=v.sharing,v.environment,v.between,v.defect FILE=LOCAL_VALUES
```

To bias only the sum of the squared between probabilities, use:

```plumed
UNITS LENGTH=A
d: VORONOI_GROUP CENTERS=1-5 ASSIGNED=6,7 GROUPS=1,1,2,3,3 KAPPA=2 REFERENCE=0 ORDER=4 POWER=2 BIASABLE
r: RESTRAINT ARG=d AT=0 KAPPA=2
PRINT ARG=d,r.bias FILE=COLVAR
```

For each query, let P(c) be the normalized subset weight of group
multiplicity pattern c. Its contribution is (1 - sum_c P(c)^2)^POWER.
The derivative follows the group polynomials in reverse. Coincident centers
and queries are invalid. One group or a single possible set gives zero.
Choose the full pool carefully. Summing can hide local changes at one site.

The CPU handles arbitrary valid orders.
Matching monitor actions through order four reuse group rows within a single geometry evaluation. Each rank evaluates
the complete pool independently. For larger pools, PLUMED_NUM_THREADS
controls parallelism over assigned atoms on CPU.
*/
//+ENDPLUMEDOC

class VoronoiGroup : public Colvar {
  using Row=group_monitor::Row;
  using Core=ReactiveVoronoiOrderK;
  group_monitor::Settings cfg{};
  std::vector<int> off;
  std::vector<double> ref,direction,probabilities,result;
  // Any active consumer can fill the common rows. Only immutable input
  // definitions are compared during setup. POWER is a per-action reduction.
  struct Evaluation {
    group_monitor::Settings plan{};
    std::vector<Row> rows;
    std::vector<double> counts;
    std::vector<Vector> positions;
    Tensor box;
    std::uint64_t version=0;
  };
  std::shared_ptr<Evaluation> shared;
  std::vector<std::size_t> sizes;
  bool nopbc=false,tagged=false;
  static constexpr double threshold=group_monitor::Settings::threshold;
  // One reusable workspace per thread. Only a bias needs the reverse pass.
  struct Workspace {
    std::vector<double> logMass,score,r,ds;
    std::vector<Vector> unit;
    std::map<int,std::unique_ptr<Core>> cores;
    std::vector<group_monitor::Polynomial<4>> before;
    std::vector<group_monitor::GroupMoments<4>> prefix,groupTerms;
    // A map move can throw on MSVC. Keep vector growth from copying the owned cores.
    Workspace(Workspace&&) = default;
    Workspace& operator=(Workspace&&) = default;
    explicit Workspace(const group_monitor::Settings& cfg)
      : logMass(cfg.groups),score(cfg.centers),r(cfg.centers),unit(cfg.centers) {
      if(cfg.power) {
        ds.resize(cfg.centers);
        if(cfg.order<=4) {
          prefix.resize(cfg.groups);
          groupTerms.resize(cfg.groups);
          before.resize(cfg.centers);
        }
      }
    }
  };
  std::vector<Workspace> work;
  std::vector<std::vector<double>> buffers;
  template<class F> void forQueries(double* out,std::size_t width,double* cell,F&& body);
  double scoreGradient(Workspace&,double first);
  void setupOutputs(const std::vector<AtomNumber>& atoms);
  void calculateBias();
  int power=1;
  bool sameInput(const VoronoiGroup&) const;
  bool current() const;
  double stableBetween(Workspace&,int);
  std::pair<double,double> prepareDistances(Workspace&,int h,bool rectangular);
  void evaluateCPU();
public:
  static void registerKeywords(Keywords&);
  explicit VoronoiGroup(const ActionOptions&);
  void calculate() override;
  void apply() override {
    if(cfg.power) {
      Colvar::apply();
      return;
    }
    for(unsigned i=0; i<getNumberOfComponents(); i++) {
      if(getPntrToComponent(i)->forcesWereAdded()) {
        error("forces on VORONOI_GROUP monitors are unsupported");
      }
    }
  }
  void turnOnDerivatives() override {
    if(cfg.power) {
      Colvar::turnOnDerivatives();
      return;
    }
    error("VORONOI_GROUP is a monitoring action and cannot be used for biasing");
  }
};

PLUMED_REGISTER_ACTION(VoronoiGroup,"VORONOI_GROUP")

void VoronoiGroup::registerKeywords(Keywords& k) {
  Colvar::registerKeywords(k);
  k.add("atoms","CENTERS","Distinct candidate atoms");
  k.add("atoms","ASSIGNED","Distinct mobile atoms disjoint from CENTERS");
  k.add("optional","GROUPS","One group index per center, numbered consecutively from one. Defaults to a group per center");
  k.add("compulsory","REFERENCE","One reference occupancy or one per group in increasing group order");
  k.add("compulsory","KAPPA","Positive inverse length for the full-pool linear score");
  k.add("compulsory","ORDER","2","Cardinality of each unordered set");
  k.add("compulsory","POWER","1","Positive integer exponent before summation for sharing, between and loss");
  k.add("optional","CONTACT","Two quadruples of reference distance, inner radius, outer radius and inverse length, first for donors then for partners");
  k.add("compulsory","ANGULAR","0","Nonnegative angular exponent for CONTACT");
  k.add("optional","DIRECTION","One coefficient in [-1,1] per group for signed and absolute partner projections");
  k.addFlag("BIASABLE",false,"return only the sum of powered between probabilities with analytic derivatives");
  k.setValueDescription("scalar","sum of per-query between probabilities raised to POWER when BIASABLE is used");
  k.addFlag("LOCAL",false,"return contributions in ASSIGNED order and the environment of each query, keeping defect scalar");
  k.addOutputComponent("environment","LOCAL","vector","mean group defect excluding this query");
  k.addOutputComponent("defect","default","scalar","sum of squared group occupancy defects");
  k.addOutputComponent("sharing","default","scalar/vector","powered single-center group uncertainties");
  k.addOutputComponent("between","default","scalar/vector","powered subset group uncertainties");
  k.addOutputComponent("external","default","scalar/vector","smooth external group competitions");
  k.addOutputComponent("loss","CONTACT","scalar/vector","powered null weights");
  k.addOutputComponent("competition","CONTACT","scalar/vector","directed partner competitions");
  k.addOutputComponent("product","CONTACT","scalar/vector","external competition times null weight");
  k.addOutputComponent("projection","DIRECTION","scalar/vector","signed partner projection");
  k.addOutputComponent("mass","DIRECTION","scalar/vector","partner projection onto absolute coefficients");
}

VoronoiGroup::VoronoiGroup(const ActionOptions& ao): Action(ao),Colvar(ao) {
  std::vector<AtomNumber> centers,queries,atoms;
  std::vector<int> group;
  std::vector<double> contact;
  parseAtomList("CENTERS",centers);
  parseAtomList("ASSIGNED",queries);
  parseVector("GROUPS",group);
  parseVector("REFERENCE",ref);
  parseVector("CONTACT",contact);
  parseVector("DIRECTION",direction);
  parse("KAPPA",cfg.kappa);
  parse("ORDER",cfg.order);
  parse("ANGULAR",cfg.angular);
  parse("POWER",power);
  parseFlag("NOPBC",nopbc);
  parseFlag("LOCAL",cfg.local);
  bool biasable=false;
  parseFlag("BIASABLE",biasable);
  if(!biasable && checkNumericalDerivatives()) {
    error("NUMERICAL_DERIVATIVES requires BIASABLE");
  }
  cfg.power=biasable ? power : 0;
  checkRead();
  if(centers.empty() || queries.empty() || centers.size()+queries.size()>static_cast<std::size_t>(std::numeric_limits<int>::max()/3)) {
    error("CENTERS and ASSIGNED must be nonempty and fit atom indices");
  }
  cfg.centers=centers.size();
  cfg.queries=queries.size();
  // Group labels are one-based. Without GROUPS each center is a separate site.
  if(group.empty()) {
    group.resize(centers.size());
    std::iota(group.begin(),group.end(),1);
  }
  if(group.size()!=centers.size() || *std::min_element(group.begin(),group.end())<1 || *std::max_element(group.begin(),group.end())>cfg.centers) {
    error("invalid GROUPS length or index");
  }
  cfg.groups=*std::max_element(group.begin(),group.end());
  sizes.assign(cfg.groups,0);
  for(int g:group) {
    ++sizes[g-1];
  }
  if(std::find(sizes.begin(),sizes.end(),0)!=sizes.end()) {
    error("GROUPS must be consecutive");
  }
  if(ref.size()==1) {
    ref.resize(cfg.groups,ref.front());
  }
  const auto finite=[](double t) {
    return std::isfinite(t);
  };
  if(ref.size()!=sizes.size() || !std::all_of(ref.begin(),ref.end(),finite)) {
    error("invalid REFERENCE");
  }
  if(!(finite(cfg.kappa) && cfg.kappa>0) || power<1 || cfg.order<1 || cfg.order>cfg.centers) {
    error("invalid KAPPA, POWER or ORDER");
  }
  tagged=!direction.empty();
  if(cfg.angular<0 || (contact.empty() && (tagged || cfg.angular!=0))) {
    error("check CONTACT and ANGULAR");
  }
  // Contacts have separate radial windows for the donor and partner.
  if(!contact.empty()) {
    if(contact.size()!=8 || !std::all_of(contact.begin(),contact.end(),finite)) {
      error("CONTACT requires eight finite parameters");
    }
    for(int i: {
          0,4
        }) {
      if(!(contact[i]>0 && contact[i+1]>0 && contact[i+2]>contact[i+1] && contact[i+3]>0 &&
           contact[i]*contact[i+3]<300)) {
        error("invalid CONTACT range or exponential scale");
      }
    }
    cfg.donor= {contact[0],contact[1],contact[2],contact[3]};
    cfg.partner= {contact[4],contact[5],contact[6],contact[7]};
    if(cfg.donor.off>cfg.partner.off) {
      error("donor cutoff exceeds partner cutoff");
    }
  }
  if(!tagged) {
    direction.assign(cfg.groups,0);
  }
  const auto validDirection=[](double v) {
    return std::abs(v)<=1;
  };
  if(direction.size()!=sizes.size() || !std::all_of(direction.begin(),direction.end(),validDirection)) {
    error("invalid DIRECTION");
  }

  // Keep input order within each group.
  off.resize(cfg.groups+1);
  std::partial_sum(sizes.begin(),sizes.end(),off.begin()+1);
  auto next=off;
  atoms.resize(centers.size());
  for(int i=0; i<cfg.centers; i++) {
    atoms[next[group[i]-1]++]=centers[i];
  }
  atoms.insert(atoms.end(),queries.begin(),queries.end());
  std::set<unsigned> seen;
  for(auto a:atoms)
    if(!seen.insert(a.index()).second) {
      error("repeated or overlapping atoms");
    }
  setupOutputs(atoms);

  // Monitors can reuse the same rows at different orders. A higher order
  // changes the reduction plan, so invalidate cached positions.
  if(!biasable && cfg.order<=4) {
    for(auto* other:plumed.getActionSet().select<VoronoiGroup*>()) {
      if(!other->cfg.power && other->cfg.order<=4 && sameInput(*other)) {
        shared=other->shared;
        shared->plan.order=std::max(shared->plan.order,cfg.order);
        shared->positions.clear();
        log.printf("  sharing VORONOI_GROUP rows with %s\n",other->getLabel().c_str());
        break;
      }
    }
  }
  if(!shared) {
    shared=std::make_shared<Evaluation>();
    shared->plan=cfg;
    shared->rows.resize(cfg.queries);
    shared->counts.resize(cfg.groups);
  }
  if(cfg.order<=4) {
    shared->plan.orders|=1u<<cfg.order;
  }
}

void VoronoiGroup::setupOutputs(const std::vector<AtomNumber>& atoms) {
  // Only the scalar path requests derivatives. Monitor shapes depend on LOCAL.
  if(cfg.power) {
    if(cfg.local || cfg.contacts() || tagged) {
      error("BIASABLE returns only scalar between and cannot use LOCAL, CONTACT or DIRECTION");
    }
    addValueWithDerivatives();
    setNotPeriodic();
    requestAtoms(atoms);
  } else {
    addComponent("defect");
    componentIsNotPeriodic("defect");
    std::vector<std::size_t> shape;
    if(cfg.local) {
      shape.push_back(cfg.queries);
    }
    auto output=[this,&shape](const std::string& name) {
      addComponent(name,shape);
      componentIsNotPeriodic(name);
    };
    for(auto name: {
          "sharing","between","external"
        })
      output(name);
    if(cfg.contacts())
      for(auto name: {
            "loss","competition","product"
          })
        output(name);
    if(tagged)
      for(auto name: {
            "projection","mass"
          })
        output(name);
    if(cfg.local) {
      output("environment");
    }
    ActionAtomistic::requestAtoms(atoms);
  }
}

bool VoronoiGroup::sameInput(const VoronoiGroup& b) const {
  return cfg.kappa==b.cfg.kappa && cfg.local==b.cfg.local &&
         cfg.angular==b.cfg.angular && cfg.donor==b.cfg.donor && cfg.partner==b.cfg.partner &&
         nopbc==b.nopbc && off==b.off &&
         direction==b.direction && ref==b.ref && getAbsoluteIndexes()==b.getAbsoluteIndexes();
}

bool VoronoiGroup::current() const {
  const auto& v=getPositions();
  // Also check snapshots for same-step transforms when launch is disabled.
  return shared->version==getEvaluationId() && v.size()==shared->positions.size() &&
         std::memcmp(v.data(),shared->positions.data(),v.size()*sizeof(Vector))==0 &&
         (nopbc || std::memcmp(&getPbc().getBox(),&shared->box,sizeof(Tensor))==0);
}

double VoronoiGroup::stableBetween(Workspace& w,int k) {
  const auto& r=w.r;
  auto& score=w.score;
  if(k==cfg.centers || cfg.groups==1) {
    return 0;
  }
  auto& core=w.cores[k];
  if(!core) {
    core=std::make_unique<Core>(k,sizes);
  }
  // Center scores at the kth distance for widely separated shells.
  score=r;
  const auto kth=score.begin()+(k-1);
  std::nth_element(score.begin(),kth,score.end());
  const double pivot=*kth;
  for(int i=0; i<cfg.centers; i++) {
    score[i]=cfg.kappa*(pivot-r[i]);
  }
  return core->evaluate(score,Core::Method::Bernoulli).between;
}

// Collect per-group minima together with all distances in one pass.
std::pair<double,double> VoronoiGroup::prepareDistances(Workspace& w,int h,bool rectangular) {
  auto& unit=w.unit;
  auto& r=w.r;
  using group_monitor::imageComponent;
  const auto& box=getBox();
  const Vector& x=getPosition(cfg.centers+h);
  const bool skew=!rectangular && !nopbc;
  if(skew) {
    for(int i=0; i<cfg.centers; ++i) {
      unit[i]=getPosition(i)-x;
    }
    getPbc().apply(unit);
  }
  double first=std::numeric_limits<double>::infinity(),second=first;
  for(int g=0; g<cfg.groups; g++) {
    double nearest=std::numeric_limits<double>::infinity();
    for(int i=off[g]; i<off[g+1]; i++) {
      Vector d=skew ? unit[i] : getPosition(i)-x;
      if(rectangular) {
        for(int j=0; j<3; j++) {
          d[j]=imageComponent(d[j],box(j,j));
        }
      }

      r[i]=d.modulo();
      if(!(r[i]>0 && std::isfinite(cfg.kappa*r[i]))) {
        throw std::domain_error("invalid center-query distance or score");
      }
      nearest=std::min(nearest,r[i]);
      if(cfg.power) {
        unit[i]=d;
      } else if(cfg.contacts() && r[i]<cfg.partner.off) {
        unit[i]=d/r[i];
      }
    }
    w.logMass[g]=nearest;
    second=std::min(second,std::max(first,nearest));
    first=std::min(first,nearest);
  }
  return {first,second};
}

// Assigned atoms are independent. Reduce group counts or center gradients
// in thread order and the ten bias scalars in fixed query chunks.
template<class F>
void VoronoiGroup::forQueries(double* out,std::size_t width,double* cell,F&& body) {
  const unsigned chunk=1+255/cfg.centers;
  const unsigned nt=OpenMP::getGoodNumThreads(cfg.queries,chunk);
  while(work.size()<nt) {
    work.emplace_back(cfg);
  }
  if(static_cast<unsigned>(cfg.queries)<=chunk) {
    for(int h=0; h<cfg.queries; ++h) {
      body(work.front(),h,out,cell);
    }
    return;
  }
  OpenMP::ChunkedSum<double> sums(cfg.queries,chunk,cell ? 10 : 1);
  std::vector<std::exception_ptr> failure(nt);
  buffers.resize(nt);
  for(auto& b:buffers) {
    b.assign(width,0.);
  }
  OpenMP::parallel(nt,[&]() {
    const unsigned t=OpenMP::getThreadNum();
    #pragma omp for schedule(static) nowait
    for(std::size_t c=0; c<sums.chunks(); ++c) {
      try {
        for(std::size_t h=sums.begin(c); h<sums.end(c); ++h) {
          body(work[t],h,buffers[t].data(),sums.data(c));
        }
      } catch(...) {
        failure[t]=std::current_exception();
      }
    }
    OpenMP::addThreadBuffers(buffers,out,width);
  });
  for(const auto& ex:failure) {
    if(ex) {
      std::rethrow_exception(ex);
    }
  }
  if(cell) {
    sums.addTotal(cell);
  }
}

void VoronoiGroup::evaluateCPU() {
  using namespace group_monitor;
  const auto& plan=shared->plan;
  auto& rows=shared->rows;
  auto& counts=shared->counts;
  std::fill(counts.begin(),counts.end(),0);
  if(cfg.local) {
    probabilities.resize(static_cast<std::size_t>(cfg.queries)*cfg.groups);
  }
  const bool rectangular=!nopbc && voronoiDiagonalBox(getBox());
  forQueries(counts.data(),counts.size(),nullptr,[&](Workspace& scratch,int h,double* partial,double*) {
    auto& logMass=scratch.logMass;
    const auto& r=scratch.r;
    const auto& unit=scratch.unit;
    Row a{};
    const auto [first,second]=prepareDistances(scratch,h,rectangular);
    // Retain group multiplicities even after excluding a dominant donor.
    // A common offset cancels. Center on the nearest remaining group.
    const double origin=cfg.groups>1 ? second : first;
    // Reuse the local exponentials for small orders. The shift used for
    // exclusions need not be safe for products, so scale those to first.
    constexpr int degree=4;
    const bool compact=plan.order>1 && plan.order<=degree;
    GroupMoments<degree> total{};
    // A singleton group contributes (1+w*t) and (1+w*w*t). Avoid
    // extra log/exp round trips and general polynomial convolutions.
    // Excluding the leading site multiplies two remaining weights.
    // Keep even the smallest pair above exp(-600) on this path.
    const bool scaled=cfg.kappa*(*std::max_element(r.begin(),r.end())-first)<300;
    if(scaled && cfg.groups==cfg.centers) {
      for(int i=0; i<cfg.centers; ++i) {
        const double w=std::exp(cfg.kappa*(first-r[i]));
        logMass[i]=w;
        if(compact) {
          total.z.append(w);
          total.q.append(w*w);
        }
      }
    } else {
      for(int g=0; g<cfg.groups; g++) {
        const double shift=scaled ? first : logMass[g];
        double sum=0;
        if(compact) {
          Polynomial<degree> group{};
          for(int i=off[g]; i<off[g+1]; i++) {
            group.append(std::exp(cfg.kappa*(shift-r[i])));
          }
          sum=group.coefficient[0];
          if(!scaled) {
            const double scale=std::exp(cfg.kappa*(first-shift));
            double factor=scale;
            for(double& v:group.coefficient) {
              v*=factor;
              factor*=scale;
            }
          }
          GroupMoments<degree> term;
          term.set(group);
          total.merge(term);
        } else {
          for(int i=off[g]; i<off[g+1]; i++) {
            sum+=std::exp(cfg.kappa*(shift-r[i]));
          }
        }
        logMass[g]=scaled ? sum : cfg.kappa*(origin-shift)+std::log(sum);
      }
    }
    if(scaled) {
      summarize<true>(logMass.data(),cfg.groups,a);
    } else {
      summarize(logMass.data(),cfg.groups,a);
    }
    for(int g=0; g<cfg.groups; g++) {
      partial[g]+=logMass[g];
    }
    if(cfg.local) {
      std::copy(logMass.begin(),logMass.end(),probabilities.data()+static_cast<std::size_t>(h)*cfg.groups);
    }
    if(plan.order>degree) {
      a.between=stableBetween(scratch,plan.order);
    } else {
      for(int k=2; k<=plan.order; k++) {
        if(plan.wants(k)) {
          const double b=total.between(k);
          a.subset(k,plan.order)=b<threshold ? stableBetween(scratch,k) : b;
        }
      }
    }
    if(cfg.contacts()) {
      double z=1;
      for(int donor=0; donor<cfg.groups; donor++) {
        for(int i=off[donor]; i<off[donor+1]; i++) {
          const double w=cfg.donor.value(r[i]);
          if(w==0) {
            continue;
          }
          z+=w;
          Contact b{};
          for(int g=0; g<cfg.groups; g++) {
            if(g==donor) {
              continue;
            }
            double mass=0;
            for(int j=off[g]; j<off[g+1]; j++) {
              if(r[j]<cfg.partner.off) {
                mass+=cfg.partner.value(r[j])*angularWeight(dotProduct(unit[i],unit[j]),cfg.angular);
              }
            }
            b.add(mass,direction[g]);
          }
          b.contribute(w,a);
        }
      }
      normalize(a,z);
    }
    rows[h]=a;
  });
  if(cfg.local) {
    for(int h=0; h<cfg.queries; h++) {
      const auto* p=probabilities.data()+static_cast<std::size_t>(h)*cfg.groups;
      for(int g=0; g<cfg.groups; g++) {
        rows[h].environment+=environmentTerm(p[g],counts[g],ref[g]);
      }
    }
  }
}

// Small orders use a compact polynomial adjoint.
// For high degrees or small mismatch use the positive general recurrence.
double VoronoiGroup::scoreGradient(Workspace& w,double first) {
  auto& ds=w.ds;
  auto& score=w.score;
  const auto& r=w.r;
  auto& prefix=w.prefix;
  auto& groupTerms=w.groupTerms;
  auto& before=w.before;
  using namespace group_monitor;
  const int k=cfg.order;
  if(k==cfg.centers || cfg.groups==1) {
    std::fill(ds.begin(),ds.end(),0.);
    return 0;
  }
  if(k<=4) {
    for(int i=0; i<cfg.centers; i++) {
      score[i]=std::exp(cfg.kappa*(first-r[i]));
    }
    // A singleton group has only a degree-one term; append it as in evaluateCPU.
    const auto appendGroup=[&](GroupMoments<4>& moments,int g) {
      if(off[g+1]-off[g]==1) {
        const double weight=score[off[g]];
        moments.z.append(weight);
        moments.q.append(weight*weight);
      } else {
        moments.merge(groupTerms[g]);
      }
    };
    GroupMoments<4> total{};
    for(int g=0; g<cfg.groups; ++g) {
      prefix[g]=total;
      groupTerms[g].set(groupPrefix(score.data(),off[g],off[g+1],before.data()));
      appendGroup(total,g);
    }
    const double z=total.z.coefficient[k-1];
    const double b=total.between(k);
    if(b>=threshold && z>1.e-70) {
      const double scale=power*std::pow(b,power-1);
      GroupMoments<4> suffix{};
      for(int g=cfg.groups-1; g>=0; --g) {
        auto outside=prefix[g];
        outside.merge(suffix);
        groupReverse(k,z,total.q.coefficient[k-1]/(z*z),scale,groupTerms[g].z,outside,
                     score.data(),off[g],off[g+1],before.data(),ds.data());
        appendGroup(suffix,g);
      }
      return std::pow(b,power);
    }
  }
  const double b=stableBetween(w,k);
  w.cores.at(k)->pullback(power*std::pow(b,power-1),ds);
  return std::pow(b,power);
}

void VoronoiGroup::calculateBias() {
  const int n=cfg.centers+cfg.queries;
  // Store the contracted gradient followed by the box derivatives and value.
  result.assign(3*std::size_t(n)+10,0.);
  double* cell=result.data()+3*std::size_t(n);
  const bool rectangular=!nopbc && voronoiDiagonalBox(getBox());
  forQueries(result.data(),3*cfg.centers,cell,[&](Workspace& w,int h,double* centers,double* partial) {
    const double first=prepareDistances(w,h,rectangular).first;
    partial[9]+=scoreGradient(w,first);
    for(int i=0; i<cfg.centers; ++i) {
      const Vector grad=(-cfg.kappa*w.ds[i]/w.r[i])*w.unit[i];
      for(int j=0; j<3; ++j) {
        centers[3*i+j]+=grad[j];
        result[3*(cfg.centers+h)+j]-=grad[j];
        for(int l=0; l<3; ++l) {
          partial[3*l+j]-=w.unit[i][l]*grad[j];
        }
      }
    }
  });
  for(double x:result) {
    if(!std::isfinite(x)) {
      error("nonfinite group derivative or value");
    }
  }
  setValue(cell[9]);
  for(int i=0; i<n; ++i) {
    setAtomsDerivatives(i,Vector(result[3*i],result[3*i+1],result[3*i+2]));
  }
  Tensor virial;
  for(int j=0; j<9; ++j) {
    virial(j/3,j%3)=cell[j];
  }
  setBoxDerivatives(virial);
}

void VoronoiGroup::calculate() {
  if(!nopbc && (!getPbc().isSet() || !std::isfinite(getBox().determinant()) || std::abs(getBox().determinant())<=1e-14)) {
    error("invalid periodic box");
  }
  if(cfg.power) {
    calculateBias();
    return;
  }
  const bool reuse=shared.use_count()>1;
  if(!reuse || !current()) {
    if(reuse) {
      shared->positions.clear();
    }
    evaluateCPU();
    if(reuse) {
      shared->positions=getPositions();
      shared->box=getPbc().getBox();
      shared->version=getEvaluationId();
    }
  }
  const auto& counts=shared->counts;
  const unsigned end=getNumberOfComponents()-(cfg.local ? 1 : 0);
  double value[9]= {};
  for(int g=0; g<cfg.groups; g++) {
    const double d=counts[g]-ref[g];
    value[0]+=d*d;
  }
  for(int h=0; h<cfg.queries; h++) {
    auto& a=shared->rows[h];
    const double between=cfg.order==1 ? a.sharing : a.subset(cfg.order,shared->plan.order);
    const double terms[]= {0,std::pow(a.sharing,power),std::pow(between,power),a.external,
                           std::pow(a.loss,power),a.competition,a.external*a.loss,a.projection,a.mass
                          };
    if(cfg.local) {
      for(unsigned i=1; i<end; i++) {
        if(!std::isfinite(terms[i])) {
          error("nonfinite local group observable");
        }
        getPntrToComponent(i)->set(h,terms[i]);
      }
      if(!std::isfinite(a.environment)) {
        error("nonfinite local environment");
      }
      getPntrToComponent(end)->set(h,a.environment);
    } else {
      for(unsigned i=1; i<end; i++) {
        value[i]+=terms[i];
      }
    }
  }
  const unsigned scalars=cfg.local ? 1 : end;
  for(unsigned i=0; i<scalars; i++) {
    if(!std::isfinite(value[i])) {
      error("nonfinite group observable");
    }
    getPntrToComponent(i)->set(value[i]);
  }
}

}
}
