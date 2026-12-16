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
#include "Colvar.h"
#include "ReactiveVoronoiGroup.h"
#include "ReactiveVoronoiOrderK.h"
#include "core/ActionRegister.h"
#include "core/PlumedMain.h"
#include <algorithm>
#include <limits>
#include <stdexcept>
#include <numeric>
#include <set>

namespace PLMD {
namespace colvar {
namespace group_monitor {
Registry& groupRegistry() {
  static Registry r;
  return r;
}
namespace {
// Construct the register before the LOAD registration lock is acquired.
[[maybe_unused]] const auto& initializer=groupRegistry();
}
}

//+PLUMEDOC COLVAR VORONOI_GROUP
/*
Monitor the distribution of mobile atoms among fixed, disjoint groups of centers.
These dimensionless outputs are for analysis with PRINT. They cannot be biased.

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
g: VORONOI_GROUP CENTERS=1-6 ASSIGNED=7,8 GROUPS=1,1,2,2,3,3 REFERENCE=1,1,0 KAPPA=8 ORDER=2 POWER=4 CONTACT=1.5,1.35,1.75,16,2.15,3,3.6,8 ANGULAR=6 DIRECTION=0,-1,1
PRINT ARG=g.defect,g.sharing,g.loss,g.between,g.projection,g.mass FILE=COLVAR
```

To resolve two queries separately while retaining a common occupancy pool:

```plumed
UNITS LENGTH=A
v: VORONOI_GROUP CENTERS=1-6 ASSIGNED=7,8 GROUPS=1,1,2,2,3,3 REFERENCE=1,1,0 KAPPA=8 ORDER=2 LOCAL
PRINT ARG=v.sharing,v.environment,v.between,v.defect FILE=LOCAL_VALUES
```

The CPU handles arbitrary valid orders. The optional CUDA extension supports
orders through three with at most 1024 centers and 256 groups for orthorhombic
cells or NOPBC. AUTO can fall back to CPU. Extreme score ranges are retried
on CPU as a whole. Each rank evaluates the complete pool independently.
*/
//+ENDPLUMEDOC

class VoronoiGroup : public Colvar {
  using Row=group_monitor::Row;
  using Core=ReactiveVoronoiOrderK;
  group_monitor::Settings cfg{};
  std::vector<int> off;
  std::vector<double> ref,direction,counts,logMass,score,r,probabilities;
  std::vector<Vector> unit;
  std::vector<Row> rows;
  std::vector<std::size_t> sizes;
  std::unique_ptr<Core> core;
  std::unique_ptr<group_monitor::Backend> gpu;
  std::string backend;
  bool nopbc=false,tagged=false,warned=false;
  int power=1;
  bool hasDiagonalBox() const;
  void evaluateCPU();
  bool evaluateGPU();
public:
  static void registerKeywords(Keywords&);
  explicit VoronoiGroup(const ActionOptions&);
  void calculate() override;
  void apply() override {
    for(unsigned i=0; i<getNumberOfComponents(); i++) {
      if(getPntrToComponent(i)->forcesWereAdded()) {
        error("forces on VORONOI_GROUP monitors are unsupported");
      }
    }
  }
  void turnOnDerivatives() override {
    error("VORONOI_GROUP is a monitoring action and cannot be used for biasing");
  }
};

PLUMED_REGISTER_ACTION(VoronoiGroup,"VORONOI_GROUP")

void VoronoiGroup::registerKeywords(Keywords& k) {
  Colvar::registerKeywords(k);
  k.remove("NUMERICAL_DERIVATIVES");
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
  k.add("compulsory","BACKEND","CPU","CPU, CUDA or AUTO for the optional accelerator");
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
  parse("BACKEND",backend);
  parseFlag("NOPBC",nopbc);
  parseFlag("LOCAL",cfg.local);
  checkRead();
  if(centers.empty() || queries.empty() || centers.size()+queries.size()>static_cast<std::size_t>(std::numeric_limits<int>::max()/3)) {
    error("CENTERS and ASSIGNED must be nonempty and fit atom indices");
  }
  cfg.centers=centers.size();
  cfg.queries=queries.size();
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
  if(direction.size()!=sizes.size() || !std::all_of(direction.begin(),direction.end(),[](double v) {
  return std::abs(v)
           <=1;
  })) error("invalid DIRECTION");
  if(backend!="CPU" && backend!="AUTO" && backend!="CUDA") {
    error("unknown BACKEND");
  }

  // Stable grouping makes the CPU subset core and the device use the same layout.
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
  rows.resize(cfg.queries);
  counts.resize(cfg.groups);
  logMass.resize(cfg.groups);
  score.resize(cfg.centers);
  r.resize(cfg.centers);
  unit.resize(cfg.centers);
}

bool VoronoiGroup::hasDiagonalBox() const {
  for(int i=0; i<3; i++) {
    if(getBox()(i,i)<=0) {
      return false;
    }
    for(int j=0; j<3; j++) {
      if(i!=j && getBox()(i,j)!=0) {
        return false;
      }
    }
  }
  return true;
}

void VoronoiGroup::evaluateCPU() {
  using namespace group_monitor;
  if(cfg.order>1 && !core) {
    core=std::make_unique<Core>(cfg.order,sizes);
  }
  if(cfg.local) {
    probabilities.resize(static_cast<std::size_t>(cfg.queries)*cfg.groups);
  }
  const bool rectangular=!nopbc && hasDiagonalBox();
  for(int h=0; h<cfg.queries; h++) {
    Row a{};
    const Vector& x=getPosition(cfg.centers+h);
    double first=std::numeric_limits<double>::infinity(),second=first;
    for(int g=0; g<cfg.groups; g++) {
      double nearest=std::numeric_limits<double>::infinity();
      for(int i=off[g]; i<off[g+1]; i++) {
        Vector d=getPosition(i)-x;
        if(rectangular) {
          for(int j=0; j<3; j++) {
            d[j]=imageComponent(d[j],getBox()(j,j));
          }
        } else if(!nopbc) {
          d=pbcDistance(x,getPosition(i));
        }
        r[i]=d.modulo();
        if(!(r[i]>0 && std::isfinite(cfg.kappa*r[i]))) {
          error("invalid center-query distance or score");
        }
        nearest=std::min(nearest,r[i]);
        if(cfg.contacts() && r[i]<cfg.partner.off) {
          unit[i]=d/r[i];
        }
      }
      logMass[g]=nearest;
      second=std::min(second,std::max(first,nearest));
      first=std::min(first,nearest);
    }
    // Retain group multiplicities even after excluding a dominant donor.
    // A common offset cancels. Center on the nearest remaining group.
    const double origin=cfg.groups>1 ? second : first;
    for(int g=0; g<cfg.groups; g++) {
      const double nearest=logMass[g];
      double sum=0;
      for(int i=off[g]; i<off[g+1]; i++) {
        sum+=std::exp(cfg.kappa*(nearest-r[i]));
      }
      logMass[g]=cfg.kappa*(origin-nearest)+std::log(sum);
    }
    summarize(logMass.data(),cfg.groups,a);
    for(int g=0; g<cfg.groups; g++) {
      counts[g]+=logMass[g];
    }
    if(cfg.local) {
      std::copy(logMass.begin(),logMass.end(),probabilities.data()+static_cast<std::size_t>(h)*cfg.groups);
    }
    a.between=a.sharing;
    if(cfg.order>1) {
      // Center distances before scaling. For widely separated shells the
      // ordering near the kth center matters even when the first is certain.
      score=r;
      const auto kth=score.begin()+(cfg.order-1);
      std::nth_element(score.begin(),kth,score.end());
      const double pivot=*kth;
      for(int i=0; i<cfg.centers; i++) {
        score[i]=cfg.kappa*(pivot-r[i]);
      }
      a.between=core->evaluate(score, {},Core::Method::Bernoulli).between;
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
  }
  if(cfg.local) {
    for(int h=0; h<cfg.queries; h++) {
      const auto* p=probabilities.data()+static_cast<std::size_t>(h)*cfg.groups;
      for(int g=0; g<cfg.groups; g++) {
        rows[h].environment+=environmentTerm(p[g],counts[g],ref[g]);
      }
    }
  }
}

bool VoronoiGroup::evaluateGPU() {
  if(backend=="CPU") {
    return false;
  }
  double box[3]= {};
  if(!nopbc) {
    if(!hasDiagonalBox()) {
      if(backend=="CUDA") {
        error("CUDA requires an orthorhombic box with positive diagonal lengths");
      }
      return false;
    }
    for(int i=0; i<3; i++) {
      box[i]=getBox()(i,i);
    }
  }
  if(!gpu) {
    try {
      if(cfg.order>3 || cfg.centers>1024 || cfg.groups>256) {
        throw std::runtime_error("CUDA group or order capacity exceeded");
      }
      const auto& images=plumed.getLoadedLibraryHandles();
      const auto& reg=group_monitor::groupRegistry();
      if(!reg.check(images,"CUDA")) {
        throw std::runtime_error("load the gpu_voronoi extension");
      }
      gpu=reg.get(images,"CUDA")(cfg,off,direction,ref,plumed.getGpuDeviceId());
      log.printf("  VORONOI_GROUP backend CUDA\n");
    } catch(const std::exception& ex) {
      if(backend=="CUDA") {
        error(ex.what());
      }
      log.printf("  VORONOI_GROUP AUTO fallback to CPU: %s\n",ex.what());
      backend="CPU";
      return false;
    }
  }
  static_assert(sizeof(Vector)==3*sizeof(double),"packed atomic positions required");
  if(gpu->run(&getPositions()[0][0],box,rows.data(),counts.data())) {
    return true;
  }
  if(!warned) {
    log.printf("  Retrying unsafe group scores on CPU\n");
    warned=true;
  }
  return false;
}

void VoronoiGroup::calculate() {
  if(!nopbc && (!getPbc().isSet() || !std::isfinite(getBox().determinant()) || std::abs(getBox().determinant())<=1e-14)) {
    error("invalid periodic box");
  }
  if(!evaluateGPU()) {
    std::fill(counts.begin(),counts.end(),0);
    evaluateCPU();
  }
  const unsigned end=getNumberOfComponents()-(cfg.local ? 1 : 0);
  double value[9]= {};
  for(int g=0; g<cfg.groups; g++) {
    const double d=counts[g]-ref[g];
    value[0]+=d*d;
  }
  for(int h=0; h<cfg.queries; h++) {
    const auto& a=rows[h];
    const double terms[]= {0,std::pow(a.sharing,power),std::pow(a.between,power),a.external,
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
