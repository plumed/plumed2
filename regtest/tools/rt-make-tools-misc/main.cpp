// Small tools: Units, LeptonCall, TokenizedLine, GridCoordinatesObject, AtomDistribution
// and LatticeReduction::reduceSlow (the cases not reached by the other regtests).
#include "plumed/tools/AtomDistribution.h"
#include "plumed/tools/Exception.h"
#include "plumed/tools/Grid.h"
#include "plumed/tools/GridCoordinatesObject.h"
#include "plumed/tools/LatticeReduction.h"
#include "plumed/tools/LeptonCall.h"
#include "plumed/tools/Random.h"
#include "plumed/tools/SwitchingFunction.h"
#include "plumed/tools/Tensor.h"
#include "plumed/tools/TokenizedLine.h"
#include "plumed/tools/Units.h"
#include "plumed/tools/Vector.h"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <functional>
#include <memory>
#include <string>
#include <vector>

using namespace PLMD;

static std::ofstream ofs;

static void check(bool ok,const std::string& what) {
  ofs<<(ok?"OK   ":"FAIL ")<<what<<std::endl;
}

static void expectError(const std::string& what,const std::string& key,const std::function<void()>& f) {
  try {
    f();
  } catch(const Exception& e) {
    const std::string msg=e.what();
    check(msg.find(key)!=std::string::npos,what+" -> \""+key+"\"");
    return;
  }
  check(false,what+" (no error)");
}

static void testUnits() {
  Units u;
  u.setEnergy("j/mol");
  check(u.getEnergy()==0.001 && u.getEnergyString()=="j/mol","Units: j/mol");
  u.setLength("um");
  check(u.getLength()==1000.0,"Units: um");
  u.setTime("ns");
  check(u.getTime()==1000.0,"Units: ns");
  u.setEnergy("2.5");
  check(u.getEnergy()==2.5 && u.getEnergyString().empty(),"Units: energy as a number");
  expectError("Units: unknown energy","problem with setting the energy unit",[&]() {
    u.setEnergy("kJ/mol");
  });
  expectError("Units: unknown length","problem with setting the length unit",[&]() {
    u.setLength("nanometer");
  });
  expectError("Units: unknown time","problem with setting the time unit",[&]() {
    u.setTime("s");
  });
  expectError("Units: unknown charge","problem with setting the charge unit",[&]() {
    u.setCharge("C");
  });
  expectError("Units: unknown mass","problem with setting the mass unit",[&]() {
    u.setMass("kg");
  });
  expectError("Units: negative energy","energy unit should be positive",[&]() {
    u.setEnergy("-1");
  });
}

static void testLeptonCall() {
  LeptonCall a;
  a.set("x*y+x",{"x","y"});
  LeptonCall b;
  b.set("x",{"x"});
  // the copy evaluates its own expressions, not those of the original
  b=a;
  const std::vector<double> args= {2.0,3.0};
  check(b.getNumberOfArguments()==2 && b.evaluate(args)==8.0,"LeptonCall: copy assignment");
  check(b.evaluateDeriv(0,args)==4.0 && b.evaluateDeriv(1,args)==2.0,"LeptonCall: derivatives of the copy");
  const LeptonCall& same=b;
  b=same;
  check(b.evaluate(args)==8.0,"LeptonCall: self assignment");
  a.set("x-y",{"x","y"});
  check(b.evaluate(args)==8.0 && a.evaluate(args)==-1.0,"LeptonCall: the copy does not change with the original");
  expectError("LeptonCall: undefined variable","variable z is not defined in lepton function",[&]() {
    LeptonCall c;
    c.set("x+z",{"x"});
  });
}

static void testTokenizedLine() {
  // the words as given by Tools::getWords (the braces of the replicas are removed)
  std::vector<std::string> words= {"A=1","b=@replicas:x,y,z","FLAG"};
  const TokenizedLine fromVector(words);
  const TokenizedLine fromIterators(words.begin(),words.end());
  for(const TokenizedLine* t : {&fromVector,&fromIterators}) {
    check(t->size()==3 && !t->empty(),"TokenizedLine: size");
    check(t->getValue("A")=="1" && t->getValue("A",2)=="1","TokenizedLine: getValue of a single value");
    check(t->getValue("B")=="@replicas:x,y,z","TokenizedLine: getValue of replicas, the whole value");
    check(t->getValue("B",0)=="x" && t->getValue("B",2)=="z","TokenizedLine: getValue of a replica");
    check(t->getValue("B",3)=="" && t->getValue("C")=="","TokenizedLine: getValue of a missing replica and of a missing key");
    check(t->getValue("FLAG")=="","TokenizedLine: getValue of a flag");
  }
}

static void testGridCoordinates() {
  {
    GridCoordinatesObject g;
    expectError("GridCoordinatesObject: unknown geometry","is invalid geometry type",[&]() {
      g.setup("cube",{false},0,0.0);
    });
  }
  {
    GridCoordinatesObject g;
    g.setup("flat",{false,false},0,0.0);
    std::vector<double> spacing;
    expectError("GridCoordinatesObject: auto bounds","GRID_MIN and GRID_MAX must be set",[&]() {
      g.setBounds({"auto","0"},{"1","1"},{2,2},spacing);
    });
  }
  {
    // spacing and number of bins together: they must agree
    GridCoordinatesObject g;
    g.setup("flat",{false},0,0.0);
    std::vector<double> spacing= {0.25};
    g.setBounds({"0"},{"1"},{4},spacing);
    check(g.getNbin(false)[0]==4 && g.getNumberOfPoints()==5,"GridCoordinatesObject: spacing and bins that agree");
    // the point is converted to indices with the vector overload
    std::vector<unsigned> ind(1);
    g.getIndices(std::vector<double>(1,0.6),ind);
    check(ind[0]==2,"GridCoordinatesObject: getIndices of a point");
    GridCoordinatesObject h;
    h.setup("flat",{false},0,0.0);
    std::vector<double> wrong= {0.3};
    expectError("GridCoordinatesObject: spacing and bins that do not agree","mismatch between input spacing and input number of bins",[&]() {
      h.setBounds({"0"},{"1"},{4},wrong);
    });
  }
  {
    // on a sphere, the index of a grid point is the point itself
    GridCoordinatesObject g;
    g.setup("fibonacci",{false,false,false},20,-2.0);
    bool ok=true;
    std::vector<double> x(3);
    for(unsigned i=0; i<g.getNumberOfPoints(); i++) {
      g.getGridPointCoordinates(i,x);
      ok=ok && g.getIndex(x)==i;
    }
    check(ok,"GridCoordinatesObject: getIndex on a fibonacci sphere");
  }
}

static void testAtomDistribution() {
  const std::vector<std::string> distributions=AtomDistribution::getDistributionList();
  const std::vector<std::string> decorators=AtomDistribution::getDecoratorsList();
  check(distributions.size()==AtomDistribution::getDistributionDocumentation().size(),"AtomDistribution: one documentation per distribution");
  check(decorators.size()==AtomDistribution::getDecoratorsDocumentation().size(),"AtomDistribution: one documentation per decorator");
  // every distribution is in the error message of an unknown one, every decorator in the error of an unknown decorator
  try {
    AtomDistribution::getAtomDistribution("cubic");
    check(false,"AtomDistribution: unknown distribution (no error)");
  } catch(const Exception& e) {
    const std::string msg=e.what();
    bool all=msg.find("but the input was \"cubic\"")!=std::string::npos;
    for(const auto & d : distributions) {
      all=all && msg.find("\""+d+"\"")!=std::string::npos;
    }
    check(all,"AtomDistribution: unknown distribution, the error lists the distributions");
  }
  try {
    AtomDistribution::getAtomDistribution("sc|stretch 2");
    check(false,"AtomDistribution: unknown decorator (no error)");
  } catch(const Exception& e) {
    const std::string msg=e.what();
    bool all=msg.find("but the input was \"stretch 2\"")!=std::string::npos;
    for(const auto & d : decorators) {
      all=all && msg.find("\""+d+"\"")!=std::string::npos;
    }
    check(all,"AtomDistribution: unknown decorator, the error lists the decorators");
  }
  // decorators with their default parameters, around a replica: the number of atoms is that of the replicas
  for(const std::string decorator : {"scale","wiggle","box 3 3 3","fix","fix 2"}) {
    auto d=AtomDistribution::getAtomDistribution("sc|reply 2 1 1|"+decorator);
    unsigned natoms=10;
    check(d->overrideNat(natoms) && natoms==20,"AtomDistribution: overrideNat through \""+decorator+"\"");
  }
  {
    // scale: default factor 2
    Random r1,r2;
    auto base=AtomDistribution::getAtomDistribution("sc");
    auto scaled=AtomDistribution::getAtomDistribution("sc|scale");
    std::vector<Vector> p1(8),p2(8);
    std::vector<double> b1(9),b2(9);
    base->frame(p1,b1,0,r1);
    scaled->frame(p2,b2,0,r2);
    bool ok=true;
    for(unsigned i=0; i<p1.size(); i++) {
      ok=ok && modulo(2.0*p1[i]-p2[i])<1e-12;
    }
    check(ok && std::fabs(2.0*b1[0]-b2[0])<1e-12,"AtomDistribution: scale with the default factor");
  }
  {
    // wiggle: default radius 0.1
    Random r1,r2;
    auto base=AtomDistribution::getAtomDistribution("sc");
    auto wiggled=AtomDistribution::getAtomDistribution("sc|wiggle");
    std::vector<Vector> p1(8),p2(8);
    std::vector<double> b1(9),b2(9);
    base->frame(p1,b1,0,r1);
    wiggled->frame(p2,b2,0,r2);
    bool ok=true;
    for(unsigned i=0; i<p1.size(); i++) {
      ok=ok && modulo(p1[i]-p2[i])<=0.1+1e-12;
    }
    check(ok,"AtomDistribution: wiggle with the default radius");
  }
  {
    // fix with a stride: a new frame every 3 steps
    Random rng;
    auto d=AtomDistribution::getAtomDistribution("cube|fix 3");
    std::vector<Vector> p(5);
    std::vector<double> b(9);
    std::vector<std::vector<Vector>> frames;
    for(unsigned step=0; step<7; step++) {
      d->frame(p,b,step,rng);
      frames.push_back(p);
    }
    auto same=[&](unsigned i,unsigned j) {
      for(unsigned k=0; k<p.size(); k++) {
        if(modulo(frames[i][k]-frames[j][k])!=0.0) {
          return false;
        }
      }
      return true;
    };
    const bool ok=same(0,1) && same(1,2) && !same(2,3) && same(3,4) && same(4,5) && !same(5,6);
    check(ok,"AtomDistribution: fix with a stride");
  }
  {
    // inscribed fcc and bcc with an odd number of points along the side of the cube
    for(const std::string kind : {"ifcc","ibcc"}) {
      Random rng;
      auto d=AtomDistribution::getAtomDistribution(kind);
      std::vector<Vector> p(5);
      std::vector<double> b(9);
      d->frame(p,b,0,rng);
      bool ok=true;
      for(unsigned i=0; i<p.size(); i++) {
        for(unsigned k=0; k<3; k++) {
          ok=ok && p[i][k]>=0.0 && p[i][k]<b[4*k];
        }
        for(unsigned j=0; j<i; j++) {
          ok=ok && modulo(p[i]-p[j])>1e-6;
        }
      }
      check(ok,"AtomDistribution: "+kind+" with 5 atoms: distinct atoms in the box");
    }
  }
}

// a basis whose vectors are pairwise reduced, but not reduced in three dimensions:
// reduceSlow replaces the longest vector with a-b-c
static void testLatticeReduction() {
  const Tensor t(1.0,0.0,0.0, 0.49,0.87,0.0, 0.49,-0.35,0.8);
  Tensor slow(t),fast(t);
  LatticeReduction::reduceSlow(slow);
  LatticeReduction::reduceFast(fast);
  check(LatticeReduction::isReduced(slow),"LatticeReduction: reduceSlow gives a reduced basis");
  std::vector<double> ms,mf;
  for(unsigned i=0; i<3; i++) {
    ms.push_back(modulo2(slow.getRow(i)));
    mf.push_back(modulo2(fast.getRow(i)));
  }
  std::sort(ms.begin(),ms.end());
  std::sort(mf.begin(),mf.end());
  bool same=true;
  for(unsigned i=0; i<3; i++) {
    same=same && std::fabs(ms[i]-mf[i])<1e-12;
  }
  check(same,"LatticeReduction: reduceSlow and reduceFast give vectors of the same lengths");
  check(std::fabs(std::fabs(slow.determinant())-std::fabs(t.determinant()))<1e-12,"LatticeReduction: reduceSlow keeps the volume");
  check(ms[0]+ms[1]+ms[2]<modulo2(t.getRow(0))+modulo2(t.getRow(1))+modulo2(t.getRow(2))-0.05,"LatticeReduction: reduceSlow shortened the basis");
  // a basis where the three-vector combination is not shorter
  Tensor u(1.0,0.0,0.0, -0.5,0.866,0.0, 0.3,0.3,1.0);
  const double before=modulo2(u.getRow(2));
  LatticeReduction::reduceSlow(u);
  check(std::fabs(modulo2(u.getRow(2))-before)<1e-12 && LatticeReduction::isReduced(u),"LatticeReduction: reduceSlow keeps a reduced basis");
}

static void testSwitchingFunction() {
  std::string err;
  {
    SwitchingFunctionAccelerable acc;
    check(acc.description().find("not initialized!")!=std::string::npos,"SwitchingFunctionAccelerable: description before set()");
    acc.set("CUSTOM FUNC=1-x R_0=1",err);
    check(err.find("not compatible with acceleration")!=std::string::npos,"SwitchingFunctionAccelerable: CUSTOM is an error");
    err.clear();
    acc.set("STEP R_0=1",err);
    check(err.find("cannot understand switching function type 'STEP'")!=std::string::npos,"SwitchingFunctionAccelerable: unknown type");
    err.clear();
    acc.set("RATIONAL R_0=1 WIDTH=2",err);
    check(err.find("rogue keywords in switching function input : WIDTH=2")!=std::string::npos,"SwitchingFunctionAccelerable: rogue keyword");
    err.clear();
    acc.set("RATIONAL R_0=0.5 D_0=0.1",err);
    check(err.empty() && acc.get_data().d0==0.1 && acc.get_d0()==0.1,"SwitchingFunctionAccelerable: get_data");
  }
  {
    SwitchingFunction sf;
    err.clear();
    sf.set("RATIONAL R_0=1 WIDTH=2",err);
    check(err.find("rogue keywords in switching function input : WIDTH=2")!=std::string::npos,"SwitchingFunction: rogue keyword");
    err.clear();
    sf.set("RATIONAL R_0=0.5 D_0=0.1",err);
    check(err.empty() && sf.get_d0()==0.1 && sf.get_data().d0==0.1,"SwitchingFunction: get_d0 and get_data");
    double df1,df2;
    const double v1=sf.calculate(0.4,df1);
    const SwitchingFunction& same=sf;
    sf=same;
    const double v2=sf.calculate(0.4,df2);
    check(v1==v2 && df1==df2,"SwitchingFunction: self assignment");
  }
}

// a grid that counts the values read
class CountingGrid : public Grid {
public:
  mutable unsigned reads=0;
  using Grid::Grid;
  double getValue(index_t index) const override {
    reads++;
    return Grid::getValue(index);
  }
};

// the largest minimum of the bias along the paths between two points of a one dimensional grid
// (METAD CALC_TRANSITION_BIAS), against the minima over the ranges of grid points
static void testGridPathMinimum() {
  const std::vector<double> values= {5.0,4.0,3.0,1.0,0.5,0.5,1.0,3.0,4.0,2.0};
  for(int periodic=0; periodic<2; periodic++) {
    const std::string p=(periodic ? ", periodic" : "");
    // 10 points from 0 to 9 (non periodic, maximum 9) or from 0 to 10 (periodic)
    CountingGrid g("bias",{"x"},{"0"},{periodic ? "10" : "9"},{periodic ? 10u : 9u},false,false,{periodic==1},{"0"},{periodic ? "10" : "0"});
    check(g.getSize()==values.size(),"Grid path minimum: grid size"+p);
    for(unsigned i=0; i<values.size(); i++) {
      g.setValue(i,values[i]);
    }
    const std::vector<std::pair<unsigned,unsigned>> pairs= {{1,8},{8,1},{5,0},{0,5},{9,2},{4,4}};
    for(const auto & pr : pairs) {
      const unsigned lo=std::min(pr.first,pr.second),hi=std::max(pr.first,pr.second);
      double direct=values[lo];
      for(unsigned i=lo; i<=hi; i++) {
        direct=std::fmin(direct,values[i]);
      }
      double expected=direct;
      if(periodic) {
        double crossing=values[hi];
        for(unsigned i=hi; i<values.size(); i++) {
          crossing=std::fmin(crossing,values[i]);
        }
        for(unsigned i=0; i<=lo; i++) {
          crossing=std::fmin(crossing,values[i]);
        }
        expected=std::fmax(direct,crossing);
      }
      const double got=g.findMaximalPathMinimum({pr.first+0.2},{pr.second+0.2});
      check(got==expected,"Grid path minimum from "+std::to_string(pr.first)+" to "+std::to_string(pr.second)
            +p+" ("+std::to_string(got)+")");
    }
    // the search starts from the source and stops at a zero value: a source that has not
    // been visited yet is the only point read on each path
    g.setValue(9,0.0);
    g.reads=0;
    const double got=g.findMaximalPathMinimum({9.2},{1.2});
    check(got==0.0 && g.reads==(periodic ? 2u : 1u),"Grid path minimum from a zero source: one point read on each path"+p);
    // negative values with no zero before them along the paths (the example of the review of #1867)
    CountingGrid h("bias",{"x"},{"0"},{periodic ? "5" : "4"},{periodic ? 5u : 4u},false,false,{periodic==1},{"0"},{periodic ? "5" : "0"});
    const std::vector<double> signedValues= {-4.0,0.0,3.0,-2.0,4.0};
    for(unsigned i=0; i<signedValues.size(); i++) {
      h.setValue(i,signedValues[i]);
    }
    check(h.findMaximalPathMinimum({4.2},{1.2})==-2.0,"Grid path minimum with negative values from 4 to 1"+p);
  }
}

int main() {
  ofs.open("logfile");
  testUnits();
  testLeptonCall();
  testTokenizedLine();
  testGridCoordinates();
  testAtomDistribution();
  testLatticeReduction();
  testSwitchingFunction();
  testGridPathMinimum();
  return 0;
}
