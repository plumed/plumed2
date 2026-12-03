// Dense and sparse grids: values and derivatives set and added by index and by
// indices, minimum and maximum, the points stored, and the checkpoint round trip.
#include "plumed/tools/Grid.h"
#include "plumed/tools/Checkpoint.h"
#include "plumed/tools/Exception.h"
#include "plumed/core/Value.h"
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

// 2D, x in [0,2] with 4 bins (5 points), y periodic in [-pi,pi) with 6 bins
static std::unique_ptr<GridBase> makeGrid(bool sparse,bool usederiv,bool spline=false) {
  Value x("x"),y("y");
  x.setNotPeriodic();
  y.setDomain("-pi","pi");
  std::vector<Value*> args= {&x,&y};
  if(sparse) {
    return std::make_unique<SparseGrid>("f",args,std::vector<std::string> {"0","-pi"},std::vector<std::string> {"2","pi"},std::vector<unsigned> {4,6},spline,usederiv);
  }
  return std::make_unique<Grid>("f",args,std::vector<std::string> {"0","-pi"},std::vector<std::string> {"2","pi"},std::vector<unsigned> {4,6},spline,usederiv);
}

static void testStorage(bool sparse) {
  const std::string kind=sparse ? "sparse" : "dense";
  ofs<<"# "<<kind<<std::endl;
  auto g=makeGrid(sparse,false);
  check(g->getNumberOfPoints()==30,kind+": number of points");
  g->setValue(std::vector<unsigned> {1,2},2.0);
  g->addValue(std::vector<unsigned> {1,2},0.5);
  g->setValue(7,-1.0);
  g->addValue(7,-2.0);
  check(g->getValue(std::vector<unsigned> {1,2})==2.5 && g->getValue(g->getIndex(std::vector<unsigned> {1,2}))==2.5,kind+": value set and added by indices");
  check(g->getValue(7)==-3.0,kind+": value set and added by index");
  check(g->getValue(std::vector<double> {0.5+1e-9,-pi+2*pi/6*2+1e-9})==2.5,kind+": value at a point (no spline)");
  if(sparse) {
    check(g->getSize()==2,"sparse: two points stored");
    check(g->getMinValue()==-3.0 && g->getMaxValue()==2.5,"sparse: minimum and maximum");
    unsigned n=0;
    g->forEachStoredPoint([&](GridBase::index_t,double) {
      n++;
    });
    check(n==2,"sparse: forEachStoredPoint visits the stored points");
  } else {
    check(g->getSize()==30,"dense: size");
    check(g->getMinValue()==-3.0 && g->getMaxValue()==2.5,"dense: minimum and maximum");
  }

  // derivatives
  auto d=makeGrid(sparse,true);
  std::vector<double> der= {1.0,-1.0};
  d->setValueAndDerivatives(std::vector<unsigned> {2,3},1.5,der);
  d->addValueAndDerivatives(std::vector<unsigned> {2,3},0.5,der);
  const double extra[2]= {0.25,0.5};
  d->addValueAndDerivatives(d->getIndex(std::vector<unsigned> {2,3}),1.0,extra,2);
  d->setValueAndDerivatives(4,-0.5,der);
  std::vector<double> out(2);
  const double v=d->getValueAndDerivatives(std::vector<unsigned> {2,3},out);
  check(v==3.0 && out[0]==2.25 && out[1]==-1.5,kind+": value and derivatives set and added");
  std::vector<double> out2(2);
  check(d->getValueAndDerivatives(std::vector<double> {1.0+1e-9,1e-9},out2)==3.0 && out2==out,kind+": value and derivatives at a point (no spline)");

  // checkpoint
  CheckpointWriter w("test");
  d->writeCheckpoint(w);
  const std::string content=w.finalize();
  auto r=makeGrid(sparse,true);
  CheckpointReader cr(content);
  r->readCheckpoint(cr);
  std::vector<double> o3(2),o4(2);
  bool same=true;
  for(GridBase::index_t i=0; i<d->getNumberOfPoints(); i++) {
    same = same && d->getValueAndDerivatives(i,o3)==r->getValueAndDerivatives(i,o4) && o3==o4;
  }
  check(same,kind+": checkpoint round trip");
  auto nd=makeGrid(sparse,false);
  try {
    CheckpointReader cr2(content);
    nd->readCheckpoint(cr2);
    check(false,kind+": checkpoint of a grid with derivatives read into one without (no error)");
  } catch(const Exception& e) {
    check(std::string(e.what()).find("different setting for derivatives")!=std::string::npos,kind+": checkpoint of a grid with derivatives read into one without");
  }
}

int main() {
  ofs.open("logfile");
  testStorage(false);
  testStorage(true);

  // the maximum of a dense grid with negative values only
  auto g=makeGrid(false,false);
  for(GridBase::index_t i=0; i<g->getNumberOfPoints(); i++) {
    g->setValue(i,-1.0-0.1*i);
  }
  check(g->getMaxValue()==-1.0,"dense: maximum of negative values");
  check(g->getMinValue()==-1.0-0.1*29,"dense: minimum of negative values");

  // a sparse grid counts the points that are not stored as zeros
  auto s=makeGrid(true,false);
  s->setValue(3,-2.0);
  check(s->getMaxValue()==0.0 && s->getMinValue()==-2.0,"sparse: the points not stored are zero");
  // ... but only if there is at least one: here all the points are stored and negative
  for(GridBase::index_t i=0; i<s->getNumberOfPoints(); i++) {
    s->setValue(i,-1.0-0.1*i);
  }
  check(s->getMaxValue()==-1.0,"sparse: maximum of negative values, all the points stored");
  check(s->getMinValue()==-1.0-0.1*29,"sparse: minimum of negative values, all the points stored");

  return 0;
}
