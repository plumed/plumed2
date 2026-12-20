// Unit test of two VES tools: GridLinearInterpolation (also on periodic grids) and FermiSwitchingFunction.
// Every check prints one line to "logfile", which is compared with logfile.reference.
#include "plumed/ves/GridLinearInterpolation.h"
#include "plumed/ves/FermiSwitchingFunction.h"
#include "plumed/tools/Grid.h"
#include "plumed/tools/Keywords.h"
#include "plumed/tools/Exception.h"
#include <cmath>
#include <fstream>
#include <functional>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

using namespace PLMD;
using namespace PLMD::ves;

static std::ofstream ofs;

static void check(bool ok,const std::string& what) {
  ofs<<(ok?"OK   ":"FAIL ")<<what<<std::endl;
}

static bool close(double a,double b) {
  return std::abs(a-b)<=1e-12*(1.0+std::abs(b));
}

static void checkValue(const std::string& what,double got,double ref) {
  if(close(got,ref)) {
    check(true,what);
  } else {
    std::ostringstream os;
    os.precision(17);
    os<<what<<" (got "<<got<<", expected "<<ref<<")";
    check(false,os.str());
  }
}

static void checkData(const std::string& what,const std::vector<double>& got,const std::vector<double>& ref) {
  bool ok=got.size()==ref.size();
  for(unsigned i=0; ok && i<got.size(); i++) {
    ok=close(got[i],ref[i]);
  }
  if(ok) {
    check(true,what);
  } else {
    std::ostringstream os;
    os<<what<<" (got";
    for(const auto g: got) {
      os<<" "<<g;
    }
    os<<", expected";
    for(const auto r: ref) {
      os<<" "<<r;
    }
    os<<")";
    check(false,os.str());
  }
}

// f must throw a PLMD::Exception whose message contains key
static void expectError(const std::string& what,const std::string& key,const std::function<void()>& f) {
  try {
    f();
  } catch(const Exception& e) {
    const std::string msg=e.what();
    if(msg.find(key)!=std::string::npos) {
      check(true,what+" -> \""+key+"\"");
    } else {
      check(false,what+" (wrong message: "+msg+")");
    }
    return;
  }
  check(false,what+" (no error)");
}

// A multilinear function (linear in each variable) and its gradient,
// which multilinear interpolation must reproduce exactly.
static double func(const std::vector<double>& x) {
  double f=1.0+2.0*x[0];
  if(x.size()>1) {
    f+=3.0*x[1]+0.5*x[0]*x[1];
  }
  if(x.size()>2) {
    f+=-x[2]+0.25*x[0]*x[1]*x[2];
  }
  return f;
}

static std::vector<double> grad(const std::vector<double>& x) {
  std::vector<double> d(x.size());
  d[0]=2.0;
  if(x.size()>1) {
    d[0]+=0.5*x[1];
    d[1]=3.0+0.5*x[0];
  }
  if(x.size()>2) {
    d[0]+=0.25*x[1]*x[2];
    d[1]+=0.25*x[0]*x[2];
    d[2]=-1.0+0.25*x[0]*x[1];
  }
  return d;
}

static std::unique_ptr<Grid> makeGrid(unsigned dim,bool usederiv) {
  const std::vector<std::string> names= {"x","y","z"};
  const std::vector<std::string> gmin= {"0","-1","0"};
  const std::vector<std::string> gmax= {"2","2","1"};
  const std::vector<unsigned> nbin= {4,3,2};
  auto grid=std::make_unique<Grid>("f",
                                   std::vector<std::string>(names.begin(),names.begin()+dim),
                                   std::vector<std::string>(gmin.begin(),gmin.begin()+dim),
                                   std::vector<std::string>(gmax.begin(),gmax.begin()+dim),
                                   std::vector<unsigned>(nbin.begin(),nbin.begin()+dim),
                                   false,usederiv,
                                   std::vector<bool>(dim,false),
                                   std::vector<std::string>(gmin.begin(),gmin.begin()+dim),
                                   std::vector<std::string>(gmax.begin(),gmax.begin()+dim));
  for(GridBase::index_t i=0; i<grid->getSize(); i++) {
    const std::vector<double> x=grid->getPoint(i);
    if(usederiv) {
      std::vector<double> d=grad(x);
      grid->setValueAndDerivatives(i,func(x),d);
    } else {
      grid->setValue(i,func(x));
    }
  }
  return grid;
}

static std::string str(const std::vector<double>& x) {
  std::ostringstream os;
  for(unsigned i=0; i<x.size(); i++) {
    os<<(i>0?",":"")<<x[i];
  }
  return os.str();
}

static void testInterpolation() {
  ofs<<"# GridLinearInterpolation"<<std::endl;
  // inside a cell, on a grid point, and on the upper boundary
  const std::vector<std::vector<double>> args= {{0.3,0.1,0.2},{1.0,0.0,0.5},{2.0,2.0,1.0},{1.7,-0.6,0.9}};
  for(unsigned dim=1; dim<=3; dim++) {
    auto grid=makeGrid(dim,false);
    auto dgrid=makeGrid(dim,true);
    for(const auto& a: args) {
      const std::vector<double> x(a.begin(),a.begin()+dim);
      const std::string where=std::to_string(dim)+"D at ("+str(x)+")";
      checkValue("value "+where,GridLinearInterpolation::getGridValueWithLinearInterpolation(grid.get(),x),func(x));
      std::vector<double> der;
      checkValue("value with derivatives "+where,GridLinearInterpolation::getGridValueAndDerivativesWithLinearInterpolation(dgrid.get(),x,der),func(x));
      checkData("derivatives "+where,der,grad(x));
    }
  }

  // the adjacent grid points of (0.3,0.1): x bins of 0.5 from 0, y bins of 1 from -1
  auto grid=makeGrid(2,false);
  const auto idx=GridLinearInterpolation::getAdjacentIndices(grid.get(), {0.3,0.1});
  check(idx==std::vector<std::vector<unsigned>>({{0,1},{1,2}}),"getAdjacentIndices");
  const auto pts=GridLinearInterpolation::getAdjacentPoints(grid.get(), {0.3,0.1});
  check(pts==std::vector<std::vector<unsigned>>({{0,1},{1,1},{0,2},{1,2}}),"getAdjacentPoints (column-major)");

  auto grid1=makeGrid(1,false);
  auto grid3=makeGrid(3,false);
  std::vector<double> der;
  // the private 1D/2D/ND functions check the number of arguments
  expectError("1D grid with two arguments","input value is of the wrong size",[&]() {
    GridLinearInterpolation::getGridValueWithLinearInterpolation(grid1.get(), {0.1,0.1});
  });
  expectError("2D grid with one argument","input value is of the wrong size",[&]() {
    GridLinearInterpolation::getGridValueWithLinearInterpolation(grid.get(), {0.1});
  });
  expectError("3D grid with two arguments","do not match",[&]() {
    GridLinearInterpolation::getGridValueWithLinearInterpolation(grid3.get(), {0.1,0.1});
  });
  expectError("derivatives, 1D grid with two arguments","input value is of the wrong size",[&]() {
    GridLinearInterpolation::getGridValueAndDerivativesWithLinearInterpolation(grid1.get(), {0.1,0.1},der);
  });
  expectError("derivatives, 3D grid with one argument","do not match",[&]() {
    GridLinearInterpolation::getGridValueAndDerivativesWithLinearInterpolation(grid3.get(), {0.1},der);
  });
}

// periodic grids on [-1,1): two points (-1 and 0) in 1D, 2x4 points in 2D
static double fper(const std::vector<double>& x) {
  double f=1.0+x[0]*x[0];
  if(x.size()>1) {
    f+=0.5*x[1];
  }
  return f;
}

static std::unique_ptr<Grid> makePeriodicGrid(unsigned dim) {
  const std::vector<unsigned> nbin= {2,4};
  auto grid=std::make_unique<Grid>("f",std::vector<std::string>(dim,"x"),std::vector<std::string>(dim,"-1"),
                                   std::vector<std::string>(dim,"1"),std::vector<unsigned>(nbin.begin(),nbin.begin()+dim),
                                   false,false,std::vector<bool>(dim,true),
                                   std::vector<std::string>(dim,"-1"),std::vector<std::string>(dim,"1"));
  for(GridBase::index_t i=0; i<grid->getSize(); i++) {
    grid->setValue(i,fper(grid->getPoint(i)));
  }
  return grid;
}

static void testPeriodic() {
  ofs<<"# GridLinearInterpolation on periodic grids"<<std::endl;
  const double below=std::nextafter(1.0,0.0); // rounds to 1, the same point as -1
  auto g1=makePeriodicGrid(1);
  // between the last point (0) and the maximum the value goes to that of the first point (-1)
  checkValue("1D, between the last point and the maximum",
             GridLinearInterpolation::getGridValueWithLinearInterpolation(g1.get(), {0.5}),0.5*(fper({0.0})+fper({-1.0})));
  checkValue("1D, just below the maximum",
             GridLinearInterpolation::getGridValueWithLinearInterpolation(g1.get(), {below}),fper({-1.0}));
  auto g2=makePeriodicGrid(2);
  // points of the second argument: -1,-0.5,0,0.5
  checkValue("2D, between the last points and the maxima",
             GridLinearInterpolation::getGridValueWithLinearInterpolation(g2.get(), {0.5,0.75}),
             0.25*(fper({0.0,0.5})+fper({-1.0,0.5})+fper({0.0,-1.0})+fper({-1.0,-1.0})));
  checkValue("2D, just below both maxima",
             GridLinearInterpolation::getGridValueWithLinearInterpolation(g2.get(), {below,below}),fper({-1.0,-1.0}));
  checkValue("2D, just below the first maximum",
             GridLinearInterpolation::getGridValueWithLinearInterpolation(g2.get(), {below,0.25}),0.5*(fper({-1.0,0.0})+fper({-1.0,0.5})));
}

static void testFermi() {
  ofs<<"# FermiSwitchingFunction"<<std::endl;
  Keywords keys;
  FermiSwitchingFunction::registerKeywords(keys);
  check(keys.exists("R_0") && keys.exists("FERMI_LAMBDA") && keys.exists("FERMI_EXP_MAX"),"registerKeywords");

  FermiSwitchingFunction sf;
  std::string errors;
  sf.set("FERMI R_0=1.5 FERMI_LAMBDA=2.0 FERMI_EXP_MAX=50",errors);
  check(errors.empty(),"set from a string");
  checkValue("get_r0",sf.get_r0(),1.5);
  check(sf.description()=="1.5.  Using fermi switching function with parameter lambda=2","description: "+sf.description());
  double df=0.0;
  checkValue("value at R_0",sf.calculate(1.5,df),0.5);
  checkValue("derivative at R_0",df,-0.5);
  const double e=std::exp(2.0*(2.0-1.5));
  checkValue("value at 2.0",sf.calculate(2.0,df),1.0/(1.0+e));
  checkValue("derivative at 2.0",df,-2.0*e/((1.0+e)*(1.0+e)));
  checkValue("value with the exponent capped at FERMI_EXP_MAX",sf.calculate(100.0,df),1.0/(1.0+std::exp(50.0)));
  FermiSwitchingFunction copy(sf);
  checkValue("copy constructor",copy.calculate(2.0,df),1.0/(1.0+e));

  FermiSwitchingFunction sd;
  sd.set(1.0,4.0);
  checkValue("set from values, default FERMI_EXP_MAX=100",sd.calculate(1000.0,df),1.0/(1.0+std::exp(100.0)));
  sd.set(1.0,4.0,10.0);
  checkValue("set from values with FERMI_EXP_MAX",sd.calculate(1000.0,df),1.0/(1.0+std::exp(10.0)));

  const std::vector<std::pair<std::string,std::string>> bad= {
    {"","missing all input"},
    {"GAUSS R_0=1 FERMI_LAMBDA=1","only FERMI is supported"},
    {"FERMI FERMI_LAMBDA=1","R_0 is required"},
    {"FERMI R_0=1","FERMI_LAMBDA is required"},
    {"FERMI R_0=1 FERMI_LAMBDA=1 FOO=2","rogue keywords in switching function input : FOO=2"}
  };
  for(const auto& b: bad) {
    FermiSwitchingFunction s;
    std::string msg;
    s.set(b.first,msg);
    check(msg.find(b.second)!=std::string::npos,"set(\""+b.first+"\") -> \""+b.second+"\"");
    if(!b.first.empty()) {
      expectError("calculate after a failed set(\""+b.first+"\")","unset FermiSwitchingFunction",[&]() {
        s.calculate(1.0,df);
      });
    }
  }
  FermiSwitchingFunction unset;
  expectError("calculate on an unset function","unset FermiSwitchingFunction",[&]() {
    unset.calculate(1.0,df);
  });
}

int main() {
  ofs.open("logfile");
  testInterpolation();
  testPeriodic();
  testFermi();
  return 0;
}
