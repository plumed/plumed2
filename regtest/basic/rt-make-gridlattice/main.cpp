#include "plumed/tools/GridLattice.h"
#include "plumed/tools/Grid.h"
#include "plumed/tools/GridCoordinatesObject.h"
#include "testUtils.h"
#include <cmath>
#include <cstdio>
#include <iostream>
#include <limits>
#include <string>
#include <vector>

using namespace PLMD;

template <typename T>
std::string str(const T* v, std::size_t n) {
  std::string s;
  for(std::size_t i=0; i<n; ++i) {
    s+=(i>0?" ":"")+std::to_string(v[i]);
  }
  return s;
}

std::string ind(const unsigned* v, std::size_t n) {
  std::string s;
  for(std::size_t i=0; i<n; ++i) {
    s+=(i>0?" ":"")+(v[i]==std::numeric_limits<unsigned>::max() ? std::string("out") : std::to_string(v[i]));
  }
  return s;
}

std::string num(double x) {
  char buf[64];
  std::snprintf(buf,sizeof(buf),"%.17g",x);
  return buf;
}

// fewer digits, for results that depend on the order of the floating point operations (FMA, libm)
std::string approx(double x) {
  if(std::fabs(x)<1e-10) {
    x=0.0;
  }
  char buf[64];
  std::snprintf(buf,sizeof(buf),"%.10f",x);
  return buf;
}

int main() {
  tee out("output");
  // x: non-periodic, from -1 to 1 with 4 bins (5 points); y: periodic, from -pi to pi with 6 bins (6 points)
  GridLattice g({false,true});
  g.setFromBounds({"-1","-pi"},{"1","pi"},{4,6});
  g.setArgNames({"x","y"});
  out << "points along " << str(g.getNumberOfPointsAlong().data(),2) << " total " << g.getNumberOfPoints() << "\n";
  out << "min " << g.getMin()[0] << " " << g.getMin()[1] << " max " << g.getMax()[0] << " " << g.getMax()[1] << "\n";

  // indices of points (periodic: brought back into the grid; non-periodic: "out" outside)
  const std::vector<std::vector<double>> points={{0.1,0.1},{-1.0,-3.14159265358979},{1.0,3.14159265358979},{1.2,3.2},
    {-1.5,-4.0},{0.9,10.0},{0.0,-10.0}
  };
  for(const auto& p : points) {
    unsigned idx[2];
    g.getIndices(p.data(),idx,2);
    out << "point " << p[0] << " " << p[1] << ": indices " << ind(idx,2) << " isInside " << g.isInside(p.data())
        << " inRange " << g.inRange(p.data()) << "\n";
  }
  // coordinates of the points
  for(GridLattice::index_t i=0; i<g.getNumberOfPoints(); i+=7) {
    std::vector<double> x(2);
    g.getPoint(i,x);
    out << "point " << i << " indices " << str(g.getIndices(i).data(),2) << " at " << num(x[0]) << " " << num(x[1]) << "\n";
  }
  // neighbours (size_t and unsigned outputs, signed centre also outside the grid)
  const std::vector<std::vector<long long>> centers={{2,3},{0,0},{4,5},{-2,1},{6,-7},{-5,0}};
  const unsigned neigh[2]= {1,1};
  for(const auto& c : centers) {
    std::vector<GridLattice::index_t> n1(g.getMaxNeighbors(neigh));
    std::vector<unsigned> n2(g.getMaxNeighbors(neigh));
    const std::size_t k1=g.getNeighbors(c.data(),neigh,n1.data());
    const std::size_t k2=g.getNeighbors(c.data(),neigh,n2.data());
    out << "neighbours of " << c[0] << " " << c[1] << ": " << (k1>0 ? str(n1.data(),k1) : std::string("none")) << (k1==k2 && std::equal(n1.begin(),n1.begin()+k1,n2.begin()) ? "" : " MISMATCH") << "\n";
  }
  // a neighbourhood larger than the periodic direction: each point once
  const unsigned bigneigh[2]= {0,5};
  const long long c0[2]= {1,2};
  std::vector<unsigned> nb(g.getMaxNeighbors(bigneigh));
  out << "large neighbourhood: " << str(nb.data(),g.getNeighbors(c0,bigneigh,nb.data())) << "\n";
  // neighbours of a point outside the grid
  const std::vector<GridLattice::index_t> outside=g.getNeighbors(std::vector<double>({-1.3,0.0}),std::vector<unsigned>({1,0}));
  out << "neighbours of (-1.3,0): " << str(outside.data(),outside.size()) << "\n";
  // spline neighbours at the end of the non-periodic direction and across the periodic boundary
  const unsigned s1[2]= {4,5};
  GridLattice::index_t sn[4];
  const unsigned ns=g.getSplineNeighbors(s1,2,sn,4);
  out << "spline neighbours of 4 5: " << str(sn,ns) << "\n";
  try {
    const unsigned bad[2]= {5,0};
    g.getIndex(bad,2);
  } catch(const PLMD::Exception& e) {
    out << "getIndex outside: error\n";
  }

  // GridBase and GridCoordinatesObject give the same geometry (same lattice code)
  Grid grid("f",{"x","y"},{"-1","-pi"},{"1","pi"},{4,6},false,false,{false,true},{"0.","-pi"},{"0.","pi"});
  GridCoordinatesObject gco;
  gco.setup("flat",{false,true},0,0.0);
  std::vector<double> spacing;
  gco.setBounds({"-1","-pi"},{"1","pi"},{4,6},spacing);
  bool same=(grid.getNumberOfPoints()==gco.getNumberOfPoints());
  for(std::size_t i=0; i<gco.getNumberOfPoints(); ++i) {
    std::vector<double> a(2), b(2);
    grid.getPoint(i,a);
    gco.getGridPointCoordinates(i,b);
    same=same && a==b;
    std::size_t nn;
    std::vector<std::size_t> gn;
    gco.getNeighbors(b,{1,2},nn,gn);
    const std::vector<GridLattice::index_t> bn=grid.getNeighbors(a,{1,2});
    same=same && nn==bn.size() && std::equal(bn.begin(),bn.end(),gn.begin());
  }
  out << "GridBase and GridCoordinatesObject: " << (same ? "same" : "DIFFERENT") << "\n";

  // spline interpolation of f=cos(y)+x^2 (y periodic), from its values and derivatives at the points
  auto f=[&](GridLattice::index_t index,double* d) {
    std::vector<double> p(2);
    g.getPoint(index,p);
    d[0]=2*p[0];
    d[1]=-std::sin(p[1]);
    return std::cos(p[1])+p[0]*p[0];
  };
  for(const auto& p : std::vector<std::vector<double>>({{0.1,0.3},{-0.77,2.9},{0.99,-3.1},{0.3,3.14159265358979},{0.3,-3.14159265358979},{0.3,6.0}})) {
    double d[2];
    const double v=g.splineInterpolation(p.data(),d,f);
    out << "spline at " << p[0] << " " << p[1] << ": " << approx(v) << " der " << approx(d[0]) << " " << approx(d[1])
        << " exact " << approx(std::cos(p[1])+p[0]*p[0]) << "\n";
  }
  // GridBase gives the same spline from its own values and derivatives
  Grid sgrid("f",{"x","y"},{"-1","-pi"},{"1","pi"},{4,6},true,true,{false,true},{"0.","-pi"},{"0.","pi"});
  for(GridLattice::index_t i=0; i<sgrid.getNumberOfPoints(); ++i) {
    std::vector<double> d(2);
    const double v=f(i,d.data());
    sgrid.setValueAndDerivatives(i,v,d);
  }
  bool samespline=true;
  for(const auto& p : std::vector<std::vector<double>>({{0.1,0.3},{-0.77,2.9},{0.99,-3.1}})) {
    std::vector<double> d1(2), d2(2);
    const double v1=sgrid.getValueAndDerivatives(p,d1);
    const double v2=g.splineInterpolation(p.data(),d2.data(),f);
    samespline=samespline && v1==v2 && d1==d2;
  }
  out << "GridBase spline: " << (samespline ? "same" : "DIFFERENT") << "\n";
  try {
    const double outside[2]= {1.6,0.0};
    double d[2];
    g.splineInterpolation(outside,d,f);
  } catch(const PLMD::Exception& e) {
    out << "spline outside: error\n";
  }

  // overloads with vectors of indices (GridBase interface)
  out << "neighbours of indices 2 3: " << str(g.getNeighbors(std::vector<unsigned>({2,3}),std::vector<unsigned>({1,1})).data(),9) << "\n";
  const std::vector<GridLattice::index_t> nearest=g.getNearestNeighbors(std::vector<unsigned>({0,0}));
  out << "nearest neighbours of indices 0 0: " << str(nearest.data(),nearest.size()) << "\n";
  try {
    g.getNeighbors(std::vector<double>({std::numeric_limits<double>::quiet_NaN(),0.0}),std::vector<unsigned>({1,1}));
  } catch(const PLMD::Exception& e) {
    out << "neighbours of nan: error\n";
  }
  // a copy has its own accelerator and the same geometry
  const GridLattice copy(g);
  bool samecopy=copy.onSameLattice(g) && copy.getNumberOfPoints()==g.getNumberOfPoints();
  for(GridLattice::index_t i=0; i<g.getNumberOfPoints(); ++i) {
    samecopy=samecopy && copy.getPoint(i)==g.getPoint(i);
  }
  out << "copy: " << (samecopy ? "same" : "DIFFERENT") << "\n";
  // not on the same lattice: other dimension, or other number of points along a periodic direction
  GridLattice g1({false});
  g1.setFromBounds({"-1"},{"1"},{4});
  GridLattice g7({false,true});
  g7.setFromBounds({"-1","-pi"},{"1","pi"},{4,7});
  out << "same lattice: other dimension " << g.onSameLattice(g1) << ", other periodic bins " << g.onSameLattice(g7) << "\n";
  // from 1 to 16 dimensions (one accelerator for each), and no more
  for(unsigned dim=1; dim<=17; ++dim) {
    try {
      GridLattice gd(std::vector<bool>(dim,true));
      gd.setFromBounds(std::vector<std::string>(dim,"0"),std::vector<std::string>(dim,"1"),std::vector<unsigned>(dim,2));
      const std::vector<unsigned> last(dim,1);
      out << "dimension " << dim << ": " << gd.getNumberOfPoints() << " points, last at " << num(gd.getPoint(last)[dim-1])
          << ", index " << gd.getIndex(last.data(),dim) << "\n";
    } catch(const PLMD::Exception& e) {
      out << "dimension " << dim << ": error\n";
    }
  }
  return 0;
}
