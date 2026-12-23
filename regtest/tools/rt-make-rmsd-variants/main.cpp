// RMSD: every calc_* method with OPTIMAL and OPTIMAL-FAST, with the same and with different
// alignment and displacement weights. OPTIMAL-FAST must give the same results as OPTIMAL,
// the derivatives are checked against finite differences, and the errors are checked.
#include "plumed/tools/RMSD.h"
#include "plumed/tools/Exception.h"
#include "plumed/tools/Matrix.h"
#include "plumed/tools/Tensor.h"
#include "plumed/tools/Vector.h"
#include <array>
#include <cmath>
#include <fstream>
#include <functional>
#include <sstream>
#include <string>
#include <vector>

using namespace PLMD;

static std::ofstream ofs;

static void check(bool ok,const std::string& what) {
  ofs<<(ok?"OK   ":"FAIL ")<<what<<std::endl;
}

static void checkSmall(const std::string& what,double diff,double tol) {
  if(std::isfinite(diff) && diff<=tol) {
    check(true,what);
  } else {
    std::ostringstream os;
    os.precision(6);
    os<<what<<" (difference "<<diff<<", tolerance "<<tol<<")";
    check(false,os.str());
  }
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

// the largest of two errors; a NaN error stays NaN (std::fmax would drop it)
static double worst(double a,double b) {
  return (std::isnan(a) || std::isnan(b)) ? std::nan("") : std::fmax(a,b);
}

static double diff(const std::vector<Vector>& a,const std::vector<Vector>& b) {
  if(a.size()!=b.size()) {
    return 1e300;
  }
  double d=0.0;
  for(unsigned i=0; i<a.size(); i++) {
    d=worst(d,modulo(a[i]-b[i]));
  }
  return d;
}

static double diff(const Tensor& a,const Tensor& b) {
  double d=0.0;
  for(unsigned i=0; i<3; i++)
    for(unsigned j=0; j<3; j++) {
      d=worst(d,std::fabs(a(i,j)-b(i,j)));
    }
  return d;
}

static double diff(const Matrix<std::vector<Vector> >& a,const Matrix<std::vector<Vector> >& b) {
  double d=0.0;
  for(unsigned i=0; i<3; i++)
    for(unsigned j=0; j<3; j++) {
      d=worst(d,diff(a(i,j),b(i,j)));
    }
  return d;
}

static double diff(const std::array<std::array<Tensor,3>,3>& a,const std::array<std::array<Tensor,3>,3>& b) {
  double d=0.0;
  for(unsigned i=0; i<3; i++)
    for(unsigned j=0; j<3; j++) {
      d=worst(d,diff(a[i][j],b[i][j]));
    }
  return d;
}

// deterministic structures, not centered
static std::vector<Vector> structure(unsigned n,double phase) {
  std::vector<Vector> p(n);
  for(unsigned i=0; i<n; i++) {
    p[i]=Vector(1.0+std::sin(1.3*i+phase),0.5*std::cos(2.1*i+phase)-0.2,0.3*i+0.4*std::sin(0.7*i*i+phase));
  }
  return p;
}

// every quantity returned by the calc_* methods
struct Results {
  double calculate=0.0;
  std::vector<Vector> der;
  double ddistdref=0.0;
  std::vector<Vector> ddistdref_dpos,ddistdref_dref;
  double rotdpos=0.0;
  std::vector<Vector> rotdpos_dpos,rotdpos_dref;
  Tensor rotdpos_rot;
  Matrix<std::vector<Vector> > rotdpos_drotdpos;
  double rotdref=0.0;
  std::vector<Vector> rotdref_dpos,rotdref_dref;
  Tensor rotdref_rot;
  Matrix<std::vector<Vector> > rotdref_drotdpos,rotdref_drotdref;
  double rr01=0.0;
  Tensor rr01_rot;
  Vector rr01_center;
  std::array<std::array<Tensor,3>,3> rr01_drot;
  double rot=0.0;
  std::vector<Vector> rot_dpos;
  Tensor rot_rot;
  double close=0.0;
  std::vector<Vector> close_dpos;
  double pca=0.0;
  std::vector<Vector> pca_dpos,pca_aligned,pca_cpos,pca_cref;
  Tensor pca_rot;
  Matrix<std::vector<Vector> > pca_drotdpos;
  double fit=0.0;
  Tensor fit_rot;
  Matrix<std::vector<Vector> > fit_drotdpos;
  std::vector<Vector> fit_cpos;
  Vector fit_center;
  double fitDerivativeError=0.0;
};

static Results compute(RMSD& r,const std::vector<Vector>& pos,bool squared) {
  Results o;
  o.der.resize(pos.size());
  o.calculate=r.calculate(pos,o.der,squared);
  o.ddistdref=r.calc_DDistDRef(pos,o.ddistdref_dpos,o.ddistdref_dref,squared);
  o.rotdpos=r.calc_DDistDRef_Rot_DRotDPos(pos,o.rotdpos_dpos,o.rotdpos_dref,o.rotdpos_rot,o.rotdpos_drotdpos,squared);
  o.rotdref=r.calc_DDistDRef_Rot_DRotDPos_DRotDRef(pos,o.rotdref_dpos,o.rotdref_dref,o.rotdref_rot,o.rotdref_drotdpos,o.rotdref_drotdref,squared);
  o.rr01=r.calc_Rot_DRotDRr01(pos,o.rr01_rot,o.rr01_drot,squared,&o.rr01_center);
  o.rot_dpos.resize(pos.size());
  o.rot=r.calc_Rot(pos,o.rot_dpos,o.rot_rot,squared);
  // the close structure is the reference itself (rotation from the reference to the close structure: identity),
  // and the rotation from the close structure to the positions is the optimal one: the same distance as calculate()
  o.close_dpos.resize(pos.size());
  o.close=r.calculateWithCloseStructure(pos,o.close_dpos,o.rr01_rot,Tensor::identity(),o.rr01_drot,squared);
  o.pca_dpos.resize(pos.size());
  o.pca=r.calc_PCAelements(pos,o.pca_dpos,o.pca_rot,o.pca_drotdpos,o.pca_aligned,o.pca_cpos,o.pca_cref,squared);
  o.fit=r.calc_FitElements(pos,o.fit_rot,o.fit_drotdpos,o.fit_cpos,o.fit_center,squared);
  const auto correlationDerivatives=r.getCorrelationDerivatives();
  for(unsigned a=0; a<3; ++a) {
    for(unsigned b=0; b<3; ++b) {
      // calc_FitElements differentiates the transposed rotation.
      for(std::size_t i=0; i<pos.size(); ++i) {
        const Vector expected=matmul(o.rr01_drot[b][a],correlationDerivatives[i]);
        o.fitDerivativeError=worst(o.fitDerivativeError,modulo(expected-o.fit_drotdpos(a,b)[i]));
      }
    }
  }
  return o;
}

static void compare(const std::string& what,const Results& a,const Results& b,double tol) {
  checkSmall(what+": calculate",std::fabs(a.calculate-b.calculate),tol);
  checkSmall(what+": calculate derivatives",diff(a.der,b.der),tol);
  checkSmall(what+": calc_DDistDRef",std::fabs(a.ddistdref-b.ddistdref),tol);
  checkSmall(what+": calc_DDistDRef DDistDPos",diff(a.ddistdref_dpos,b.ddistdref_dpos),tol);
  checkSmall(what+": calc_DDistDRef DDistDRef",diff(a.ddistdref_dref,b.ddistdref_dref),tol);
  checkSmall(what+": calc_DDistDRef_Rot_DRotDPos",std::fabs(a.rotdpos-b.rotdpos),tol);
  checkSmall(what+": calc_DDistDRef_Rot_DRotDPos DDistDPos",diff(a.rotdpos_dpos,b.rotdpos_dpos),tol);
  checkSmall(what+": calc_DDistDRef_Rot_DRotDPos DDistDRef",diff(a.rotdpos_dref,b.rotdpos_dref),tol);
  checkSmall(what+": calc_DDistDRef_Rot_DRotDPos Rotation",diff(a.rotdpos_rot,b.rotdpos_rot),tol);
  checkSmall(what+": calc_DDistDRef_Rot_DRotDPos DRotDPos",diff(a.rotdpos_drotdpos,b.rotdpos_drotdpos),tol);
  checkSmall(what+": calc_DDistDRef_Rot_DRotDPos_DRotDRef",std::fabs(a.rotdref-b.rotdref),tol);
  checkSmall(what+": calc_DDistDRef_Rot_DRotDPos_DRotDRef DDistDPos",diff(a.rotdref_dpos,b.rotdref_dpos),tol);
  checkSmall(what+": calc_DDistDRef_Rot_DRotDPos_DRotDRef DDistDRef",diff(a.rotdref_dref,b.rotdref_dref),tol);
  checkSmall(what+": calc_DDistDRef_Rot_DRotDPos_DRotDRef Rotation",diff(a.rotdref_rot,b.rotdref_rot),tol);
  checkSmall(what+": calc_DDistDRef_Rot_DRotDPos_DRotDRef DRotDPos",diff(a.rotdref_drotdpos,b.rotdref_drotdpos),tol);
  checkSmall(what+": calc_DDistDRef_Rot_DRotDPos_DRotDRef DRotDRef",diff(a.rotdref_drotdref,b.rotdref_drotdref),tol);
  checkSmall(what+": calc_Rot_DRotDRr01",std::fabs(a.rr01-b.rr01),tol);
  checkSmall(what+": calc_Rot_DRotDRr01 Rotation",diff(a.rr01_rot,b.rr01_rot),tol);
  checkSmall(what+": calc_Rot_DRotDRr01 DRotDRr01",diff(a.rr01_drot,b.rr01_drot),tol);
  checkSmall(what+": calc_Rot",std::fabs(a.rot-b.rot),tol);
  checkSmall(what+": calc_Rot DDistDPos",diff(a.rot_dpos,b.rot_dpos),tol);
  checkSmall(what+": calc_Rot Rotation",diff(a.rot_rot,b.rot_rot),tol);
  checkSmall(what+": calculateWithCloseStructure",std::fabs(a.close-b.close),tol);
  checkSmall(what+": calculateWithCloseStructure DDistDPos",diff(a.close_dpos,b.close_dpos),tol);
  checkSmall(what+": calc_PCAelements",std::fabs(a.pca-b.pca),tol);
  checkSmall(what+": calc_PCAelements DDistDPos",diff(a.pca_dpos,b.pca_dpos),tol);
  checkSmall(what+": calc_PCAelements Rotation",diff(a.pca_rot,b.pca_rot),tol);
  checkSmall(what+": calc_PCAelements DRotDPos",diff(a.pca_drotdpos,b.pca_drotdpos),tol);
  checkSmall(what+": calc_PCAelements aligned positions",diff(a.pca_aligned,b.pca_aligned),tol);
  checkSmall(what+": calc_PCAelements centered positions",diff(a.pca_cpos,b.pca_cpos),tol);
  checkSmall(what+": calc_PCAelements centered reference",diff(a.pca_cref,b.pca_cref),tol);
  checkSmall(what+": calc_FitElements",std::fabs(a.fit-b.fit),tol);
  checkSmall(what+": calc_FitElements Rotation",diff(a.fit_rot,b.fit_rot),tol);
  checkSmall(what+": calc_FitElements DRotDPos",diff(a.fit_drotdpos,b.fit_drotdpos),tol);
  checkSmall(what+": calc_FitElements centered positions",diff(a.fit_cpos,b.fit_cpos),tol);
  checkSmall(what+": calc_FitElements center",modulo(a.fit_center-b.fit_center),tol);
}

// all the methods give the same distance
static void consistency(const std::string& what,const Results& a,double tol) {
  const double d[]= {a.ddistdref,a.rotdpos,a.rotdref,a.rr01,a.rot,a.close,a.pca,a.fit};
  double m=0.0;
  for(double x : d) {
    m=worst(m,std::fabs(x-a.calculate));
  }
  checkSmall(what+": all the methods give the same distance",m,tol);
  checkSmall(what+": same DDistDPos from calculate and calc_DDistDRef",diff(a.der,a.ddistdref_dpos),tol);
  checkSmall(what+": same DDistDPos from calculate and calculateWithCloseStructure",diff(a.der,a.close_dpos),tol);
  // calc_FitElements gives the rotation from the positions to the reference
  checkSmall(what+": same rotation from calc_Rot and calc_FitElements",diff(a.rot_rot,a.fit_rot.transpose()),tol);
  checkSmall(what+": same center from calc_Rot_DRotDRr01 and calc_FitElements",modulo(a.rr01_center-a.fit_center),tol);
  checkSmall(what+": correlation derivatives reproduce DRotDPos",a.fitDerivativeError,tol);
  // rotation matrix: orthogonal with determinant one
  checkSmall(what+": rotation is orthogonal",diff(matmul(a.rot_rot,a.rot_rot.transpose()),Tensor::identity()),tol);
  checkSmall(what+": rotation has determinant one",std::fabs(a.rot_rot.determinant()-1.0),tol);
}

// derivatives against central finite differences
static void finiteDifferences(const std::string& what,const std::vector<double>& align,const std::vector<double>& displace,
                              const std::vector<Vector>& ref,const std::vector<Vector>& pos,bool squared) {
  RMSD r;
  r.set(align,displace,ref,"OPTIMAL");
  const Results a=compute(r,pos,squared);
  const double eps=1e-6;
  const unsigned n=pos.size();
  std::vector<Vector> dnum(n),dref(n);
  Matrix<std::vector<Vector> > drot(3,3);
  for(unsigned i=0; i<3; i++)
    for(unsigned j=0; j<3; j++) {
      drot(i,j).resize(n);
    }
  std::vector<Vector> tmp(n);
  for(unsigned iat=0; iat<n; iat++)
    for(unsigned k=0; k<3; k++) {
      std::vector<Vector> pp(pos),pm(pos);
      pp[iat][k]+=eps;
      pm[iat][k]-=eps;
      Tensor rp,rm;
      const double vp=r.calc_Rot(pp,tmp,rp,squared);
      const double vm=r.calc_Rot(pm,tmp,rm,squared);
      dnum[iat][k]=(vp-vm)/(2*eps);
      for(unsigned i=0; i<3; i++)
        for(unsigned j=0; j<3; j++) {
          drot(i,j)[iat][k]=(rp(i,j)-rm(i,j))/(2*eps);
        }
      std::vector<Vector> rfp(ref),rfm(ref);
      rfp[iat][k]+=eps;
      rfm[iat][k]-=eps;
      RMSD rp2,rm2;
      rp2.set(align,displace,rfp,"OPTIMAL");
      rm2.set(align,displace,rfm,"OPTIMAL");
      dref[iat][k]=(rp2.calculate(pos,tmp,squared)-rm2.calculate(pos,tmp,squared))/(2*eps);
    }
  const double tol=1e-6;
  checkSmall(what+": DDistDPos vs finite differences",diff(a.der,dnum),tol);
  checkSmall(what+": DDistDRef vs finite differences",diff(a.ddistdref_dref,dref),tol);
  checkSmall(what+": DRotDPos vs finite differences",diff(a.rotdpos_drotdpos,drot),tol);
}

static void testVariants() {
  const unsigned n=7;
  const std::vector<Vector> ref=structure(n,0.0);
  const std::vector<Vector> pos=structure(n,0.4);
  std::vector<double> same(n),align(n),displace(n);
  for(unsigned i=0; i<n; i++) {
    same[i]=1.0+0.1*i;
    align[i]=1.0+0.2*(i%3);
    displace[i]=2.0-0.1*i;
  }
  for(int squared=0; squared<2; squared++) {
    for(int equal=1; equal>=0; equal--) {
      const std::vector<double>& a=(equal ? same : align);
      const std::vector<double>& d=(equal ? same : displace);
      const std::string what=std::string(equal ? "align==displace" : "align!=displace")+(squared ? ", squared" : "");
      RMSD opt,fast;
      opt.set(a,d,ref,"OPTIMAL");
      fast.set(a,d,ref,"OPTIMAL-FAST");
      check(opt.getMethod()=="OPTIMAL" && fast.getMethod()=="OPTIMAL-FAST",what+": getMethod");
      const Results ro=compute(opt,pos,squared);
      const Results rf=compute(fast,pos,squared);
      compare(what+", OPTIMAL-FAST vs OPTIMAL",ro,rf,1e-9);
      consistency(what+", OPTIMAL",ro,1e-9);
      finiteDifferences(what,a,d,ref,pos,squared);
    }
  }
}

// atoms on a line: the rotation around the line is arbitrary, so the lowest eigenvalue
// of the quaternion matrix is degenerate
static void testCollinear() {
  const unsigned n=4;
  std::vector<Vector> ref(n),pos(n);
  const Vector u=Vector(1.0,1.0,0.0)/std::sqrt(2.0);
  for(unsigned i=0; i<n; i++) {
    ref[i]=Vector(0.3*i,0.0,0.0);
    pos[i]=Vector(1.0,2.0,3.0)+0.5*i*u;
  }
  // centered coordinates along the line: -1.5,-0.5,0.5,1.5 (mean square 1.25)
  const double expected=0.2*std::sqrt(1.25);
  for(const std::string type : {
        "OPTIMAL","OPTIMAL-FAST"
      }) {
    RMSD r;
    r.set(std::vector<double>(n,1.0),std::vector<double>(n,1.0),ref,type);
    std::vector<Vector> der(n);
    const double d=r.calculate(pos,der,false);
    checkSmall("collinear atoms, "+type+": distance",std::fabs(d-expected),1e-9);
    Vector sum;
    for(const auto & x : der) {
      sum+=x;
    }
    checkSmall("collinear atoms, "+type+": derivatives sum to zero",modulo(sum),1e-9);
  }
}

static void testErrors() {
  const unsigned n=4;
  const std::vector<Vector> ref=structure(n,0.0);
  const std::vector<Vector> pos=structure(n,0.3);
  const std::vector<double> w(n,1.0);
  {
    RMSD r;
    expectError("unknown type","unknown RMSD type",[&]() {
      r.set(w,w,ref,"WRONG");
    });
  }
  RMSD r;
  r.set(w,w,ref,"SIMPLE");
  check(r.getMethod()=="SIMPLE","SIMPLE: getMethod");
  std::vector<Vector> d1,d2,d3,d4;
  Tensor rot;
  Matrix<std::vector<Vector> > m1,m2;
  std::array<std::array<Tensor,3>,3> drr01;
  Vector center;
  const std::string key="not implemented for SIMPLE";
  expectError("SIMPLE: calc_DDistDRef",key,[&]() {
    r.calc_DDistDRef(pos,d1,d2);
  });
  expectError("SIMPLE: calc_DDistDRef_Rot_DRotDPos",key,[&]() {
    r.calc_DDistDRef_Rot_DRotDPos(pos,d1,d2,rot,m1);
  });
  expectError("SIMPLE: calc_DDistDRef_Rot_DRotDPos_DRotDRef",key,[&]() {
    r.calc_DDistDRef_Rot_DRotDPos_DRotDRef(pos,d1,d2,rot,m1,m2);
  });
  expectError("SIMPLE: calc_Rot_DRotDRr01",key,[&]() {
    r.calc_Rot_DRotDRr01(pos,rot,drr01);
  });
  expectError("SIMPLE: calc_Rot",key,[&]() {
    r.calc_Rot(pos,d1,rot);
  });
  expectError("SIMPLE: calculateWithCloseStructure",key,[&]() {
    r.calculateWithCloseStructure(pos,d1,rot,rot,drr01);
  });
  expectError("SIMPLE: calc_PCAelements",key,[&]() {
    r.calc_PCAelements(pos,d1,rot,m1,d2,d3,d4);
  });
  expectError("SIMPLE: calc_FitElements",key,[&]() {
    r.calc_FitElements(pos,rot,m1,d1,center);
  });
}

// RMSDCoreData used directly: the getters before the calculation, and the centers not removed
static void testCoreData() {
  const unsigned n=5;
  const std::vector<Vector> ref=structure(n,0.0);
  // RMSDCoreData takes a View<Vector>
  std::vector<Vector> pos=structure(n,0.5);
  const std::vector<double> align(n,1.0/n);
  std::vector<double> displace(n);
  for(unsigned i=0; i<n; i++) {
    displace[i]=(i+1.0)/15.0;
  }
  {
    RMSDCoreData cd(align,displace,make_view(pos),ref);
    const std::string key="initialize";
    expectError("RMSDCoreData: getDistance before doCoreCalc","without being initialized",[&]() {
      cd.getDistance(false);
    });
    expectError("RMSDCoreData: getDDistanceDPositions before getDistance","calculate the distance via getDistance first",[&]() {
      cd.getDDistanceDPositions();
    });
    expectError("RMSDCoreData: getDDistanceDReference before getDistance","calculate the distance via getDistance first",[&]() {
      cd.getDDistanceDReference();
    });
    expectError("RMSDCoreData: getDRotationDPositions",key,[&]() {
      cd.getDRotationDPositions();
    });
    expectError("RMSDCoreData: getDRotationDReference",key,[&]() {
      cd.getDRotationDReference();
    });
    expectError("RMSDCoreData: getAlignedPositionsToReference",key,[&]() {
      cd.getAlignedPositionsToReference();
    });
    expectError("RMSDCoreData: getCenteredPositions",key,[&]() {
      cd.getCenteredPositions();
    });
    expectError("RMSDCoreData: getCenteredReference",key,[&]() {
      cd.getCenteredReference();
    });
    expectError("RMSDCoreData: getPositionsCenter",key,[&]() {
      cd.getPositionsCenter();
    });
    expectError("RMSDCoreData: getReferenceCenter",key,[&]() {
      cd.getReferenceCenter();
    });
    expectError("RMSDCoreData: getRotationMatrixReferenceToPositions",key,[&]() {
      cd.getRotationMatrixReferenceToPositions();
    });
    expectError("RMSDCoreData: getRotationMatrixPositionsToReference",key,[&]() {
      cd.getRotationMatrixPositionsToReference();
    });
    expectError("RMSDCoreData: getDRotationDRr01",key,[&]() {
      cd.getDRotationDRr01();
    });
  }
  {
    // the centers are calculated, not removed
    RMSDCoreData cd(align,displace,make_view(pos),ref);
    cd.calcPositionsCenter();
    cd.calcReferenceCenter();
    {
      cd.doCoreCalc(true,false);
      cd.getDistance(false);
      // the centered reference is the reference minus its center
      Vector cr;
      for(unsigned i=0; i<n; i++) {
        cr+=align[i]*ref[i];
      }
      checkSmall("RMSDCoreData: getReferenceCenter",modulo(cd.getReferenceCenter()-cr),1e-12);
      std::vector<Vector> centered(ref);
      for(auto & x : centered) {
        x-=cr;
      }
      checkSmall("RMSDCoreData: getCenteredReference",diff(cd.getCenteredReference(),centered),1e-12);
      // inverse transform: transposed indexes
      const auto direct=cd.getDRotationDReference(false);
      const auto inverse=cd.getDRotationDReference(true);
      double m=0.0;
      for(unsigned i=0; i<3; i++)
        for(unsigned j=0; j<3; j++) {
          m=worst(m,diff(direct(i,j),inverse(j,i)));
        }
      checkSmall("RMSDCoreData: getDRotationDReference(inverseTransform)",m,1e-12);
    }
  }
}

// the comparisons fail when a single component is NaN
static void testHelpers() {
  const double nan=std::nan("");
  Tensor t,tn;
  tn(1,2)=nan;
  std::vector<Vector> v(3),vn(3);
  vn[1][2]=nan;
  Matrix<std::vector<Vector> > m(3,3),mn(3,3);
  for(unsigned i=0; i<3; i++)
    for(unsigned j=0; j<3; j++) {
      m(i,j)=v;
      mn(i,j)=v;
    }
  mn(2,1)=vn;
  std::array<std::array<Tensor,3>,3> a,an;
  an[0][2]=tn;
  check(std::isnan(diff(t,tn)) && std::isnan(diff(v,vn)) && std::isnan(diff(m,mn)) && std::isnan(diff(a,an)),
        "comparison helpers: a NaN component gives a NaN difference");
}

int main() {
  ofs.open("logfile");
  testHelpers();
  testVariants();
  testCollinear();
  testErrors();
  testCoreData();
  return 0;
}
