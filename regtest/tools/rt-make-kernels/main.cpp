// KernelFunctions and HistogramBead: values against the formulas, derivatives
// against finite differences, the kernels read from a hills file, and the errors.
#include "plumed/tools/KernelFunctions.h"
#include "plumed/tools/HistogramBead.h"
#include "plumed/tools/Exception.h"
#include "plumed/tools/IFile.h"
#include "plumed/tools/Tools.h"
#include "plumed/core/Value.h"
#include <cmath>
#include <fstream>
#include <functional>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

using namespace PLMD;

static std::ofstream ofs;

static void check(bool ok,const std::string& what) {
  ofs<<(ok?"OK   ":"FAIL ")<<what<<std::endl;
}

static void checkClose(const std::string& what,double got,double ref,double tol=1e-10) {
  const bool ok=std::isfinite(got) && std::abs(got-ref)<=tol*(1.0+std::abs(ref));
  if(ok) {
    check(true,what);
  } else {
    std::ostringstream os;
    os.precision(15);
    os<<what<<" (got "<<got<<", expected "<<ref<<")";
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

// two arguments: the first is periodic in [-pi,pi] if requested
struct Args {
  Value v0,v1;
  std::vector<Value*> pos;
  explicit Args(bool periodic) {
    if(periodic) {
      v0.setDomain("-pi","pi");
    } else {
      v0.setNotPeriodic();
    }
    v1.setNotPeriodic();
    pos= {&v0,&v1};
  }
  void set(double x,double y) {
    v0.set(x);
    v1.set(y);
  }
};

// usederiv=false for the uniform kernel: asking for its derivatives is an error in debug builds
static double value(const KernelFunctions& k,Args& a,double x,double y,std::vector<double>& der,bool usederiv=true) {
  a.set(x,y);
  der.assign(2,0.0);
  return k.evaluate(a.pos,der,usederiv);
}

// compares the derivatives with central finite differences
static void checkDerivatives(const std::string& what,const KernelFunctions& k,Args& a,double x,double y) {
  std::vector<double> der,tmp;
  value(k,a,x,y,der);
  const double eps=1e-6;
  const double dx=(value(k,a,x+eps,y,tmp)-value(k,a,x-eps,y,tmp))/(2*eps);
  const double dy=(value(k,a,x,y+eps,tmp)-value(k,a,x,y-eps,tmp))/(2*eps);
  checkClose(what+" d/dx",der[0],dx,1e-6);
  checkClose(what+" d/dy",der[1],dy,1e-6);
}

static void testKernelFunctions() {
  ofs<<"# KernelFunctions"<<std::endl;
  const std::vector<double> c= {0.2,-0.3};
  const std::vector<double> w= {0.5,0.8};
  const double h=1.7;
  Args a(false);
  std::vector<double> der;
  // points with r<1, 1<r<3.5 and beyond the stretched-gaussian cutoff (r=3.54)
  const std::vector<std::vector<double>> pts= {{0.4,-0.1},{0.9,0.5},{2.5,1.0}};
  for(const std::string type: {
        "gaussian","truncated-gaussian","stretched-gaussian","triangular","uniform"
      }) {
    KernelFunctions k(c,w,type,"DIAGONAL",h);
    check(k.ndim()==2 && k.getCenter()==c,type+": ndim and center");
    double sh=0,sa=0,sb=0,r2cut=0;
    std::vector<double> sw;
    const bool separable=k.getSeparableGaussian(sh,sa,sb,r2cut,sw);
    check(separable==(type.find("gaussian")!=std::string::npos),type+": getSeparableGaussian");
    for(const auto& p: pts) {
      const double r2=std::pow((p[0]-c[0])/w[0],2)+std::pow((p[1]-c[1])/w[1],2);
      const double r=std::sqrt(r2);
      double ref=0.0;
      if(type=="gaussian" || type=="truncated-gaussian") {
        ref=h*std::exp(-0.5*r2);
      } else if(type=="stretched-gaussian") {
        ref=(0.5*r2<dp2cutoff) ? h*(sa*std::exp(-0.5*r2)+sb) : 0.0;
      } else if(type=="triangular") {
        ref=r<1.0 ? h*(1.0-r) : 0.0;
      } else {
        ref=r<1.0 ? h : 0.0;
      }
      std::ostringstream where;
      where<<type<<" at ("<<p[0]<<","<<p[1]<<")";
      checkClose(where.str()+" value",value(k,a,p[0],p[1],der,type!="uniform"),ref);
      if(type=="uniform") {
        check(der[0]==0.0 && der[1]==0.0,where.str()+" zero derivatives");
      } else {
        checkDerivatives(where.str(),k,a,p[0],p[1]);
      }
    }
    // at the center the derivatives are zero (r=0 must not give nan)
    value(k,a,c[0],c[1],der,type!="uniform");
    check(der[0]==0.0 && der[1]==0.0,type+": zero derivatives at the center");
    // the cutoff of the support
    const std::vector<double> sup=k.getContinuousSupport();
    const double f=(type.find("gaussian")!=std::string::npos) ? std::sqrt(2.0*6.25) : 1.0;
    checkClose(type+": continuous support",sup[1],f*w[1]);
    const std::vector<unsigned> isup=k.getSupport({0.1,0.1});
    check(isup[0]==unsigned(std::ceil(f*w[0]/0.1)),type+": support in bins");
  }

  // multivariate: sig is the upper triangle of the metric
  const std::vector<double> m= {4.0,1.0,2.0};
  KernelFunctions km(c,m,"gaussian","MULTIVARIATE",h);
  {
    const double dx=0.5-c[0], dy=0.1-c[1];
    const double r2=4*dx*dx+2*dx*dy+2*dy*dy;
    checkClose("multivariate value",value(km,a,0.5,0.1,der),h*std::exp(-0.5*r2));
    checkDerivatives("multivariate",km,a,0.5,0.1);
    const std::vector<double> sup=km.getContinuousSupport();
    check(sup.size()==2 && sup[0]>0.0 && sup[1]>sup[0],"multivariate continuous support (the wider direction is y)");
  }
  KernelFunctions kmt(c,m,"triangular","MULTIVARIATE",h);
  checkDerivatives("multivariate triangular",kmt,a,0.4,-0.2);

  // von Mises: periodic first argument
  Args ap(true);
  KernelFunctions kv(c,m,"gaussian","VON-MISSES",h);
  checkDerivatives("von Mises",kv,ap,1.0,0.1);
  checkDerivatives("von Mises across the boundary",kv,ap,-3.0,0.1);
  std::vector<double> d2;
  checkClose("von Mises is periodic",value(kv,ap,1.0,0.1,der),value(kv,ap,1.0-2*pi,0.1,d2));
  checkClose("von Mises, same derivatives one period apart",der[0],d2[0]);
  checkClose("von Mises at the center",value(kv,ap,c[0],c[1],der),h);
  checkDerivatives("von Mises, both arguments not periodic",kv,a,0.6,0.1);
  expectError("support of a von Mises kernel","cannot find support",[&]() {
    kv.getContinuousSupport();
  });

  // integration in 1D: the position is moved inside [lowI,uppI], with zero derivatives outside
  {
    Value v;
    v.setNotPeriodic();
    std::vector<Value*> p= {&v};
    std::vector<double> d(1);
    KernelFunctions k1({0.0}, {1.0},"gaussian","DIAGONAL",1.0);
    v.set(-3.0);
    const double val=k1.evaluate(p,d,true,true,-1.0,2.0);
    check(v.get()==-1.0 && d[0]==0.0,"integration: position moved to the lower bound, zero derivative");
    checkClose("integration: value at the lower bound",val,std::exp(-0.5));
    v.set(3.0);
    k1.evaluate(p,d,true,true,-1.0,2.0);
    check(v.get()==2.0 && d[0]==0.0,"integration: position moved to the upper bound");
    v.set(0.5);
    k1.evaluate(p,d,true,true,-1.0,2.0);
    checkClose("integration: derivative inside",d[0],-0.5*std::exp(-0.125));
  }

  expectError("unknown metric","FOO is not a valid metric type",[&]() {
    KernelFunctions k(c,w,"gaussian","FOO",h);
  });
  expectError("unknown kernel","foo is an invalid kernel type",[&]() {
    KernelFunctions k(c,w,"foo","DIAGONAL",h);
  });

  // kernels read from a hills file
  {
    std::ofstream f("hills");
    f<<"#! FIELDS time x y sigma_x sigma_y height multivariate kerneltype\n"
     <<"1 0.2 -0.3 0.25 0.64 1.7 false gaussian\n"
     <<"2 0.2 -0.3 0.25 0.64 1.7 false triangular\n"
     <<"#! FIELDS time x y sigma_x_x sigma_y_x sigma_y_y height multivariate\n"
     <<"3 0.2 -0.3 0.5 0.0 0.25 1.7 true\n"
     <<"4 0.2 -0.3 0.5 0.0 0.25 1.7 von-misses\n";
  }
  IFile ifile;
  ifile.open("hills");
  ifile.allowIgnoredFields();
  std::vector<std::unique_ptr<KernelFunctions>> kk;
  for(int i=0; i<4; i++) {
    kk.push_back(KernelFunctions::read(&ifile,i>=2, {"x","y"}));
    ifile.scanField();
  }
  check(KernelFunctions::read(&ifile,false, {"x","y"})==nullptr,"read returns null at the end of the file");
  ifile.close();
  KernelFunctions ref(c,w,"gaussian","DIAGONAL",h);
  KernelFunctions reft(c,w,"triangular","DIAGONAL",h);
  // cholesky factor diag(0.5,0.25) -> covariance diag(0.25,0.0625) -> metric diag(4,16)
  KernelFunctions refm(c, {4.0,0.0,16.0},"stretched-gaussian","MULTIVARIATE",h);
  KernelFunctions refv(c, {4.0,0.0,16.0},"stretched-gaussian","VON-MISSES",h);
  std::vector<double> d1;
  checkClose("read: diagonal, variances (not cholesky)",value(*kk[0],a,0.4,-0.1,der),value(ref,a,0.4,-0.1,d1));
  checkClose("read: kerneltype triangular",value(*kk[1],a,0.4,-0.1,der),value(reft,a,0.4,-0.1,d1));
  checkClose("read: multivariate, cholesky",value(*kk[2],a,0.4,-0.1,der),value(refm,a,0.4,-0.1,d1));
  checkClose("read: von-misses, cholesky",value(*kk[3],ap,0.4,-0.1,der),value(refv,ap,0.4,-0.1,d1));
}

// numerical integral of the kernel over the window, and derivative by finite differences
static void checkBead(const std::string& what,const HistogramBead& b,double x,double l,double u,double width,bool triangular,double period=0.0) {
  double df=0.0;
  const double val=b.calculate(x,df);
  const int n=20000;
  double integral=0.0;
  for(int i=0; i<n; i++) {
    const double t=l+(u-l)*(i+0.5)/n;
    double z=(t-x);
    if(period>0.0) {
      z-=period*std::floor(z/period+0.5);
    }
    z/=width;
    const double k=triangular ? std::max(0.0,1.0-std::abs(z)) : std::exp(-0.5*z*z)/std::sqrt(2*pi);
    integral+=k*(u-l)/n/width;
  }
  checkClose(what+" value",val,integral,1e-7);
  double tmp;
  const double eps=1e-6;
  const double fd=(b.calculate(x+eps,tmp)-b.calculate(x-eps,tmp))/(2*eps);
  checkClose(what+" derivative",df,fd,1e-6);
  double dfc=0.0;
  const double valc=b.calculateWithCutoff(x,dfc);
  checkClose(what+" value with cutoff",valc,val,1e-9);
  checkClose(what+" derivative with cutoff",dfc,df,1e-9);
}

static void testHistogramBead() {
  ofs<<"# HistogramBead"<<std::endl;
  for(const auto type: {
        HistogramBead::KernelType::gaussian,HistogramBead::KernelType::triangular
      }) {
    const bool tri=(type==HistogramBead::KernelType::triangular);
    const std::string name=tri ? "triangular" : "gaussian";
    HistogramBead b(type,1.0,2.0,0.3);
    for(const double x: {
          0.5,0.9,1.5,1.95,2.2
        }) {
      checkBead(name+" at "+std::to_string(x),b,x,1.0,2.0,0.3,tri);
    }
    check(b.getlowb()==1.0 && b.getbigb()==2.0,name+": bounds");
    checkClose(name+": cutoff (in units of the argument)",b.getCutoff(),0.3*(tri ? 1.0 : std::sqrt(2.0*6.25)));
    double df=1.0;
    check(b.calculateWithCutoff(5.0,df)==0.0 && df==0.0,name+": zero beyond the cutoff");
    // periodic: the argument is moved in [-pi,pi) before it is compared with the window
    HistogramBead p(type,-pi,pi,2.5,3.0,0.2);
    checkBead(name+" periodic",p,3.1-2*pi,2.5,3.0,0.2,tri,2*pi);
    // copies
    HistogramBead c1(b);
    HistogramBead c2(std::move(c1));
    HistogramBead c3(HistogramBead::KernelType::gaussian,0,1,1);
    c3=c2;
    HistogramBead c4(HistogramBead::KernelType::gaussian,0,1,1);
    c4=std::move(c3);
    double d1,d2;
    check(c4.calculate(1.3,d1)==b.calculate(1.3,d2) && d1==d2 && c4.description()==b.description(),name+": copy and move");
    ofs<<"     "<<b.description()<<std::endl;
  }
  // the derivatives with respect to the bounds of the gaussian window
  HistogramBead g(HistogramBead::KernelType::gaussian,1.0,2.0,0.3);
  double df;
  g.calculate(1.4,df);
  checkClose("gaussian: lboundDerivative-uboundDerivative is the derivative",g.lboundDerivative(1.4)-g.uboundDerivative(1.4),df);
  checkClose("gaussian: lboundDerivative",g.lboundDerivative(1.4),std::exp(-0.5*(0.4/0.3)*(0.4/0.3))/(std::sqrt(2*pi)*0.3));

  // set from a string
  HistogramBead s(HistogramBead::KernelType::gaussian,0,1,1);
  std::string err;
  s.set("TRIANGULAR LOWER=1.0 UPPER=3.0 SMEAR=0.25",err);
  check(err.empty() && s.getlowb()==1.0 && s.getbigb()==3.0 && s.getCutoff()==0.5,"set from a string");
  checkBead("triangular set from a string",s,2.9,1.0,3.0,0.5,true);
  s.set("GAUSSIAN LOWER=1.0 UPPER=3.0",err);
  checkBead("gaussian set from a string (SMEAR=0.5)",s,2.9,1.0,3.0,1.0,false);
  for(const auto& t: std::vector<std::pair<std::string,std::string>> {
  {"","No input has been specified"},
  {"GAUSSIAN UPPER=1","Lower bound has not been specified"},
  {"GAUSSIAN LOWER=1","Upper bound has not been specified"},
  {"GAUSSIAN LOWER=2 UPPER=1","Lower bound is higher than upper bound"}
}) {
    std::string e;
    HistogramBead bb(HistogramBead::KernelType::gaussian,0,5,1);
    bb.set(t.first,e);
    check(e.find(t.second)!=std::string::npos,"set(\""+t.first+"\") -> \""+t.second+"\"");
  }
  expectError("set with an unknown kernel","cannot understand kernel type FOO",[&]() {
    std::string e;
    s.set("FOO LOWER=1 UPPER=2",e);
  });
  check(HistogramBead::getKernelType("gaussian")==HistogramBead::KernelType::gaussian &&
        HistogramBead::getKernelType("triangular")==HistogramBead::KernelType::triangular,"getKernelType");
  expectError("getKernelType with an unknown kernel","cannot understand kernel type uniform",[&]() {
    HistogramBead::getKernelType("uniform");
  });
}

int main() {
  ofs.open("logfile");
  testKernelFunctions();
  testHistogramBead();
  return 0;
}
