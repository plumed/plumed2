// Unit test of the VES coefficient classes (CoeffsBase, CoeffsVector, CoeffsMatrix).
// Every check prints one line to "logfile", which is compared with logfile.reference.
// The files written by the classes are compared with their .reference files.
#include "plumed/ves/CoeffsVector.h"
#include "plumed/ves/CoeffsMatrix.h"
#include "plumed/tools/Communicator.h"
#include "plumed/tools/Exception.h"
#include "plumed/tools/File.h"
#include <cmath>
#include <fstream>
#include <functional>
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

static void writeText(const std::string& name,const std::string& text) {
  std::ofstream f(name);
  f<<text;
}

static std::string readText(const std::string& name) {
  std::ifstream f(name);
  std::stringstream ss;
  ss<<f.rdbuf();
  return ss.str();
}

static void replaceAll(std::string& s,const std::string& from,const std::string& to) {
  for(size_t pos=s.find(from); pos!=std::string::npos; pos=s.find(from,pos+to.size())) {
    s.replace(pos,from.size(),to);
  }
}

static void testBase(Communicator& comm) {
  ofs<<"# CoeffsBase"<<std::endl;
  CoeffsVector v("coeffs", {"a","b"}, {3,2}, comm);
  check(v.numberOfCoeffs()==6 && v.getSize()==6,"number of coeffs");
  check(v.numberOfDimensions()==2,"number of dimensions");
  check(v.shapeOfIndices(0)==3 && v.shapeOfIndices(1)==2 && v.shapeOfIndices()==std::vector<unsigned>({3,2}),"shape of indices");
  check(v.getTypeStr()=="Generic" && v.isGenericCoeffs() && !v.isLinearBasisSetCoeffs() && !v.isMultiLinearBasisSetCoeffs(),"type Generic");
  check(v.getPntrToAction()==NULL && v.getPntrToVesBias()==NULL,"no action linked");
  check(v.getIndex({2,1})==5 && v.getIndices(4)==std::vector<unsigned>({1,1}),"column-major index (2D)");
  check(v.indicesExist({2,1}) && !v.indicesExist({3,0}) && !v.indicesExist({0,2}),"indicesExist");

  CoeffsVector v3("c3", {"x","y","z"}, {2,3,2}, comm);
  bool roundtrip=true;
  for(size_t i=0; i<v3.numberOfCoeffs(); i++) {
    roundtrip = roundtrip && v3.getIndex(v3.getIndices(i))==i;
  }
  check(roundtrip,"getIndex(getIndices(i))==i (3D)");
  check(v3.getIndices(7)==std::vector<unsigned>({1,0,1}) && v3.getIndex({1,0,1})==7,"column-major index (3D)");

  // descriptions
  check(v.getCoeffDescription(0)=="C(0,0)" && v.getCoeffDescription({2,1})=="C(2,1)","default descriptions");
  v.setAllCoeffsDescriptions("D");
  check(v.getCoeffDescription(3)=="D(0,1)","descriptions with a prefix");
  v.setCoeffDescription({1,1},"special");
  v.setCoeffDescription(0,"first");
  check(v.getCoeffDescription(4)=="special" && v.getAllCoeffsDescriptions()[0]=="first","setCoeffDescription");
  v.setAllCoeffsDescriptions(std::vector<std::string>({"p","q","r","s","t","u"}));
  check(v.getCoeffDescription(5)=="u","setAllCoeffsDescriptions from a vector");
  expectError("setAllCoeffsDescriptions with the wrong size","doesn't match the number of coeffs",[&]() {
    v.setAllCoeffsDescriptions(std::vector<std::string>({"p","q"}));
  });

  // dimension labels
  check(v.getDimensionLabel(0)=="a" && v.getAllDimensionLabels()==std::vector<std::string>({"a","b"}),"dimension labels");
  v.setAllDimensionLabels("x");
  check(v.getAllDimensionLabels()==std::vector<std::string>({"x0","x1"}),"setAllDimensionLabels with a prefix");
  v.setAllDimensionLabels(std::vector<std::string>({"a","b"}));
  v.setDimensionLabel(1,"bb");
  check(v.getDimensionLabel(1)=="bb","setDimensionLabel");
  expectError("setDimensionLabel outside the dimensions","outside the number of dimensions",[&]() {
    v.setDimensionLabel(2,"c");
  });

  // labels
  check(v.getLabel()=="coeffs" && v.getDataLabel()=="coeffs","labels");
  v.setLabel("l1");
  v.setDataLabel("d1");
  check(v.getLabel()=="l1" && v.getDataLabel()=="d1","setLabel, setDataLabel");
  v.setLabels("l2","d2");
  check(v.getLabel()=="l2" && v.getDataLabel()=="d2","setLabels(label,datalabel)");
  v.setLabels("bias.coeffs");
  check(v.getLabel()=="bias.coeffs" && v.getDataLabel()=="bias.coeffs","setLabels(label)");
  v.replaceLabelString("coeffs","gradient");
  check(v.getLabel()=="bias.gradient" && v.getDataLabel()=="bias.gradient","replaceLabelString, found");
  v.replaceLabelString("missing","hessian");
  check(v.getLabel()=="bias.gradient_hessian","replaceLabelString, not found");

  // state
  check(v.isActive(),"active by default");
  v.deactivate();
  check(!v.isActive(),"deactivate");
  v.activate();
  check(v.isActive(),"activate");
  check(!v.isIterationCounterActive() && v.getIterationCounter()==0 && v.getTimeValue()<0.0,"iteration counter off by default");
  v.turnOnIterationCounter();
  v.setIterationCounter(3);
  v.setTime(1.5);
  check(v.isIterationCounterActive() && v.getIterationCounter()==3 && v.getTimeValue()==1.5,"setIterationCounter, setTime");
  v.setIterationCounterAndTime(4,2.0);
  check(v.getIterationCounter()==4 && v.getTimeValue()==2.0,"setIterationCounterAndTime");
  v.turnOffIterationCounter();
  check(!v.isIterationCounterActive(),"turnOffIterationCounter");
  check(v.getOutputFmt()=="%30.16e","default output format");
  v.setOutputFmt("%10.4f");
  check(v.getOutputFmt()=="%10.4f","setOutputFmt");
  v.resetOutputFmt();
  check(v.getOutputFmt()=="%30.16e","resetOutputFmt");
}

static void testVectorArithmetic(Communicator& comm) {
  ofs<<"# CoeffsVector arithmetic"<<std::endl;
  const std::vector<double> d1= {1,2,3,4,5,6};
  const std::vector<double> d2= {6,5,4,3,2,1};
  const std::vector<double> x= {1,0,1,0,1,0};
  CoeffsVector v("v", {"a","b"}, {3,2}, comm);
  CoeffsVector w("w", {"a","b"}, {3,2}, comm);
  v=d1;
  w.setValues(d2);
  checkData("operator=(vector), setValues(vector)",v.getDataAsVector(),d1);
  checkData("getDataAsVector",w.getDataAsVector(),d2);

  // element access
  check(v[2]==3 && v(3)==4 && v[std::vector<unsigned>({1,1})]==5 && v(std::vector<unsigned>({2,1}))==6,"operator[] and operator()");
  const CoeffsVector& cv=v;
  check(cv[0]==1 && cv(1)==2 && cv[std::vector<unsigned>({2,0})]==3 && cv(std::vector<unsigned>({0,1}))==4,"const operator[] and operator()");
  check(v.getValue(4)==5 && v.getValue({1,1})==5,"getValue");
  CoeffsVector a(v);
  a.setValue(0,10);
  a.setValue({1,0},20);
  a.addToValue(2,0.5);
  a.addToValue({0,1},-4);
  a[std::vector<unsigned>({1,1})]=7;
  a(std::vector<unsigned>({2,1}))=8;
  checkData("setValue, addToValue",a.getDataAsVector(), {10,20,3.5,0,7,8});
  check(a.countValues(0.0)==1 && v.countValues(7.0)==0,"countValues");

  // scaling and products
  checkData("double*v",(2.0*v).getDataAsVector(), {2,4,6,8,10,12});
  checkData("v*double",(v*2.0).getDataAsVector(), {2,4,6,8,10,12});
  checkData("v*w",(v*w).getDataAsVector(), {6,10,12,12,10,6});
  checkData("v*vector",(v*x).getDataAsVector(), {1,0,3,0,5,0});
  checkData("vector*v",(x*v).getDataAsVector(), {1,0,3,0,5,0});
  a.setValues(v);
  a.multiplyWithValues(d2);
  checkData("multiplyWithValues",a.getDataAsVector(), {6,10,12,12,10,6});
  a.setValues(v);
  a*=3.0;
  a.scaleAllValues(0.5);
  checkData("operator*=(double), scaleAllValues",a.getDataAsVector(), {1.5,3,4.5,6,7.5,9});

  // signs and sums
  checkData("unary +",(+v).getDataAsVector(),d1);
  checkData("unary -",(-v).getDataAsVector(), {-1,-2,-3,-4,-5,-6});
  checkData("v+double",(v+1.0).getDataAsVector(), {2,3,4,5,6,7});
  checkData("double+v",(1.0+v).getDataAsVector(), {2,3,4,5,6,7});
  checkData("v-double",(v-1.0).getDataAsVector(), {0,1,2,3,4,5});
  checkData("double-v",(1.0-v).getDataAsVector(), {0,-1,-2,-3,-4,-5});
  checkData("v+vector",(v+x).getDataAsVector(), {2,2,4,4,6,6});
  checkData("vector+v",(x+v).getDataAsVector(), {2,2,4,4,6,6});
  checkData("v-vector",(v-x).getDataAsVector(), {0,2,2,4,4,6});
  checkData("vector-v",(x-v).getDataAsVector(), {0,-2,-2,-4,-4,-6});
  checkData("v+w",(v+w).getDataAsVector(), {7,7,7,7,7,7});
  checkData("v-w",(v-w).getDataAsVector(), {-5,-3,-1,1,3,5});
  a.setValues(v);
  a+=1.0;
  a-=0.5;
  a+=x;
  a-=d2;
  a+=w;
  a-=v;
  a*=w;
  checkData("compound assignments",a.getDataAsVector(), {9,2.5,6,1.5,3,0.5});
  a.addToValues(1.0);
  a.subtractFromValues(0.5);
  a.addToValues(x);
  a.subtractFromValues(x);
  a.addToValues(v);
  a.subtractFromValues(w);
  checkData("addToValues, subtractFromValues",a.getDataAsVector(), {4.5,0,5.5,3,6.5,6});
  a=2.0;
  checkData("operator=(double)",a.getDataAsVector(),std::vector<double>(6,2.0));
  a.setAllValuesToZero();
  checkData("setAllValuesToZero",a.getDataAsVector(),std::vector<double>(6,0.0));
  a.setValues(3.0);
  a.clear();
  checkData("clear",a.getDataAsVector(),std::vector<double>(6,0.0));

  // shapes and errors
  CoeffsVector t("t", {"a","b"}, {2,3}, comm);
  CoeffsVector s("s", {"a"}, {4}, comm);
  check(v.sameShape(w) && CoeffsVector::sameShape(v,w),"sameShape, same shape");
  check(!v.sameShape(t) && !v.sameShape(s),"sameShape, different shape");
  expectError("setValues with the wrong size","Incorrect size",[&]() {
    v.setValues(std::vector<double>(5,0.0));
  });
  expectError("addToValues with the wrong size","Incorrect size",[&]() {
    v.addToValues(s);
  });
  expectError("subtractFromValues with the wrong size","Incorrect size",[&]() {
    v.subtractFromValues(std::vector<double>(4,0.0));
  });
  expectError("multiplyWithValues with the wrong size","Incorrect size",[&]() {
    v.multiplyWithValues(std::vector<double>(4,0.0));
  });
  expectError("v*=w with the wrong size","do not have the same size",[&]() {
    v*=s;
  });
  expectError("averageVectors with different shapes","same shape",[&]() {
    CoeffsVector::averageVectors(v,t);
  });
  expectError("averageVectors (set) with different shapes","same shape",[&]() {
    CoeffsVector::averageVectors({&v,&t});
  });

  // resizing
  CoeffsVector r(v);
  r.resizeCoeffs(std::vector<unsigned>({2,3}));
  check(r.numberOfCoeffs()==6 && r.shapeOfIndices(0)==2 && r.shapeOfIndices(1)==3,"resizeCoeffs shape");
  checkData("resizeCoeffs keeps the common coefficients",r.getDataAsVector(), {1,2,4,5,0,0});
  check(r.getCoeffDescription(5)=="C(1,2)","resizeCoeffs resets the descriptions");
  CoeffsVector big("big", {"a","b"}, {4,1}, comm);
  big.setValuesFromDifferentShape(v);
  checkData("setValuesFromDifferentShape",big.getDataAsVector(), {1,2,3,0});
  expectError("setValuesFromDifferentShape with another dimension","same dimension",[&]() {
    s.setValuesFromDifferentShape(v);
  });
  expectError("resizeCoeffs changing the dimension","dimension must be constant",[&]() {
    r.resizeCoeffs(std::vector<unsigned>({6}));
  });
}

static void testVectorStatistics(Communicator& comm) {
  ofs<<"# CoeffsVector statistics"<<std::endl;
  CoeffsVector u("u", {"a","b"}, {3,2}, comm);
  u=std::vector<double>({-3,1,-7,2,0.5,-1});
  size_t idx=99;
  checkValue("getMinValue",u.getMinValue(idx),-7);
  check(idx==2,"getMinValue index");
  checkValue("getMaxValue",u.getMaxValue(idx),2);
  check(idx==3,"getMaxValue index");
  checkValue("getMinAbsValue",u.getMinAbsValue(idx),0.5);
  check(idx==4,"getMinAbsValue index");
  checkValue("getMaxAbsValue",u.getMaxAbsValue(idx),7);
  check(idx==2,"getMaxAbsValue index");
  checkValue("getMinValue()",u.getMinValue(),-7);
  checkValue("getMaxValue()",u.getMaxValue(),2);
  checkValue("getMinAbsValue()",u.getMinAbsValue(),0.5);
  checkValue("getMaxAbsValue()",u.getMaxAbsValue(),7);
  CoeffsVector n("n", {"a","b"}, {3,2}, comm);
  n=std::vector<double>({-3,-1,-7,-2,-5,-4});
  checkValue("getMaxValue, all values negative",n.getMaxValue(idx),-1);
  check(idx==1,"getMaxValue index, all values negative");

  checkValue("getL1Norm",u.getL1Norm(),14.5);
  checkValue("getL2Norm",u.getL2Norm(),std::sqrt(64.25));
  checkValue("getNorm",u.getNorm(),std::sqrt(64.25));
  checkValue("getRMS",u.getRMS(),std::sqrt(64.25/6.0));
  checkValue("getLpNorm(1)",u.getLpNorm(1.0),14.5);
  checkValue("getLpNorm(2)",u.getLpNorm(2.0),std::sqrt(64.25));
  checkValue("getLpNorm(3), with negative values",u.getLpNorm(3.0),std::cbrt(380.125));
  CoeffsVector un(u);
  un.normalizeCoeffs();
  checkValue("normalizeCoeffs gives norm 1",un.getNorm(),1.0);
  checkValue("normalizeCoeffs keeps the direction",un.getValue(2),-7.0/std::sqrt(64.25));
  expectError("normalizeCoeffs of zeros","all zero",[&]() {
    CoeffsVector z("z", {"a"}, {2}, comm);
    z.normalizeCoeffs();
  });

  // averaging
  CoeffsVector v("v", {"a","b"}, {3,2}, comm);
  CoeffsVector w("w", {"a","b"}, {3,2}, comm);
  v=std::vector<double>({1,2,3,4,5,6});
  w=std::vector<double>({6,5,4,3,2,1});
  CoeffsVector v1(v), w1(w), u1(u);
  CoeffsVector::averageVectors(v1,w1);
  checkData("averageVectors (pair), first",v1.getDataAsVector(),std::vector<double>(6,3.5));
  checkData("averageVectors (pair), second",w1.getDataAsVector(),std::vector<double>(6,3.5));
  v1.setValues(v);
  w1.setValues(w);
  CoeffsVector::averageVectors({&v1,&w1,&u1});
  const std::vector<double> mean3= {4.0/3,8.0/3,0,3,7.5/3,2};
  checkData("averageVectors (set), first",v1.getDataAsVector(),mean3);
  checkData("averageVectors (set), last",u1.getDataAsVector(),mean3);

  CoeffsVector av("aver", {"a","b"}, {3,2}, comm);
  av.addToAverage(v);
  checkData("addToAverage, 1",av.getDataAsVector(),v.getDataAsVector());
  av.addToAverage(w);
  checkData("addToAverage, 2",av.getDataAsVector(),std::vector<double>(6,3.5));
  av.addToAverage(u);
  checkData("addToAverage, 3",av.getDataAsVector(),mean3);
  av.resetAveraging();
  checkData("resetAveraging",av.getDataAsVector(),std::vector<double>(6,0.0));
  av.setupExponentiallyDecayingAveraging(2);
  av.addToAverage(v);
  av.addToAverage(w);
  av.addToAverage(u);
  checkData("addToAverage, exponentially decaying",av.getDataAsVector(), {0.25,2.25,-1.75,2.75,2,1.25});
  av.turnOffExponentiallyDecayingAveraging();
  av.resetAveragingCounter();
  av.addToAverage(v);
  checkData("addToAverage, decay off and counter reset",av.getDataAsVector(),v.getDataAsVector());

  // random values: the sign of the seed does not matter
  CoeffsVector g1("g1", {"a","b"}, {3,2}, comm);
  CoeffsVector g2("g2", {"a","b"}, {3,2}, comm);
  g1.randomizeValuesGaussian(1234);
  g2.randomizeValuesGaussian(-1234);
  check(g1.getDataAsVector()==g2.getDataAsVector() && g1.getMaxAbsValue()>0.0,"randomizeValuesGaussian");

  // MPI sums on a serial communicator leave the values unchanged
  CoeffsVector m(v);
  m.sumCommMPI();
  m.sumCommMPI(comm);
  m.sumMultiSimCommMPI(comm);
  checkData("sumCommMPI, sumMultiSimCommMPI (serial)",m.getDataAsVector(),v.getDataAsVector());
}

static void testVectorFiles(Communicator& comm) {
  ofs<<"# CoeffsVector files"<<std::endl;
  CoeffsVector v("coeffs", {"a","b"}, {3,2}, comm, true);
  v=std::vector<double>({1,2,3,4,5,6});
  v.setIterationCounterAndTime(5,2.5);
  v.writeToFile("coeffs.data",true);
  v*=2.0;
  v.setIterationCounterAndTime(6,3.0);
  v.writeToFile("coeffs.data",false,true);

  CoeffsVector r("coeffs", {"a","b"}, {3,2}, comm, true);
  check(r.readFromFile("coeffs.data")==6,"readFromFile, number read");
  checkData("readFromFile reads the last set",r.getDataAsVector(), {2,4,6,8,10,12});
  check(r.getIterationCounter()==6 && r.getTimeValue()==3.0,"readFromFile, iteration and time");
  {
    IFile ifile;
    ifile.link(comm);
    ifile.open("coeffs.data");
    check(r.readOneSetFromFile(ifile)==6,"readOneSetFromFile, number read");
    checkData("readOneSetFromFile reads the first set",r.getDataAsVector(), {1,2,3,4,5,6});
    check(r.getIterationCounter()==5 && r.getTimeValue()==2.5,"readOneSetFromFile, iteration and time");
    ifile.close();
  }
  CoeffsVector rh("coeffs", {"a","b"}, {3,2}, comm);
  check(rh.readFromFile("coeffs.data",false,true)==6,"readFromFile without the header");
  checkData("readFromFile without the header",rh.getDataAsVector(), {2,4,6,8,10,12});

  // two vectors in the same file
  CoeffsVector w("aux", {"a","b"}, {3,2}, comm);
  w=std::vector<double>({6,5,4,3,2,1});
  CoeffsVector::writeToFile("coeffs-set.data", {&v,&w});
  {
    OFile ofile;
    ofile.link(comm);
    ofile.open("coeffs-aux.data");
    w.writeToFile(ofile,&v,true);
    ofile.close();
  }
  CoeffsVector t("t", {"a","b"}, {2,3}, comm);
  expectError("writeToFile of vectors with different shapes","do not have the same shape",[&]() {
    CoeffsVector::writeToFile("coeffs-bad.data", {&v,&t});
  });

  // files that do not match the coefficients
  expectError("reading a file with another shape","shape of indices 3 in file doesn't match defined value 2",[&]() {
    CoeffsVector bad("coeffs", {"a","b"}, {2,3}, comm);
    bad.readFromFile("coeffs.data");
  });
  expectError("reading a file with another number of coefficients","the number of coeffs 6 in file doesn't match the defined value 9",[&]() {
    CoeffsVector bad("coeffs", {"a","b"}, {3,3}, comm);
    bad.readFromFile("coeffs.data");
  });
  expectError("reading a file with another dimension","the number of dimensions 2 in file doesn't match the defined value 1",[&]() {
    CoeffsVector bad("coeffs", {"a"}, {6}, comm);
    bad.readFromFile("coeffs.data");
  });
  std::string text=readText("coeffs.data");
  replaceAll(text,"type Generic","type LinearBasisSet");
  writeText("coeffs-type.data",text);
  expectError("reading a file with another type","coeffs type LinearBasisSet from file doesn't match the defined value Generic",[&]() {
    CoeffsVector bad("coeffs", {"a","b"}, {3,2}, comm);
    bad.readFromFile("coeffs-type.data");
  });

  // hand-written data
  const std::string header=
    "#! FIELDS idx_a idx_b coeffs index\n"
    "#! SET type Generic\n"
    "#! SET ndimensions 2\n"
    "#! SET ncoeffs_total 6\n"
    "#! SET shape_a 3\n"
    "#! SET shape_b 2\n";
  writeText("coeffs-missing.data",header+
            "0 0 1.0 0\n"
            "1 0 2.0 1\n"
            "2 0 3.0 2\n"
            "0 1 4.0 3\n");
  CoeffsVector part("coeffs", {"a","b"}, {3,2}, comm);
  check(part.readFromFile("coeffs-missing.data",true)==4,"missing coefficients ignored");
  checkData("missing coefficients ignored",part.getDataAsVector(), {1,2,3,4,0,0});
  expectError("missing coefficients","missing coefficients when reading from file",[&]() {
    CoeffsVector bad("coeffs", {"a","b"}, {3,2}, comm);
    bad.readFromFile("coeffs-missing.data");
  });
  writeText("coeffs-index.data",header+
            "0 0 1.0 0\n"
            "1 0 2.0 2\n");
  expectError("index column that does not match","problem with indices at index 2",[&]() {
    CoeffsVector bad("coeffs", {"a","b"}, {3,2}, comm);
    bad.readFromFile("coeffs-index.data");
  });
  writeText("coeffs-range.data",header+
            "0 0 1.0 0\n"
            "5 0 2.0 5\n");
  expectError("index out of range","the index idx_a=5 read from file",[&]() {
    CoeffsVector bad("coeffs", {"a","b"}, {3,2}, comm);
    bad.readFromFile("coeffs-range.data");
  });
  writeText("coeffs-repeated.data",header+
            "0 0 1.0 0\n"
            "1 0 2.0 1\n"
            "2 0 3.0 2\n"
            "0 1 4.0 3\n"
            "2 1 6.0 5\n"
            "1 1 5.0 4\n");
  expectError("coefficients in the wrong order","something strange about the coefficient file",[&]() {
    CoeffsVector bad("coeffs", {"a","b"}, {3,2}, comm);
    bad.readFromFile("coeffs-repeated.data");
  });
}

static void testMatrix(Communicator& comm) {
  ofs<<"# CoeffsMatrix"<<std::endl;
  CoeffsMatrix d("hessian", {"a"}, {3}, comm, true);
  CoeffsMatrix f("matrix", {"a"}, {3}, comm, false);
  check(d.isDiagonal() && d.getSize()==3,"diagonal matrix size");
  check(!f.isDiagonal() && f.getSize()==6,"full (symmetric) matrix size");
  check(d.getMatrixIndex(2,2)==2,"diagonal matrix index");
  check(f.getMatrixIndex(0,0)==0 && f.getMatrixIndex(0,1)==1 && f.getMatrixIndex(0,2)==2 &&
        f.getMatrixIndex(1,1)==3 && f.getMatrixIndex(1,2)==4 && f.getMatrixIndex(2,2)==5,"full matrix index, upper triangle");
  check(f.getMatrixIndex(1,0)==1 && f.getMatrixIndex(2,0)==2 && f.getMatrixIndex(2,1)==4,"full matrix index, symmetric");

  // element access
  f.setValue(2,0,7.0);
  check(f.getValue(0,2)==7.0,"setValue/getValue are symmetric");
  f.setValue({1}, {2},3.0);
  f.addToValue({2}, {1},1.0);
  f.addToValue(1,1,2.0);
  f(0,0)=1.0;
  f(std::vector<unsigned>({0}),std::vector<unsigned>({1}))=4.0;
  const CoeffsMatrix& cf=f;
  check(f.getValue({2}, {1})==4.0 && cf(1,2)==4.0 && cf(std::vector<unsigned>({1}),std::vector<unsigned>({1}))==2.0,"element access");
  checkData("element access, data",f.getDataAsVector(), {1,4,7,2,4,0});

  // matrix times vector
  CoeffsVector c("c", {"a"}, {3}, comm);
  c=std::vector<double>({1,1,2});
  f=std::vector<double>({1,2,3,4,5,6});
  checkData("full matrix * vector",(f*c).getDataAsVector(), {9,16,20});
  d=std::vector<double>({2,3,4});
  checkData("diagonal matrix * vector",(d*c).getDataAsVector(), {2,3,8});
  CoeffsVector c4("c4", {"a"}, {4}, comm);
  expectError("matrix * vector with the wrong size","wrong size",[&]() {
    CoeffsVector tmp=f*c4;
  });

  // arithmetic
  const std::vector<double> d1= {1,2,3,4,5,6};
  const std::vector<double> d2= {6,5,4,3,2,1};
  const std::vector<double> x= {1,0,1,0,1,0};
  CoeffsMatrix g("g", {"a"}, {3}, comm, false);
  g.setValues(d2);
  checkData("double*M",(2.0*f).getDataAsVector(), {2,4,6,8,10,12});
  checkData("M*double",(f*2.0).getDataAsVector(), {2,4,6,8,10,12});
  checkData("M*M (element-wise)",(f*g).getDataAsVector(), {6,10,12,12,10,6});
  checkData("unary +",(+f).getDataAsVector(),d1);
  checkData("unary -",(-f).getDataAsVector(), {-1,-2,-3,-4,-5,-6});
  checkData("M+double",(f+1.0).getDataAsVector(), {2,3,4,5,6,7});
  checkData("double+M",(1.0+f).getDataAsVector(), {2,3,4,5,6,7});
  checkData("M-double",(f-1.0).getDataAsVector(), {0,1,2,3,4,5});
  checkData("double-M",(1.0-f).getDataAsVector(), {0,-1,-2,-3,-4,-5});
  checkData("M+vector",(f+x).getDataAsVector(), {2,2,4,4,6,6});
  checkData("vector+M",(x+f).getDataAsVector(), {2,2,4,4,6,6});
  checkData("M-vector",(f-x).getDataAsVector(), {0,2,2,4,4,6});
  checkData("vector-M",(x-f).getDataAsVector(), {0,-2,-2,-4,-4,-6});
  checkData("M+M",(f+g).getDataAsVector(), {7,7,7,7,7,7});
  checkData("M-M",(f-g).getDataAsVector(), {-5,-3,-1,1,3,5});
  CoeffsMatrix a(f);
  a+=1.0;
  a-=0.5;
  a+=x;
  a-=d2;
  a+=g;
  a-=f;
  a*=g;
  a*=2.0;
  checkData("compound assignments",a.getDataAsVector(), {18,5,12,3,6,1});
  a.addToValues(1.0);
  a.subtractFromValues(0.5);
  a.addToValues(x);
  a.subtractFromValues(x);
  a.addToValues(f);
  a.subtractFromValues(g);
  a.scaleAllValues(0.5);
  checkData("addToValues, subtractFromValues, scaleAllValues",a.getDataAsVector(), {6.75,1.25,5.75,2.25,4.75,3.25});
  a=2.0;
  checkData("operator=(double)",a.getDataAsVector(),std::vector<double>(6,2.0));
  a.setValues(f);
  checkData("setValues(matrix)",a.getDataAsVector(),d1);
  a.setValues(3.0);
  a.setAllValuesToZero();
  checkData("setAllValuesToZero",a.getDataAsVector(),std::vector<double>(6,0.0));
  a.setValues(3.0);
  a.clear();
  checkData("clear",a.getDataAsVector(),std::vector<double>(6,0.0));
  expectError("setValues with the wrong size","Incorrect size",[&]() {
    a.setValues(std::vector<double>(3,0.0));
  });
  expectError("addToValues with the wrong size","Incorrect size",[&]() {
    a.addToValues(d);
  });
  expectError("subtractFromValues with the wrong size","Incorrect size",[&]() {
    a.subtractFromValues(std::vector<double>(3,0.0));
  });
  expectError("M*=M with the wrong size","do not have the same size",[&]() {
    a*=d;
  });

  // shapes
  CoeffsMatrix f4("f4", {"a"}, {4}, comm, false);
  check(f.sameShape(g) && CoeffsMatrix::sameShape(f,d) && !f.sameShape(f4),"sameShape (matrices)");
  check(f.sameShape(c) && CoeffsMatrix::sameShape(c,f) && CoeffsMatrix::sameShape(f,c) && !f4.sameShape(c) && c.sameShape(f),"sameShape (matrix and vector)");
  CoeffsMatrix fromvec("fromvec", &c, comm, false);
  check(fromvec.getLabel()=="fromvec" && fromvec.getSize()==6 && fromvec.sameShape(c),"CoeffsMatrix from a CoeffsVector");
  CoeffsVector fromMat("fromMat", &f, comm);
  check(fromMat.getLabel()=="fromMat" && fromMat.getSize()==3 && fromMat.sameShape(f),"CoeffsVector from a CoeffsMatrix");

  // statistics and averaging
  CoeffsMatrix n("n", {"a"}, {3}, comm, false);
  n=std::vector<double>({-3,-1,-7,-2,-5,-4});
  checkValue("getMinValue",f.getMinValue(),1);
  checkValue("getMaxValue",f.getMaxValue(),6);
  checkValue("getMaxValue, all values negative",n.getMaxValue(),-1);
  CoeffsMatrix f1(f), g1(g), n1(n);
  CoeffsMatrix::averageMatrices(f1,g1);
  checkData("averageMatrices (pair)",g1.getDataAsVector(),std::vector<double>(6,3.5));
  f1=d1;
  g1=d2;
  CoeffsMatrix::averageMatrices({&f1,&g1,&n1});
  const std::vector<double> mean3= {4.0/3,2,0,5.0/3,2.0/3,1};
  checkData("averageMatrices (set)",n1.getDataAsVector(),mean3);
  expectError("averageMatrices with different shapes","same shape",[&]() {
    CoeffsMatrix::averageMatrices(f,f4);
  });
  expectError("averageMatrices (set) with different shapes","same shape",[&]() {
    CoeffsMatrix::averageMatrices({&f,&f4});
  });
  CoeffsMatrix av("aver", {"a"}, {3}, comm, false);
  av.addToAverage(f);
  av.addToAverage(g);
  av.addToAverage(n);
  checkData("addToAverage",av.getDataAsVector(),mean3);
  av.resetAveraging();
  av.setupExponentiallyDecayingAveraging(2);
  av.addToAverage(f);
  av.addToAverage(g);
  av.addToAverage(n);
  checkData("addToAverage, exponentially decaying",av.getDataAsVector(), {0.25,1.25,-1.75,0.75,-0.75,-0.25});
  av.turnOffExponentiallyDecayingAveraging();
  av.resetAveragingCounter();
  av.addToAverage(f);
  checkData("addToAverage, decay off and counter reset",av.getDataAsVector(),d1);
  CoeffsMatrix r1("r1", {"a"}, {3}, comm, false);
  CoeffsMatrix r2("r2", {"a"}, {3}, comm, false);
  r1.randomizeValuesGaussian(4321);
  r2.randomizeValuesGaussian(-4321);
  check(r1.getDataAsVector()==r2.getDataAsVector() && r1.getMaxValue()!=r1.getMinValue(),"randomizeValuesGaussian");
  CoeffsMatrix m(f);
  m.sumCommMPI();
  m.sumCommMPI(comm);
  m.sumMultiSimCommMPI(comm);
  checkData("sumCommMPI, sumMultiSimCommMPI (serial)",m.getDataAsVector(),d1);
  check(&m.getCommunicator()==&comm,"getCommunicator");

  // files
  CoeffsMatrix d2d("hessian", {"a","b"}, {2,2}, comm, true, true);
  d2d=std::vector<double>({1,2,3,4});
  d2d.setIterationCounterAndTime(7,1.5);
  d2d.writeToFile("matrix-diagonal.data");
  f.writeToFile("matrix-full.data");
  f*=2.0;
  f.writeToFile("matrix-full.data",true);
}

int main() {
  ofs.open("logfile");
  Communicator comm;
  testBase(comm);
  testVectorArithmetic(comm);
  testVectorStatistics(comm);
  testVectorFiles(comm);
  testMatrix(comm);
  return 0;
}
