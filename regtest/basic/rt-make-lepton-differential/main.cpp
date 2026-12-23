#ifdef LEPTON_DIFFERENTIAL_SOURCE_HEADERS
#include "lepton/Lepton.h"
#include "tools/LeptonWorkspace.h"
#else
#include "plumed/lepton/Lepton.h"
#ifndef LEPTON_DIFFERENTIAL_LEGACY
#include "plumed/tools/LeptonWorkspace.h"
#endif
#endif
#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <exception>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <random>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <thread>
#include <type_traits>
#include <utility>
#include <vector>

using namespace PLMD::lepton;

namespace {
using Variables = std::map<std::string,double>;

struct Options {
  std::uint64_t seed = 1765;
  unsigned count = 32;
  unsigned depth = 3;
  unsigned threads = 4;
  unsigned repeats = 16;
  int selectedCase = -1;
};

struct Case {
  std::string formula;
  unsigned variables = 1;
  bool special = false;
  bool derivatives = true;
};

struct KnownDifferences {
  unsigned minMax = 0;
  unsigned zeroNegation = 0;
};

const std::array<std::string,5> names = {"x", "y", "z", "u", "v"};

const char* architecture() {
#if defined(__aarch64__) || defined(_M_ARM64)
  return "ARM64";
#elif defined(_WIN64)
  return "Windows x64";
#elif defined(__x86_64__)
  return "x86-64 System V";
#else
  return "other";
#endif
}

bool same(double expected, double actual) {
  if(std::isnan(expected) || std::isnan(actual)) {
    return std::isnan(expected) && std::isnan(actual);
  }
  if(expected == actual) {
    return expected != 0 || std::signbit(expected) == std::signbit(actual);
  }
  if(!std::isfinite(expected) || !std::isfinite(actual)) {
    return false;
  }
  return std::abs(expected-actual) <= 2e-12+2e-11*std::max(std::abs(expected),std::abs(actual));
}

class LinearProbe : public CustomFunction {
  int arity;
public:
  explicit LinearProbe(int arity) : arity(arity) {}
  int getNumArguments() const override {
    return arity;
  }
  double evaluate(const double* args) const override {
    double sum = 0.125;
    for(int i=0; i<arity; ++i) {
      sum += (i+1)*args[i]/arity;
    }
    return sum;
  }
  double evaluateDerivative(const double*, const int* order) const override {
    int total = 0;
    int index = 0;
    for(int i=0; i<arity; ++i) {
      total += order[i];
      if(order[i]) {
        index = i;
      }
    }
    return total == 1 ? double(index+1)/arity : 0;
  }
  CustomFunction* clone() const override {
    return new LinearProbe(*this);
  }
};

std::string randomExpression(std::mt19937_64& random, unsigned depth, unsigned variables) {
  if(!depth || random()%5 == 0) {
    if(variables && random()%4 != 0) {
      return names[random()%variables];
    }
    return std::to_string(1+random()%7)+"/8";
  }
  const auto left = "("+randomExpression(random,depth-1,variables)+")";
  switch(random()%12) {
  case 0:
    return "sin"+left;
  case 1:
    return "erf"+left;
  case 2:
    return "sech"+left;
  case 3:
    return "sqrt(1+square"+left+")";
  case 4:
    return "log(1+square"+left+")";
  case 5:
    return "exp(-square"+left+")";
  case 6:
    return left+"^3+"+left+"^5+"+left+"^7";
  case 7:
    return left+"^(-2)+"+left+"^(-3)";
  default:
    break;
  }
  const auto right = "("+randomExpression(random,depth-1,variables)+")";
  switch(random()%4) {
  case 0:
    return left+"+"+right;
  case 1:
    return left+"-"+right;
  case 2:
    return left+"*"+right;
  default:
    return left+"/(1+square"+right+")";
  }
}

std::vector<Case> makeCases(const Options& options) {
  std::vector<Case> cases = {
    {"3.25", 0}, {"x*0+2",1,true}, {"x"}, {"-x",1,true}, {"x+y",2}, {"x-y",2}, {"x*y",2}, {"x/y",2},
    {"x^y",2}, {"x^2+x^3+x^4+x^7"}, {"x^(-2)+x^(-3)+x^(-6)"}, {"x^1.5"},
    {"sqrt(x)"}, {"exp(x)"}, {"log(x)"}, {"sin(x)"}, {"cos(x)"}, {"tan(x)"},
    {"sec(x)"}, {"csc(x)"}, {"cot(x)"}, {"asin(x)"}, {"acos(x)"}, {"atan(x)"},
    {"atan2(x,y)",2}, {"sinh(x)"}, {"cosh(x)"}, {"tanh(x)"}, {"acot(x)"},
    {"asec(x)"}, {"acsc(x)"}, {"coth(x)"}, {"sech(x)"}, {"csch(x)"}, {"asinh(x)"},
    {"acosh(x)"}, {"atanh(x)"}, {"acoth(x)"}, {"asech(x)"}, {"acsch(x)"},
    {"erf(x)"}, {"erfc(x)"}, {"step(x)"}, {"delta(x)"}, {"nandelta(x)"},
    {"square(x)"}, {"cube(x)"}, {"recip(x)"}, {"min(x,y)",2}, {"max(x,y)",2}, {"abs(x)"},
    {"floor(x)"}, {"ceil(x)"}, {"select(x,y,z)",3}, {"probe(1,x,y)",2},
    {"erf(x)+erfc(x)+atan2(y,x)+asinh(x)+sqrt(1+x*x)",2},
    {"select(x,y,z)",3,true}, {"step(x)",1,true}, {"delta(x)",1,true},
    {"nandelta(x)",1,true}, {"abs(x)",1,true}, {"min(x,y)",2,true}, {"max(x,y)",2,true},
    {"x^(-3)",1,true}, {"x^2+x^4+x^6",1,true}, {"sqrt(x)",1,true},
    {"log(x)",1,true}, {"asin(x)",1,true}, {"acosh(x)",1,true}, {"atan2(x,y)",2,true},
    {"erf(x)+erfc(y)",2,true}
  };
  // All 48 results must remain live across the C++ calls which compute later arguments.
  std::string wide = "wide(";
  for(unsigned i=0; i<48; ++i) {
    const auto n = std::to_string(i+1);
    if(i) {
      wide += ',';
    }
    wide += "erf(sin(x+"+n+"/64))+exp(cos(y-"+n+"/128))/16";
  }
  cases.push_back({wide+")",2,false,false});
  std::string deep = "x";
  for(unsigned i=0; i<24; ++i) {
    deep = "erf("+deep+"+y/64)";
  }
  cases.push_back({deep,2,false,false});

  std::mt19937_64 random(options.seed);
  for(unsigned i=0; i<options.count; ++i) {
    const unsigned variables = i%(names.size()+1);
    cases.push_back({randomExpression(random,options.depth,variables),variables});
  }
  return cases;
}

std::vector<Variables> inputs(const Case& test, std::uint64_t seed) {
  std::mt19937_64 random(seed);
  const double infinity = std::numeric_limits<double>::infinity();
  const double nan = std::numeric_limits<double>::quiet_NaN();
  const std::vector<double> edges = {-0.0,0.0,-infinity,infinity,nan,
                                     std::nextafter(0.0,-1.0),std::nextafter(0.0,1.0),
                                     -1.0,1.0,std::nextafter(-1.0,-2.0),std::nextafter(1.0,0.0),
                                     std::nextafter(1.0,2.0),-0.5,0.5
                                    };
  std::vector<Variables> result(test.special ? edges.size()*2 : 8);
  for(unsigned i=0; i<result.size(); ++i) {
    for(unsigned j=0; j<test.variables; ++j) {
      result[i][names[j]] = test.special ? edges[(i+j*(i<edges.size() ? 3 : 1))%edges.size()]
                            : (static_cast<int>(random()%4095)-2047)/1024.0;
    }
    if(test.special && i==edges.size() && test.variables>1) {
      result[i]["x"] = 0.0;
      result[i]["y"] = -0.0;
    }
  }
  return result;
}

class Trial {
  const Options& options;
  const Case& test;
  int index;
  std::string derivative;
  bool jit;
public:
  Trial(const Options& options, const Case& test, int index, std::string derivative, bool jit)
    : options(options), test(test), index(index), derivative(std::move(derivative)), jit(jit) {}

  [[noreturn]] void fail(const std::string& path, const Variables& values,
                         double expected, double actual) const {
    std::ostringstream message;
    message << std::setprecision(17) << architecture() << ' ' << (jit ? "AsmJit" : "interpreter")
            << " seed=" << options.seed;
    if(index>=0) {
      message << " case=" << index;
    }
    message << " derivative=" << derivative
            << " path=" << path << "\nexpression=" << test.formula << "\ninputs=";
    for(const auto& [name,value] : values) {
      message << name << '=' << value << ' ';
    }
    message << "\nexpected=" << expected << " actual=" << actual
            << "\nreplay: PLUMED_USE_ASMJIT=" << (jit ? "yes" : "no") << " <test executable>"
            << " --seed " << options.seed << " --count " << options.count
            << " --depth " << options.depth << " --threads " << options.threads << " --repeats " << options.repeats;
    if(index>=0) {
      message << " --case " << index;
    }
    throw std::runtime_error(message.str());
  }

  void check(const std::string& path, const Variables& values, double expected, double actual) const {
    if(!same(expected,actual)) {
      fail(path,values,expected,actual);
    }
  }
};

// These are the established native min/max instruction semantics. Keep the
// exception confined to these two operations and still check the new APIs
// against the platform result, including the sign of zero.
double minMaxReference(double x, double y, bool minimum, double reference) {
#if defined(__aarch64__) || defined(_M_ARM64)
  if(std::isnan(x) || std::isnan(y)) {
    return std::numeric_limits<double>::quiet_NaN();
  }
  if(x==0 && y==0) {
    const bool negative = minimum ? std::signbit(x)||std::signbit(y)
                          : std::signbit(x)&&std::signbit(y);
    return negative ? -0.0 : 0.0;
  }
#elif defined(__x86_64__) || defined(_M_X64)
  static_cast<void>(minimum);
  if(std::isnan(x) || std::isnan(y) || x==y) {
    return y;
  }
#else
  static_cast<void>(x);
  static_cast<void>(y);
  static_cast<void>(minimum);
#endif
  return reference;
}

#if defined(__x86_64__) || defined(_M_X64)
// The existing x86 JIT negates by subtracting from +0. Reevaluate the tree
// with that one substitution to check whether it explains a zero-sign change.
double evaluateWithX86Negation(const ExpressionTreeNode& node, const Variables& values) {
  const auto& children = node.getChildren();
  std::vector<double> args(std::max(std::size_t{1},children.size()));
  for(std::size_t i=0; i<children.size(); ++i) {
    args[i] = evaluateWithX86Negation(children[i],values);
  }
  const auto& operation = node.getOperation();
  if(operation.getId()==Operation::NEGATE && args[0]==0.0) {
    return 0.0;
  }
  return operation.evaluate(args.data(),values);
}
#endif

#ifndef LEPTON_DIFFERENTIAL_LEGACY
static_assert(!std::is_copy_constructible_v<CompiledUnaryExpression>);
static_assert(!std::is_move_constructible_v<CompiledUnaryExpression>);
static_assert(!std::is_copy_constructible_v<CompiledArgumentExpression>);
static_assert(!std::is_move_constructible_v<CompiledArgumentExpression>);

class GuardedBuffer {
  static constexpr std::size_t guard = 4;
  static constexpr double canary = 0x1.abc02f51p+87;
  std::vector<double> storage;
public:
  explicit GuardedBuffer(std::size_t size) : storage(size+2*guard,canary) {}

  double* reset(double poison) {
    std::fill(storage.begin()+guard,storage.end()-guard,poison);
    return storage.size()==2*guard ? nullptr : storage.data()+guard;
  }

  void check() const {
    for(std::size_t i=0; i<guard; ++i) {
      if(storage[i]!=canary || storage[storage.size()-i-1]!=canary) {
        throw std::runtime_error("Lepton wrote outside its advertised scratch buffer");
      }
    }
  }
};

void checkShared(const Trial& trial, const ParsedExpression& expression, const Options& options,
                 const std::vector<Variables>& points, const std::vector<double>& expected,
                 const std::set<std::string>& used, unsigned variables, bool jit, bool concurrent,
                 bool wide) {
  using PLMD::LeptonWorkspace;
  const std::vector<std::string> ordered(names.begin(),names.begin()+variables);
  std::vector<std::string> sparse(9,"unused");
  for(auto it=ordered.rbegin(); it!=ordered.rend(); ++it) {
    sparse.push_back(*it);
    sparse.emplace_back("unused");
  }
  if(variables) {
    sparse.push_back(ordered.front());
  }

  const CompiledArgumentExpression packed(expression,ordered);
  const CompiledArgumentExpression scattered(expression,sparse);
  std::unique_ptr<CompiledUnaryExpression> unary;
  if(used.size()<=1) {
    unary = std::make_unique<CompiledUnaryExpression>(expression);
  }
  if((packed.workspaceSize()==0)!=jit || (scattered.workspaceSize()==0)!=jit ||
      (unary && (unary->workspaceSize()==0)!=jit)) {
    throw std::runtime_error("Requested backend did not produce the expected interpreter workspace requirement");
  }
  if(wide && ((!jit && scattered.workspaceSize()<=256) || scattered.argumentBufferSize()!=48)) {
    throw std::runtime_error("The wide probe must exercise the heap scratch path");
  }

  const auto exercise = [&](unsigned worker, unsigned repeats) {
    GuardedBuffer unaryWork(unary ? unary->workspaceSize() : 0);
    GuardedBuffer unaryArgs(unary ? unary->argumentBufferSize() : 0);
    GuardedBuffer packedWork(packed.workspaceSize()), packedArgs(packed.argumentBufferSize());
    std::array<GuardedBuffer,2> arrayWork{GuardedBuffer(scattered.workspaceSize()),
                                          GuardedBuffer(scattered.workspaceSize())};
    std::array<GuardedBuffer,2> arrayArgs{GuardedBuffer(scattered.argumentBufferSize()),
                                          GuardedBuffer(scattered.argumentBufferSize())};
    std::vector<double> denseValues(ordered.size());
    std::vector<double> scatteredValues(sparse.size(),-481.25);
    for(unsigned i=0; i<repeats; ++i) {
      const auto point = (i+worker*3)%points.size();
      const auto& values = points[point];
      for(unsigned j=0; j<ordered.size(); ++j) {
        denseValues[j] = values.at(ordered[j]);
      }
      for(unsigned j=0; j<sparse.size(); ++j) {
        const auto value = values.find(sparse[j]);
        if(value!=values.end()) {
          scatteredValues[j] = value->second;
        }
      }
      if(variables) {
        scatteredValues[9+2*(variables-1)] = 127.5; // Last occurrence supplies the live input.
      }
      const auto slot = i%2;
      const double poison = slot ? -0x1.7p+12 : std::numeric_limits<double>::quiet_NaN();
      trial.check("ordered input",values,expected[point],
                  packed.evaluate(denseValues.data(),packedWork.reset(poison),jit ? nullptr : packedArgs.reset(poison)));
      packedWork.check();
      packedArgs.check();
      trial.check("sparse and duplicate input",values,expected[point],
                  scattered.evaluate(scatteredValues.data(),arrayWork[slot].reset(poison),
                                     jit ? nullptr : arrayArgs[slot].reset(poison)));
      arrayWork[slot].check();
      arrayArgs[slot].check();
      if(unary) {
        const double x = used.empty() ? poison : values.at(*used.begin());
        trial.check("unary input",values,expected[point],
                    unary->evaluate(x,unaryWork.reset(poison),jit ? nullptr : unaryArgs.reset(poison)));
        unaryWork.check();
        unaryArgs.check();
      }
      if(concurrent) {
        auto value = LeptonWorkspace::withScratch(scattered.workspaceSize(), scattered.argumentBufferSize(),
        [&](double* workspace, double* arguments) {
          return scattered.evaluate(scatteredValues.data(), workspace, arguments);
        });
        trial.check("LeptonWorkspace",values,expected[point],value);
      }
    }
  };
  exercise(0,points.size());
  if(concurrent) {
    std::atomic<bool> start{false};
    std::atomic<unsigned> ready{0};
    std::vector<std::exception_ptr> errors(options.threads);
    std::vector<std::thread> threads;
    threads.reserve(options.threads);
    try {
      for(unsigned i=0; i<options.threads; ++i) {
        threads.emplace_back([&,i] {
          ready.fetch_add(1,std::memory_order_relaxed);
          while(!start.load(std::memory_order_acquire)) {
            std::this_thread::yield();
          }
          try {
            exercise(i,options.repeats);
          } catch(...) {
            errors[i]
            = std::current_exception();
          }
        });
      }
    } catch(...) {
      start.store(true,std::memory_order_release);
      for(auto& thread : threads) {
        thread.join();
      }
      throw;
    }
    while(ready.load(std::memory_order_relaxed)!=options.threads) {
      std::this_thread::yield();
    }
    start.store(true,std::memory_order_release);
    for(auto& thread : threads) {
      thread.join();
    }
    for(const auto& error : errors) {
      if(error) {
        std::rethrow_exception(error);
      }
    }
  }
}

class ReentrantProbe : public CustomFunction {
  const CompiledUnaryExpression* inner;
public:
  explicit ReentrantProbe(const CompiledUnaryExpression& inner) : inner(&inner) {}
  int getNumArguments() const override {
    return 1;
  }
  double evaluate(const double* args) const override {
    if(inner->workspaceSize()==0) {
      return inner->evaluate(args[0],nullptr,nullptr);
    }
    GuardedBuffer workspace(inner->workspaceSize()), arguments(inner->argumentBufferSize());
    return inner->evaluate(args[0],workspace.reset(99.0),arguments.reset(99.0));
  }
  double evaluateDerivative(const double*, const int*) const override {
    throw std::logic_error("The reentrant probe is evaluated only as a value");
  }
  CustomFunction* clone() const override {
    return new ReentrantProbe(*this);
  }
};

void checkReentrant(const Options& options, bool jit) {
  const CompiledUnaryExpression inner(Parser::parse("square(x)+erf(x)"));
  const Case test{"erf(y)+nested(x)*x+atan2(y,x)",2,false,false};
  // The parsed expression and the original CustomFunction are gone before the
  // generated code runs. Only the cloned, read-only callback remains.
  const auto outer = [&] {
    ReentrantProbe probe(inner);
    return CompiledArgumentExpression(Parser::parse(test.formula,{{"nested",&probe}}),{"y","x"});
  }();
  const Trial trial(options,test,-1,"reentrant value",jit);
  GuardedBuffer workspace(outer.workspaceSize()), arguments(outer.argumentBufferSize());
  for(double x : {
        -1.0,0.25,0.75,2.0
        }) {
    const double y = x+0.125;
    const double values[] = {y,x};
    const double expected = std::erf(y)+(x*x+std::erf(x))*x+std::atan2(y,x);
    trial.check("nested fallback", {{"x",x},{"y",y}},expected,
    outer.evaluate(values,workspace.reset(-5.0),jit ? nullptr : arguments.reset(31.0)));
    workspace.check();
    arguments.check();
  }
}

void checkLargeJitStack(bool spill) {
  // 512 doubles fill a page by themselves. With 510 distinct arguments, the
  // scratch is slightly smaller but keeping the arguments live adds spills.
  const int arity = spill ? 510 : 512;
  LinearProbe probe(arity);
  std::string formula = "probe(";
  for(int i=0; i<arity; ++i) {
    if(i>0) {
      formula += ',';
    }
    formula += "x";
    if(spill) {
      formula += "+" + std::to_string(i);
    }
  }
  formula += ')';
  const auto parsed = Parser::parse(formula, {{"probe",&probe}});
  const CompiledUnaryExpression unary(parsed);
  const CompiledArgumentExpression array(parsed, {"unused","x"});
  auto bound = parsed.createCompiledExpression();
  if(unary.workspaceSize()!=0 || array.workspaceSize()!=0) {
    throw std::runtime_error("A large JIT frame must still use generated code");
  }
  const double values[] = {7.0,0.25};
  bound.getVariableReference("x") = values[1];
  const auto expected = parsed.evaluate({{"x",values[1]}});
  if(!same(expected,unary.evaluate(values[1],nullptr,nullptr)) ||
      !same(expected,array.evaluate(values,nullptr,nullptr)) ||
      !same(expected,bound.evaluate())) {
    throw std::runtime_error("Large JIT frame produced an incorrect result");
  }
}

void checkGaussianSum(bool jit) {
  const double values[] = {0.25,0.5};
  std::string formula = "0";
  double expectedValue = 0;
  double expectedDerivative = 0;
  for(int i=1; i<=96; ++i) {
    const double amplitude = 0.5+0.001*i;
    const double widthX = 0.8+0.002*i;
    const double widthY = 0.7+0.001*i;
    const double centerX = 0.01*i;
    const double centerY = 0.015*i;
    formula += "+" + std::to_string(amplitude) + "*exp(-" +
               std::to_string(widthX) + "*(x-" + std::to_string(centerX) + ")^2-" +
               std::to_string(widthY) + "*(y-" + std::to_string(centerY) + ")^2)";
    const double dx = values[0]-centerX;
    const double dy = values[1]-centerY;
    const double term = amplitude*std::exp(-widthX*dx*dx-widthY*dy*dy);
    expectedValue += term;
    expectedDerivative -= 2*widthX*dx*term;
  }
  const auto parsed = Parser::parse(formula);
  const auto derivative = parsed.differentiate("x");
  const CompiledArgumentExpression valueCode(parsed, {"x","y"});
  const CompiledArgumentExpression derivativeCode(derivative, {"x","y"});
  const auto check = [&](const CompiledArgumentExpression& compiled, double expected) {
    if((compiled.workspaceSize()==0)!=jit) {
      throw std::runtime_error("Unexpected backend for the Gaussian sum");
    }
    const auto evaluate = [&](double* work, double* args) {
      return compiled.evaluate(values,work,args);
    };
    const double observed = jit ? evaluate(nullptr,nullptr)
                            : PLMD::LeptonWorkspace::withScratch(compiled.workspaceSize(),compiled.argumentBufferSize(),evaluate);
    if(!same(expected,observed)) {
      throw std::runtime_error("Gaussian sum produced an incorrect result");
    }
  };
  check(valueCode,expectedValue);
  check(derivativeCode,expectedDerivative);
}
#endif

void checkLegacyLifetime(const Options& options, bool jit) {
  const Case test{"erf(x)+y*x",2,false,false};
  CompiledExpression assigned;
  auto copy = [&] {
    const auto source = Parser::parse(test.formula).createCompiledExpression();
    assigned = source;
    return CompiledExpression(source);
  }();
  double x = 0.25;
  double y = -2.0;
  std::map<std::string,double*> external{{"x",&x},{"y",&y}};
  copy.setVariableLocations(external);
  const Trial trial(options,test,-1,"legacy lifetime",jit);
  for(double value : {
        0.25,-0.75,1.0
      }) {
    x = value;
    assigned.getVariableReference("x") = x;
    assigned.getVariableReference("y") = y;
    const double expected = std::erf(x)+y*x;
    trial.check("legacy copied and externally bound", {{"x",x},{"y",y}},expected,copy.evaluate());
    trial.check("legacy assigned and internally bound", {{"x",x},{"y",y}},expected,assigned.evaluate());
  }
}

void runCase(const Case& test, const Options& options, unsigned index, bool jit, KnownDifferences& knownDifferences) {
  LinearProbe probe(3), wide(48);
  const auto parsed = Parser::parse(test.formula, {{"probe",&probe},{"wide",&wide}});
  std::vector<std::pair<ParsedExpression,std::string>> variants{{parsed,"value"}};
  if(test.derivatives && test.variables) {
    auto first = parsed.differentiate("x");
    variants.emplace_back(first,"dx");
    variants.emplace_back(first.differentiate("x"),"dxx");
    if(test.variables>1) {
      variants.emplace_back(first.differentiate("y"),"dxy");
    }
  }
  const auto points = inputs(test,options.seed+index);
  for(const auto& [expression,derivative] : variants) {
    const auto optimized = expression.optimize();
    auto legacy = optimized.createCompiledExpression();
    const Trial trial(options,test,index,derivative,jit);
    std::vector<double> expected;
    for(const auto& point : points) {
      double reference = optimized.evaluate(point);
      if(jit && test.special && derivative=="value" && (test.formula=="min(x,y)" || test.formula=="max(x,y)")) {
        const double native = minMaxReference(point.at("x"),point.at("y"),test.formula=="min(x,y)",reference);
        knownDifferences.minMax += !same(native,reference);
        reference = native;
      }
      for(const auto& name : legacy.getVariables()) {
        legacy.getVariableReference(name) = point.at(name);
      }
      const double bound = legacy.evaluate();
#if defined(__x86_64__) || defined(_M_X64)
      if(jit && reference==0.0 && bound==0.0 && !same(reference,bound)) {
        const double native = evaluateWithX86Negation(optimized.getRootNode(),point);
        if(same(native,bound)) {
          ++knownDifferences.zeroNegation;
          reference = native;
        }
      }
#endif
      trial.check("legacy vs optimized parse tree",point,reference,bound);
      expected.push_back(reference);
    }
#ifndef LEPTON_DIFFERENTIAL_LEGACY
    const bool wide = test.formula.rfind("wide(",0)==0;
    checkShared(trial,optimized,options,points,expected,legacy.getVariables(),test.variables,jit,
                derivative=="value" && (index%13==0 || wide),wide);
#endif
  }
}

Options parseOptions(int argc,char** argv) {
  Options options;
  for(int i=1; i<argc; i+=2) {
    if(i+1==argc) {
      throw std::runtime_error("Expected a value after "+std::string(argv[i]));
    }
    const std::string flag(argv[i]);
    const std::string argument(argv[i+1]);
    if(argument.empty() || argument.find_first_not_of("0123456789")!=std::string::npos) {
      throw std::runtime_error("Expected an unsigned decimal integer after "+flag);
    }
    const auto value = std::stoull(argument);
    if(flag=="--seed") {
      options.seed = value;
    } else if(flag=="--count" && value<=100000) {
      options.count = value;
    } else if(flag=="--depth" && value<=8) {
      options.depth = value;
    } else if(flag=="--threads" && value>0 && value<=128) {
      options.threads = value;
    } else if(flag=="--repeats" && value>0 && value<=1000000) {
      options.repeats = value;
    } else if(flag=="--case" && value<100100) {
      options.selectedCase = value;
    } else {
      throw std::runtime_error("Unknown flag or out-of-range value for "+flag);
    }
  }
  return options;
}
}

int main(int argc,char** argv) {
  try {
    const auto options = parseOptions(argc,argv);
    const char* setting = std::getenv("PLUMED_USE_ASMJIT");
    const bool requestedJit = setting && std::string(setting)=="yes";
    if(!setting || (std::string(setting)!="yes" && std::string(setting)!="no")) {
      throw std::runtime_error("Set PLUMED_USE_ASMJIT explicitly to yes or no");
    }
    if(useAsmJit()!=requestedJit) {
      throw std::runtime_error("This build cannot provide the requested Lepton configuration");
    }
#ifdef LEPTON_DIFFERENTIAL_LEGACY
    const bool expectJit = requestedJit;
#else
    const bool expectJit = requestedJit && isAsmJitAvailable();
#endif
    if(requestedJit && !expectJit) {
      std::cout << "AsmJit unavailable on this host. Checking interpreter fallback.\n";
    }
    const auto cases = makeCases(options);
    if(options.selectedCase>=0 && static_cast<unsigned>(options.selectedCase)>=cases.size()) {
      throw std::runtime_error("Selected case does not exist");
    }
    KnownDifferences knownDifferences;
    const bool trace = std::getenv("LEPTON_DIFFERENTIAL_TRACE") != nullptr;
    for(unsigned i=0; i<cases.size(); ++i) {
      if(options.selectedCase<0 || static_cast<unsigned>(options.selectedCase)==i) {
        if(trace) {
          std::cerr << "seed=" << options.seed << " case=" << i << " expression=" << cases[i].formula << '\n';
        }
        try {
          runCase(cases[i],options,i,expectJit,knownDifferences);
        } catch(...) {
          std::cerr << architecture() << ' ' << (expectJit ? "AsmJit" : "interpreter")
                    << " seed=" << options.seed << " case=" << i << " expression=" << cases[i].formula << '\n';
          throw;
        }
      }
    }
    if(options.selectedCase<0) {
      checkLegacyLifetime(options,expectJit);
#ifndef LEPTON_DIFFERENTIAL_LEGACY
      checkReentrant(options,expectJit);
      if(expectJit) {
        checkLargeJitStack(false);
        checkLargeJitStack(true);
      }
      checkGaussianSum(expectJit);
#endif
    }
    std::ofstream("output") << "Lepton differential tests passed\n";
    std::cout << architecture() << ' ' << (expectJit ? "AsmJit" : "interpreter") << " seed="
              << options.seed << " cases=" << (options.selectedCase<0 ? cases.size() : 1)
              << " legacy min/max edge differences=" << knownDifferences.minMax
              << " legacy x86 zero-negation differences=" << knownDifferences.zeroNegation << '\n';
  } catch(const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 1;
  }
}
