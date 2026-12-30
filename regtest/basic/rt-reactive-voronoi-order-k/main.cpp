#include "plumed/colvar/ReactiveVoronoiOrderK.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <limits>
#include <stdexcept>
#include <vector>

using Core=PLMD::colvar::ReactiveVoronoiOrderK;
using Method=Core::Method;
using Scores=std::vector<double>;

void near(double a,double b,double tolerance=2e-13) {
  if(!(std::abs(a-b)<=tolerance)) {
    throw std::runtime_error("subset distribution mismatch");
  }
}

template<class F> void rejects(F operation) {
  try {
    operation();
  } catch(const std::logic_error&) {
    return;
  }
  throw std::runtime_error("invalid subset input accepted");
}

// Exhaustively enumerate two groups with two and three centers. A fixed
// subset size makes the first group's count sufficient to identify a pattern.
double reference(unsigned order,const Scores& scores) {
  double z=0;
  std::array<double,3> groups{};
  for(unsigned mask=0; mask<32; ++mask) {
    unsigned count=0, first=0;
    double score=0;
    for(unsigned j=0; j<5; ++j) {
      if(mask&(1u<<j)) {
        ++count;
        first+=(j<2);
        score+=scores[j];
      }
    }
    if(count==order) {
      const double w=std::exp(score);
      z+=w;
      groups[first]+=w;
    }
  }
  double grouped=0;
  for(double x:groups) {
    grouped+=x*x;
  }
  return 1-grouped/(z*z);
}

void test(unsigned order,Method method) {
  Scores scores{0.4,-1,0.4,0,1.7}, grad;
  Core core(order, {2,3});
  const auto v=core.evaluate(scores,method);
  if(v.method!=method) {
    throw std::runtime_error("unexpected fallback");
  }
  near(v.between,reference(order,scores));
  core.pullback(1,grad);
  double sum=0;
  for(unsigned j=0; j<scores.size(); ++j) {
    Scores plus=scores, minus=scores;
    const double step=1e-5;
    plus[j]+=step;
    minus[j]-=step;
    const double diff=reference(order,plus)-reference(order,minus);
    near(grad.at(j),diff/(2*step),1e-9);
    sum+=grad[j];
  }
  near(sum,0);
  for(auto& s:scores) {
    s+=1000;
  }
  near(core.evaluate(scores,method).between,v.between);
  Scores scaled;
  core.pullback(-1.7,scaled);
  for(unsigned j=0; j<grad.size(); ++j) {
    near(scaled.at(j),-1.7*grad[j]);
  }
}

int main() {
  const Method methods[]= {Method::Log,Method::Bernoulli};
  for(const auto method:methods) {
    for(unsigned k=1; k<=5; ++k) {
      test(k,method);
    }
    Scores grad;
    Core one(1, {2,1});
    const double tail=std::log(1e-20);
    const auto tiny=one.evaluate({0,tail,tail},method);
    near(tiny.between,2e-20,1e-33);
    one.pullback(1,grad);
    near(grad.at(0),-2e-20,1e-33);
    Core pair(2, {1,1,1});
    const auto large=pair.evaluate({1e16,0,0},method);
    near(large.between,0.5);
    pair.pullback(1,grad);
    for(double x:grad) {
      near(x,0);
    }
    if(large.method!=Method::Log) {
      throw std::runtime_error("missing range fallback");
    }
  }
  // Visit both weak leaves first so their degree-two product is materialized.
  Core fallback(2, {2,2});
  const auto safe=fallback.evaluate({-300,-300,0,0},Method::Bernoulli);
  const auto retry=fallback.evaluate({-400,-400,0,0},Method::Bernoulli);
  if(safe.method!=Method::Bernoulli || retry.method!=Method::Log) {
    throw std::runtime_error("incorrect intermediate mass guard");
  }
  near(retry.between/std::exp(-400.),8,1e-12);
  const auto reordered=fallback.evaluate({0,0,-400,-400},Method::Bernoulli);
  near(reordered.between/retry.between,1,1e-12);
  rejects([] {Core(0,{1});});
  rejects([] {Core(1,{0,1});});
  rejects([] {Core(3,{2});});
  Core core(1, {1});
  Scores grad;
  rejects([&] {core.pullback(1,grad);});
  near(core.evaluate({0},Method::Log).between,0);
  rejects([&] {core.pullback(std::numeric_limits<double>::infinity(),grad);});
  rejects([&] {core.evaluate({0,1},Method::Log);});
  rejects([&] {core.evaluate({std::numeric_limits<double>::quiet_NaN()},Method::Log);});
  rejects([&] {core.pullback(1,grad);});
  std::ofstream("output")<<"Subset values, derivatives and range guards passed\n";
}
