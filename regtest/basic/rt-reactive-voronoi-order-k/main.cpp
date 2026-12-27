#include "plumed/colvar/ReactiveVoronoiOrderK.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <limits>
#include <stdexcept>
#include <vector>

using Core=PLMD::colvar::ReactiveVoronoiOrderK;
using Q=Core::Quantity;
using Method=Core::Method;
using Scores=std::vector<double>;
using Observables=std::array<double,5>;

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

// Enumerate all subsets of two groups with two and three centers. The
// target pattern fills the first group before using the second.
Observables reference(unsigned order,const Scores& scores,const Scores& direction) {
  double z=0, collision=0, projection=0;
  std::array<double,3> groups{};
  for(unsigned mask=0; mask<32; ++mask) {
    unsigned count=0, first=0;
    double score=0, dot=0;
    for(unsigned j=0; j<5; ++j) {
      if(mask&(1u<<j)) {
        ++count;
        first+=(j<2);
        score+=scores[j];
        dot+=direction[j];
      }
    }
    if(count==order) {
      const double w=std::exp(score);
      z+=w;
      collision+=w*w;
      groups[first]+=w;
      projection+=w*dot;
    }
  }
  double grouped=0;
  for(double x:groups) {
    grouped+=x*x;
  }
  return {std::log(z),groups[std::min(order,2u)]/z,(grouped-collision)/(z*z),
          1-grouped/(z*z),projection/z};
}

void test(unsigned order,Method method) {
  Scores scores{0.4,-1,0.4,0,1.7}, direction{1.2,0.6,-0.2,0,-1.1}, grad;
  const auto first=std::min(order,2u);
  Core core(order, {2,3}, {first,order-first});
  const auto v=core.evaluate(scores,direction,method);
  if(v.method!=method) {
    throw std::runtime_error("unexpected fallback");
  }
  const Observables values{v.logPartition,v.pattern,v.within,v.between,v.projection};
  const auto expected=reference(order,scores,direction);
  const Q outputs[]= {Q::LogPartition,Q::Pattern,Q::Within,Q::Between,Q::Projection};
  Scores combined(scores.size());
  const Observables weights{0.3,-1,2,0.4,-0.7};
  for(unsigned i=0; i<values.size(); ++i) {
    near(values[i],expected[i]);
    core.gradient(outputs[i],grad);
    double sum=0;
    for(unsigned j=0; j<scores.size(); ++j) {
      Scores plus=scores, minus=scores;
      const double step=1e-5;
      plus[j]+=step;
      minus[j]-=step;
      const double diff=reference(order,plus,direction)[i]-reference(order,minus,direction)[i];
      near(grad.at(j),diff/(2*step),1e-9);
      combined[j]+=weights[i]*grad[j];
      sum+=grad[j];
    }
    near(sum,i==0 ? order : 0);
  }
  core.pullback({weights[0],weights[1],weights[2],weights[3],weights[4]},grad);
  for(unsigned j=0; j<scores.size(); ++j) {
    near(grad.at(j),combined[j]);
  }
  for(auto& s:scores) {
    s+=1000;
  }
  const auto shifted=core.evaluate(scores,direction,method);
  near(shifted.logPartition,v.logPartition+1000*order,1e-12);
  near(shifted.pattern,v.pattern);
  near(shifted.between,v.between);
}

int main() {
  const Method methods[]= {Method::Log,Method::Bernoulli};
  for(const auto method:methods) {
    for(unsigned k=1; k<=5; ++k) {
      test(k,method);
    }
    Scores grad;
    Core constant(1, {1,1,1});
    constant.evaluate({0,-0.03,0}, {1e16,1e16,1e16},method);
    constant.gradient(Q::Projection,grad);
    for(double x:grad) {
      near(x,0);
    }
    Core opposite(1, {1,1}, {1,0});
    constexpr double scale=1e308;
    near(opposite.evaluate({0,0}, {scale,-scale},method).projection,0);
    opposite.gradient(Q::Pattern,grad);
    near(grad.at(0),0.25);
    opposite.gradient(Q::Projection,grad);
    // Compare in the original units. The reciprocal of 1e308 is subnormal.
    near(grad.at(0),0.5*scale,2e-13*scale);
    near(grad.at(1),-0.5*scale,2e-13*scale);
    Core one(1, {2,1}, {0,1});
    const double tail=std::log(1e-20);
    const auto tiny=one.evaluate({0,tail,tail}, {},method);
    near(tiny.pattern,1e-20,1e-33);
    near(tiny.within,2e-20,1e-33);
    near(tiny.between,2e-20,1e-33);
    one.gradient(Q::Between,grad);
    near(grad.at(0),-2e-20,1e-33);
    Core pair(2, {1,1,1}, {1,1,0});
    const auto large=pair.evaluate({1e16,0,0}, {},method);
    near(large.pattern,0.5);
    near(large.between,0.5);
    pair.gradient(Q::Pattern,grad);
    near(grad.at(1),0.25);
    if(large.method!=Method::Log) {
      throw std::runtime_error("missing range fallback");
    }
  }
  // Visit both weak leaves first so their degree-two product is materialized.
  Core fallback(2, {4});
  const auto safe=fallback.evaluate({-300,-300,0,0}, {},Method::Bernoulli);
  const auto retry=fallback.evaluate({-400,-400,0,0}, {},Method::Bernoulli);
  if(safe.method!=Method::Bernoulli || retry.method!=Method::Log) {
    throw std::runtime_error("incorrect intermediate mass guard");
  }
  near(retry.within/std::exp(-400.),8,1e-12);
  const auto reordered=fallback.evaluate({0,0,-400,-400}, {},Method::Bernoulli);
  near(reordered.within/retry.within,1,1e-12);
  rejects([] {Core(0,{1});});
  rejects([] {Core(1,{0,1});});
  rejects([] {Core(3,{2});});
  rejects([] {Core(2,{1,2},{2,0});});
  rejects([] {Core(1,{1,2},{0,0});});
  Core core(1, {1});
  Scores grad;
  rejects([&] {core.gradient(Q::LogPartition,grad);});
  near(core.evaluate({0}).logPartition,0);
  rejects([&] {core.gradient(Q::Pattern,grad);});
  rejects([&] {core.pullback({0,0,std::numeric_limits<double>::infinity(),0,0},grad);});
  rejects([&] {core.evaluate({0},{1,2});});
  rejects([&] {core.evaluate({std::numeric_limits<double>::quiet_NaN()});});
  rejects([&] {core.gradient(Q::LogPartition,grad);});
  std::ofstream("output")<<"Subset values, derivatives and range guards passed\n";
}
