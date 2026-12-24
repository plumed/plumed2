/* +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
   Copyright (c) 2026 The plumed team
   (see the PEOPLE file at the root of the distribution for a list of names)

   See http://www.plumed.org for more information.

   This file is part of plumed, version 2.

   plumed is free software: you can redistribute it and/or modify
   it under the terms of the GNU Lesser General Public License as published by
   the Free Software Foundation, either version 3 of the License, or
   (at your option) any later version.

   plumed is distributed in the hope that it will be useful,
   but WITHOUT ANY WARRANTY; without even the implied warranty of
   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
   GNU Lesser General Public License for more details.

   You should have received a copy of the GNU Lesser General Public License
   along with plumed.  If not, see <http://www.gnu.org/licenses/>.
+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++ */
/*
COORDINATION, DHENERGY, LENNARD_JONES and GHBFIX with USEGPU GPU_BACKEND=CUDA (colvar/CoordinationBackend.h).

The calculation is that of CUDACOORDINATION (PairSum.cuh), with the interactions of the CPU (colvar/CoordinationPairs.h).
The cell lists are built with a skin and are updated only when the atoms have moved, with the same result.
*/
#include "colvar/CoordinationBackend.h"
#include "core/Action.h"
#include "tools/Communicator.h"

#include "PairSum.cuh"

#include <cmath>
#include <memory>
#include <type_traits>

namespace PLMD {
namespace colvar {

namespace {

/// The skin of the cell lists, relative to the cutoff: with a larger one the lists are updated
/// less often (on the CPU), but there are more candidates that are not within the cutoff
constexpr double relativeSkin = 0.15;

class CudaCoordinationBackend :
  public CoordinationBackend {
  Action& action;
  int gpu;
  bool singlePrecision=false;
/// One of the two is created at the first step
  std::unique_ptr<GPU::PairSum<double>> doubleSum;
  std::unique_ptr<GPU::PairSum<float>> floatSum;
/// Queues the work. makePair(sum) returns the interaction in the precision of sum, with its arrays on the GPU
  template<typename T,class MakePair>
  void run(std::unique_ptr<GPU::PairSum<T>>& sum,const CoordinationInput& in,MakePair&& makePair,CoordinationResult& result);
  template<typename T>
  void finish(std::unique_ptr<GPU::PairSum<T>>& sum,CoordinationResult& result);
  template<typename T>
  void cancel(std::unique_ptr<GPU::PairSum<T>>& sum);
  template<class MakePair>
  void run(const CoordinationInput& in,MakePair&& makePair,CoordinationResult& result) {
    if(singlePrecision) {
      run(floatSum,in,makePair,result);
    } else {
      run(doubleSum,in,makePair,result);
    }
  }
public:
  explicit CudaCoordinationBackend(Action& action):
    action(action),
    gpu(CUDAHELPERS::chooseGPU(action)) {
    if(gpu<0) {
      plumed_merror("no GPU available");
    }
  }
  bool setSinglePrecision() override {
    singlePrecision=true;
    return true;
  }
  bool onlyRational() const override {
    return true;
  }
  bool asynchronous() const override {
    return true;
  }
  void finish(CoordinationResult& result) override {
    finish(doubleSum,result);
    finish(floatSum,result);
  }
  void cancel() override {
    cancel(doubleSum);
    cancel(floatSum);
  }
  void calculate(const CoordinationInput& in,const CoordinationPair<double>& pair,CoordinationResult& result) override {
    run(in,[&](auto& sum) {
      using T=typename std::decay_t<decltype(sum)>::precision;
      return CoordinationPair<T> {pair.switchingFunction.template convert<T>()};
    },result);
  }
  void calculate(const CoordinationInput&,const AccelerableSwitchPair&,CoordinationResult&) override {
    // see onlyRational()
    plumed_merror("only the RATIONAL switching functions can be used with GPU_BACKEND=CUDA");
  }
  void calculate(const CoordinationInput& in,const DHEnergyPair<double>& pair,CoordinationResult& result) override {
    run(in,[&](auto& sum) {
      using T=typename std::decay_t<decltype(sum)>::precision;
      return DHEnergyPair<T> {T(pair.k),T(pair.prefactor),T(pair.shift),sum.copyParameters(0,pair.charges,in.positions.size())};
    },result);
  }
  void calculate(const CoordinationInput& in,const LennardJonesPair<double>& pair,CoordinationResult& result) override {
    run(in,[&](auto& sum) {
      using T=typename std::decay_t<decltype(sum)>::precision;
      const std::size_t n2=std::size_t(pair.ntypes)*pair.ntypes;
      return LennardJonesPair<T> {pair.ntypes,
                                  pair.ntypes>1 ? sum.copyTypes(pair.types,in.positions.size()) : nullptr,
                                  sum.copyParameters(0,pair.c6,n2),
                                  sum.copyParameters(1,pair.c12,n2),
                                  sum.copyParameters(2,pair.shift,n2)
                                 };
    },result);
  }
  void calculate(const CoordinationInput& in,const GHBFIXPair<double>& pair,CoordinationResult& result) override {
    run(in,[&](auto& sum) {
      using T=typename std::decay_t<decltype(sum)>::precision;
      return GHBFIXPair<T> {T(pair.d0),T(pair.middle),T(pair.A),T(pair.B),T(pair.C),T(pair.D),pair.ntypes,
                            sum.copyTypes(pair.types,in.positions.size()),
                            sum.copyParameters(0,pair.etas,std::size_t(pair.ntypes)*pair.ntypes)
                           };
    },result);
  }
};

template<typename T,class MakePair>
void CudaCoordinationBackend::run(std::unique_ptr<GPU::PairSum<T>>& sum,const CoordinationInput& in,MakePair&& makePair,CoordinationResult& result) {
  if(in.natomsA==0 || in.cutoff2==0.0) {
    // no pairs: nothing to be queued
    result.value=0.0;
    result.virial.zero();
    result.derivatives.assign(in.positions.size(),Vector(0.0,0.0,0.0));
    return;
  }
  CUDAHELPERS::deviceGuard guard(gpu);
  if(!sum) {
    typename GPU::PairSum<T>::Settings settings;
    settings.natomsA=in.natomsA;
    settings.natomsB=in.natomsB;
    settings.pairs=in.pairs;
    settings.cutoff2=in.cutoff2;
    settings.skin=relativeSkin*std::sqrt(in.cutoff2);
    settings.absoluteIndexes=in.absoluteIndexes;
    sum=std::make_unique<GPU::PairSum<T>>(gpu,action.comm,settings);
  }
  try {
    sum->launch(in.positions,in.pbc,makePair(*sum));
  } catch(...) {
    // everything is created again if there is a next step: the destructor waits for the queued work
    sum.reset();
    throw;
  }
}

template<typename T>
void CudaCoordinationBackend::finish(std::unique_ptr<GPU::PairSum<T>>& sum,CoordinationResult& result) {
  if(!sum) {
    return;
  }
  try {
    sum->collect(result.value,result.virial,result.derivatives);
  } catch(...) {
    sum.reset();
    throw;
  }
}

template<typename T>
void CudaCoordinationBackend::cancel(std::unique_ptr<GPU::PairSum<T>>& sum) {
  if(!sum) {
    return;
  }
  try {
    sum->cancel();
  } catch(...) {
    sum.reset();
  }
}

GpuBackendRegistration<CoordinationBackend,CudaCoordinationBackend> registration("CUDA");

}

}
}
