/* +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
   Copyright (c) 2012-2023 The plumed team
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
// PLUMED_HEADER_ONLY
#ifndef __PLUMED_tools_LeptonWorkspace_h
#define __PLUMED_tools_LeptonWorkspace_h

#include <array>
#include <cstddef>
#include <memory>

// Functions that own a LeptonWorkspace are kept out of line: otherwise the
// evaluations with generated code, that need no scratch, pay for its stack frame.
#if defined(_MSC_VER)
#define __PLUMED_LEPTON_NOINLINE __declspec(noinline)
#define PLUMED_LEPTON_SCRATCH_INLINE __forceinline
#elif defined(__GNUC__)
#define __PLUMED_LEPTON_NOINLINE __attribute__((noinline))
#define PLUMED_LEPTON_SCRATCH_INLINE inline __attribute__((always_inline))
#else
#define __PLUMED_LEPTON_NOINLINE
#define PLUMED_LEPTON_SCRATCH_INLINE inline
#endif

namespace PLMD {

/// Caller-owned scratch for one Lepton evaluation with the interpreter.
/// It is not needed when workspaceSize() of the compiled expression is zero.
class LeptonWorkspace {
  static constexpr std::size_t workspaceCapacity = 256;
  static constexpr std::size_t argumentCapacity = 8;
  using LocalWorkspace = std::array<double,workspaceCapacity>;
  using LocalArguments = std::array<double,argumentCapacity>;

  LocalWorkspace localWorkspace;
  LocalArguments localArguments;
  std::unique_ptr<double[]> largeWorkspace;
  std::unique_ptr<double[]> largeArguments;

  template<class Evaluate>
  static __PLUMED_LEPTON_NOINLINE auto withLargeScratch(
    std::size_t workspaceSize, std::size_t argumentBufferSize, const Evaluate& evaluate) {
    LeptonWorkspace scratch(workspaceSize, argumentBufferSize);
    return evaluate(scratch.workspace(), scratch.arguments());
  }

public:
  // The evaluator writes each scratch entry before reading it.
  // cppcheck-suppress uninitMemberVar
  LeptonWorkspace(std::size_t workspaceSize, std::size_t argumentBufferSize)
    : largeWorkspace(workspaceSize > localWorkspace.size() ? new double[workspaceSize] : nullptr),
      largeArguments(argumentBufferSize > localArguments.size() ? new double[argumentBufferSize] : nullptr) {}
  double* workspace() {
    return largeWorkspace ? largeWorkspace.get() : localWorkspace.data();
  }
  double* arguments() {
    return largeArguments ? largeArguments.get() : localArguments.data();
  }

  // Keep the small buffer dispatch in the interpreter caller. GCC can
  // otherwise outline it and introduce a second stack frame.
  template<class Evaluate>
  static PLUMED_LEPTON_SCRATCH_INLINE auto withScratch(
    std::size_t workspaceSize, std::size_t argumentBufferSize, const Evaluate& evaluate) {
    if(workspaceSize>workspaceCapacity || argumentBufferSize>argumentCapacity) {
      return withLargeScratch(workspaceSize, argumentBufferSize, evaluate);
    }
    LocalWorkspace workspace;
    LocalArguments arguments;
    return evaluate(workspace.data(), arguments.data());
  }
};

}

#undef PLUMED_LEPTON_SCRATCH_INLINE

#endif
