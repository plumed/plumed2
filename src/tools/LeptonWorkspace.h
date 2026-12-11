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

namespace PLMD {

/// Caller-owned scratch for one Lepton evaluation.
class LeptonWorkspace {
  std::array<double,256> localWorkspace;
  std::array<double,8> localArguments;
  std::unique_ptr<double[]> largeWorkspace;
  std::unique_ptr<double[]> largeArguments;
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
};

}

#endif
