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
#ifndef __PLUMED_tools_LeptonCall_h
#define __PLUMED_tools_LeptonCall_h

#include "core/Action.h"
#include "lepton/Lepton.h"
#include "View.h"
#include <array>
#include <memory>

namespace PLMD {

/// Scratch used only for the current evaluation. Typical expressions fit inline.
class LeptonWorkspace {
  std::array<double,64> localWorkspace;
  std::array<double,8> localArguments;
  std::unique_ptr<double[]> largeWorkspace;
  std::unique_ptr<double[]> largeArguments;
public:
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

/// \ingroup TOOLBOX
class LeptonCall {
private:
  unsigned nargs{0};
  bool allow_extra_args{false};
  std::shared_ptr<const lepton::CompiledArgumentExpression> expression;
  std::vector<std::shared_ptr<const lepton::CompiledArgumentExpression>> expression_deriv;
  double evaluateProgram(const lepton::CompiledArgumentExpression&, View<const double>) const;
public:
  void set(const std::string & func,
           const std::vector<std::string>& var,
           Action* action=nullptr,
           bool extraArgs=false );
  unsigned getNumberOfArguments() const ;
  double evaluate( const std::vector<double>& args ) const ;
  double evaluate( View<const double> args ) const ;
  double evaluateDeriv( unsigned ider, View<const double> args ) const ;
  double evaluateDeriv( unsigned ider, const std::vector<double>& args ) const ;
};

inline
unsigned LeptonCall::getNumberOfArguments() const {
  return nargs;
}

}

#endif

