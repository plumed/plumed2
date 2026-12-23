/* +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
   Copyright (c) 2012-2026 The plumed team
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
#include "LeptonCall.h"
#include "LeptonWorkspace.h"
#include "lepton/Operation.h"
#include <algorithm>

namespace PLMD {

void LeptonCall::set(const std::string& func,
                     const std::vector<std::string>& var,
                     Action* action,
                     const bool extraArgs) {
  const auto parsed = lepton::Parser::parse(func);
  // Simplification can expose constant subexpressions for the second pass.
  const auto optimized = parsed.optimize(lepton::Constants()).optimize();
  if( action ) {
    action->log << "  function as parsed by lepton: " << optimized << "\n";
  }
  const auto program = optimized.createProgram();
  for(int i=0; i<program.getNumOperations(); ++i) {
    const auto& operation = program.getOperation(i);
    if(operation.getId() != lepton::Operation::VARIABLE) {
      continue;
    }
    const auto name = operation.getName();
    if(std::find(var.begin(), var.end(), name) == var.end()) {
      if( action ) {
        action->error("variable " + name + " is not defined");
      } else {
        plumed_merror("variable " + name + " is not defined in lepton function");
      }
    }
  }
  auto value = std::make_shared<const lepton::CompiledArgumentExpression>(optimized.getRootNode(), var);
  std::vector<std::shared_ptr<const lepton::CompiledArgumentExpression>> derivatives;
  derivatives.reserve(var.size());
  if( action ) {
    action->log << "  derivatives as computed by lepton:\n";
  }
  for(const auto& name : var) {
    const auto derivative = parsed.differentiate(name).optimize(lepton::Constants());
    if( action ) {
      action->log << "    " << derivative << "\n";
    }
    derivatives.push_back(std::make_shared<const lepton::CompiledArgumentExpression>(derivative, var));
  }
  nargs = var.size();
  allow_extra_args = extraArgs;
  expression = std::move(value);
  expression_deriv = std::move(derivatives);
}

// Interpreter only: generated code needs no scratch
static __PLUMED_LEPTON_NOINLINE double interpret(const lepton::CompiledArgumentExpression& program, const double* args) {
  return LeptonWorkspace::withScratch(program.workspaceSize(), program.argumentBufferSize(),
  [&](double* workspace, double* arguments) {
    return program.evaluate(args, workspace, arguments);
  });
}

double LeptonCall::evaluateProgram(const lepton::CompiledArgumentExpression& program, View<const double> args) const {
  plumed_dbg_assert(allow_extra_args || args.size() == nargs);
  return program.workspaceSize()==0 ? program.evaluate(args.data(), nullptr, nullptr) : interpret(program, args.data());
}

double LeptonCall::evaluate(const std::vector<double>& args) const {
  return evaluate(View<const double>(args.data(), args.size()));
}

double LeptonCall::evaluate(View<const double> args) const {
  plumed_dbg_assert(expression);
  return evaluateProgram(*expression, args);
}

double LeptonCall::evaluateDeriv(unsigned ider, const std::vector<double>& args) const {
  return evaluateDeriv(ider, View<const double>(args.data(), args.size()));
}

double LeptonCall::evaluateDeriv(unsigned ider, View<const double> args) const {
  plumed_dbg_assert(ider < nargs);
  return evaluateProgram(*expression_deriv[ider], args);
}

}
