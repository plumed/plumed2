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
#include "lepton/Operation.h"
#include <algorithm>
#include <array>

namespace PLMD {

std::set<std::string> getLeptonVariables(const lepton::ParsedExpression& expression) {
  const auto program = expression.createProgram();
  std::set<std::string> variables;
  for(int i=0; i<program.getNumOperations(); ++i) {
    const auto& operation = program.getOperation(i);
    if(operation.getId() == lepton::Operation::VARIABLE) {
      variables.insert(operation.getName());
    }
  }
  return variables;
}

// Keep the interpreter's stack frame off the generated-code path.
#if defined(_MSC_VER)
__declspec(noinline)
#elif defined(__GNUC__)
__attribute__((noinline))
#endif
static double evaluateWithScratch(const lepton::CompiledInputExpression& expression, const double* values,
                                  std::size_t size) {
  std::array<double, 128> scratch;
  if(size <= scratch.size()) {
    return expression.evaluate(values, scratch.data());
  }
  std::unique_ptr<double[]> large(new double[size]);
  return expression.evaluate(values, large.get());
}

double evaluateLepton(const lepton::CompiledInputExpression& expression, const double* values) {
  const auto size = expression.scratchSize();
  return size ? evaluateWithScratch(expression, values, size) : expression.evaluate(values, nullptr);
}

void LeptonCall::set(const std::string& func,
                     const std::vector<std::string>& var,
                     Action* action,
                     const bool extraArgs) {
  const auto parsed = lepton::Parser::parse(func);
  const auto pe = parsed.optimize(lepton::Constants());
  if(action) {
    action->log << "  function as parsed by lepton: " << pe << "\n";
  }
  // Match the second optimization performed by createCompiledExpression().
  const auto optimized = pe.optimize();
  for(const auto& name : getLeptonVariables(optimized)) {
    if(std::find(var.begin(), var.end(), name) == var.end()) {
      if(action) {
        action->error("variable " + name + " is not defined");
      } else {
        plumed_merror("variable " + name + " is not defined in lepton function");
      }
    }
  }
  auto value = std::make_shared<const lepton::CompiledInputExpression>(optimized.getRootNode(), var);
  if(action) {
    action->log << "  derivatives as computed by lepton:\n";
  }
  std::vector<std::shared_ptr<const lepton::CompiledInputExpression>> derivatives;
  derivatives.reserve(var.size());
  for(const auto& name : var) {
    const auto derivative = parsed.differentiate(name).optimize(lepton::Constants());
    if(action) {
      action->log << "    " << derivative << "\n";
    }
    derivatives.push_back(std::make_shared<const lepton::CompiledInputExpression>(derivative.optimize().getRootNode(), var));
  }
  nargs = var.size();
  allow_extra_args = extraArgs;
  expression = std::move(value);
  expression_deriv = std::move(derivatives);
}

double LeptonCall::evaluate(const std::vector<double>& args) const {
  return evaluate(View<const double>(args.data(), args.size()));
}

double LeptonCall::evaluate(View<const double> args) const {
  plumed_dbg_assert(expression);
  plumed_dbg_assert(allow_extra_args || args.size() == nargs);
  return evaluateLepton(*expression, args.data());
}

double LeptonCall::evaluateDeriv(unsigned ider, const std::vector<double>& args) const {
  return evaluateDeriv(ider, View<const double>(args.data(), args.size()));
}

double LeptonCall::evaluateDeriv(unsigned ider, View<const double> args) const {
  plumed_dbg_assert(ider < nargs);
  plumed_dbg_assert(allow_extra_args || args.size() == nargs);
  return evaluateLepton(*expression_deriv[ider], args.data());
}

}
