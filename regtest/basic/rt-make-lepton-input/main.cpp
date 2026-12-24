#ifdef PLUMED_LEPTON_TEST_SOURCE_HEADERS
#include "lepton/Lepton.h"
#include "lepton/Operation.h"
#include "tools/LeptonCall.h"
#else
#include "plumed/lepton/Lepton.h"
#include "plumed/lepton/Operation.h"
#include "plumed/tools/LeptonCall.h"
#endif
#include <atomic>
#include <cmath>
#include <fstream>
#include <iostream>
#include <limits>
#include <map>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>
#include "guarded-stack.h"

#if defined(_MSC_VER) && defined(_M_X64)
#include <intrin.h>
#endif

using namespace PLMD::lepton;

static bool expectGeneratedCode() {
  if (!useAsmJit()) return false;
#if defined(__aarch64__) || defined(_M_ARM64)
  return true;
#elif defined(_MSC_VER) && defined(_M_X64)
  int registers[4];
  __cpuid(registers, 1);
  constexpr int avxAndOsXsave = (1 << 28) | (1 << 27);
  return (registers[2] & avxAndOsXsave) == avxAndOsXsave && (_xgetbv(0) & 6) == 6;
#elif defined(__x86_64__)
  return __builtin_cpu_supports("avx");
#else
  return false;
#endif
}

static bool same(double actual, double expected) {
  if (std::isnan(expected)) return std::isnan(actual);
  if (expected == 0 && actual == 0) return std::signbit(expected) == std::signbit(actual);
  if (std::isinf(expected)) return actual == expected;
  return std::abs(actual - expected) <= 1e-12 * (1 + std::abs(expected));
}

static void check(const ParsedExpression& expression, const std::vector<std::string>& names) {
  const auto tree = expression.optimize();
  const CompiledInputExpression program(tree.getRootNode(), names);
  auto legacy = expression.createCompiledExpression();
  const auto scratchSize = program.scratchSize();
  if ((scratchSize == 0) != expectGeneratedCode())
    throw std::runtime_error("Unexpected scratch size for the selected Lepton backend");
  std::map<std::string, std::size_t> offsets;
  for (std::size_t i = 0; i < names.size(); ++i) offsets[names[i]] = i;
  std::vector<std::pair<double*, std::size_t>> bindings;
  for (const auto& name : legacy.getVariables())
    bindings.emplace_back(&legacy.getVariableReference(name), offsets.at(name));

  constexpr std::size_t sampleCount = 32;
  constexpr unsigned maxThreads = 6;
  struct Sample {
    std::vector<double> input;
    double expected;
  };
  std::vector<Sample> samples(maxThreads * sampleCount);
  for (std::size_t i = 0; i < samples.size(); ++i) {
    auto& sample = samples[i];
    for (std::size_t j = 0; j < names.size(); ++j)
      sample.input.push_back((1.0 + ((11*i + 7*j) % 211)) / 250.0);
    for (const auto& binding : bindings) *binding.first = sample.input[binding.second];
    sample.expected = legacy.evaluate();
  }

  for (unsigned count : {1u, 2u, maxThreads}) {
    std::atomic<unsigned> ready{0};
    std::atomic<bool> failed{false};
    std::vector<std::thread> threads;
    for (unsigned t = 0; t < count; ++t) {
      threads.emplace_back([&, t] {
        std::vector<double> scratch(scratchSize + 2, std::numeric_limits<double>::quiet_NaN());
        scratch.front() = 17.0;
        scratch.back() = -13.0;
        double* buffer = scratchSize ? scratch.data() + 1 : nullptr;
        ++ready;
        while (ready.load() != count) std::this_thread::yield();
        for (std::size_t i = t * sampleCount; i < (t + 1) * sampleCount; ++i) {
          const auto& sample = samples[i];
          if (!same(program.evaluate(sample.input.data(), buffer), sample.expected)) failed = true;
        }
        if (scratch.front() != 17.0 || scratch.back() != -13.0) failed = true;
      });
    }
    for (auto& thread : threads) thread.join();
    if (failed) throw std::runtime_error("Concurrent Lepton result or scratch mismatch");
  }
}

static void checkValueAndDerivatives(const std::string& formula, const std::vector<std::string>& inputs,
                                    const std::vector<std::string>& differentiate) {
  const auto expression = Parser::parse(formula);
  check(expression, inputs);
  for (const auto& name : differentiate) check(expression.differentiate(name), inputs);
}

static void checkRawTrees() {
  const ExpressionTreeNode nan(new Operation::Constant(std::numeric_limits<double>::quiet_NaN()));
  const ExpressionTreeNode negateNan(new Operation::Negate(), nan);
  const CompiledInputExpression nanProgram(negateNan, {});
  std::vector<double> scratch(nanProgram.scratchSize());
  if (!std::isnan(nanProgram.evaluate(nullptr, scratch.data())))
    throw std::runtime_error("Negating a NaN constant did not produce NaN");

  const auto angle = Parser::parse("atan2(-0,x)");
  const CompiledInputExpression angleProgram(angle.getRootNode(), {"x"});
  scratch.resize(angleProgram.scratchSize());
  const double x = -1.0;
  if (!same(angleProgram.evaluate(&x, scratch.data()), -std::acos(-1.0)))
    throw std::runtime_error("Negating zero gave the wrong angle");
}

static void checkLargeExpression(const ParsedExpression& expression, const double* values, double expected) {
  const auto optimized = expression.optimize();
  const CompiledInputExpression explicitInputs(optimized.getRootNode(), {"x", "y"});
  auto bound = expression.createCompiledExpression();
  bound.getVariableReference("x") = values[0];
  bound.getVariableReference("y") = values[1];
  if (!expectGeneratedCode() && explicitInputs.scratchSize() <= 128)
    throw std::runtime_error("Large expression no longer exercises heap scratch");
  double explicitResult = 0.0, boundResult = 0.0;
  std::thread freshStack([&] {
    explicitResult = PLMD::evaluateLepton(explicitInputs, values);
    boundResult = bound.evaluate();
  });
  freshStack.join();
  if (!same(explicitResult, expected) || !same(boundResult, expected))
    throw std::runtime_error("Large Lepton expression gave the wrong result");
}

int main() {
  std::cout << "Lepton backend: " << (expectGeneratedCode() ? "generated code" : "interpreter") << '\n';
  checkRawTrees();
  checkValueAndDerivatives("step(x)+erf(x)+exp(-0.2*x^2)", {"x"}, {"x"});
  checkValueAndDerivatives("1/(1+x2^3)", {"x2"}, {"x2"});
  checkValueAndDerivatives("2.5", {}, {"x"});
  checkValueAndDerivatives("0.1*x+y", {"x", "y"}, {"x", "y"});
  checkValueAndDerivatives("t+u*v+x*y+sin(z)", {"z", "x", "y", "t", "v", "u", "x"},
                           {"t", "u", "v", "x", "y", "z"});
  checkValueAndDerivatives("select(step(x-0.4),y*y,x+z)", {"z", "y", "x"}, {"x", "y", "z"});
  std::vector<std::string> sparse(5002, "unused");
  sparse[0] = "x";
  sparse[1] = "y";
  sparse.back() = "x";
  checkValueAndDerivatives("x*y+erf(x)", sparse, {"x", "y"});

  std::string gaussians = "0";
  const double values[] = {0.3, 0.4};
  double expectedValue = 0.0, expectedDerivative = 0.0;
  for (int i = 1; i <= 384; ++i) {
    const double amplitude = 0.5 + 0.001*i;
    const double xCoeff = 0.8 + 0.002*i, yCoeff = 0.7 + 0.001*i;
    const double xCenter = 0.01*i, yCenter = 0.015*i;
    gaussians += "+" + std::to_string(amplitude) + "*exp(-" + std::to_string(xCoeff) +
                 "*(x-" + std::to_string(xCenter) + ")^2-" + std::to_string(yCoeff) +
                 "*(y-" + std::to_string(yCenter) + ")^2)";
    const double dx = values[0] - xCenter, dy = values[1] - yCenter;
    const double term = amplitude * std::exp(-xCoeff*dx*dx - yCoeff*dy*dy);
    expectedValue += term;
    expectedDerivative -= 2*xCoeff*dx*term;
    if (i == 96) checkValueAndDerivatives(gaussians, {"x", "y"}, {"x", "y"});
  }
  const auto large = Parser::parse(gaussians);
  checkLargeExpression(large, values, expectedValue);
  checkLargeExpression(large.differentiate("x"), values, expectedDerivative);

#if defined(_WIN32) || defined(__linux__) || defined(__APPLE__)
  if (expectGeneratedCode()) leptonStackTest::run();
#endif

  PlaceholderFunction callback(1);
  const auto custom = Parser::parse("callback(x)", {{"callback", &callback}});
  try {
    const CompiledInputExpression unsupported(custom.getRootNode(), {"x"});
    throw std::runtime_error("Accepted a user-supplied callback");
  } catch (const Exception&) {
  }
  const auto missing = Parser::parse("x+y");
  try {
    const CompiledInputExpression incomplete(missing.getRootNode(), {"x"});
    throw std::runtime_error("Accepted an unbound variable");
  } catch (const Exception&) {
  }
  std::ofstream("output") << "Concurrent explicit-input Lepton checks passed\n";
}
