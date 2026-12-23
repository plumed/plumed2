/* +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
 * -------------------------------------------------------------------------- *
 *                                   Lepton                                   *
 * -------------------------------------------------------------------------- *
 * This is part of the Lepton expression parser originating from              *
 * Simbios, the NIH National Center for Physics-Based Simulation of           *
 * Biological Structures at Stanford, funded under the NIH Roadmap for        *
 * Medical Research, grant U54 GM072970. See https://simtk.org.               *
 *                                                                            *
 * Portions copyright (c) 2013-2016 Stanford University and the Authors.      *
 * Authors: Peter Eastman                                                     *
 * Contributors:                                                              *
 *                                                                            *
 * Permission is hereby granted, free of charge, to any person obtaining a    *
 * copy of this software and associated documentation files (the "Software"), *
 * to deal in the Software without restriction, including without limitation  *
 * the rights to use, copy, modify, merge, publish, distribute, sublicense,   *
 * and/or sell copies of the Software, and to permit persons to whom the      *
 * Software is furnished to do so, subject to the following conditions:       *
 *                                                                            *
 * The above copyright notice and this permission notice shall be included in *
 * all copies or substantial portions of the Software.                        *
 *                                                                            *
 * THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR *
 * IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,   *
 * FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL    *
 * THE AUTHORS, CONTRIBUTORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM,    *
 * DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR      *
 * OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE  *
 * USE OR OTHER DEALINGS IN THE SOFTWARE.                                     *
 * -------------------------------------------------------------------------- *
+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++ */
#ifndef __PLUMED_lepton_CompiledExpression_h
#define __PLUMED_lepton_CompiledExpression_h

/* -------------------------------------------------------------------------- *
 *                                   lepton                                   *
 * -------------------------------------------------------------------------- *
 * This is part of the lepton expression parser.                              *
 * See https://openmm.org/development.                                        *
 *                                                                            *
 * Portions copyright (c) 2013-2022 Stanford University and the Authors.      *
 * Authors: Peter Eastman                                                     *
 * Contributors:                                                              *
 *                                                                            *
 * Permission is hereby granted, free of charge, to any person obtaining a    *
 * copy of this software and associated documentation files (the "Software"), *
 * to deal in the Software without restriction, including without limitation  *
 * the rights to use, copy, modify, merge, publish, distribute, sublicense,   *
 * and/or sell copies of the Software, and to permit persons to whom the      *
 * Software is furnished to do so, subject to the following conditions:       *
 *                                                                            *
 * The above copyright notice and this permission notice shall be included in *
 * all copies or substantial portions of the Software.                        *
 *                                                                            *
 * THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR *
 * IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,   *
 * FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL    *
 * THE AUTHORS, CONTRIBUTORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM,    *
 * DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR      *
 * OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE  *
 * USE OR OTHER DEALINGS IN THE SOFTWARE.                                     *
 * -------------------------------------------------------------------------- */

#include "ExpressionTreeNode.h"
#include "windowsIncludes.h"
#include <cstddef>
#include <map>
#include <set>
#include <string>
#include <utility>
#include <vector>

namespace PLMD {
namespace lepton {

bool useAsmJit();
// Whether this build and the host CPU and OS can run generated code.
bool isAsmJitAvailable();

// Utility class.
// Implement an unique pointer to asmjit::JitRuntime.
// Needed to decouple asmjit header file from this one.
class AsmJitRuntimePtr {
/// if ASMJIT is not defined, just set the pointer to null
  void* ptr=nullptr;
public:
/// constructor
  AsmJitRuntimePtr();
/// destructor
  ~AsmJitRuntimePtr();
/// deleted copy constructor
  AsmJitRuntimePtr(const AsmJitRuntimePtr&) = delete;
/// deleted assignment
  AsmJitRuntimePtr & operator=(const AsmJitRuntimePtr&) = delete;
/// get the pointer
  void* get() {
    return ptr;
  }
};

class Operation;
class ParsedExpression;
class CompiledUnaryExpression;
class CompiledArgumentExpression;

/**
 * A CompiledExpression is a highly optimized representation of an expression for cases when you want to evaluate
 * it many times as quickly as possible.  You should treat it as an opaque object; none of the internal representation
 * is visible.
 *
 * A CompiledExpression is created by calling createCompiledExpression() on a ParsedExpression.
 *
 * WARNING: CompiledExpression is NOT thread safe.  You should never access a CompiledExpression from two threads at
 * the same time.
 */

class LEPTON_EXPORT CompiledExpression {
public:
    CompiledExpression();
    CompiledExpression(const CompiledExpression& expression);
    ~CompiledExpression();
    CompiledExpression& operator=(const CompiledExpression& expression);
    /**
     * Get the names of all variables used by this expression.
     */
    const std::set<std::string>& getVariables() const;
    /**
     * Get a reference to the memory location where the value of a particular variable is stored.  This can be used
     * to set the value of the variable before calling evaluate().
     */
    double& getVariableReference(const std::string& name);
    /**
     * You can optionally specify the memory locations from which the values of variables should be read.
     * This is useful, for example, when several expressions all use the same variable.  You can then set
     * the value of that variable in one place, and it will be seen by all of them.
     */
    void setVariableLocations(std::map<std::string, double*>& variableLocations);
    /**
     * Evaluate the expression.  The values of all variables should have been set before calling this.
     */
    double evaluate() const;
private:
    friend class ParsedExpression;
    friend class CompiledUnaryExpression;
    friend class CompiledArgumentExpression;
    enum class InputMode { bound, scalar, array };
    explicit CompiledExpression(const ParsedExpression& expression);
    explicit CompiledExpression(const ExpressionTreeNode& optimized, InputMode input,
                                const std::vector<std::string>& argumentNames = {});
    // The test for generated code is inline and the interpreter is out of line, so that
    // the calls to generated code do not save the registers used by the interpreter.
    double evaluateUnary(double x, double* callerWorkspace, double* callerArgs) const {
        return unaryCode ? unaryCode(x) : interpretUnary(x, callerWorkspace, callerArgs);
    }
    double evaluateArguments(const double* values, double* callerWorkspace, double* callerArgs) const {
        return argumentCode ? argumentCode(values) : interpretArguments(values, callerWorkspace, callerArgs);
    }
    double interpretUnary(double x, double* callerWorkspace, double* callerArgs) const;
    double interpretArguments(const double* values, double* callerWorkspace, double* callerArgs) const;
    double evaluateInWorkspace(double* workspace, double* argValues) const;
    void compileExpression(const ExpressionTreeNode& node, std::vector<std::pair<ExpressionTreeNode, int> >& temps);
    int findTempIndex(const ExpressionTreeNode& node, std::vector<std::pair<ExpressionTreeNode, int> >& temps);
    std::map<std::string, double*> variablePointers;
    std::vector<std::pair<double*, double*> > variablesToCopy;
    std::vector<std::vector<int> > arguments;
    std::vector<int> target;
    std::vector<Operation*> operation;
    std::map<std::string, int> variableIndices;
    std::set<std::string> variableNames;
    mutable std::vector<double> workspace;
    mutable std::vector<double> argValues;
    std::map<std::string, double> dummyVariables;
    InputMode inputMode = InputMode::bound;
    int unaryIndex = -1;
    std::vector<std::pair<int, std::size_t>> inputLocations;
    double (*jitCode)();
    double (*unaryCode)(double) = nullptr;
    double (*argumentCode)(const double*) = nullptr;
    // Generated code with a stack frame larger than a page
    double (*largeUnaryCode)(double) = nullptr;
    double (*largeArgumentCode)(const double*) = nullptr;
    std::size_t largeFrameSize = 0;
    // Zero with generated code
    std::size_t callerWorkspaceSize = 0;
    void generateJitCode();
    void findPowerGroups(std::vector<std::vector<int> >& groups, std::vector<std::vector<int> >& groupPowers, std::vector<int>& stepGroup);
    std::vector<double> constants;
    AsmJitRuntimePtr runtimeptr;
};

/**
 * A compiled expression with at most one variable. Evaluation takes its value
 * explicitly and uses only caller-owned scratch. One expression can be shared
 * by concurrent callers, each supplying its own workspace and arguments buffers.
 * Any custom operations used in the expression must also permit concurrent calls.
 */
class LEPTON_EXPORT CompiledUnaryExpression {
public:
    explicit CompiledUnaryExpression(const ParsedExpression& expression);
    /** Compile this already optimized tree without changing its variables. */
    explicit CompiledUnaryExpression(const ExpressionTreeNode& optimized)
        : compiled(optimized, CompiledExpression::InputMode::scalar) {}
    CompiledUnaryExpression(const CompiledUnaryExpression&) = delete;
    CompiledUnaryExpression& operator=(const CompiledUnaryExpression&) = delete;

    /** Interpreter workspace size. It is zero with generated code, that needs no caller scratch. */
    std::size_t workspaceSize() const { return compiled.unaryCode ? 0 : compiled.callerWorkspaceSize; }
    /** Size of the arguments buffer, used only by the interpreter. */
    std::size_t argumentBufferSize() const { return compiled.argValues.size(); }

    /** The two buffers must have workspaceSize() and argumentBufferSize() elements, respectively.
        If workspaceSize() is zero they are not used and can be null. */
    double evaluate(double value, double* workspace, double* arguments) const {
        return compiled.evaluateUnary(value, workspace, arguments);
    }
private:
    const CompiledExpression compiled;
};

/**
 * A compiled expression whose inputs are supplied in the order specified at
 * construction. The expression can be shared by concurrent callers, each
 * supplying its own workspace and arguments buffers. Custom operations must
 * also permit concurrent calls.
 */
class LEPTON_EXPORT CompiledArgumentExpression {
public:
    CompiledArgumentExpression(const ParsedExpression& expression, const std::vector<std::string>& argumentNames);
    /** Compile this already optimized tree without changing its variables. */
    CompiledArgumentExpression(const ExpressionTreeNode& optimized, const std::vector<std::string>& argumentNames)
        : compiled(optimized, argumentNames.size() == 1 ? CompiledExpression::InputMode::scalar : CompiledExpression::InputMode::array,
                   argumentNames) {}

    CompiledArgumentExpression(const CompiledArgumentExpression&) = delete;
    CompiledArgumentExpression& operator=(const CompiledArgumentExpression&) = delete;

    /** Interpreter workspace size. It is zero with generated code, that needs no caller scratch. */
    std::size_t workspaceSize() const {
        return compiled.unaryCode || compiled.argumentCode ? 0 : compiled.callerWorkspaceSize;
    }
    /** Size of the arguments buffer, used only by the interpreter. */
    std::size_t argumentBufferSize() const { return compiled.argValues.size(); }

    /** The input array follows the construction order. The scratch buffers must have the reported sizes.
        If workspaceSize() is zero they are not used and can be null. */
    double evaluate(const double* values, double* workspace, double* arguments) const {
        if (compiled.inputMode == CompiledExpression::InputMode::scalar)
            return compiled.evaluateUnary(compiled.unaryIndex >= 0 ? values[0] : 0, workspace, arguments);
        return compiled.evaluateArguments(values, workspace, arguments);
    }
private:
    const CompiledExpression compiled;
};

} // namespace lepton
} // namespace PLMD


#endif // __PLUMED_lepton_CompiledExpression_h
