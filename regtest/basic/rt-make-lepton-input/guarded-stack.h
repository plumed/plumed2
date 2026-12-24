#ifndef PLUMED_REGTEST_LEPTON_GUARDED_STACK_H
#define PLUMED_REGTEST_LEPTON_GUARDED_STACK_H

// Keep this test separate from ordinary numerical checks. Uncommitted pages
// must need to be touched in order for a missing JIT probe to be observable.
#if defined(_WIN32) || defined(__linux__) || defined(__APPLE__)
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <vector>

#ifdef _WIN32
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#include <process.h>
#else
#include <alloca.h>
#include <csignal>
#include <pthread.h>
#include <sys/mman.h>
#include <unistd.h>
#endif

namespace leptonStackTest {
using PLMD::lepton::CompiledExpression;
using PLMD::lepton::CompiledInputExpression;
using PLMD::lepton::Parser;

struct Evaluation {
  const CompiledInputExpression* explicitInputs;
  const CompiledExpression* bound;
  const double* values;
  double result = 0;
#ifdef _WIN32
  std::size_t stackBytes = 0;
#endif

  void run() {
    result = bound ? bound->evaluate() : explicitInputs->evaluate(values, nullptr);
  }
};

#ifdef _WIN32
static void evaluateOnWindowsStack(Evaluation& evaluation) {
  MEMORY_BASIC_INFORMATION memory{};
  if (VirtualQuery(&memory, &memory, sizeof(memory))) {
    evaluation.stackBytes = reinterpret_cast<std::uintptr_t>(&memory)
                            - reinterpret_cast<std::uintptr_t>(memory.BaseAddress);
  }
  evaluation.run();
}

static unsigned __stdcall evaluateThread(void* data) {
  evaluateOnWindowsStack(*static_cast<Evaluation*>(data));
  return 0;
}

static void runGuarded(Evaluation& evaluation) {
  SYSTEM_INFO info{};
  GetSystemInfo(&info);
  const auto thread = reinterpret_cast<HANDLE>(_beginthreadex(nullptr, info.dwPageSize, evaluateThread, &evaluation, 0, nullptr));
  if (!thread) {
    throw std::runtime_error("Could not start thread with one committed page");
  }
  const auto wait = WaitForSingleObject(thread, INFINITE);
  DWORD result = 0;
  const bool finished = wait == WAIT_OBJECT_0 && GetExitCodeThread(thread, &result);
  CloseHandle(thread);
  if (!finished || result || !evaluation.stackBytes) {
    throw std::runtime_error("Windows test thread did not complete");
  }
}
#else
struct GuardedStack {
  Evaluation& evaluation;
  const std::size_t page;
  const std::size_t size;
  char* const base;
  std::vector<char> signalStack = std::vector<char>(128 * 1024);
  std::uintptr_t committed = 0;
  const char* error = nullptr;
};

static GuardedStack* guarded;

static void growStack(int, siginfo_t* fault, void*) {
  const auto address = reinterpret_cast<std::uintptr_t>(fault->si_addr);
  const auto base = reinterpret_cast<std::uintptr_t>(guarded->base);
  const auto next = guarded->committed - guarded->page;
  if (address < base || address >= guarded->committed) {
    _exit(87);
  }
  if (address < next) {
    constexpr char message[] = "JIT skipped the next stack page\n";
    const auto written = write(STDERR_FILENO, message, sizeof(message) - 1);
    if (written < 0) {
      _exit(88);
    }
    _exit(86);
  }
  if (mprotect(reinterpret_cast<void*>(next), guarded->page, PROT_READ | PROT_WRITE)) {
    _exit(88);
  }
  guarded->committed = next;
}

__attribute__((noinline, no_sanitize_address))
static void evaluateOnProtectedStack(GuardedStack& stack) {
  stack_t alternative{};
  alternative.ss_sp = stack.signalStack.data();
  alternative.ss_size = stack.signalStack.size();
  stack_t previous{};
  if (sigaltstack(&alternative, &previous)) {
    stack.error = "Could not install the alternate signal stack";
    return;
  }
  const auto position = reinterpret_cast<std::uintptr_t>(&alternative);
  const auto base = reinterpret_cast<std::uintptr_t>(stack.base);
  stack.committed = position - position % stack.page;
  if (stack.committed <= base || stack.committed >= base + stack.size ||
      mprotect(stack.base, stack.committed - base, PROT_NONE)) {
    stack.error = "Could not protect the worker's stack pages";
  } else {
    stack.evaluation.run();
  }
  // An existing signal stack may belong to a tool such as a sanitizer.
  // Otherwise the temporary stack stays alive until this thread has exited.
  if (!(previous.ss_flags & SS_DISABLE) && sigaltstack(&previous, nullptr)) {
    stack.error = "Could not restore the alternate signal stack";
  }
}

static void* evaluateThread(void* data) {
  auto& stack = *static_cast<GuardedStack*>(data);
  if (stack.page > 4096) {
    // Leave roughly a quarter page below the entry point, so a frame just
    // larger than one page still exercises a skipped guard page.
    volatile char position = 0;
    const auto offset = reinterpret_cast<std::uintptr_t>(&position) % stack.page;
    const auto size = (offset + stack.page - stack.page / 4) % stack.page + stack.page;
    auto* padding = static_cast<volatile char*>(alloca(size));
    padding[0] = 0;
    evaluateOnProtectedStack(stack);
    padding[size - 1] = position;
  } else {
    evaluateOnProtectedStack(stack);
  }
  return nullptr;
}

static void runGuarded(Evaluation& evaluation) {
  const auto pageSize = sysconf(_SC_PAGESIZE);
  if (pageSize <= 0) {
    throw std::runtime_error("Could not read the page size");
  }
  const auto page = static_cast<std::size_t>(pageSize);
  const std::size_t size = 1024 * 1024;
  auto* base = static_cast<char*>(mmap(nullptr, size, PROT_READ | PROT_WRITE, MAP_PRIVATE | MAP_ANON, -1, 0));
  if (base == MAP_FAILED) {
    throw std::runtime_error("Could not reserve a guarded stack");
  }
  GuardedStack stack{evaluation, page, size, base};
  guarded = &stack;
  struct sigaction action {
  }, previousSegv{}, previousBus{};
  action.sa_sigaction = growStack;
  action.sa_flags = SA_SIGINFO | SA_ONSTACK;
  sigemptyset(&action.sa_mask);
  if (sigaction(SIGSEGV, &action, &previousSegv) || sigaction(SIGBUS, &action, &previousBus)) {
    throw std::runtime_error("Could not install stack fault handlers");
  }
  pthread_attr_t attributes;
  pthread_t thread;
  if (pthread_attr_init(&attributes) || pthread_attr_setstack(&attributes, base, size) ||
      pthread_create(&thread, &attributes, evaluateThread, &stack) || pthread_join(thread, nullptr)) {
    throw std::runtime_error("Could not run a thread with a guarded stack");
  }
  pthread_attr_destroy(&attributes);
  sigaction(SIGBUS, &previousBus, nullptr);
  sigaction(SIGSEGV, &previousSegv, nullptr);
  munmap(base, size);
  guarded = nullptr;
  if (stack.error) {
    throw std::runtime_error(stack.error);
  }
}
#endif

static std::string balancedSum(const std::vector<std::string>& names, std::size_t first, std::size_t last) {
  if (last == first + 1) {
    return names[first];
  }
  const auto middle = first + (last - first) / 2;
  return "(" + balancedSum(names, first, middle) + "+" + balancedSum(names, middle, last) + ")";
}

static void run() {
  // Expression compilation loads the inputs before evaluation, so distinct
  // variables keep enough registers live to force stack spills.
#if defined(__aarch64__) || defined(_M_ARM64)
#ifndef _WIN32
  // Keep the frame within the current AArch64 emitter's displacement range.
  const std::size_t count = sysconf(_SC_PAGESIZE) > 4096 ? 3072 : 2048;
#else
  const std::size_t count = 2048;
#endif
#else
  const std::size_t count = 8192;
#endif
  std::vector<std::string> names;
  std::vector<double> values;
  double expected = 0;
  for (std::size_t i = 0; i < count; ++i) {
    names.push_back("v" + std::to_string(i));
    values.push_back(1.0 + i % 16);
    expected += values.back();
  }
  const auto expression = Parser::parse(balancedSum(names, 0, count)).optimize();
  const CompiledInputExpression explicitInputs(expression.getRootNode(), names);
  if (explicitInputs.scratchSize()) {
    throw std::runtime_error("Stack growth test requires generated Lepton code");
  }
  auto bound = expression.createCompiledExpression();
  for (std::size_t i = 0; i < names.size(); ++i) {
    bound.getVariableReference(names[i]) = values[i];
  }
  // Use fresh stacks for each evaluator. A previous probe must not commit
  // the pages needed for the next evaluation.
  const CompiledExpression* bindings[] = {nullptr, &bound};
  for (const auto* binding : bindings) {
    Evaluation evaluation{&explicitInputs, binding, values.data()};
#ifndef _WIN32
    // Resolve any lazy symbols before protecting the test stack.
    evaluation.run();
    evaluation.result = 0;
#endif
    runGuarded(evaluation);
    if (evaluation.result != expected) {
      throw std::runtime_error("Guarded-stack Lepton evaluation gave the wrong result");
    }
  }
}
} // namespace leptonStackTest
#endif
#endif
