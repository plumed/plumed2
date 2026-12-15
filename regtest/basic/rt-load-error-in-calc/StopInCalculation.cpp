#include "core/ActionPilot.h"
#include "core/ActionRegister.h"

#include <cstdio>
#include <stdexcept>

namespace PLMD {
namespace {

struct LibraryLifetime {
  ~LibraryLifetime() {
    std::fputs("test library unloaded\n", stderr);
  }
};

LibraryLifetime libraryLifetime;

class LoadedActionError final : public std::runtime_error {
public:
  LoadedActionError() : std::runtime_error("custom error from loaded action") {}
  ~LoadedActionError() override {
    std::fputs("custom exception destroyed\n", stderr);
  }
};

class StopInCalculation : public ActionPilot {
  bool custom = false;
public:
  explicit StopInCalculation(const ActionOptions& options)
    : Action(options), ActionPilot(options) {
    parseFlag("CUSTOM", custom);
    checkRead();
  }

  static void registerKeywords(Keywords& keys) {
    Action::registerKeywords(keys);
    ActionPilot::registerKeywords(keys);
    keys.add("compulsory", "STRIDE", "1", "frequency for running this action");
    keys.addFlag("CUSTOM", false, "throw a custom exception defined in this library");
  }

  std::string writeInGraph() const override {
    if(custom) {
      throw LoadedActionError();
    }
    return Action::writeInGraph();
  }

  void calculate() override {
    if(custom) {
      try {
        throw LoadedActionError();
      } catch(...) {
        plumed_error_nested() << "nested error thrown inside loaded action";
      }
    }
    plumed_error() << "PLUMED error from loaded action";
  }

  void apply() override {}
};

PLUMED_REGISTER_ACTION(StopInCalculation, "STOP_IN_CALCULATION")

}
}
