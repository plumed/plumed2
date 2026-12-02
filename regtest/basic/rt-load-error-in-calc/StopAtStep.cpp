// An action that stops with an error during the calculation, from a library
// loaded with LOAD. The exception is created by this library, so reporting it
// runs code of this library (the virtual functions of the exception).
#include "core/ActionPilot.h"
#include "core/ActionRegister.h"

namespace PLMD {
namespace rtloaderror {

class StopAtStep : public ActionPilot {
  long long int step=0;
public:
  explicit StopAtStep(const ActionOptions&ao):
    Action(ao),
    ActionPilot(ao) {
    parse("STEP",step);
    checkRead();
  }
  static void registerKeywords(Keywords& keys) {
    Action::registerKeywords(keys);
    ActionPilot::registerKeywords(keys);
    keys.add("compulsory","STRIDE","1","the frequency with which the step is checked");
    keys.add("compulsory","STEP","the step at which the calculation stops with an error");
  }
  void calculate() override {
    if(getStep()==step) {
      plumed_error()<<"stopped at step "<<step;
    }
  }
  void apply() override {}
};

PLUMED_REGISTER_ACTION(StopAtStep,"STOP_AT_STEP")

}
}
