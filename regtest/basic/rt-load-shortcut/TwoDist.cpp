// A shortcut that lives in a library loaded with LOAD, made of actions of the same library:
// its input lines, the outputs (t.sum) and the action created with a suffix (TWODIST_SCALAR) are
// found through the actions that LOAD registers (they stopped with "found no action with name
// TWODIST_LOCALSUM to create shortcut" and "found no element in t with label sum").
#include "core/ActionShortcut.h"
#include "core/ActionRegister.h"
#include "function/Combine.h"
#include "function/FunctionOfScalar.h"

namespace PLMD {
namespace rtloadshortcut {

// a type of this library: the registry attributes an action to the library that defines its creator,
// and a creator also instantiated in the kernel (FunctionOfScalar<Combine>) can be the kernel's (macOS)
struct LocalSum : public function::Combine {};
typedef function::FunctionOfScalar<LocalSum> LocalCombine;
PLUMED_REGISTER_ACTION(LocalCombine,"TWODIST_LOCALSUM")
PLUMED_REGISTER_ACTION(LocalCombine,"TWODIST_SCALAR")

class TwoDist : public ActionShortcut {
public:
  explicit TwoDist(const ActionOptions&);
  static void registerKeywords(Keywords& keys);
};

PLUMED_REGISTER_ACTION(TwoDist,"TWODIST")

void TwoDist::registerKeywords(Keywords& keys) {
  ActionShortcut::registerKeywords(keys);
  keys.add("compulsory","ATOMS1","the atoms of the first distance");
  keys.add("compulsory","ATOMS2","the atoms of the second distance");
  keys.setValueDescription("scalar","the first distance minus the second");
  keys.addOutputComponent("sum","default","scalar","the sum of the two distances");
  keys.needsAction("DISTANCE");
  keys.needsAction("TWODIST_LOCALSUM");
  keys.addActionNameSuffix("_SCALAR");
}

TwoDist::TwoDist(const ActionOptions&ao):
  Action(ao),
  ActionShortcut(ao) {
  std::string a1, a2;
  parse("ATOMS1",a1);
  parse("ATOMS2",a2);
  const std::string& l=getShortcutLabel();
  readInputLine(l + "_d1: DISTANCE ATOMS=" + a1);
  readInputLine(l + "_d2: DISTANCE ATOMS=" + a2);
  readInputLine(l + "_sum: TWODIST_LOCALSUM ARG=" + l + "_d1," + l + "_d2 PERIODIC=NO");
  readInputLine(l + ": TWODIST_SCALAR ARG=" + l + "_d1," + l + "_d2 COEFFICIENTS=1,-1 PERIODIC=NO");
}

}
}
