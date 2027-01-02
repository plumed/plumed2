#include "colvar/Colvar.h"
#include "core/ActionRegister.h"

namespace PLMD {

// a distance (component d) and a component without derivatives (component n)
class MonitoredDistance : public Colvar {
public:
  static void registerKeywords( Keywords& keys );
  explicit MonitoredDistance(const ActionOptions&);
  void calculate() override;
};

PLUMED_REGISTER_ACTION(MonitoredDistance,"MONITORED_DISTANCE")

void MonitoredDistance::registerKeywords( Keywords& keys ) {
  Colvar::registerKeywords( keys );
  keys.add("atoms","ATOMS","the pair of atoms");
  keys.addOutputComponent("d","default","scalar","the distance");
  keys.addOutputComponent("n","default","scalar","a number without derivatives");
}

MonitoredDistance::MonitoredDistance(const ActionOptions&ao):
  PLUMED_COLVAR_INIT(ao) {
  std::vector<AtomNumber> atoms;
  parseAtomList("ATOMS",atoms);
  checkRead();
  addComponentWithDerivatives("d");
  componentIsNotPeriodic("d");
  addComponent("n");
  componentIsNotPeriodic("n");
  requestAtoms(atoms);
}

void MonitoredDistance::calculate() {
  const Vector distance=delta(getPosition(0),getPosition(1));
  const double value=distance.modulo();
  Value* d=getPntrToComponent("d");
  setAtomsDerivatives(d,0,-distance/value);
  setAtomsDerivatives(d,1,distance/value);
  setBoxDerivatives(d,-Tensor(distance,distance/value));
  d->set(value);
  getPntrToComponent("n")->set(1.0);
}

}
