#include "plumed/tools/Tools.h"
#include "plumed/tools/AtomNumber.h"
#include <fstream>

int main() {
  PLMD::AtomNumber atom;
  const bool valid=PLMD::Tools::convertNoexcept("7",atom) && atom.serial()==7;
  const bool rejected=!PLMD::Tools::convertNoexcept("0",atom) && atom.serial()==7;
  std::ofstream out("output");
  out<<"valid "<<valid<<" zero rejected without changing atom "<<rejected<<"\n";
}
