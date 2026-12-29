#include "plumed/tools/Tools.h"
#include "plumed/tools/AtomNumber.h"
#include <fstream>
#include <limits>
#include <string>

int main() {
  const unsigned limit=std::numeric_limits<unsigned>::max()/2;
  PLMD::AtomNumber atom;
  bool ok=PLMD::Tools::convertNoexcept(std::to_string(limit-1),atom) && atom.serial()==limit-1;
  for(const std::string& invalid : {std::string("0"),std::string("-1"),std::to_string(limit),
                                   std::to_string(limit+1),"-"+std::to_string(std::numeric_limits<unsigned>::max())}) {
    ok=ok && !PLMD::Tools::convertNoexcept(invalid,atom) && atom.serial()==limit-1;
  }
  std::ofstream("output")<<(ok ? "PASS" : "FAIL")<<" atom serial range and unchanged destination\n";
}
