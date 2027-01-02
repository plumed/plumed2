#include "plumed/tools/SwitchingFunction.h"
#include <cfenv>
#include <fstream>
#include <string>

int main() {
  std::ofstream ofs("output");
  for(const std::string definition : {
        "CUSTOM FUNC=exp(-x) R_0=1.0 D_MAX=2.0", "MATHEVAL FUNC=exp(-x) R_0=1.0 D_MAX=2.0", "CUSTOM FUNC=exp(-x) R_0=1.0"
      }) {
    PLMD::SwitchingFunctionAccelerable function;
    std::string error;
    std::feclearexcept(FE_ALL_EXCEPT);
    function.set(definition,error);
    ofs<<definition<<" : "<<(error.empty() ? "no error" : error)
       <<(std::fetestexcept(FE_DIVBYZERO|FE_INVALID) ? " (with an invalid operation)" : "")<<"\n";
  }
}
