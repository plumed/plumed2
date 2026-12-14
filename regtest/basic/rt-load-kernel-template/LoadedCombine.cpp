// A library loaded with LOAD that registers, under a name of its own, a template that the kernel
// instantiates too (COMBINE_SCALAR). The registry attributes an action to the library that contains
// its registration: with the address of the creator, the action was attributed to the kernel on
// macOS, where the weak definitions are shared by all the loaded libraries, and it was not found
// ("Action COMBINE_LOADED is not known").
#include "core/ActionRegister.h"
#include "function/Combine.h"
#include "function/FunctionOfScalar.h"

namespace PLMD {
namespace rtloadkerneltemplate {

typedef function::FunctionOfScalar<function::Combine> LoadedCombine;
PLUMED_REGISTER_ACTION(LoadedCombine,"COMBINE_LOADED")

}
}
