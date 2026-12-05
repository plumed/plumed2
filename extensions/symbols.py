"""Native identity symbol names shared by source and plugin generators."""


def module_symbol(name):
    # Preserve the existing ABI for C-compatible names. A separate prefix plus
    # complete hexadecimal encoding makes hyphenated names collision-free.
    if "-" in name:
        return "plumed_encoded_module_" + name.encode("ascii").hex()
    return "plumed_module_" + name


def module_identity(name, build_id):
    symbol = module_symbol(name)
    abi_symbol = "plumed_extension_abi_" + build_id
    return (
        '#include "config/Config.h"\n'
        f'extern "C" const char {abi_symbol};\n'
        f'extern "C" const char* {symbol}() {{ return "{build_id}"; }}\n'
        f'extern "C" const void* {symbol}_kernel() {{\n'
        f"  return {abi_symbol} == 1\n"
        "    ? reinterpret_cast<const void*>(&PLMD::config::getModuleBuildID)\n"
        "    : nullptr;\n"
        "}\n"
    )
