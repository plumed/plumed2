"""Compile/link probes for optional native features, independent of conda policy."""

import os
import re
import shlex
import subprocess

from symbols import module_symbol


def require_shared_hdf5_for_threads(library, compiler_flags, soext):
    """Keep thread-exit callbacks out of an unloadable HDF5 provider."""
    nm = shlex.split(os.environ.get("NM", "nm"))
    dynamic = [] if soext == "dylib" else ["-D"]
    imports = subprocess.check_output([*nm, *dynamic, "-u", library], text=True)
    if re.search(r"\b_?H5Fopen(?:@\S+)?[ \t]*$", imports, re.MULTILINE):
        return
    macros = subprocess.check_output(
        [*compiler_flags, "-dM", "-E", "-x", "c++", "-"],
        input="#include <hdf5.h>\n",
        text=True,
    )
    if re.search(
        r"^#define H5_HAVE_THREADSAFE(?:_API)?[ \t]+1\b", macros, re.MULTILINE
    ):
        raise SystemExit(
            "The hdf5 extension requires a shared HDF5 library when thread safety is enabled."
        )


PROBES = {
    "BOOST_SERIALIZATION": {
        "source": "#include <boost/archive/text_oarchive.hpp>\n#include <sstream>\nint main(){std::ostringstream s; boost::archive::text_oarchive a(s); int n=0; a << n;}",
        "libraries": ["boost_serialization"],
    },
    "FFTW": {
        "source": "#include <fftw3.h>\nint main(){return fftw_plan_dft_1d(1, nullptr, nullptr, FFTW_FORWARD, FFTW_ESTIMATE)==nullptr;}",
        "libraries": ["fftw3"],
    },
    "LIBTORCH": {
        "source": "#include <torch/torch.h>\n#include <torch/script.h>\nint main(){return torch::ones({1}).numel()!=1;}",
        "libraries": ["torch_cpu", "c10"],
        "includes": ["include/torch/csrc/api/include"],
    },
    "LIBMETATOMIC": {
        "source": """#include <torch/script.h>
#include <metatensor.hpp>
#include <metatensor/torch.hpp>
#include <metatomic/torch.hpp>
#if METATOMIC_TORCH_VERSION_MAJOR != 0 || METATOMIC_TORCH_VERSION_MINOR != 1 || METATOMIC_TORCH_VERSION_PATCH < 12
#error metatomic-torch >=0.1.12,<0.2 is required
#endif
int main(){metatomic_torch::version(); metatensor_torch::version(); mts_version();}
""",
        "libraries": [
            "metatomic_torch",
            "metatensor_torch",
            "metatensor",
            "torch_cpu",
            "c10",
        ],
        "includes": ["include/torch/csrc/api/include"],
    },
    "LIBHDF5": {
        "source": "#include <hdf5.h>\nint main(){unsigned a,b,c; return H5get_libversion(&a,&b,&c);}",
        "libraries": ["hdf5"],
        "pkg_config": [["hdf5"]],
    },
    "LIBITENSOR": {
        "source": '#include <itensor/all.h>\nint main(){auto i=itensor::Index(2,"i"); auto j=itensor::Index(2,"j"); auto t=itensor::ITensor(i,j); return 0;}',
        "libraries": ["itensor", "openblas", "hdf5_hl", "hdf5"],
        "flags": ["-fconcepts"],
    },
    "KENREF": {
        "source": """#include "core/ModelRegistry.h"
#if !__has_include("KEnRefBias_setup.cpp")
#error missing KEnRef PLUMED interface source
#endif
int main(){::kenref::bootstrapModels();}
""",
        "libraries": [],
        "flags": ["-DKENREF_DOUBLE"],
        "pkg_config": [
            ["kenref_plumed", "kenref_core >= 2.0.0"],
            ["kenref_plumed_and_eigen3", "kenref_and_eigen3 >= 2.0.0"],
        ],
    },
}


class FeatureProbes:
    def __init__(
        self, compiler, cppflags, cxxflags, ldflags, prefix, directory, resolved=None
    ):
        self.compiler = compiler
        self.cppflags = cppflags
        self.cxxflags = cxxflags
        self.ldflags = ldflags
        self.prefix = prefix
        self.directory = directory
        self.resolved = resolved or {}
        directory.mkdir(parents=True, exist_ok=True)
        self.results = {}

    def probe(self, feature):
        if feature in self.results:
            return self.results[feature]
        definition = PROBES[feature]
        includes = ["-I" + str(self.prefix / "include")]
        includes += [
            "-I" + str(self.prefix / path) for path in definition.get("includes", [])
        ]
        includes += definition.get("flags", [])
        native = ["-l" + name for name in definition["libraries"]]
        configured = self.resolved.get(feature)
        if configured:
            includes += configured[0]
            native = list(configured[1])
        packages_to_try = definition.get("pkg_config", [])
        # A packaged HDF5 supplies both headers and library in this prefix.
        # A system pkg-config entry can otherwise mix two HDF5 ABIs.
        if configured or (
            feature == "LIBHDF5" and (self.prefix / "include" / "hdf5.h").is_file()
        ):
            packages_to_try = ()
        for packages in packages_to_try:
            pkg_environment = dict(os.environ, PKG_CONFIG_ALLOW_SYSTEM_LIBS="1")
            try:
                cflags, libraries = (
                    subprocess.check_output(
                        ["pkg-config", argument, *packages],
                        text=True,
                        stderr=subprocess.DEVNULL,
                        env=pkg_environment,
                    )
                    for argument in ("--cflags", "--libs")
                )
            except (OSError, subprocess.CalledProcessError):
                continue
            includes += shlex.split(cflags)
            native = shlex.split(libraries)
            break
        source = self.directory / (feature + ".cpp")
        output = self.directory / (feature + ".exe")
        source.write_text(definition["source"])
        command = [
            *self.compiler,
            *self.cppflags,
            *self.cxxflags,
            *includes,
            source,
            *self.ldflags,
            "-L" + str(self.prefix / "lib"),
            *native,
            "-o",
            output,
        ]
        result = subprocess.run(
            list(map(str, command)), check=False, text=True, capture_output=True
        )
        log = result.stdout + result.stderr
        if result.returncode and feature == "BOOST_SERIALIZATION":
            # MacPorts can provide only the multithreaded library name.
            command[command.index("-lboost_serialization")] = "-lboost_serialization-mt"
            result = subprocess.run(
                list(map(str, command)), check=False, text=True, capture_output=True
            )
            log += (
                "\nRetry with boost_serialization-mt:\n" + result.stdout + result.stderr
            )
            if result.returncode == 0:
                native[native.index("-lboost_serialization")] = (
                    "-lboost_serialization-mt"
                )
        # Recent LibTorch headers require C++20. Upgrade only the modules using
        # these headers, retaining the kernel's C++ ABI and compiler settings.
        if result.returncode and feature in ("LIBTORCH", "LIBMETATOMIC"):
            includes.append("-std=c++20")
            command.insert(
                len(self.compiler) + len(self.cppflags) + len(self.cxxflags),
                "-std=c++20",
            )
            result = subprocess.run(
                list(map(str, command)), check=False, text=True, capture_output=True
            )
            log += "\nRetry with C++20:\n" + result.stdout + result.stderr
        (self.directory / (feature + ".log")).write_text(log)
        enabled = result.returncode == 0
        self.results[feature] = (
            enabled,
            includes if enabled else [],
            native if enabled else [],
        )
        print(
            f"Native feature {feature}: {'enabled' if enabled else 'unavailable'}",
            flush=True,
        )
        return self.results[feature]

    def module_flags(self, features, required=(), optional=(), disabled=()):
        unknown = (set(required) | set(optional)) - PROBES.keys()
        if unknown:
            raise ValueError(
                "No native compile/link probe for " + ", ".join(sorted(unknown))
            )
        features = (set(features) | set(required) | set(optional)) - set(disabled)
        cpp = []
        libraries = []
        enabled = {}
        for feature in PROBES:
            if feature not in features:
                continue
            available, includes, native = self.probe(feature)
            cpp.append("-U__PLUMED_HAS_" + feature)
            if available:
                cpp += ["-D__PLUMED_HAS_" + feature + "=1", *includes]
                libraries += native
            enabled[feature] = available
            if feature in required and not available:
                raise ValueError(
                    "Required conda feature " + feature + " is unavailable"
                )
        cpp += ["-U__PLUMED_HAS_" + feature for feature in disabled]
        enabled.update({feature: False for feature in disabled})
        # A later archive can require another occurrence of a library that
        # was passed earlier and discarded by the linker under --as-needed.
        return cpp, libraries, enabled


def dependency_identity(name, dependencies):
    """Keep declared native dependencies under --as-needed/dead_strip_dylibs."""
    code = ""
    for index, dependency in enumerate(dependencies):
        symbol = module_symbol(dependency)
        code += f'extern "C" const char* {symbol}();\n'
        code += f'extern "C" const void* plumed_dependency_anchor_{module_symbol(name)}_{index}() {{ return reinterpret_cast<const void*>(&{symbol}); }}\n'
    return code


def feature_identity(name, features):
    """Export actual compiled features instead of trusting installed metadata."""
    code = f'extern "C" const char* {module_symbol(name)}_features() {{ return ""\n'
    for feature in sorted(set(features)):
        code += f"#if defined(__PLUMED_HAS_{feature}) && __PLUMED_HAS_{feature}\n"
        names = {"MPI": "mpi real_mpi", "THREAD_MPI": "thread_mpi mpi"}.get(
            feature, feature.lower()
        )
        code += '  "' + names + ' "\n#endif\n'
    return code + "; }\n"
