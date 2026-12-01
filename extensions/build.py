#!/usr/bin/env python3
"""Build shared modules against a native or installed kernel."""

import argparse
import hashlib
import json
import os
import re
import shlex
import shutil
import subprocess
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import python_embed
from conda_config import build_environment, supported
from features import FeatureProbes, dependency_identity, feature_identity
from hpc_modulefile import modulefile, modulefile_name, site_dependencies
from inventory import build_modules, generate_catalog
from symbols import module_symbol

root = Path(__file__).resolve().parent.parent
config = {}
for line in (root / "Makefile.conf").read_text().splitlines():
    match = re.match(r"^(\w+)=(.*)$", line)
    if match:
        config[match[1]] = match[2]
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("action", choices=("build", "install"))
parser.add_argument("--native-kernel", type=Path)
parser.add_argument("--destdir", default="")
parser.add_argument("--libdir", type=Path)
parser.add_argument("--includedir", type=Path)
args = parser.parse_args()
native = args.native_kernel is not None
soext = config["SOEXT"]
environment = dict(os.environ, PLUMED_AUTOLOAD="0")
if native:
    base_kernel = args.native_kernel.resolve(strict=True)
    base_libdir = base_kernel.parent
    base_headers = root / "src"
    base = Path(config["prefix"])
    selected = config["PLUMED_NATIVE_EXTENSIONS"].split()
    build_id = (root / "src/config/module-build-id").read_text().strip()
    builtin = set(
        subprocess.check_output(
            [str(root / "src/maketools/find_modules.sh")], text=True
        ).split()
    )
    work = (
        root
        / "_extensions"
        / ("native-install" if args.action == "install" else "native")
    )
    if args.action == "install":
        if not (args.libdir and args.includedir):
            parser.error("native install needs --libdir and --includedir")
        install_libdir = Path(args.destdir + str(args.libdir))
        install_headers = (
            Path(args.destdir + str(args.includedir)) / config["program_name"]
        )
    else:
        install_libdir = work
else:
    base = Path(config["EXTENSION_BASE"])
    prefix = Path(config["EXTENSION_PREFIX"])
    base_libdir = base / "lib"
    base_headers = base / "include/plumed"
    base_kernel = base_libdir / f"libplumedKernel.{soext}"
    install_libdir = prefix / "lib"
    install_headers = prefix / "include/plumed"
    selected = config["EXTENSION_MODULES"].split()
    build_id = config["EXTENSION_BUILD_ID"]
    work = root / "_extensions"
    program = str(base / "bin/plumed")
    builtin = set(
        subprocess.check_output(
            [program, "--list-modules"], env=environment, text=True
        ).split()
    )
    current_id = subprocess.check_output(
        [program, "--module-build-id"], env=environment, text=True
    ).strip()
    if current_id != build_id:
        raise SystemExit("The installed base changed: configure the extensions again")
conda_build = not native and os.environ.get("PLUMED_CONDA_BUILD") == "1"
modules = generate_catalog()["modules"] if conda_build else build_modules()
install_modulefiles = args.action == "install" and not conda_build
if install_modulefiles:
    try:
        hpc_dependencies = site_dependencies(
            os.environ.get("PLUMED_MODULEFILE_DEPENDENCIES")
        )
    except (OSError, ValueError) as error:
        parser.error(f"PLUMED_MODULEFILE_DEPENDENCIES: {error}")
work.mkdir(parents=True, exist_ok=True)
# Modules with "toolchain: cuda": see extensions/configure.py and src/maketools/cuda-flags
cuda_backend = config.get("EXTENSION_CUDA_BACKEND", "nvcc")
cuda_compiler = shlex.split(config.get("EXTENSION_CUDA_COMPILER", "")) or [cuda_backend]
cudart = config.get("EXTENSION_CUDART", "shared")
# Modules with "toolchain: openacc": see extensions/configure.py
nvcxx = shlex.split(config.get("EXTENSION_NVCXX", "")) or ["nvc++"]
acctarget = config.get("EXTENSION_ACCTARGET", "gpu")
nvcxxflags = shlex.split(config.get("EXTENSION_NVCXXFLAGS", ""))

# Installed kernel headers are immutable, but an installed older extension must
# not hide the source headers of another extension being rebuilt in this tree.
module_headers = work / ("headers-" + build_id)
module_headers.mkdir(exist_ok=True)
for module in modules:
    if module in builtin:
        continue
    link = module_headers / module
    target = root / "src" / module
    if link.is_symlink() and link.resolve() != target.resolve():
        link.unlink()
    if not link.exists():
        link.symlink_to(target, target_is_directory=True)


# Preserve literal quotes in -D flags: make passes these through a shell once.
def flags(key):
    return shlex.split(config.get(key, ""))


# PACKAGE_STRING is informational and contains escaped spaces; all ABI feature
# macros and compiler flags are preserved without running shell expansions.
cppflags = [word for word in flags("CPPFLAGS") if not word.startswith("-DPACKAGE_")]
compiler = shlex.split(os.environ.get("CXX", "")) or flags("CXX")
cxxflags = shlex.split(os.environ.get("CXXFLAGS", "")) or flags("CXXFLAGS")
if not any(flag.startswith("-std=") for flag in cxxflags):
    cxxflags.append("-std=c++17")
if "-fPIC" not in cxxflags:
    cxxflags.append("-fPIC")
linker_flags = flags("LDSHARED")[len(flags("CXX")) :]
base_runpath = flags("LD_MAIN_RUNPATH")
external_runpath = []
if (
    len(base_runpath) >= 2
    and base_runpath[-2] == "-Wl,-R"
    and base_runpath[-1].startswith("-Wl,")
    and linker_flags[-len(base_runpath) :] == base_runpath
):
    # The kernel's first entry is a Make variable for its install directory.
    # The extension supplies its own kernel path and preserves the user's
    # remaining library search paths without passing unexpanded Make syntax.
    linker_flags = linker_flags[:-2]
    external_runpath = [
        path for path in base_runpath[-1][4:].split(":")[1:] if Path(path).is_absolute()
    ]
linker = [*compiler, *linker_flags]
# Runtime flags generated by parallel code belong to the extension itself.
# The kernel's private native libraries do not: importing all of them also
# requires development symlinks absent from a runtime-only base installation.
runtime_flags = [
    flag
    for flag in cxxflags
    if flag.startswith(
        ("-fopenmp", "-qopenmp", "-fiopenmp", "-openmp", "-mp", "-pthread", "-stdlib=")
    )
]
# The kernel and extensions may themselves use POSIX dynamic loading. On
# older Linux sysroots these symbols still live in a separate system library.
runtime_flags += [flag for flag in flags("LIBS") if flag == "-ldl"]
# Apple Clang can enable OpenMP with a preprocessor flag and an explicit
# runtime library. Its driver then contributes no OpenMP linker flags.
dynamic_flags = flags("DYNAMIC_LIBS")
openmp_libraries = [
    flag
    for flag in dynamic_flags
    if flag in ("-lomp", "-lgomp", "-liomp5")
    or (
        Path(flag).is_absolute()
        and re.match(r"^lib(?:omp|gomp|iomp5)\.", Path(flag).name)
    )
]
if openmp_libraries:
    runtime_flags += [
        flag for flag in dynamic_flags if flag.startswith("-L")
    ] + openmp_libraries
cppflags += shlex.split(os.environ.get("CPPFLAGS", ""))


# USE describes source dependencies. Of these, only omitted modules are separate
# libraries. No shortcut/action dependency inference is performed.
def dependencies(name):
    return [
        dep
        for dep in modules[name]["source_use"]
        if dep not in builtin and dep in modules
    ]


# Dependencies already installed as extensions of the base, for its build (e.g. the
# a separately installed symfunc): linked, not built again unless selected.
installed = {}
variants = {}
registrations = (
    [] if native else sorted((base_libdir / "plumed/plugins").glob("*.plumed"))
)
for registration in registrations:
    fields = dict(
        line.split(" ", 1)
        for line in registration.read_text().splitlines()
        if " " in line
    )
    library = base_libdir / f"libplumed-ext-{registration.stem}.{soext}"
    if (
        registration.stem in modules
        and registration.stem not in selected
        and fields.get("build") == build_id
        and library.exists()
    ):
        installed[registration.stem] = library
        variants[registration.stem] = fields.get("variant", "")

order = []
visiting = set()


def visit(name):
    if name in order:
        return
    if name in visiting:
        raise SystemExit(f"cyclic module dependency: {name}")
    visiting.add(name)
    for dep in dependencies(name):
        if dep not in installed:
            visit(dep)
    visiting.remove(name)
    order.append(name)


def available(name):
    return supported(modules[name]["conda"]) and all(
        dep in installed or available(dep) for dep in dependencies(name)
    )


for module in selected:
    if conda_build and not available(module):
        print(
            f"Skipping {module}: unsupported conda target or hard dependency",
            flush=True,
        )
        continue
    visit(module)

if native and args.action == "build":
    for registration in (work / "plumed/plugins").glob("*.plumed"):
        if registration.stem not in order:
            registration.unlink()


def run(command, env=None):
    print(shlex.join(map(str, command)), flush=True)
    subprocess.run(list(map(str, command)), check=True, env=env)


header_hash = hashlib.sha256()
for header in sorted((root / "src").rglob("*")):
    if not header.is_file() or header.suffix not in (
        ".h",
        ".hpp",
        ".inl",
        ".tpp",
        ".cuh",
    ):
        continue
    header_hash.update(str(header.relative_to(root / "src")).encode())
    header_hash.update(header.read_bytes())
# Native headers/ABI can change independently of the immutable base package.
for metadata in sorted((base / "conda-meta").glob("*.json")):
    header_hash.update(metadata.read_bytes())
headers = header_hash.hexdigest()


def compile_source(task):
    command, source, obj, env = task
    # the compiler that an MPI wrapper calls is part of the command
    wrapped = [
        (env or os.environ).get(variable, "")
        for variable in ("OMPI_CXX", "MPICH_CXX", "I_MPI_CXX")
    ]
    signature = hashlib.sha256(
        (json.dumps([*map(str, command), *wrapped]) + headers + build_id).encode()
        + source.read_bytes()
    ).hexdigest()
    stamp = obj.with_suffix(".signature")
    if obj.exists() and stamp.exists() and stamp.read_text() == signature:
        return
    run(command, env)
    stamp.write_text(signature)


numeric_symbols = {}
for component in ("blas", "lapack"):
    header = (root / "src" / component / (component + ".h")).read_text()
    numeric_symbols[component] = set(
        re.findall(r"PLUMED_BLAS_F77_FUNC\(\s*([a-z0-9_]+)\s*,", header)
    )

native_report = {}
extension_ldflags = flags("LDFLAGS")
resolved_features = {}
if native:
    extension_ldflags += flags("EXTENSION_NATIVE_LDFLAGS")
    if flags("ITENSOR_LIBS"):
        resolved_features["LIBITENSOR"] = (
            [],
            flags("ITENSOR_LIBS") + flags("HDF5_LIBS"),
        )
    if config.get("HAVE_KENREF") == "yes":
        # configure may have installed KEnRef into a private prefix accessible
        # through pkg-config only during configure.
        resolved_features["KENREF"] = (
            flags("KENREF_PLUMED_CPPFLAGS") + flags("KENREF_INCLUDE"),
            flags("KENREF_LIBS"),
        )
probes = FeatureProbes(
    compiler,
    cppflags,
    cxxflags,
    extension_ldflags,
    base,
    work / "probes",
    resolved=resolved_features,
)


def numeric_link_flags(objects):
    # Public inline matrix helpers can emit native BLAS/LAPACK calls even when
    # the module itself has no feature guards. Inspect actual imports, keeping
    # this independent of shortcut/action dependencies.
    nm = shlex.split(os.environ.get("NM", "nm"))
    output = subprocess.check_output([*nm, "-u", *map(str, objects)], text=True)
    undefined = {
        line.split()[-1].split("@", 1)[0].strip("_").lower()
        for line in output.splitlines()
        if line.split()
    }
    needed = {
        component: sorted(undefined & names)
        for component, names in numeric_symbols.items()
    }
    selected = []
    if any(needed.values()):
        dynamic = flags("DYNAMIC_LIBS")
        for index, flag in enumerate(dynamic):
            lower = flag.lower()
            provider = any(
                name in lower
                for name in ("openblas", "mkl", "atlas", "blis", "accelerate", "veclib")
            )
            direct = any(
                needed[component] and component in lower for component in needed
            )
            if flag.startswith("-L") or (
                (flag.startswith("-l") or Path(flag).is_absolute())
                and (provider or direct)
            ):
                selected.append(flag)
            elif (
                flag == "-framework"
                and index + 1 < len(dynamic)
                and dynamic[index + 1] == "Accelerate"
            ):
                selected.extend([flag, "Accelerate"])
    return selected, needed


def cuda_flags(*arguments):
    """The only copy of the flag rules for nvcc and hipcc, shared with configure."""
    output = subprocess.check_output(
        [str(root / "src/maketools/cuda-flags"), *map(str, arguments)], text=True
    )
    return output.splitlines()


cuda_toolchain = {}


def cuda_settings():
    """Compiler flags, link flags and registration variant of the cuda toolchain."""
    if cuda_toolchain:
        return cuda_toolchain
    extra = shlex.split(config.get("EXTENSION_NVCCFLAGS", ""))
    libdir = config.get("EXTENSION_CUDA_LIBDIR", "")
    if cuda_backend == "hipcc":
        hipcc = shutil.which(cuda_compiler[0])
        if not hipcc:
            raise SystemExit(f"{cuda_compiler[0]} not found")
        targets = config.get("EXTENSION_HIP_ARCHITECTURES", "")
        flags_ = ["-x", "hip"] + [
            "--offload-arch=" + target for target in targets.split()
        ]
        if any(flag.startswith("-D__PLUMED_HAS_MPI") for flag in cppflags):
            flags_ += cuda_flags("mpi-include", *compiler)
        if not libdir:
            libdir = str(Path(hipcc).resolve().parent.parent / "lib")
        libraries = ["-lamdhip64"]
        version = subprocess.check_output(
            [str(Path(hipcc).parent / "hipconfig"), "--version"], text=True
        )
        variant = "rocm" + ".".join(version.strip().split(".")[:2])
        macro = "-D__PLUMED_HAS_HIP=1"
    else:
        flags_ = ["-ccbin", *cuda_flags("host-compiler", *compiler)]
        if not libdir:
            for directory in cuda_flags("libdirs", *cuda_compiler):
                if (Path(directory) / f"libcudart.{soext}").exists() or (
                    Path(directory) / "libcudart_static.a"
                ).exists():
                    libdir = directory
                    break
            else:
                raise SystemExit(
                    "cannot find the CUDA runtime library: set CUDA_LIBDIR"
                )
        libraries = (
            ["-lcudart"]
            if cudart == "shared"
            else ["-lcudart_static", "-ldl", "-lrt", "-lpthread"]
        )
        version = subprocess.check_output([*cuda_compiler, "--version"], text=True)
        release = re.search(r"release ([0-9]+\.[0-9]+)", version)
        if not release:
            raise SystemExit(f"cannot read the CUDA version from {cuda_compiler[0]}")
        variant = "cuda" + release[1]
        macro = "-D__PLUMED_HAS_CUDA=1"
    # The GPU runtime belongs to this library: never unload it while an MD code
    # may still hold GPU memory (PLUMED unloads libraries when it is destroyed).
    nodelete = [] if soext == "dylib" else ["-Wl,-z,nodelete"]
    cuda_toolchain.update(
        flags=flags_,
        extra=extra,
        link=["-L" + libdir, *libraries, *nodelete],
        variant=os.environ.get("PLUMED_EXTENSION_VARIANT", variant),
        macro=macro,
    )
    return cuda_toolchain


openacc_toolchain = {}


def openacc_exports():
    """The version script of the openacc modules: only their identity is exported."""
    script = work / "openacc-exports.map"
    # a named version node: nvc++ links the NVIDIA runtime with version scripts of its
    # own, and ld refuses an anonymous one next to them
    text = "PLUMED_MODULE {\n  global:\n    plumed_module_*;\n    plumed_dependency_anchor_*;\n  local:\n    *;\n};\n"
    if not script.is_file() or script.read_text() != text:
        script.write_text(text)
    return script


def openacc_settings():
    """Compiler, flags, link flags and registration variant of the openacc toolchain."""
    if openacc_toolchain:
        return openacc_toolchain
    compiler_ = nvcxx
    env = None
    if any(flag.startswith("-D__PLUMED_HAS_MPI") for flag in cppflags):
        # the MPI wrapper of the base (without a launcher such as ccache), calling
        # nvc++: these variables are read by the OpenMPI, MPICH and Intel MPI
        # wrappers; a value already set in the environment takes precedence
        launcher = Path(compiler[0]).name in ("ccache", "sccache")
        compiler_ = compiler[1:] if launcher else compiler
        env = dict(os.environ)
        for variable in ("OMPI_CXX", "MPICH_CXX", "I_MPI_CXX"):
            env.setdefault(variable, shlex.join(nvcxx))
    target = ["-acc=" + acctarget]
    macros = ["-D__PLUMED_HAS_OPENACC=1"]
    # code that is only needed with GPUs (e.g. keeping the CUDA context of the MD code)
    if "gpu" in acctarget.split(","):
        macros.append("-DPLUMED_OPENACC_GPU")
    version = subprocess.check_output([*nvcxx, "--version"], text=True, env=env)
    release = re.search(r"nvc\+\+ ([0-9]+\.[0-9]+)", version)
    if not release:
        raise SystemExit(f"cannot read the NVHPC version from {nvcxx[0]}")
    if "gpu" in acctarget.split(","):
        # the CUDA version of the device code, when it is chosen with -gpu=...,cudaX.Y
        cuda = re.search(r"-gpu=\S*cuda([0-9]+\.[0-9]+)", " ".join(nvcxxflags))
        suffix = "_cuda" + cuda[1] if cuda else ""
    else:
        suffix = "_host"
    openacc_toolchain.update(
        compiler=compiler_,
        env=env,
        flags=[*nvcxxflags, *target],
        macros=macros,
        # -static-nvidia keeps the NVIDIA runtime private to the library (otherwise,
        # with a kernel built with GCC and OpenMP, the acc_* calls resolve to libgomp).
        # nodelete: the static runtime is finalized when the library is unloaded,
        # which would invalidate the GPU memory of the MD code (PLUMED unloads the
        # libraries when it is destroyed, MD codes destroy PLUMED before freeing
        # their own GPU memory). -Bsymbolic: the module calls its own copies of the
        # recompiled core sources (see recompile in module.yml), never the ones of
        # the kernel, whose OpenACC directives were ignored by the C++ compiler.
        # The version script keeps these copies, and the ones of the templates of
        # the modules it uses, out of the dynamic symbol table: other libraries must
        # not call them (e.g. symfunc, installed as an extension, ran its CPU sums
        # with the copies compiled by nvc++, without OpenMP); only the identity of
        # the module (plumed_module_*, plumed_dependency_anchor_*) is exported.
        link=[
            *nvcxxflags,
            *target,
            "-static-nvidia",
            *(
                []
                if soext == "dylib"
                else [
                    "-Wl,-z,nodelete",
                    "-Wl,-Bsymbolic",
                    "-Wl,--version-script=" + str(openacc_exports()),
                ]
            ),
        ],
        variant=os.environ.get(
            "PLUMED_EXTENSION_VARIANT", "nvhpc" + release[1] + suffix
        ),
    )
    return openacc_toolchain


def kernel_providers(symbols):
    """The libraries loaded with the kernel that define some of the symbols.

    -llapack can be found where the kernel does not take its LAPACK from: with
    the NVIDIA HPC SDK in LIBRARY_PATH (as its environment modules do) the C++
    compiler of the base finds the SDK's liblapack, whose routines are not in
    that library itself, and a module linked with -z defs then misses them."""
    if not symbols or soext == "dylib":
        return []
    nm = shlex.split(os.environ.get("NM", "nm"))
    result = []
    for line in subprocess.check_output(
        ["ldd", str(base_kernel)], text=True
    ).splitlines():
        fields = line.split()
        if "=>" not in fields or fields.index("=>") + 1 >= len(fields):
            continue
        path = fields[fields.index("=>") + 1]
        if not os.path.isabs(path):
            continue
        defined = subprocess.run(
            [*nm, "-D", "--defined-only", path],
            text=True,
            capture_output=True,
            check=False,
        ).stdout
        names = {
            entry.split()[-1].split("@", 1)[0].strip("_").lower()
            for entry in defined.splitlines()
            if entry.split()
        }
        if names & symbols:
            result.append(path)
    return result


def base_libraries(flags, symbols=()):
    """The -l flags as the libraries that the C++ compiler of the base links,
    followed by the libraries of the kernel that define the numeric symbols.

    nvc++ searches its own library directories first, and the NVIDIA HPC SDK has
    its own BLAS and LAPACK (e.g. a liblapack without the symbols of the system
    one): the module must link the libraries of the kernel."""
    launcher = Path(compiler[0]).name in ("ccache", "sccache")
    base_compiler = compiler[1:] if launcher else compiler
    search = [flag for flag in flags if flag.startswith("-L")]
    result = []
    for flag in flags:
        if flag.startswith("-l"):
            path = subprocess.check_output(
                [*base_compiler, *search, f"-print-file-name=lib{flag[2:]}.{soext}"],
                text=True,
            ).strip()
            if os.path.isabs(path) and Path(path).exists():
                flag = os.path.normpath(path)
        result.append(flag)
    return result + [
        path for path in kernel_providers(set(symbols)) if path not in result
    ]


def nvcxx_compatible(flags):
    """The C++ flags of the base without those that nvc++ must not get.

    The kernel is compiled by the C++ compiler and uses its OpenMP runtime: the
    module must not bring NVIDIA's (one OpenMP runtime per process). nvc++ does
    not know the other flags."""
    dropped = ("-fno-gnu-unique", "-Wno-unknown-pragmas", "-fconcepts")
    return [
        flag
        for flag in flags
        if flag not in dropped
        and not flag.startswith(("-fopenmp", "-qopenmp", "-fiopenmp", "-mp="))
        and flag not in ("-openmp", "-mp")
    ]


def check_recompiled_binding(library, objects):
    """Fail if a recompiled core symbol can be resolved to another library at runtime."""
    nm = shlex.split(os.environ.get("NM", "nm"))
    defined = {
        line.split()[-1]
        for line in subprocess.check_output(
            [*nm, "--defined-only", "--extern-only", *map(str, objects)], text=True
        ).splitlines()
        if len(line.split()) == 3
    }
    relocations = subprocess.check_output(
        [os.environ.get("READELF", "readelf"), "-rW", str(library)], text=True
    )
    unbound = sorted(
        {
            fields[4].split("@")[0]
            for fields in map(str.split, relocations.splitlines())
            if len(fields) >= 5 and fields[4].split("@")[0] in defined
        }
    )
    if not defined or unbound:
        raise SystemExit(
            f"{library.name}: recompiled core symbols resolved at runtime: "
            + (" ".join(unbound) if defined else "no symbol found in the objects")
        )
    print(
        f"{library.name}: the {len(defined)} symbols of the recompiled core sources"
        " are bound to the copies in the library",
        flush=True,
    )


python_toolchain = {}


def python_settings():
    """Compiler flags, link flags and registration variant of the python toolchain."""
    if python_toolchain:
        return python_toolchain
    python = config.get("EXTENSION_PYTHON_EMBED")
    if not python:
        raise SystemExit(
            "configure again: no Python for the modules with toolchain python"
        )
    try:
        python_toolchain.update(python_embed.settings(python, soext))
    except ValueError as error:
        raise SystemExit(str(error)) from error
    # GCC: no STB_GNU_UNIQUE symbols, which would prevent the library from being
    # unloaded (and the interpreter from being started again by a new library).
    probe = work / "probes" / "no-gnu-unique.cpp"
    probe.parent.mkdir(parents=True, exist_ok=True)
    probe.write_text("int main(){}\n")
    python_toolchain["cxxflags"] = (
        ["-fno-gnu-unique"]
        if subprocess.run(
            [
                *compiler,
                "-Werror",
                "-fno-gnu-unique",
                "-c",
                probe,
                "-o",
                probe.with_suffix(".o"),
            ],
            check=False,
            capture_output=True,
        ).returncode
        == 0
        else []
    )
    python_toolchain["variant"] = os.environ.get(
        "PLUMED_EXTENSION_VARIANT", python_toolchain["variant"]
    )
    return python_toolchain


def python_runtime(name, module_cppflags, module_cxxflags, search):
    """macOS: the private library that links libpython for the module.

    The module itself is linked with -undefined dynamic_lookup, so that when PLUMED
    runs inside a Python process the Python symbols are those of that process. When
    it is not, this library (a dependency of the module) loads libpython and makes
    its symbols global (extensions/python_runtime.cpp)."""
    settings = python_settings()
    directory = work / name
    obj = directory / "python_runtime.o"
    compile_source(
        (
            [
                *compiler,
                *module_cppflags,
                *module_cxxflags,
                *settings["flags"],
                "-I" + str(base_headers),
                "-I" + str(root / "src"),
                "-c",
                root / "extensions/python_runtime.cpp",
                "-o",
                obj,
            ],
            root / "extensions/python_runtime.cpp",
            obj,
            None,
        )
    )
    library = work / f"libplumed-ext-{name}-python.{soext}"
    run(
        [
            *linker,
            *flags("LDFLAGS"),
            "-Wl,-install_name,@rpath/" + library.name,
            *search[1:],
            "-L" + str(base_libdir),
            "-o",
            library,
            obj,
            base_kernel,
            *settings["link"],
        ]
    )
    kernel_id = (
        subprocess.check_output(["otool", "-D", str(base_kernel)], text=True)
        .splitlines()[1]
        .strip()
    )
    run(
        [
            "install_name_tool",
            "-change",
            kernel_id,
            ("@loader_path/" if native and args.action == "install" else "@rpath/")
            + base_kernel.name,
            library,
        ]
    )
    return library


installed_files = []
for name in order:
    directory = work / name
    directory.mkdir(exist_ok=True)
    sources = sorted((root / "src" / name).glob("*.cpp"))
    toolchain = modules[name]["toolchain"]
    cuda_sources = (
        sorted((root / "src" / name).glob("*.cu")) if toolchain == "cuda" else []
    )
    # core sources compiled again by nvc++ into the module (recompile in module.yml)
    recompiled = [root / "src" / source for source in modules[name]["recompile"]]
    identity = directory / "module_identity.cpp"
    policy = modules[name]["conda"] if conda_build else {}
    module_env = build_environment(
        policy, dict(os.environ, CPPFLAGS="", CXXFLAGS="", LDFLAGS="")
    )
    module_cppflags = cppflags + shlex.split(module_env.get("CPPFLAGS", ""))
    if toolchain == "cuda":
        module_cppflags.append(cuda_settings()["macro"])
    elif toolchain == "openacc":
        module_cppflags += openacc_settings()["macros"]
    module_cxxflags = cxxflags + shlex.split(module_env.get("CXXFLAGS", ""))
    if toolchain == "python":
        module_cppflags += [python_settings()["macro"], *python_settings()["flags"]]
        module_cxxflags += python_settings()["cxxflags"]
    module_ldflags = extension_ldflags + shlex.split(module_env.get("LDFLAGS", ""))
    module_probes = probes
    if any(policy.get(key) for key in ("cppflags", "cxxflags", "ldflags")):
        module_probes = FeatureProbes(
            compiler,
            module_cppflags,
            module_cxxflags,
            module_ldflags,
            base,
            work / "probes" / name,
        )
    try:
        feature_flags, native_flags, enabled_features = module_probes.module_flags(
            modules[name]["feature_guards"],
            sorted(
                (set(modules[name]["requires"]) - {"PYTHON_EMBED"})
                | set(policy.get("required_features", []))
            ),
            policy.get("optional_features", []),
            policy.get("disabled_features", []),
        )
    except ValueError as error:
        raise SystemExit(f"{name}: {error}") from error
    identity.write_text(
        '#include "config/Config.h"\n'
        + f'extern "C" const char* {module_symbol(name)}() {{ return "{build_id}"; }}\n'
        + f'extern "C" const void* {module_symbol(name)}_kernel() {{ return reinterpret_cast<const void*>(&PLMD::config::getModuleBuildID); }}\n'
        + dependency_identity(name, dependencies(name))
        + feature_identity(
            name,
            re.findall(
                r"-D__PLUMED_HAS_([A-Z0-9_]+)",
                " ".join([*module_cppflags, *module_cxxflags, *feature_flags]),
            ),
        )
    )
    objects = []
    recompiled_objects = []
    tasks = []
    for source in [*sources, *cuda_sources, *recompiled, identity]:
        obj = directory / (source.stem + ".o")
        if source in recompiled:
            obj = directory / (source.parent.name + "-" + source.stem + ".o")
            recompiled_objects.append(obj)
        objects.append(obj)
        env = None
        if toolchain == "openacc":
            # every source, including the module identity, is compiled by nvc++
            settings = openacc_settings()
            language = [
                *settings["compiler"],
                *module_cppflags,
                *nvcxx_compatible(module_cxxflags),
                *settings["flags"],
            ]
            env = settings["env"]
        elif source.suffix == ".cu":
            settings = cuda_settings()
            language = [
                *cuda_compiler,
                *settings["flags"],
                *module_cppflags,
                *cuda_flags("compile", cuda_backend, *module_cxxflags),
                *settings["extra"],
            ]
        else:
            language = [*compiler, *module_cppflags, *module_cxxflags]
        # The installed base and its headers are immutable for this build ID.
        # Included module headers can change locally, so never reuse objects
        # solely based on the translation unit's timestamp.
        tasks.append(
            (
                [
                    *language,
                    *feature_flags,
                    "-I" + str(module_headers),
                    "-I" + str(base_headers),
                    "-I" + str(root / "src"),
                    f'-DPLUMED_MODULE_DIR="{name}/"',
                    "-c",
                    source,
                    "-o",
                    obj,
                ],
                source,
                obj,
                env,
            )
        )
    with ThreadPoolExecutor(max_workers=int(os.environ.get("CPU_COUNT", "8"))) as pool:
        list(pool.map(compile_source, tasks))
    library = work / f"libplumed-ext-{name}.{soext}"
    dependencies_libs = [
        installed.get(dep, work / f"libplumed-ext-{dep}.{soext}")
        for dep in dependencies(name)
    ]
    if soext == "dylib":
        search = [
            "-Wl,-install_name,@rpath/" + library.name,
            "-Wl,-rpath,@loader_path",
        ]
    else:
        # -soname=name and -rpath=dir as single tokens: nvc++ passes the words of
        # -Wl,a,b to the linker one by one, but would read "name" as an input file
        search = [
            "-Wl,-soname=" + library.name,
            "-Wl,-rpath=$ORIGIN",
            "-Wl,-z,defs",
        ]
    if not native or args.action == "build":
        runpath_flag = "-Wl,-rpath," if soext == "dylib" else "-Wl,-rpath="
        search.append(runpath_flag + str(base_libdir))
    if external_runpath:
        search.append("-Wl,-rpath=" + ":".join(external_runpath))
    if name == "kenref" and config.get("EXTENSION_RPATH") == "true":
        search.extend(
            "-Wl,-rpath," + flag[2:] for flag in native_flags if flag.startswith("-L")
        )
    toolchain_link = []
    runtime_library = None
    if toolchain == "cuda":
        toolchain_link = cuda_settings()["link"]
    elif toolchain == "python" and soext == "dylib":
        runtime_library = python_runtime(name, module_cppflags, module_cxxflags, search)
        toolchain_link = [
            "-Wl,-undefined,dynamic_lookup",
            "-Wl,-needed_library," + str(runtime_library),
        ]
    elif toolchain == "python":
        toolchain_link = python_settings()["link"]
    elif toolchain == "openacc":
        toolchain_link = openacc_settings()["link"]
    numeric_flags, imported_numeric = numeric_link_flags(objects)
    native_report[name] = {
        "module": name,
        "base_build": build_id,
        "numeric_imports": imported_numeric,
        "native_link_flags": native_flags + numeric_flags,
        "hard_modules": dependencies(name),
        "optional_features": enabled_features,
        "feature_macros": [
            "__PLUMED_HAS_" + feature
            for feature, enabled in enabled_features.items()
            if enabled
        ]
        + [
            "__PLUMED_HAS_EXTERNAL_" + component.upper()
            for component, symbols in imported_numeric.items()
            if symbols
        ],
    }
    if toolchain == "openacc":
        settings = openacc_settings()
        module_linker = [*settings["compiler"], *linker[len(compiler) :]]
        # the module must not link the OpenMP runtime of the kernel (see openacc_settings)
        module_runtime = [flag for flag in runtime_flags if flag == "-pthread"]
    else:
        module_linker, module_runtime = linker, runtime_flags
    run(
        [
            *module_linker,
            *search,
            *module_ldflags,
            "-L" + str(base_libdir),
            "-o",
            library,
            *objects,
            *dependencies_libs,
            base_kernel,
            *module_runtime,
            *[
                flag
                for flag in module_cxxflags
                if flag.startswith(
                    (
                        "-fopenmp",
                        "-qopenmp",
                        "-fiopenmp",
                        "-openmp",
                        "-mp",
                        "-pthread",
                        "-stdlib=",
                    )
                )
                and flag not in runtime_flags
                and toolchain != "openacc"
            ],
            *(
                base_libraries(
                    [*native_flags, *numeric_flags],
                    [name for names in imported_numeric.values() for name in names],
                )
                if toolchain == "openacc"
                else [*native_flags, *numeric_flags]
            ),
            *toolchain_link,
        ],
        openacc_settings()["env"] if toolchain == "openacc" else None,
    )
    if recompiled_objects and soext != "dylib":
        check_recompiled_binding(library, recompiled_objects)
    if soext == "dylib":
        kernel_id = (
            subprocess.check_output(["otool", "-D", str(base_kernel)], text=True)
            .splitlines()[1]
            .strip()
        )
        run(
            [
                "install_name_tool",
                "-change",
                kernel_id,
                ("@loader_path/" if native and args.action == "install" else "@rpath/")
                + base_kernel.name,
                library,
            ]
        )
    registration = work / f"{name}.plumed"
    variant = {
        "cuda": cuda_settings,
        "python": python_settings,
        "openacc": openacc_settings,
    }.get(toolchain)
    variants[name] = variant()["variant"] if variant else ""
    variant_record = f"variant {variants[name]}\n" if variants[name] else ""
    registration.write_text(
        f"module {name}\nbuild {build_id}\n{variant_record}library ../../{library.name}\n"
        + "requires "
        + " ".join(dependencies(name))
        + "\n"
    )
    metadata = work / f"{name}.json"
    installed_report = dict(native_report[name])
    installed_report.pop("native_link_flags")
    installed_report["native_libraries"] = list(
        dict.fromkeys(
            flag[2:] for flag in native_flags + numeric_flags if flag.startswith("-l")
        )
    )
    metadata.write_text(json.dumps(installed_report, indent=2) + "\n")
    if args.action == "install":
        include_root = install_headers
        for header in (root / "src" / name).rglob("*"):
            if not header.is_file() or header.suffix not in (
                ".h",
                ".hpp",
                ".inl",
                ".tpp",
                ".cuh",
            ):
                continue
            relative = header.relative_to(root / "src")
            destination = include_root / relative
            destination.parent.mkdir(parents=True, exist_ok=True)
            text = header.read_text()

            # Keep includes relative to the installed header. With a chosen
            # base, kernel and already-installed extension headers live there.
            def installed_include(
                match, include_root=include_root, destination=destination
            ):
                module, rest = match.groups()
                if module not in modules and module != "config":
                    return match[0]
                location = include_root
                if not native and (
                    module == "config" or module in builtin or module in installed
                ):
                    location = base_headers
                target = os.path.relpath(location / module, destination.parent)
                return '#include "' + target + "/" + rest

            text = re.sub(
                r'^#\s*include\s*"([^/"\n]+)/([^"\n]+)',
                installed_include,
                text,
                flags=re.MULTILINE,
            )
            destination.write_text(text)
            installed_files.append(
                ("include", destination.relative_to(include_root), destination)
            )
    if native or args.action == "install":
        records = install_libdir / "plumed/plugins"
        records.mkdir(parents=True, exist_ok=True)
        shutil.copy2(metadata, records / metadata.name)
        if args.action == "install":
            shutil.copy2(library, install_libdir / library.name)
            installed_files.append(("lib", library.name, install_libdir / library.name))
            if runtime_library:
                destination = install_libdir / runtime_library.name
                shutil.copy2(runtime_library, destination)
                installed_files.append(("lib", runtime_library.name, destination))
        shutil.copy2(registration, records / registration.name)
        if args.action == "install":
            for artifact in (metadata, registration):
                destination = records / artifact.name
                installed_files.append(
                    ("lib", destination.relative_to(install_libdir), destination)
                )
        if install_modulefiles:
            relative = (
                Path("plumed/plugins/modulefiles")
                / build_id
                / modulefile_name(name, variants[name])
            )
            destination = install_libdir / relative
            destination.parent.mkdir(parents=True, exist_ok=True)
            destination.write_text(
                modulefile(
                    name,
                    build_id,
                    (args.libdir if native else install_libdir) / library.name,
                    args.includedir if native else install_headers.parent,
                    [
                        *hpc_dependencies.get(name, []),
                        *(
                            modulefile_name(dep, variants[dep])
                            for dep in dependencies(name)
                        ),
                    ],
                )
            )
            installed_files.append(("lib", relative, destination))

if native and args.action == "install":
    manifest = install_libdir / f".{config['program_name']}-native-extensions"
    with tempfile.NamedTemporaryFile(
        mode="w", dir=manifest.parent, delete=False
    ) as report:
        for location, relative, destination in installed_files:
            with destination.open("rb") as installed:
                checksum = subprocess.check_output(
                    ["cksum"], stdin=installed, text=True
                ).strip()
            report.write(f"{checksum} {location}/{relative}\n")
    os.chmod(report.name, 0o644)
    os.replace(report.name, manifest)
(work / "modules.json").write_text(json.dumps(order, indent=2) + "\n")

(work / "native-dependencies.json").write_text(
    json.dumps(native_report, indent=2) + "\n"
)
