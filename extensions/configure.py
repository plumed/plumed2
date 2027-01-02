#!/usr/bin/env python3
"""Configure an installed-base build using values parsed by ./configure."""

import os
import re
import shlex
import shutil
import subprocess
import sys
from pathlib import Path

import python_embed
from inventory import build_modules, generate_catalog, grouped_conda_extensions
from toolchains import cuda_flags


def fail(message):
    sys.exit(f"configure: error: {message}")


root = Path(__file__).resolve().parent.parent
base_path, module_list, prefix_path, enable_hip, cudart = sys.argv[1:]
environment = dict(os.environ, PLUMED_AUTOLOAD="0")
for variable in ("PLUMED_ROOT", "PLUMED_INCLUDEDIR", "PLUMED_PROGRAM_NAME"):
    environment.pop(variable, None)
location = Path(base_path).absolute()
standard_layout = location.is_dir()
plumed = location / "bin/plumed" if standard_layout else location
if not plumed.is_file() or not os.access(plumed, os.X_OK):
    fail(f"cannot run {plumed}; pass the path to the installed PLUMED executable")


def query(*arguments, optional=False):
    try:
        return subprocess.check_output(
            [str(plumed), "--no-mpi", *arguments],
            env=environment,
            text=True,
            stderr=subprocess.PIPE,
        ).strip()
    except (OSError, subprocess.CalledProcessError) as error:
        if optional:
            return ""
        diagnostic = getattr(error, "stderr", "") or str(error)
        fail(f"{plumed}: {' '.join(arguments)} failed: {diagnostic.strip()}")


config = query("config", "makefile_conf")
settings = dict(re.findall(r"^(\w+)=(.*)$", config, re.MULTILINE))
program_name = settings.get("program_name", "plumed")
soext = settings.get("SOEXT")
if not soext:
    fail(f"{plumed} was built without a shared kernel")
if standard_layout:
    base = location.resolve()
else:
    configured_prefix = Path(settings.get("prefix", ""))
    if not configured_prefix.is_absolute():
        fail(f"{plumed} did not report an absolute installation prefix")
    base = configured_prefix.resolve()
layout = query("info", "--root", "--include-dir", optional=standard_layout).splitlines()
locations = []
if len(layout) == 2 and all(Path(directory).is_absolute() for directory in layout):
    locations.append(
        (Path(layout[0]).resolve().parent, Path(layout[1]).resolve() / program_name)
    )
if standard_layout:
    locations.append((base / "lib", base / "include" / program_name))
if not locations:
    fail(f"{plumed} did not report its installed library and header directories")
for base_libdir, base_headers in locations:
    kernel = base_libdir / f"lib{program_name}Kernel.{soext}"
    if kernel.is_file() and (base_headers / "wrapper" / "Plumed.h").is_file():
        break
else:
    fail(
        f"{plumed} needs a shared kernel at {kernel} "
        f"and installed headers at {base_headers}"
    )
prefix = base if prefix_path == "NONE" else Path(prefix_path).resolve()
builtin = set(query("--list-modules").split())
build_id = query("--module-build-id")
conda_build = os.environ.get("PLUMED_CONDA_BUILD") == "1"
catalog = generate_catalog()["modules"] if conda_build else build_modules()
modules = module_list.replace(":", " ").split()
if modules == ["all"]:
    # Modules compiled with another toolchain are built only when named.
    candidates = grouped_conda_extensions(catalog) if conda_build else catalog
    modules = [
        name
        for name in candidates
        if catalog[name]["toolchain"] == "cxx" and name not in builtin
    ]
if not modules:
    fail("select at least one extension module")
for name in modules:
    if not name.replace("_", "").replace("-", "").isalnum() or name not in catalog:
        fail(f"unknown module: {name}")
    if name in builtin:
        fail(f"{name} is already built into the selected base")


# A module supplied by the installed kernel already has its dependencies.
# Resolve the remaining USE graph with the same walker as native configure.
external = catalog.keys() - builtin
requested = set(modules)
table = "\n".join(
    " ".join(
        [name, str(int(name in requested))]
        + [dep for dep in catalog[name]["source_use"] if dep in external]
    )
    for name in sorted(external)
)
selection = subprocess.check_output(
    [
        "awk",
        "-v",
        "mode=closure",
        "-f",
        str(root / "src/maketools/resolve-modules.awk"),
    ],
    input=table,
    text=True,
).split()
cuda = []
uses_cuda_toolchain = any(catalog[name]["toolchain"] == "cuda" for name in selection)
if uses_cuda_toolchain or enable_hip == "yes":
    cuda_override = os.environ.get("NVCC") or os.environ.get("CUDACXX")
    nvcc = shlex.split(cuda_override or "") or ["nvcc"]
    hipcc = shlex.split(os.environ.get("HIPCC", "")) or ["hipcc"]
    candidates = cuda_flags(
        "backends",
        enable_hip,
        cuda_override or "",
        os.environ.get("CUDA_LIBDIR", ""),
    )
    compilers = {"nvcc": nvcc, "hipcc": hipcc}
    for backend in candidates:
        command = compilers[backend]
        if shutil.which(command[0]):
            break
    else:
        backend = candidates[0]
        fail(
            f"{backend.upper()}={compilers[backend][0]} not found: required by the requested GPU backend"
        )
    cuda = [
        f"EXTENSION_CUDA_BACKEND={backend}",
        f"EXTENSION_CUDA_COMPILER={shlex.join(command)}",
        f"EXTENSION_CUDART={cudart}",
        f"EXTENSION_NVCCFLAGS={os.environ.get('NVCCFLAGS', '')}",
        f"EXTENSION_HIP_ARCHITECTURES={os.environ.get('HIP_ARCHITECTURES', '')}",
        f"EXTENSION_CUDA_LIBDIR={os.environ.get('CUDA_LIBDIR', '')}",
    ]
# Modules with "toolchain: python": built for the Python given by PYTHON_BIN, or
# else for the Python running this script (one build for each Python version).
python = []
if any(catalog[name]["toolchain"] == "python" for name in selection):
    try:
        embed = python_embed.settings(
            os.environ.get("PYTHON_BIN") or os.sys.executable,
            soext,
        )
    except ValueError as error:
        fail(f"{error} (needed by the modules with toolchain python)")
    print(f"Modules with toolchain python: built for {embed['executable']}")
    python = [f"EXTENSION_PYTHON_EMBED={embed['executable']}"]
# Modules with "toolchain: openacc" are compiled and linked by nvc++: NVCXX
# (default nvc++) is the compiler, not an MPI wrapper; with an MPI base, the
# MPI wrapper of the base is used, calling NVCXX. ACCTARGET lists the OpenACC
# targets (default gpu; host runs the kernels serially on the CPU, as the CI
# does). NVCXXFLAGS is added to every compile and link.
openacc = []
if any(catalog[name]["toolchain"] == "openacc" for name in selection):
    command = shlex.split(os.environ["NVCXX"])
    if not shutil.which(command[0]):
        fail(
            f"NVCXX={command[0]} not found: it is needed by the modules with toolchain openacc"
        )
    openacc = [
        f"EXTENSION_NVCXX={shlex.join(command)}",
        f"EXTENSION_ACCTARGET={os.environ['ACCTARGET']}",
        f"EXTENSION_NVCXXFLAGS={os.environ.get('NVCXXFLAGS', '')}",
    ]
# GNU Make paths are intentionally constrained; shell commands quote all paths.
for path in (base, prefix, root, plumed, base_libdir, base_headers):
    if any(c in str(path) for c in " \t\n#$"):
        fail("extension build paths must not contain whitespace, #, or $")
(root / "Makefile.conf").write_text(
    config
    + "\n"
    + "\n".join(
        [
            f"EXTENSION_BASE={base}",
            f"EXTENSION_BASE_PROGRAM={plumed}",
            f"EXTENSION_BASE_LIBDIR={base_libdir}",
            f"EXTENSION_BASE_HEADERS={base_headers}",
            f"EXTENSION_PREFIX={prefix}",
            f"EXTENSION_MODULES={' '.join(modules)}",
            f"EXTENSION_BUILD_ID={build_id}",
            f"EXTENSION_PYTHON={os.sys.executable}",
            *cuda,
            *python,
            *openacc,
        ]
    )
    + "\n"
)
print(f"Configured extensions {', '.join(modules)} against base {build_id}")
print("Run make, then make install. No kernel will be rebuilt or installed.")
