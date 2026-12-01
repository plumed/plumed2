"""Generate Tcl environment modulefiles for installed native extensions."""

import json
from pathlib import Path


def site_dependencies(filename):
    if not filename:
        return {}
    with Path(filename).open() as source:
        data = json.load(source)
    if not isinstance(data, dict) or any(
        not isinstance(values, list)
        or any(not isinstance(value, str) or not value.strip() for value in values)
        for values in data.values()
    ):
        raise ValueError(
            "expected an object mapping PLUMED modules to lists of site modules"
        )
    return data


def modulefile_name(name, variant):
    return f"plumed-ext-{name}/{variant or 'default'}"


def tcl_word(value):
    quote = {character: "\\" + character for character in '\\"$[]'}
    quote.update({"\r": r"\r", "\n": r"\n"})
    return '"' + str(value).translate(str.maketrans(quote)) + '"'


def modulefile(name, build_id, library, includedir, dependencies):
    family = "plumed_ext_" + name.replace("-", "_")
    libdir = library.parent
    library_path = (
        "DYLD_LIBRARY_PATH" if library.suffix == ".dylib" else "LD_LIBRARY_PATH"
    )
    description = tcl_word(f"PLUMED extension {name} for kernel {build_id}")
    incompatible = tcl_word(f"Load the PLUMED kernel with build ID {build_id} first")
    load_dependencies = "".join(
        f"depends-on {tcl_word(dependency)}\n" for dependency in dependencies
    )
    return (
        "#%Module1.0\n"
        f"module-whatis {description}\n"
        "if {[module-info mode load] && (![info exists env(PLUMED_HPC_BUILD_ID)] ||\n"
        f"    $env(PLUMED_HPC_BUILD_ID) ne {tcl_word(build_id)})}} {{\n"
        f"    error {incompatible}\n"
        "}\n"
        "if {[info exists env(PLUMED_HPC_KERNEL_MODULE)]} {\n"
        "    prereq $env(PLUMED_HPC_KERNEL_MODULE)\n"
        "}\n"
        f"family {family}\n"
        + load_dependencies
        + f"prepend-path PLUMED_MODULE_PATH {tcl_word(libdir / 'plumed/plugins')}\n"
        f'append-path --delim ";" PLUMED_MODULE_OVERRIDE {tcl_word(f"{name}={library}")}\n'
        f"prepend-path CPATH {tcl_word(includedir)}\n"
        f"prepend-path INCLUDE {tcl_word(includedir)}\n"
        f"prepend-path LIBRARY_PATH {tcl_word(libdir)}\n"
        f"prepend-path {library_path} {tcl_word(libdir)}\n"
    )
