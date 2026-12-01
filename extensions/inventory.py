#!/usr/bin/env python3
"""Generate module inventory from source declarations, never shortcut needs."""

import json
import re
from pathlib import Path

from conda_policy import read_policy, validate_backend
from metadata import check_obsolete, header_field, read_header, read_metadata

ROOT = Path(__file__).resolve().parent.parent


def kernel_modules(modules):
    """Apply the shared module placement policy to the package kernel."""
    external = set()
    for name, module in modules.items():
        unknown = set(module["source_use"]) - modules.keys() - {"config"}
        if unknown:
            raise ValueError(
                f"{name}: unknown native module dependencies {sorted(unknown)}"
            )
        if module.get("placement", "any") == "extension":
            external.add(name)
    while True:
        dependants = {
            name
            for name, module in modules.items()
            if external.intersection(module["source_use"])
        }
        if dependants <= external:
            break
        external.update(dependants)
    mandatory = {name for name, module in modules.items() if module["type"] == "always"}
    if mandatory & external:
        raise ValueError(
            f"Mandatory kernel modules require extensions: {sorted(mandatory & external)}"
        )
    return sorted(modules.keys() - external)


def package_extensions(modules):
    """Extension outputs allowed by the package layout and release policy."""
    external = modules.keys() - set(kernel_modules(modules))
    available = {
        name for name in external if modules[name]["conda"].get("publish", True)
    }
    while True:
        removed = {
            name
            for name in available
            if (external - available).intersection(modules[name]["source_use"])
        }
        if not removed:
            return sorted(available)
        available.difference_update(removed)


def kernel_requirements(modules):
    """Merge declarations without dropping variant constraints or selectors."""
    result = {"build": [], "host": [], "run": []}
    for name in kernel_modules(modules):
        for kind, requirements in result.items():
            for entry in modules[name]["conda"][kind]:
                if entry not in requirements:
                    requirements.append(entry)
    return result


def conda_requirements(directory, metadata=None):
    """Compatibility entry point used by inventory and external checks."""
    return read_policy(directory, metadata)


def module_license(directory):
    candidates = [
        directory / name
        for name in ("COPYRIGHT", "LICENSE", "COPYING", "COPYING.LESSER")
    ]
    notice = next(
        (path for path in candidates if path.is_file()), ROOT / "COPYING.LESSER"
    )
    text = " ".join(notice.read_text(errors="replace").lower().split())
    files = [str(notice.relative_to(ROOT))]
    if (
        "gnu lesser general public license" in text
        or "gnu general public license" in text
    ):
        family = "LGPL" if "gnu lesser general public license" in text else "GPL"
        version = re.search(r"version\s+(\d+(?:\.\d+)?)", text)
        if not version:
            raise ValueError(f"No GNU license version in {notice}")
        number = version[1]
        if "." not in number:
            number += ".0"
        later = "any later version" in text or "or later" in text
        identifier = family + "-" + number + ("-or-later" if later else "-only")
        for name in ("COPYING.LESSER", "COPYING") if family == "LGPL" else ("COPYING",):
            if name not in files and (ROOT / name).is_file():
                files.append(name)
        license_family = "GPL"
    elif (
        "mit license" in text or "permission is hereby granted, free of charge" in text
    ):
        identifier, license_family = "MIT", "MIT"
    elif "the origin of this software must not be misrepresented" in text:
        identifier, license_family = "Zlib", "Other"
    elif "redistribution and use in source and binary forms" in text:
        identifier = "BSD-3-Clause" if "neither the name" in text else "BSD-2-Clause"
        license_family = "BSD"
    elif "cc by-nc" in text:
        identifier, license_family = "LicenseRef-CC-BY-NC-unspecified", "Other"
    elif "apache license" in text:
        identifier, license_family = "Apache-2.0", "Apache"
    else:
        identifier, license_family = "LicenseRef-" + directory.name, "Other"
    return {
        "license": identifier,
        "license_family": license_family,
        "license_file": files,
    }


def feature_guards(directory):
    evidence = {}
    for source in sorted(directory.iterdir()):
        if source.is_file() and source.suffix in (
            ".cpp",
            ".h",
            ".hpp",
            ".c",
            ".cu",
            ".cuh",
        ):
            for number, line in enumerate(
                source.read_text(errors="replace").splitlines(), 1
            ):
                if line.lstrip().startswith("#"):
                    for macro in set(re.findall(r"__PLUMED_HAS_([A-Z0-9_]+)", line)):
                        evidence.setdefault(macro, []).append(
                            f"{source.relative_to(ROOT)}:{number}"
                        )
    return evidence


def recompiled_sources(declaration, metadata):
    """Core sources that a toolchain openacc module compiles again with nvc++.

    nvc++ needs the device code of the functions that these sources define and
    that the module calls on the GPU: the module links its own copies (see
    extensions/build.py), the kernel keeps the ones compiled by the C++ compiler."""
    sources = metadata.get("recompile", [])
    if not sources:
        return []
    if header_field(metadata, "toolchain") != "openacc" or not isinstance(
        sources, list
    ):
        raise ValueError(
            f"{declaration}: recompile must be a list, in a module with toolchain openacc"
        )
    for source in sources:
        if (
            not isinstance(source, str)
            or not re.fullmatch(r"[a-z][a-z0-9_]*/[A-Za-z0-9_]+\.cpp", source)
            or not (ROOT / "src" / source).is_file()
        ):
            raise ValueError(f"{declaration}: invalid recompile source {source!r}")
        if source.split("/")[0] not in metadata["use"]:
            raise ValueError(f"{declaration}: {source} is not in a module of use")
    return list(sources)


def collect_modules(full=False):
    check_obsolete(ROOT / "src")
    modules = {}
    for declaration in sorted((ROOT / "src").glob("*/module.yml")):
        directory = declaration.parent
        metadata = read_metadata(declaration) if full else read_header(declaration)
        modules[directory.name] = {
            "type": metadata["type"],
            "source_use": metadata["use"],
            "toolchain": header_field(metadata, "toolchain"),
            "placement": header_field(metadata, "placement"),
            "requires": header_field(metadata, "requires"),
            # headers only: not enabled, linked or required (see conda/module-options.md)
            "include": header_field(metadata, "include"),
            "recompile": recompiled_sources(declaration, metadata),
            "feature_guards": feature_guards(directory),
        }
        if full:
            modules[directory.name]["conda"] = conda_requirements(directory, metadata)
            modules[directory.name]["about"] = module_license(directory)
    return modules


def build_modules():
    """Read the fields a native extension build needs using the standard library."""
    modules = collect_modules()
    kernel_modules(modules)
    return modules


def generate_catalog(write=True):
    modules = collect_modules(full=True)
    builtin = set(kernel_modules(modules))
    for name, module in modules.items():
        backend = module["toolchain"]
        if backend == "cxx":
            backend = "kernel" if name in builtin else "native"
        validate_backend(module["conda"], backend, ROOT / "src" / name)
    result = {"schema": 3, "modules": modules}
    if write:
        (ROOT / "extensions/catalog.json").write_text(
            json.dumps(result, indent=2, sort_keys=True) + "\n"
        )
    return result


if __name__ == "__main__":
    generate_catalog()
