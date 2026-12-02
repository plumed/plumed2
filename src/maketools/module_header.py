"""Python-free-build-compatible header grammar; no YAML dependency here."""

import re
from pathlib import Path

# Optional build fields and their defaults (absent from the returned header).
DEFAULTS = {"toolchain": "cxx", "placement": "any", "include": [], "requires": []}


def check_obsolete(source):
    for declaration in Path(source).glob("*/module.type"):
        raise ValueError(f"{declaration}: module.type is obsolete, use module.yml")


def read_header(path, text=None):
    """Read the restricted top-level YAML fields, preserving USE order.

    type and use are required. Optional fields are returned when present.
    toolchain openacc requires placement extension. recompile is read only
    by the extension build tools."""
    fields = {}
    for line in (Path(path).read_text() if text is None else text).splitlines():
        if not re.match(
            r"""^["']?(type|use|toolchain|placement|include|requires|recompile)["']?\s*:""",
            line,
        ):
            continue
        key = line.split(":", 1)[0]
        if re.fullmatch(r"type: (always|default-on|default-off)", line):
            value = line[6:]
        elif re.fullmatch(r"use: \[([a-z][a-z0-9_-]*(, [a-z][a-z0-9_-]*)*)?\]", line):
            value = line[6:-1].split(", ") if line[6:-1] else []
        elif re.fullmatch(r"toolchain: (cxx|cuda|python|openacc)", line):
            value = line[11:]
        elif re.fullmatch(r"placement: (any|extension)", line):
            value = line[11:]
        elif re.fullmatch(
            r"include: \[([a-z][a-z0-9_-]*(, [a-z][a-z0-9_-]*)*)?\]", line
        ):
            value = line[10:-1].split(", ") if line[10:-1] else []
        elif re.fullmatch(
            r"requires: \[([A-Z][A-Z0-9_]*(, [A-Z][A-Z0-9_]*)*)?\]", line
        ):
            value = line[11:-1].split(", ") if line[11:-1] else []
        elif re.fullmatch(
            r"recompile: \[([a-z][a-z0-9_]*/[A-Za-z0-9_]+\.cpp"
            r"(, [a-z][a-z0-9_]*/[A-Za-z0-9_]+\.cpp)*)?\]",
            line,
        ):
            value = line[12:-1].split(", ") if line[12:-1] else []
        else:
            raise ValueError(f"{path}: invalid module header syntax: {line}")
        if key in fields:
            raise ValueError(f"{path}: duplicate {key}")
        fields[key] = value
    if not {"type", "use"} <= set(fields):
        raise ValueError(f"{path}: exactly one type and use field required")
    if fields.get("toolchain") == "openacc" and fields.get("placement") != "extension":
        raise ValueError(f"{path}: toolchain openacc requires placement extension")
    return fields


def header_field(header, key):
    """A field of read_header, with the default of the optional fields."""
    value = header.get(key, DEFAULTS.get(key))
    # a copy, so that callers cannot change DEFAULTS
    return list(value) if isinstance(value, list) else value


def kernel_modules(modules, unavailable=()):
    """Select the package kernel by placement, capabilities and hard dependencies."""
    external = set(unavailable)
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
            f"Mandatory kernel modules have unavailable dependencies: {sorted(mandatory & external)}"
        )
    return sorted(modules.keys() - external)
