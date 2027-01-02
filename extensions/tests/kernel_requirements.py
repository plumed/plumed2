#!/usr/bin/env python3
"""Check the self-contained Conda kernel and its separate outputs."""

import copy
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from inventory import (
    generate_catalog,
    grouped_conda_extensions,
    kernel_modules,
    kernel_requirements,
    package_extensions,
)

modules = generate_catalog(write=False)["modules"]
selected = set(kernel_modules(modules))
published = set(package_extensions(modules))
assert {
    name for name, module in modules.items() if module["type"] == "always"
} <= selected
assert {"ves", "opes", "pamm", "symfunc", "isdb", "cltools"} <= selected
assert {
    "drr",
    "fourier",
    "hdf5",
    "isdb-pytorch",
    "metatomic",
    "pytorch",
    "pycv",
    "gpu_openacc",
    "gpu_cuda_hip",
    "gpu_voronoi",
} <= published
assert not {"kenref", "ttsketch"} & (selected | published)
assert not published & selected
assert "hdf5" not in grouped_conda_extensions(modules)
for name in selected:
    assert set(modules[name]["source_use"]) - {"config"} <= selected

base = kernel_requirements(modules)
assert all(
    not entry["spec"].startswith(
        ("libtorch", "libmetatomic", "libboost", "fftw", "hdf5")
    )
    for entries in base.values()
    for entry in entries
)
assert {"spec": "chemfiles-lib 0.10.*"} in base["host"]
assert base["host"].count({"spec": "zlib"}) == 1
assert all(entry["spec"].split()[0] not in {"zlib", "libzlib"} for entry in base["run"])
assert base["host"].count({"spec": "libopenblas"}) == 1

changed = copy.deepcopy(modules)
changed["ves"]["shortcut_needs"] = ["metatomic"]
assert "ves" in kernel_modules(changed)
changed["ves"]["source_use"].append("drr")
assert "ves" not in kernel_modules(changed)
assert "ves" in package_extensions(changed)
changed["ves"]["source_use"].append("kenref")
assert "ves" not in package_extensions(changed)
changed["drr"]["source_use"].append("not_a_native_module")
try:
    kernel_modules(changed)
except ValueError as error:
    assert "not_a_native_module" in str(error)
else:
    raise AssertionError("unknown hard dependencies must fail generation")
print("Conda kernel requirements, separate outputs and native closure passed")
