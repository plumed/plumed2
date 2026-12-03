#!/usr/bin/env python3
"""Run representative existing numerical fixtures against installed packages."""

import argparse
import importlib
import json
import os
import shlex
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--prefix", type=Path)
parser.add_argument("--list-packages", action="store_true")
parser.add_argument(
    "--gpu", action="store_true", help="include explicitly hardware-dependent fixtures"
)
args = parser.parse_args()
source = Path(__file__).resolve().parents[2]
selection = json.loads((source / "conda/plumed-extensions/regtests.json").read_text())

sys.path.insert(0, str(source / "extensions"))
supported = importlib.import_module("conda_config").supported

fixtures = [
    case
    for case in selection["tests"]
    if (case.get("hardware", "none") == "none" or args.gpu)
    and supported({"platforms": case.get("platforms", [])})
]
if not fixtures:
    parser.error("the conda regression selection must not be empty")
packages = sorted({package for case in fixtures for package in case["packages"]})
if args.list_packages:
    print(" ".join(packages))
    raise SystemExit(0)
if args.prefix is None:
    parser.error("--prefix is required to run tests")
prefix = args.prefix.resolve()
installed = {
    json.loads(record.read_text())["name"]
    for record in (prefix / "conda-meta").glob("*.json")
}
missing = set(packages) - installed
if missing:
    parser.error("missing test packages: " + ", ".join(sorted(missing)))
environment = dict(
    os.environ,
    PLUMED_PROGRAM_NAME=str(prefix / "bin/plumed"),
    PLUMED_AUTOLOAD="0",
    PLUMED_NUM_THREADS="2",
    OMP_NUM_THREADS="2",
)
with tempfile.TemporaryDirectory(prefix="plumed-installed-regressions-") as scratch:
    regtest = Path(scratch) / "regtest"
    regtest.mkdir()
    for name in ("scripts", "trajectories"):
        (regtest / name).symlink_to(source / "regtest" / name, target_is_directory=True)
    for case in fixtures:
        name = case["regtest"]
        if Path(name).is_absolute() or ".." in Path(name).parts:
            raise ValueError("invalid regtest path: " + name)
        fixture = regtest / name
        shutil.copytree(
            source / "regtest" / name,
            fixture,
            ignore=shutil.ignore_patterns("tmp", "report.txt"),
        )
        # Select the installed module only for this regression, including its
        # requirements probes. Keep the fixture inputs and references intact.
        wrapper = Path(scratch) / "plumed"
        wrapper.write_text(
            "#!/bin/sh\nexec "
            + shlex.join(
                [str(prefix / "bin/plumed"), "--load-module=" + case["module"]]
            )
            + ' "$@"\n'
        )
        wrapper.chmod(0o755)
        environment["PLUMED_PROGRAM_NAME"] = str(wrapper)
        print(f"Running installed numerical regression: {name}", flush=True)
        environment["PLUMED_REGTEST_FORCE_REQUIREMENTS"] = (
            "yes" if case.get("force_requirements", False) else "no"
        )
        result = subprocess.run(
            ["bash", str(source / "regtest/scripts/run")],
            cwd=fixture,
            env=environment,
            text=True,
            capture_output=True,
            check=False,
            timeout=120,
        )
        report_path = fixture / "report.txt"
        report = report_path.read_text() if report_path.exists() else ""
        if (
            result.returncode
            or not report
            or any(
                marker in report
                for marker in (
                    "FAILURE",
                    "NOT_APPLICABLE",
                    "DEFERRED",
                    "SKIP_ON_CI",
                )
            )
        ):
            raise AssertionError(
                f"Installed regression {name} failed or skipped:\n"
                + report
                + result.stdout
                + result.stderr
            )
        print(f"Installed numerical regression passed: {name}", flush=True)
