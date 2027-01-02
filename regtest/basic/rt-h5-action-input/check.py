"""Compare text and explicitly loaded HDF5 input for unlinked action readers."""

import os
from pathlib import Path
import shutil
import subprocess
import sys

command = sys.argv[1:]
environment = dict(os.environ, PLUMED_AUTOLOAD="0")
fixtures = Path(__file__).resolve().parents[2]


def run(directory, *args, check=True):
    result = subprocess.run(
        [*command, *args], cwd=directory, env=environment, capture_output=True
    )
    if check and result.returncode:
        raise RuntimeError((args, result.stdout, result.stderr))
    return result


built_in = run(".", "config", "-q", "module", "hdf5", check=False).returncode == 0
loads = [("module", "LOAD MODULE=hdf5")]
if not built_in:
    library = (
        run(".", "--load-module=hdf5", "modules", "--library", "hdf5")
        .stdout.decode()
        .strip()
    )
    loads.append(("filename", f"LOAD FILE={{{library}}}"))

for source, inputs, outputs, options in (
    ("gridtools/rt-test-fib-read", ["kde.grid"], ["output.grid"], []),
    (
        "basic/rt-metad-target-negative",
        ["tgt_pos", "tgt_neg"],
        ["COLVAR", "HILLS_POS", "HILLS_NEG"],
        ["--trajectory-stride", "1", "--timestep", "0.002", "--box", "15.78,3.1,4.8"],
    ),
):
    fixture = fixtures / source
    baseline = Path(f"{fixture.name}-text")
    baseline.mkdir()
    for path in ["plumed.dat", "trajectory.xyz", *inputs]:
        shutil.copyfile(fixture / path, baseline / path)
    if (fixture / "AA.pdb").exists():
        shutil.copyfile(fixture / "AA.pdb", baseline / "AA.pdb")
    args = ["driver", "--plumed", "plumed.dat", "--ixyz", "trajectory.xyz", *options]
    run(baseline, *args)
    expected = {name: (baseline / name).read_bytes() for name in outputs}

    for tag, load in loads:
        directory = Path(f"{fixture.name}-{tag}")
        shutil.copytree(baseline, directory, ignore=shutil.ignore_patterns(*outputs))
        source_data = (directory / "plumed.dat").read_text()
        for name in inputs:
            archive = f"{name}.hpa"
            run(directory, "--load-module=hdf5", "h5convert", "-i", name, "-o", archive)
            source_data = source_data.replace(f"={name}", f"={archive}")
        (directory / "plumed.dat").write_text(f"{load}\n{source_data}")
        run(directory, *args)
        for name in outputs:
            assert (directory / name).read_bytes() == expected[name], (
                source,
                tag,
                name,
            )
    print(f"{fixture.name}: OK")
