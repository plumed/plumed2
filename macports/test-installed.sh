#!/usr/bin/env bash
# Run only after native package installation on a disposable runner.
set -euo pipefail

prefix=/opt/local
python="$prefix/bin/python${1:?supply the Python version}"
plumed="$prefix/bin/plumed"
kernel="$prefix/lib/libplumedKernel.dylib"

"$plumed" --has-thread-mpi
if "$plumed" --has-real-mpi; then
    echo "The core must not link a native MPI implementation." >&2
    exit 1
fi
"$plumed" config has external_blas external_lapack zlib libhdf5 libchemfiles
imports=$(otool -L "$kernel")
for dependency in 'libomp' 'libchemfiles' 'libhdf5' 'libz\.' 'libopenblas'; do
    grep -Eq "/opt/local/.*$dependency" <<< "$imports"
done
if grep -Ei 'libmpi|/opt/homebrew|/usr/local|/miniconda' <<< "$imports"; then
    echo "Unexpected dependency in the MacPorts kernel." >&2
    exit 1
fi
"$python" extensions/tests/chemfiles.py --prefix "$prefix" --require-tpr
"$python" - <<'PY'
import array
import tempfile
from pathlib import Path
import plumed
from plumed.runtime import kernel_path

assert kernel_path() is None
with tempfile.TemporaryDirectory() as work:
    output = Path(work) / "colvar"
    pl = plumed.Plumed()
    pl.cmd("setNatoms", 2)
    pl.cmd("init")
    pl.cmd("readInputLine", "d: DISTANCE ATOMS=1,2 NOPBC")
    pl.cmd("readInputLine", f"PRINT ARG=d FILE={output}")
    pl.cmd("setStep", 0)
    buffers = {
        "setPositions": [0, 0, 0, 1, 0, 0],
        "setMasses": [1, 1],
        "setBox": [2, 0, 0, 0, 2, 0, 0, 0, 2],
        "setForces": [0] * 6,
        "setVirial": [0] * 9,
    }
    buffers = {command: array.array("d", values) for command, values in buffers.items()}
    for command, values in buffers.items():
        pl.cmd(command, values)
    pl.cmd("calc")
    pl.finalize()
    assert abs(float(output.read_text().splitlines()[-1].split()[1]) - 1) < 1e-8
PY

# Run upstream OpenMP and HDF5 regressions against the installed package.
export PATH="$prefix/bin:$PATH" ADDCPPFLAGS="-I$prefix/include"
for regression in rt-make-ompthreads rt-h5-stdio; do
    (
        cd "regtest/basic/$regression"
        bash ../../scripts/run
        if grep -Eq '^FAILURE|^NOT_APPLICABLE|^DEFERRED' report.txt; then
            exit 1
        fi
    )
done
