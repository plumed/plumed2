#!/usr/bin/env bash
# A serial PLUMED kernel must coexist with an environment selecting MPI HDF5.
set -euo pipefail
cd "$(dirname "$0")"
: "${VERSION:?set VERSION to the built package version}"
task=$(mktemp -d "${TMPDIR:-/tmp}/plumed-hdf5-variant.XXXXXX")
trap 'rm -rf "$task"' EXIT
prefix="$task/environment"
conda create -y -p "$prefix" --override-channels -c local -c conda-forge "plumed=$VERSION"
kernel=$(find "$prefix/lib" -maxdepth 1 -name 'libplumedKernel.*' -type f | head -n 1)
cp "$kernel" "$task/kernel-before"
private_hdf5=$(python -c 'import runpy; print(runpy.run_path("../python/build_dependencies.py")["LIBRARIES"]["hdf5"][0])')
conda install -y -p "$prefix" --override-channels -c local -c conda-forge \
  "hdf5[version=\"!=$private_hdf5\",build=mpi_openmpi_*]" openmpi h5py
cmp "$kernel" "$task/kernel-before"
"$prefix/bin/plumed" --has-thread-mpi
"$prefix/bin/plumed" config has libhdf5 -q
cat > "$task/input.dat" <<'INPUT'
d: DISTANCE ATOMS=1,2 NOPBC
PRINT ARG=d FILE=table.hpa
INPUT
cat > "$task/positions.xyz" <<'XYZ'
2
10 10 10
H 0 0 0
H 1 0 0
2
10 10 10
H 0 0 0
H 2 0 0
XYZ
(cd "$task"; "$prefix/bin/plumed" driver --ixyz positions.xyz --length-units nm --plumed input.dat)
"$prefix/bin/plumed" h5convert --input "$task/table.hpa" --output "$task/table.txt"
python - "$task/table.txt" <<'PY'
from pathlib import Path
import sys
rows=[line.split() for line in Path(sys.argv[1]).read_text().splitlines() if not line.startswith('#')]
assert [float(row[1]) for row in rows] == [1.0,2.0], rows
PY
# Load h5py's different shared HDF5 first, then exercise PLUMED in the same process.
"$prefix/bin/python" plumed/test_private_io.py --with-h5py "$kernel" "$private_hdf5"
echo 'Independent MPI-enabled HDF5, numerical table I/O and h5py coexistence passed'
