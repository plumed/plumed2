#!/usr/bin/env bash
# Both HDF5 majors must work with the same base and the environment's HDF5.
set -euo pipefail
: "${VERSION:?set VERSION to the built package version}"
task=$(mktemp -d "${TMPDIR:-/tmp}/plumed-hdf5-variant.XXXXXX")
trap 'rm -rf "$task"' EXIT
cd "$task"
unset PLUMED_AUTOLOAD PLUMED_KERNEL PLUMED_LIB PLUMED_ROOT PLUMED_PLUGIN_PATH
channels=(--override-channels -c local -c conda-forge)
base="$task/base"
conda create -y -p "$base" "${channels[@]}" "plumed=$VERSION"
case $(uname) in
  Darwin) suffix=dylib; linkage=(otool -L) ;;
  *) suffix=so; linkage=(ldd) ;;
esac
kernel="lib/libplumedKernel.$suffix"
base_links=$("${linkage[@]}" "$base/$kernel")
if grep -qi libhdf5 <<< "$base_links" || "$base/bin/plumed" config has libhdf5 -q; then
  echo 'The base kernel has an HDF5 dependency' >&2
  exit 1
fi
test ! -e "$base/lib/plumed/plugins/hdf5.plumed"
test ! -e "$base/lib/plumed/plugins/hdf5.json"
for record in "$base"/conda-meta/hdf5-*.json; do
  test ! -e "$record"
done
"$base/bin/plumed" --has-thread-mpi

printf '#! FIELDS time value\n0 2\n' > table.txt
cat > positions.xyz <<'DATA'
2
10 10 10
H 0 0 0
H 1 0 0
2
10 10 10
H 0 0 0
H 2 0 0
DATA
cat > input.dat <<'INPUT'
d: DISTANCE ATOMS=1,2 NOPBC
PRINT ARG=d FILE=protected.hpa
INPUT
printf 'keep this file\n' > protected.hpa
if "$base/bin/plumed" driver --ixyz positions.xyz --length-units nm --plumed input.dat > missing.log 2>&1; then
  echo 'HDF5 output unexpectedly succeeded without the extension' >&2
  exit 1
fi
grep -q 'Install plumed-ext-hdf5' missing.log
grep -Fxq 'keep this file' protected.hpa
test ! -e bck.0.protected.hpa

for series in 1.14 2; do
  prefix="$task/hdf5-$series"
  conda create -y -p "$prefix" "${channels[@]}" \
    "plumed=$VERSION"
  # Conda relocates the installed kernel and re-signs Mach-O binaries, so
  # compare bytes across transactions at the same installation prefix.
  cp "$prefix/$kernel" kernel-before
  python - "$base" "$prefix" <<'PY'
import json
import os
import sys
from pathlib import Path

pattern = f'conda-meta/plumed-{os.environ["VERSION"]}-*.json'
records = [json.loads(next(Path(prefix).glob(pattern)).read_text()) for prefix in sys.argv[1:]]
assert records[0]['sha256'] == records[1]['sha256']
PY
  conda install -y -p "$prefix" "${channels[@]}" \
    "plumed-ext-hdf5=$VERSION" "py-plumed=$VERSION" "hdf5=${series}.*=nompi_*" h5py
  cmp kernel-before "$prefix/$kernel"
  extension_links=$("${linkage[@]}" "$prefix/lib/libplumed-ext-hdf5.$suffix")
  grep -qi libhdf5 <<< "$extension_links"
  program="$prefix/bin/plumed"
  if PLUMED_AUTOLOAD=0 "$program" h5convert --input table.txt --output "$series.hpa" > disabled.log 2>&1; then
    echo 'HDF5 output unexpectedly succeeded with autoload disabled' >&2
    exit 1
  fi
  grep -q 'LOAD MODULE=hdf5' disabled.log
  test ! -e "$series.hpa"
  if "$program" h5cat missing.hpa > malformed.log 2>&1; then
    echo 'Reading a missing HDF5 archive unexpectedly succeeded' >&2
    exit 1
  fi
  grep -q 'missing.hpa' malformed.log
  "$program" h5convert --input table.txt --output "$series.hpa"
  PLUMED_AUTOLOAD=0 "$program" --load-module=hdf5 h5convert --input "$series.hpa" --output "$series.h5"
  PLUMED_AUTOLOAD=1 "$program" h5cat "$series.hpa" > eager.txt
  diff table.txt eager.txt

  # Loading by filename must work even when module discovery cannot find hdf5.
  manifest="$prefix/lib/plumed/plugins/hdf5.plumed"
  extension="$prefix/lib/libplumed-ext-hdf5.$suffix"
  mv "$manifest" manifest.saved
  PLUMED_AUTOLOAD=0 "$program" --load="$extension" h5cat "$series.hpa" > by-filename.txt
  diff table.txt by-filename.txt
  { printf 'LOAD FILE=%s\n' "$extension"; sed 's/protected.hpa/by-filename.hpa/' input.dat; } > by-filename.dat
  PLUMED_AUTOLOAD=0 "$program" driver --ixyz positions.xyz --length-units nm --plumed by-filename.dat
  test -s by-filename.hpa
  rm by-filename.hpa

  mkdir -p broken
  printf 'module hdf5\nbuild incompatible\nlibrary %s\n' "$extension" > broken/hdf5.plumed
  if PLUMED_MODULE_PATH="$PWD/broken" "$program" driver --ixyz positions.xyz --length-units nm --plumed input.dat > incompatible.log 2>&1; then
    echo 'HDF5 output unexpectedly succeeded with an incompatible extension' >&2
    exit 1
  fi
  grep -q 'built for a different PLUMED base' incompatible.log
  grep -Fxq 'keep this file' protected.hpa
  test ! -e bck.0.protected.hpa
  mv manifest.saved "$manifest"

  sed "s/protected.hpa/threads-$series.hpa/" input.dat > threads.dat
  "$program" --tmpi-threads=4 driver --ixyz positions.xyz --length-units nm --multi 2 --plumed threads.dat
  "$program" h5convert --input "threads-$series.0.hpa" --output threads.txt
  grep -Eq '^0[[:space:]]+1$' threads.txt
  if [[ $series == 2 ]]; then
    "$program" h5convert --input 1.14.h5 --output from-1.14.txt
    grep -Eq '^0[[:space:]]+2$' from-1.14.txt
  fi

  # Reuse the same extension binary with a matching Open MPI HDF5 build.
  cp "$prefix/lib/libplumed-ext-hdf5.$suffix" extension-before
  conda install -y -p "$prefix" "${channels[@]}" \
    "hdf5=${series}.*=mpi_openmpi_*" 'h5py=*=mpi_openmpi_*'
  cmp kernel-before "$prefix/$kernel"
  cmp extension-before "$prefix/lib/libplumed-ext-hdf5.$suffix"
  "$program" h5convert --input "$series.h5" --output "$series.txt"
  grep -Eq '^0[[:space:]]+2$' "$series.txt"

  # Use native HDF5 output and h5py in the same process, across kernel clients.
  PLUMED_AUTOLOAD=0 PLUMED_KERNEL="$prefix/$kernel" "$prefix/bin/python" - "$series" <<'PY'
import array
import sys
import tarfile

import h5py
import plumed

series = tuple(map(int, sys.argv[1].split('.')))
assert h5py.version.hdf5_version_tuple[:len(series)] == series

def initialize(client, log):
    client.cmd('setMDEngine', 'python')
    client.cmd('setNatoms', 2)
    client.cmd('setLogFile', log)
    client.cmd('init')
    client.cmd('readInputLine', 'd: DISTANCE ATOMS=1,2 NOPBC')

for cycle in range(2):
    filename = f'client-{cycle}.hpa'
    with plumed.Plumed() as client:
        initialize(client, f'client-{cycle}.log')
        client.cmd('readInputLine', 'LOAD MODULE=hdf5')
        client.cmd('readInputLine', f'PRINT ARG=d FILE={filename}')
        if cycle == 0:
            with plumed.Plumed() as other:
                initialize(other, 'without-module.log')
                try:
                    other.cmd('readInputLine', 'PRINT ARG=d FILE=without-module.hpa')
                except plumed.PlumedError as error:
                    assert 'requires the hdf5 module' in str(error), error
                else:
                    raise AssertionError('Explicit HDF5 loading leaked across PLUMED clients')
        box = array.array('d', [10, 0, 0, 0, 10, 0, 0, 0, 10])
        positions = array.array('d', [0, 0, 0, 0, 0, 2])
        forces = array.array('d', [0] * 6)
        virial = array.array('d', [0] * 9)
        client.cmd('setStep', 0)
        client.cmd('setBox', box)
        client.cmd('setPositions', positions)
        client.cmd('setForces', forces)
        client.cmd('setVirial', virial)
        client.cmd('calc')
    with tarfile.open(filename) as archive:
        with h5py.File(archive.extractfile(archive.getmembers()[0])) as table:
            assert table['block_0/d'][:].tolist() == [2.0]
PY
done

"$task/hdf5-1.14/bin/plumed" h5convert --input 2.h5 --output from-2.txt
grep -Eq '^0[[:space:]]+2$' from-2.txt
echo 'One base kernel passed HDF5 1.14 and 2.x extension checks, including Open MPI HDF5 and h5py'
