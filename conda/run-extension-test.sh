#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
: "${VERSION:?set VERSION to the package version}"
task=$(mktemp -d "${TMPDIR:-/tmp}/plumed-extension-test.XXXXXX")
trap 'rm -rf "$task"' EXIT
prefix="$task/environment"
conda create -y -p "$prefix" --override-channels -c local -c conda-forge "plumed=$VERSION"
kernel=$(find "$prefix/lib" -maxdepth 1 -name 'libplumedKernel.*' -type f | head -n 1)
cp "$kernel" "$task/kernel-before"
# Compatibility packages contain no plugin: the module moved into the kernel.
conda install -y -p "$prefix" --override-channels -c local -c conda-forge "plumed-ext-opes=$VERSION"
"$prefix/bin/plumed" config module opes -q
test ! -e "$prefix/lib/plumed/plugins/opes.json"
test ! -e "$prefix/lib/plumed/plugins/opes.plumed"
cmp "$kernel" "$task/kernel-before"
unset PLUMED_AUTOLOAD
"$prefix/bin/plumed" config module ves opes pamm adjmat symfunc
python extensions/tests/chemfiles.py --prefix "$prefix" --require-tpr
python extensions/tests/abi.py --prefix "$prefix"
python extensions/tests/kernel_requirements.py
python extensions/tests/requirements.py
python conda/tests/module_options.py --base "$prefix"
python extensions/tests/module_features.py --base "$prefix"

# Lightweight packages must not import unrelated stacks from the output build environment.
conda install -y -p "$prefix" --override-channels -c local -c conda-forge \
  "plumed-ext-fourier=$VERSION"
if "$prefix/bin/plumed" modules -q --has fourier; then exit 1; fi
"$prefix/bin/plumed" --load-module=fourier modules -q --has-feature fftw
for record in "$prefix"/conda-meta/{libtorch,libboost,libmetatomic-torch}-*.json; do
  test ! -e "$record"
done
# Available conda libraries must actually enable their module features; merely
# loading an identity-only library would miss broken include/link probes.
read -r -a regression_packages <<< "$(python extensions/tests/regressions.py --list-packages)"
for index in "${!regression_packages[@]}"; do
  regression_packages[index]="${regression_packages[index]}=$VERSION"
done
conda install -y -p "$prefix" --override-channels -c local -c conda-forge \
  "plumed-ext-drr=$VERSION" "plumed-ext-fourier=$VERSION" \
  "plumed-ext-pytorch=$VERSION" "plumed-ext-metatomic=$VERSION" \
  "${regression_packages[@]}"
python - "$prefix" <<'PYTHON'
import json
import sys
from pathlib import Path
reports = Path(sys.argv[1]) / "lib/plumed/plugins"
for module, feature in [
    ("drr", "BOOST_SERIALIZATION"), ("fourier", "FFTW"),
    ("isdb-pytorch", "LIBTORCH"), ("pytorch", "LIBTORCH"), ("metatomic", "LIBMETATOMIC"),
    ("metatomic", "LIBTORCH"),
]:
    report = json.loads((reports / (module + ".json")).read_text())
    assert report["optional_features"][feature], report

PYTHON
for module in drr fourier pytorch metatomic isdb-pytorch; do
  if "$prefix/bin/plumed" modules -q --has "$module"; then exit 1; fi
  "$prefix/bin/plumed" --load-module="$module" modules -q --has "$module"
done
cmp "$kernel" "$task/kernel-before"
# Runtime features follow the selected module closure; config stays static.
! "$prefix/bin/plumed" config -q has libtorch
! PLUMED_AUTOLOAD=0 "$prefix/bin/plumed" modules -q --has-feature libtorch
PLUMED_AUTOLOAD=0 "$prefix/bin/plumed" --load-module=pytorch modules -q --has-feature libtorch
! PLUMED_AUTOLOAD=0 "$prefix/bin/plumed" --load-module=pytorch modules -q --has-feature libmetatomic
python extensions/tests/isdb_pytorch.py --prefix "$prefix"
python extensions/tests/regressions.py --prefix "$prefix"

conda remove -y -p "$prefix" --override-channels -c local -c conda-forge plumed-ext-fourier
cmp "$kernel" "$task/kernel-before"
test ! -e "$prefix/lib/plumed/plugins/fourier.plumed"
"$prefix/bin/plumed" config module ves opes pamm adjmat symfunc
"$prefix/bin/plumed" --has-thread-mpi
