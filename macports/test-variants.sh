#!/usr/bin/env bash
# Run only after native package installation on a disposable runner.
set -euo pipefail
prefix=/opt/local
port="$prefix/bin/port"
plumed="$prefix/bin/plumed"
kernel="$prefix/lib/libplumedKernel.dylib"

# Both variants own only the native wrapper files.
scratch=$(mktemp -d)
trap 'rm -rf "$scratch"' EXIT
cat > "$scratch/trajectory.xyz" <<'TRAJECTORY'
2
10 10 10
H 0 0 0
H 1 0 0
TRAJECTORY
cat > "$scratch/plumed.dat" <<'INPUT'
d: DISTANCE ATOMS=1,2 NOPBC
PRINT ARG=d FILE=colvar FMT=%8.3f
INPUT
kernel_before=$(shasum -a 256 "$kernel")
for mpi in openmpi mpich; do
    sudo "$port" -N install plumed-mpi "+$mpi"
    "$port" contents plumed-mpi
    launcher="$prefix/bin/mpiexec-$mpi-mp"
    (
        cd "$scratch"
        "$launcher" -n 2 "$prefix/bin/plumed-mpi" --has-real-mpi
        "$launcher" -n 2 "$prefix/bin/plumed-mpi" driver \
            --plumed plumed.dat --ixyz trajectory.xyz --length-units nm
        awk '!/^#/ { if ($2 != 1) exit 1; found=1 } END { if (!found) exit 1 }' colvar
        rm colvar
    )
    PLUMED_KERNEL="$kernel" "$prefix/bin/plumed-mpi" --no-mpi info --root
    sudo "$port" -N uninstall plumed-mpi
    test "$kernel_before" = "$(shasum -a 256 "$kernel")"
done

# An extension is found beside the real kernel and explicitly loaded by name.
for name in drr fourier; do
    sudo "$port" -N install "plumed-ext-$name"
    PLUMED_AUTOLOAD=0 "$plumed" --load-module="$name" modules --has "$name" -q
done
python_version=${1:?supply the Python version}
sudo "$port" -N install plumed-ext-pycv "+python${python_version/./}"
PLUMED_AUTOLOAD=0 "$plumed" --load-module=pycv modules --has pycv -q

# MacPorts has a prebuilt py314-pytorch archive for the ARM64 runner.
if [[ $(uname -m) == arm64 ]]; then
    sudo "$port" -N install py314-pytorch
    torch_omp="$prefix/Library/Frameworks/Python.framework/Versions/3.14/lib/python3.14/site-packages/torch/lib/libomp.dylib"
    if [[ -f "$torch_omp" && ! "$torch_omp" -ef "$prefix/lib/libomp/libomp.dylib" ]]; then
        echo "::warning::Torch numerical regressions require the py-pytorch shared-libomp fix"
    else
        sudo "$port" -N install plumed-ext-pytorch plumed-ext-isdb-pytorch
        "$prefix/bin/python3.14" extensions/tests/isdb_pytorch.py --prefix "$prefix"
        for regression in pytorch/rt-pytorch_model_strided isdb-pytorch/rt-emmivox-fixed; do
            (
                cd "regtest/$regression"
                PLUMED_PREPEND_PATH="$prefix/bin" bash ../../scripts/run
                if grep -Eq '^FAILURE|^NOT_APPLICABLE|^DEFERRED' report.txt; then
                    exit 1
                fi
            )
        done
        sudo "$port" -N uninstall plumed-ext-pytorch plumed-ext-isdb-pytorch
    fi
fi

# Upgrade only the core first. The intentionally changed build fingerprint must
# leave a clear error for the still-active old extension. Upgrading the extension
# restores its usual loading behavior.
"$prefix/bin/python3.14" extensions/tests/registration_abi.py --base "$prefix"
old_build=$(PLUMED_AUTOLOAD=0 "$plumed" --module-build-id)
upgrade_tree="$RUNNER_TEMP/plumed-ports-upgrade"
macports/generate-portfile.sh --revision 1 --output "$upgrade_tree"
"$prefix/bin/python3.14" - "$upgrade_tree/science/plumed/Portfile" <<'PY'
import sys
from pathlib import Path

portfile = Path(sys.argv[1])
text = portfile.read_text()
line = "    configure.cxxflags-replace -Os -O3"
assert text.count(line) == 1
portfile.write_text(text.replace(line, line + "\n    configure.cxxflags-append -DPLUMED_MACPORTS_UPGRADE_TEST=1"))
PY
source "$RUNNER_TEMP/macports-ci" localports "$upgrade_tree"
sudo "$port" -N -n upgrade --no-rev-upgrade plumed
new_build=$(PLUMED_AUTOLOAD=0 "$plumed" --module-build-id)
test "$old_build" != "$new_build"
if PLUMED_AUTOLOAD=0 "$plumed" --load-module=fourier modules --has fourier -q > "$scratch/abi.log" 2>&1; then
    echo "The old extension loaded after the kernel build identity changed." >&2
    exit 1
fi
grep -F 'was built for a different PLUMED base' "$scratch/abi.log"
# The wrapper still works against the upgraded kernel at the same path.
bash macports/test-installed.sh "${1:?supply the Python version}"
sudo "$port" -N upgrade --no-rev-upgrade plumed-ext-fourier
PLUMED_AUTOLOAD=0 "$plumed" --load-module=fourier modules --has fourier -q
for package in plumed-ext-drr plumed-ext-fourier plumed-ext-pycv "py${1/./}-plumed" plumed; do
    sudo "$port" -N uninstall "$package" and installed
done
test ! -e "$kernel"
