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

"$prefix/bin/python3.14" extensions/tests/registration_abi.py --base "$prefix"
