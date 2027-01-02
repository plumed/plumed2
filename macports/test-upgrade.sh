#!/usr/bin/env bash
# Run only after native package installation on a disposable runner.
set -euo pipefail
prefix=/opt/local
port="$prefix/bin/port"
plumed="$prefix/bin/plumed"
kernel="$prefix/lib/libplumedKernel.dylib"

scratch=$(mktemp -d)
trap 'rm -rf "$scratch"' EXIT

# Upgrade only the core first. The intentionally changed build fingerprint must
# leave a clear error for the still-active old extension. Upgrading the extension
# restores its usual loading behavior.
old_build=$(PLUMED_AUTOLOAD=0 "$plumed" --module-build-id)
sudo "$port" -N -n upgrade --no-rev-upgrade plumed
new_build=$(PLUMED_AUTOLOAD=0 "$plumed" --module-build-id)
test "$old_build" != "$new_build"
if PLUMED_AUTOLOAD=0 "$plumed" --load-module=fourier modules --has fourier -q > "$scratch/abi.log" 2>&1; then
    echo "The old extension loaded after the kernel build identity changed." >&2
    exit 1
fi
grep -F 'was built for a different PLUMED base' "$scratch/abi.log"
sudo "$port" -N upgrade --no-rev-upgrade plumed-ext-fourier plumed-ext-hdf5
PLUMED_AUTOLOAD=0 "$plumed" --load-module=fourier modules --has fourier -q
# The wrapper still works against the upgraded kernel at the same path.
bash macports/test-installed.sh "${1:?supply the Python version}"
for package in plumed-ext-drr plumed-ext-fourier plumed-ext-hdf5 plumed-ext-pycv "py${1/./}-plumed" plumed; do
    sudo "$port" -N uninstall "$package" and installed
done
test ! -e "$kernel"
