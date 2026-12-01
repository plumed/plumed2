#!/usr/bin/env bash
set -euo pipefail
export PLUMED_CONDA_BUILD=1
# The generic extension route (extensions/build.py), as for the other modules: the
# module (toolchain: openacc) is compiled and linked by nvc++ of an external NVIDIA HPC
# SDK, with the NVIDIA runtime linked statically, and registered with the variant
# nvhpc<version>_cuda<version>. The same script for every module with toolchain openacc
# (conda/plumed-<module>/build.sh): the module comes from the name of the package,
# plumed-ext-<module> with - for _.
module=${PKG_NAME#plumed-ext-}
module=${module//-/_}
: "${NVHPC_HOME:?set NVHPC_HOME to the isolated NVIDIA HPC SDK installation}"
sdk="$NVHPC_HOME/Linux_$(uname -m)/$nvhpc_version"
nvcxx="$sdk/compilers/bin/nvc++"
"$nvcxx" -V
mkdir -p "$SRC_DIR/nvhpc-licenses"
cp "$sdk/compilers/license/"* "$SRC_DIR/nvhpc-licenses/"
cp "$sdk/cuda/$openacc_cuda_version/EULA.txt" "$SRC_DIR/nvhpc-licenses/CUDA-EULA.txt"
# NVHPC needs explicit GNU compiler locations: conda activation exports names,
# not an installation root containing unprefixed gcc/g++ binaries. Generate a
# private profile; never rewrite the externally supplied SDK configuration.
mkdir -p "$SRC_DIR/nvhpc-localrc"
"$sdk/compilers/bin/makelocalrc" -d "$SRC_DIR/nvhpc-localrc" \
  -x "$sdk/compilers/bin" -gcc "$(command -v "$CC")" \
  -gpp "$(command -v "$CXX")" -g77 "$(command -v gfortran)"
export NVLOCALRC="$SRC_DIR/nvhpc-localrc/localrc"
test -s "$NVLOCALRC"
sysroot=$("$CC" -print-sysroot)
test -d "$sysroot/usr/include"
# NVHPC otherwise searches host glibc libraries even with conda's GCC profile.
# Put the conda sysroot first and apply it to GNU ld's library scripts as well.
sysroot_link="-L$sysroot/usr/lib64 -L$sysroot/lib64 -L$sysroot/usr/lib -L$sysroot/lib -Xlinker --sysroot=$sysroot"
# Real GPU machine code for all supported architectures, and a serial host target
# so that ordinary CI can test the same installed artifact without a GPU.
NVCXX="$nvcxx" ACCTARGET=gpu,host \
  NVCXXFLAGS="-tp=px -gpu=ccall,cuda${openacc_cuda_version} $sysroot_link" \
  ./configure --with-extension-base="$PREFIX" --enable-extension-modules="$module" --prefix="$PREFIX"
# nvc++ does not know all the flags of conda's GCC: the C++ flags of the base are replaced.
make CXXFLAGS="-O2 -std=c++17 -fPIC"
make CXXFLAGS="-O2 -std=c++17 -fPIC" install
library="$PREFIX/lib/libplumed-ext-$module.so"
readelf -d "$library"
python - "$library" <<'PYCODE'
import re
import subprocess
import sys
versions = subprocess.check_output(["readelf", "--version-info", sys.argv[1]], text=True)
required = max((int(a), int(b)) for a, b in re.findall(r"GLIBC_(\d+)\.(\d+)", versions))
print("OpenACC minimum glibc:", ".".join(map(str, required)), flush=True)
assert required <= (2, 28), "OpenACC linked against host glibc instead of conda sysroot"
PYCODE
# Do not ship a library that depends on an SDK installation on the build host.
if readelf -d "$library" | grep NEEDED | grep -E 'lib(acc|nv|pg)'; then
  echo 'Unexpected shared NVIDIA runtime dependency' >&2
  exit 1
fi
