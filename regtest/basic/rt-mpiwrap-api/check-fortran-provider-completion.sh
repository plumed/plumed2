#!/usr/bin/env bash
# Drive the public MPIW frontend from a host using the Fortran provider.
set -euo pipefail

if [[ $# -lt 2 || ! -f "$1" || ! -f "$2" ]]; then
  echo "Usage: $0 PLUMED_KERNEL PLUMED_WRAPPER_ARCHIVE [MPIEXEC_ARGS...]" >&2
  exit 2
fi

tests=$(cd "$(dirname "$0")" && pwd)
root=$(cd "$tests/../../.." && pwd)
PLUMED_KERNEL=$(realpath "$1")
wrapper=$(realpath "$2")
shift 2
kernel_dir=$(dirname "$PLUMED_KERNEL")
include_dir="$kernel_dir/../include"
fc=$(command -v "${MPIFC:-mpifort}")
cxx=$(command -v "${CXX:-c++}")
launcher=$(command -v "${MPIEXEC:-mpiexec}")
src="$root/fortran/mpiw"
read -r -a fcflags <<< "${FCFLAGS:--O2}"
case $(uname -s) in
  Darwin) cxx_runtime=-lc++ ;;
  *) cxx_runtime=-lstdc++ ;;
esac

build=$(mktemp -d "${TMPDIR:-/tmp}/plumed-mpiw-completion.XXXXXXXX")
trap 'rm -rf -- "$build"' EXIT
cd "$build"
export PLUMED_KERNEL PLUMED_MPI_WRAPPER="$build/nonexistent-provider" PLUMED_MPI_WRAPPER_FORCE=0
export MPICC=/usr/bin/false MPICXX=/usr/bin/false
export LD_LIBRARY_PATH="$kernel_dir${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"

# Keep MPIW dispatch table references in the shared kernel when it uses -Bsymbolic.
"$cxx" -std=c++17 -fPIC -D__PLUMED_MPIWRAP=1 -I"$include_dir" -c "$tests/fortran-completion.cpp"
# Use the generated callbacks with a test-only MPI module that supplies defined error outputs.
sed 's/^  use mpi_f08$/  use completion_mpi/' "$src/plumed_mpiw_provider.f90" > provider.f90
"$fc" "${fcflags[@]}" -c "$src/tests/completion_mpi.f90" provider.f90
"$fc" "${fcflags[@]}" "$src/tests/completion.f90" provider.o completion_mpi.o \
  fortran-completion.o "$wrapper" "$PLUMED_KERNEL" "$cxx_runtime" -ldl -o completion
"$launcher" "$@" -n 5 ./completion
echo "Fortran provider completion and intercommunicator checks passed on five ranks"
