#!/usr/bin/env bash
# Variables are used inside eval strings; compile and link_libs_installed
# come from compile_options.sh.
# shellcheck disable=SC2034,SC2154
# Run the mapped-API body of main.cpp on a serial kernel with a real-MPI provider.
# The regtest itself runs the body on the embedded thread-MPI provider only, so
# the functions that thread-MPI does not provide are otherwise never dispatched.
# An MPI program owns the lifecycle (MPI_Init/MPI_Finalize) and calls the body,
# which is compiled with the kernel's serial frontend; the provider is selected
# with PLUMED_MPI_WRAPPER.
set -euo pipefail
if (($# != 4)); then
  echo 'usage: check-mpi-api-provider.sh MPI_CXX_COMPILER MPIEXEC SERIAL_KERNEL PROVIDER_LIBRARY' >&2
  exit 2
fi
mpicxx=$1
mpiexec=$2
kernel=$3
provider=$4
ROOT=$(cd "$(dirname "$0")/../../.." && pwd)
TASK_DIR=$(mktemp -d "${TMPDIR:-/tmp}/plumed-api-provider.XXXXXX")
trap 'rm -rf "$TASK_DIR"' EXIT
kernel_dir=$(cd "$(dirname "$kernel")" && pwd)
program_name=$(basename "$kernel")
program_name=${program_name#lib}
program_name=${program_name%Kernel.*}
for candidate in "$kernel_dir/$program_name" "$kernel_dir/../.."; do
  if [[ -r "$candidate/src/config/compile_options.sh" ]]; then
    mpi_root=$(cd "$candidate" && pwd)
    break
  fi
done
if [[ -z ${mpi_root:-} ]]; then
  echo 'cannot find the configured build options beside the requested kernel' >&2
  exit 1
fi
include_dir="$mpi_root/src/include"
if [[ ! -d "$include_dir" ]]; then include_dir="$mpi_root/../../include"; fi
# shellcheck disable=SC1091
source "$mpi_root/src/config/compile_options.sh"
# compile contains the quoted include directory of the installed headers
export PLUMED_INCLUDEDIR="$include_dir" PLUMED_PROGRAM_NAME="$program_name"
test_dir="$ROOT/regtest/basic/rt-mpiwrap-api"
eval "$compile" -I'"$include_dir"' -DPLUMED_MPIW_API_REGTEST_LIBRARY \
  '"$test_dir/main.cpp"' -o '"$TASK_DIR/body.o"'
cat > "$TASK_DIR/host.cpp" <<'SOURCE'
#include <mpi.h>
#include <cstddef>
#include <cstdio>

extern "C" int plumed_mpiw_api_regtest_body(int rank, const void *native_world, std::size_t native_size);

int main(int argc, char **argv) {
  MPI_Init(&argc,&argv);
  int rank=0, size=0;
  MPI_Comm_rank(MPI_COMM_WORLD,&rank);
  MPI_Comm_size(MPI_COMM_WORLD,&size);
  int result=1;
  if(size==4) {
    MPI_Comm world=MPI_COMM_WORLD;
    result=plumed_mpiw_api_regtest_body(rank,&world,sizeof(world));
  } else {
    std::fprintf(stderr,"four processes are required\n");
  }
  int combined=1;
  MPI_Allreduce(&result,&combined,1,MPI_INT,MPI_MAX,MPI_COMM_WORLD);
  MPI_Finalize();
  return combined;
}
SOURCE
# link_libs_installed: the installed kernel and the libraries it needs (OpenMP, zlib, ...)
eval '"$mpicxx"' '"$TASK_DIR/host.cpp"' '"$TASK_DIR/body.o"' \
  "$link_libs_installed" '"-Wl,-rpath,$kernel_dir"' -o '"$TASK_DIR/host"'
(
  cd "$TASK_DIR"
  env -u PLUMED_MPI_WRAPPER_FORCE PLUMED_MPI_WRAPPER="$provider" "$mpiexec" -np 4 ./host
)
grep -qx 'mapped MPI API semantic checks passed' "$TASK_DIR/output"
echo 'mapped MPI API semantic checks passed with a real-MPI provider'
