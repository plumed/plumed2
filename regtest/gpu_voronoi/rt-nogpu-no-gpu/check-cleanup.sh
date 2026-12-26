#!/usr/bin/env bash
# Optional CUDA host-side regression for Linux with nvcc and a linker supporting --wrap.
# Run after configuring PLUMED, with the matching kernel. Pass any nvcc flags as arguments.
set -euo pipefail
cd "$(dirname "$0")"
: "${PLUMED_KERNEL:?Set PLUMED_KERNEL to the matching built kernel}"
root=$(cd ../../.. && pwd -P)
tmp=$(mktemp -d)
trap 'rm -rf -- "$tmp"' EXIT
export CUDA_VISIBLE_DEVICES=-1 HIP_VISIBLE_DEVICES=-1 PLUMED_STACK_TRACE=no
export LD_LIBRARY_PATH="$(dirname "$PLUMED_KERNEL"):${LD_LIBRARY_PATH:-}"
ulimit -c 0
wrap=()
for api in GetDeviceCount GetDevice SetDevice StreamCreateWithFlags StreamSynchronize StreamDestroy Malloc MallocHost HostAlloc Free FreeHost MemcpyAsync GetLastError GetErrorString; do
  wrap+=(-Xlinker "--wrap=cuda$api")
done
for variant in base group; do
  flags=()
  if [[ $variant == group ]]; then flags+=(-DGROUP=1); fi
  nvcc -std=c++17 -O1 -I"$root/src" -Xcompiler=-fopenmp "$@" "${flags[@]}" cleanup.cu "$PLUMED_KERNEL" "${wrap[@]}" -o "$tmp/$variant"
done
for probe in ordinary base entmax allocation group upload; do
  binary=base
  if [[ $probe == group || $probe == upload ]]; then binary=group; fi
  case "$probe" in
    base|entmax|group) "$tmp/$binary" "$probe" normal ;;
  esac
  "$tmp/$binary" "$probe" get
  "$tmp/$binary" "$probe" set
done
