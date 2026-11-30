# Checks, on a node with GPUs, that the actions that run on a GPU leave the GPU of the
# MD code alone (see device_check.cpp). Not part of the regtests (the CI has no GPU):
# "make" in the regtest directory does nothing here; run it by hand with
#   make -C regtest/gpucheck check [MODULES="gpu_openacc gpu_cuda_hip"]
# with the plumed to check in the PATH (e.g. after sourcing its sourceme.sh, or with the
# installation that has the modules, built into the kernel or installed as extensions).
# MODULES lists the modules to check (by default gpu_openacc).

CUDACXX ?= nvcc
MODULES ?= gpu_openacc
PLUMED_INCLUDE_DIR = $(shell plumed --no-mpi info --include-dir)
ifdef USE_HIP
# AMD GPUs ("make USE_HIP=1 MODULES=gpu_cuda_hip check"): the HIP runtime, with the
# CUDA names mapped by the header of the gpu_cuda_hip module; the program has no kernels
HIPCC ?= hipcc
CUDACXX = $(HIPCC) -x hip --offload-host-only -I$(CURDIR)/../../src/gpu_cuda_hip
endif

all:
	@echo "On a node with GPUs: make check (see the Makefile)"

device_check: device_check.cpp
	$(CUDACXX) -std=c++17 -I$(PLUMED_INCLUDE_DIR) -D__PLUMED_WRAPPER_IMPLEMENTATION=1 -D__PLUMED_HAS_DLOPEN -D__PLUMED_WRAPPER_LINK_RUNTIME=1 $< -o $@ -ldl

# The kernel is loaded at runtime (PLUMED_KERNEL), as the MD codes do: by default the
# one of the plumed in the PATH, installed (root/../libplumedKernel.so) or in a build
# tree (root/src/lib/libplumedKernel.so). The modules then need the symbols of the
# kernel to be global.
PLUMED_ROOT = $(shell plumed --no-mpi info --root)
PLUMED_KERNEL ?= $(abspath $(firstword $(wildcard $(PLUMED_ROOT)/../libplumedKernel.so $(PLUMED_ROOT)/src/lib/libplumedKernel.so)))
check: device_check
	PLUMED_KERNEL="$(PLUMED_KERNEL)" PLUMED_LOAD_NAMESPACE=GLOBAL ./device_check follow $(MODULES)
	PLUMED_KERNEL="$(PLUMED_KERNEL)" PLUMED_LOAD_NAMESPACE=GLOBAL ./device_check md $(MODULES)

clean testclean:
	rm -f device_check device_check_*.log

valgrind:

.PHONY: all check clean testclean valgrind
