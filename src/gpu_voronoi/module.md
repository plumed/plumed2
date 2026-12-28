This module contains the GPU backend of the reactive Voronoi actions [VORONOI_COORDINATION](VORONOI_COORDINATION.md),
[VORONOI_DISTANCE](VORONOI_DISTANCE.md) and [VORONOI_POSITION](VORONOI_POSITION.md): the soft assignment of the ASSIGNED
atoms to the CENTERS and its analytic derivatives, in double precision, on NVIDIA GPUs (CUDA) or AMD GPUs (HIP). The same
CUDA sources are compiled with nvcc for NVIDIA GPUs and with hipcc for AMD GPUs. The actions are in the colvar module,
and select the backend with their BACKEND keyword:

```text
LOAD MODULE=gpu_voronoi
q: VORONOI_COORDINATION CENTERS=1,2 ASSIGNED=3,4 KAPPA=5 REFERENCE=1 POWER=2 BACKEND=CUDA
PRINT ARG=q FILE=COLVAR
```

`BACKEND=CUDA` (also on AMD GPUs) requires this backend, and stops with an error when it is not available, there is no GPU,
or the calculation is not supported; `BACKEND=AUTO` uses it when it can, and otherwise uses the CPU and writes the reason
in the log; `BACKEND=CPU` (the default) never uses it. The calculations supported by the GPU are those with one MPI rank per PLUMED instance,
an orthorhombic box or no PBC, with all the assignments or with NLIST; AUTO uses the CPU for triclinic boxes and with
more than one MPI rank.

## Installation

Configure selects this module as a separate library when CUDA or HIP is usable.
Use a named request to require it, and `--enable-hip` to select ROCm explicitly:

```bash
./configure --enable-modules=+gpu_voronoi
```

The options of configure for CUDA and HIP (`NVCCFLAGS`, `--with-cudart`, `HIP_ARCHITECTURES`, ...) are described on the
page of the [gpu_cuda_hip](module_gpu_cuda_hip.md) module. This module uses the CUDA/HIP code of gpu_cuda_hip (its
headers only): it does not need that module, and `--enable-modules=+gpu_voronoi` adds only this backend to PLUMED.
With conda, this module is installed separately, in a package for each CUDA version, on top of the same `plumed` package.

## Tests

The tests are in `regtest/gpu_voronoi`. The tests in `rt-nogpu-*` (the fallback of AUTO and the error of BACKEND=CUDA
when there is no GPU) run everywhere the module is compiled; the others compare the GPU with the CPU backend, and need a
GPU and the gpu_cuda_hip module (they use `plumed cuda-devices` to find the GPU): elsewhere they are reported as not
applicable. The tests of the reactive Voronoi actions on the CPU are in `regtest/basic/rt-reactive-voronoi*`.

## Which GPU is used

The GPU is chosen by PLUMED (`PLMD::GpuDevice`, in `src/core/GpuDevice.h`), with the same rules as the other actions that
run on a GPU (see the page of [gpu_cuda_hip](module_gpu_cuda_hip.md)), when the backend is first used, and its number is
written in the log of the action. Every step runs on that GPU, and the MD code finds its own GPU as it left it.

## How it works

Compatible Voronoi actions in one PLUMED instance share one GPU context for each KAPPA. Each context keeps device buffers
proportional to the number of CENTERS and ASSIGNED atoms; NLIST adds the candidate list, uploaded only when it is rebuilt
on the CPU. On CUDA devices with a reported FP32 to FP64 throughput ratio of at least 32, each context can also use
up to 4 MiB for dense assignment pairs and up to 256 MiB for the distance row workspace. A calculation that exceeds
either limit or cannot allocate that buffer uses the corresponding direct calculation.

The kernels go over the CENTERS for each ASSIGNED atom, with a shifted softmax for the normalization. All the
sums are done in a fixed order (no atomic additions of floating-point numbers), so the results are the same at every run.
PLUMED can start the assignment as soon as its dependencies are ready. Set `PLUMED_LAUNCH=no` to start it when the action
is reached (see [the page on actions](actions.md)). The derivatives are evaluated when the action is reached in either case.

For large VORONOI_DISTANCE groups, one warp per selected center evaluates its pair contributions to the value, defect
sensitivities, coordinate derivatives and virial. Small groups use the host pair loop. OPES, coordination reductions
and direct position terms run on the CPU. PLUMED receives the positions
and returns the forces through host memory, so each step pays for a round trip of the data: for small selections the CPU
backend can be faster. Choose the backend with matched numerical checks and timings of the actual workload, and see [PLUMED with GPU-resident MD codes](gpu-resident.md) for when a GPU action pays in a run with a GPU-resident MD code.
