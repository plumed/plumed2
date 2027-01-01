This module contains the code that runs on a GPU with CUDA (NVIDIA GPUs) or HIP (AMD GPUs):

- the `CUDA` backend of [COORDINATION](COORDINATION.md), [DHENERGY](DHENERGY.md), [LENNARD_JONES](LENNARD_JONES.md) and
  [GHBFIX](GHBFIX.md), used with `USEGPU` (see below);
- the `CUDA` backend of [SAXS](SAXS.md) and [SANS](SANS.md), used with `USEGPU` too, on one or more GPUs;
- the `CUDA` backend of [COORDINATIONNUMBER](COORDINATIONNUMBER.md), [Q1](Q1.md), [Q3](Q3.md), [Q4](Q4.md), [Q6](Q6.md), [FCCUBIC](FCCUBIC.md),
  [LOCAL_Q1](LOCAL_Q1.md), [LOCAL_Q3](LOCAL_Q3.md), [LOCAL_Q4](LOCAL_Q4.md) and [LOCAL_Q6](LOCAL_Q6.md), used with `USEGPU` too;
- the versions for the GPU of [CONTACT_MATRIX](CONTACT_MATRIX.md), [HBOND_MATRIX](HBOND_MATRIX.md), [AROUND](AROUND.md), [INCYLINDER](INCYLINDER.md),
  [INSPHERE](INSPHERE.md), [MATRIX_PRODUCT](MATRIX_PRODUCT.md) and of the vectors of [DISTANCE](DISTANCE.md), [ANGLE](ANGLE.md), [TORSION](TORSION.md),
  [DIHEDRAL_CORRELATION](DIHEDRAL_CORRELATION.md), [PLANE](PLANE.md), [POSITION](POSITION.md) and [DIPOLE](DIPOLE.md), used with `USEGPU` too;
- the `CUDA` backend of [ALPHARMSD](ALPHARMSD.md), [ANTIBETARMSD](ANTIBETARMSD.md) and [PARABETARMSD](PARABETARMSD.md), used with `USEGPU` too;
- `CUDACOORDINATION` and `CUDACOORDINATIONFLOAT`, the names of [COORDINATION](COORDINATION.md) with this backend, in double and single
  precision, in the inputs written for the previous versions of PLUMED (see below).

The same CUDA sources are compiled with nvcc for NVIDIA GPUs and with hipcc for AMD GPUs.

`CUDACOORDINATION` was developed in the lesson of the [PLUMED school](https://plumed-school.github.io/lessons/23/004/data/NAVIGATION.html)
that presents it step by step. For inputs written for the PLUMED 2.10 plugin,
replace `LOAD FILE=CudaCoordination.so` with `LOAD MODULE=gpu_cuda_hip`.

## COORDINATION, DHENERGY, LENNARD_JONES and GHBFIX

````
c: COORDINATION GROUPA=1-2000 GROUPB=2001-20000 SWITCH={RATIONAL R_0=0.3 D_MAX=0.9} USEGPU GPU_BACKEND=CUDA
e: DHENERGY GROUPA=1-2000 GROUPB=2001-20000 USEGPU GPU_BACKEND=CUDA PRECISION=FLOAT
````

(This example is not highlighted only because the manual is built without the module.)

- `GPU_BACKEND=CUDA` is the name also on AMD GPUs. It can be omitted if the module [gpu_openacc](module_gpu_openacc.md), that has
  another backend for the same actions, is not installed.
- The interactions are those of the CPU. In double precision the results are the same but for the last digits. With `PRECISION=FLOAT`
  the value has a relative error of about 1e-6, and it is faster, in particular on the GPUs that are slow in double precision (the ones for desktops).
- [COORDINATION](COORDINATION.md) can use all the switching functions but `CUSTOM`, that is computed only on the CPU. Those that are not rational are computed
  in double precision also with `PRECISION=FLOAT`, that is then used for the positions, the distances and the sums.
- The keywords of the neighbor lists (`NLIST`, `NLISTCELLS`, `NL_CUTOFF` and `NL_STRIDE`) are accepted and ignored, with a line in the log.
  The candidate pairs come from lists of cells, built on the CPU with a cutoff that is 15% larger than that of the interaction, and updated only
  when an atom has moved by more than half of the difference: no pair is lost.
- Without a cutoff ([DHENERGY](DHENERGY.md) without `CUTOFF`) all the pairs are computed.
- With MPI the first rank computes everything, on its GPU.
- The work on the GPU is queued as soon as the atoms are available, and its results are collected later: it overlaps with that of the other
  actions on the GPU and with the actions computed on the CPU. Set the environment variable `PLUMED_LAUNCH=no` to compute one action at a time.

### When the GPU is faster

The GPU is convenient when there are many pairs. These are the times in ms per step for a system of 115459 atoms (a protein with DNA, in water),
on a node of Leonardo Booster (32 cores, one A100, of which a calculation on the GPU uses 8 cores), measured with `plumed benchmark`.
The CPU uses `NLISTCELLS` with `NL_STRIDE=10` when there is a cutoff, and the updates of the list are included in the average.

| Action and number of atoms | cutoff (nm) | CPU, 8 threads | CPU, 32 threads | CUDA | CUDA, `FLOAT` | OpenACC |
|---|---|---|---|---|---|---|
| COORDINATION, 1 with 34785 | 1.2 | 0.15 | 0.15 | 0.74 | 0.74 | 1.18 |
| COORDINATION, 512 with 34785 | 1.0 | 0.47 | 0.67 | 0.83 | 0.81 | 3.55 |
| COORDINATION, 2176 with 2173 | 0.8 | 0.27 | 0.37 | 0.26 | 0.24 | 1.55 |
| COORDINATION, 2176 with 2173 | none | 8.32 | 2.64 | 0.38 | 0.32 | 1.67 |
| COORDINATION, 34785 in one group | 0.6 | 3.06 | 2.03 | 0.94 | 0.77 | 1.93 |
| the same with an `EXP` switching function | 0.6 | 3.89 | 2.25 | 0.97 | 0.81 | 1.95 |
| the same with `SMAP`, the slowest one | 0.6 | 6.46 | 2.97 | 1.13 | 0.94 | 2.08 |
| COORDINATION with `PAIR`, 2000 pairs | none | 0.20 | 0.09 | 0.25 | 0.23 | 0.35 |
| DHENERGY, 8687 with 2417 | none | 55.63 | 15.56 | 1.09 | 0.65 | 4.31 |
| DHENERGY, 8687 with 2417 | 1.5 | 1.47 | 0.94 | 0.44 | 0.40 | 5.05 |
| LENNARD_JONES, 8687 with 34785 | 1.0 | 1.87 | 1.23 | 1.09 | 1.00 | 3.70 |
| GHBFIX, 2176 with 2173 | 0.8 | 0.27 | 0.42 | 0.26 | 0.25 | 1.37 |

- Without a cutoff, and with many thousands of atoms in the groups, use the GPU.
- With a short cutoff and about two thousand atoms in both groups the CPU is as fast.
- With one or a few hundred atoms in one of the groups, or with `PAIR`, use the CPU: the time on the GPU is mostly that of the transfers.
- CUDA was faster than OpenACC in all these cases.
- Give `D_MAX` also to the switching functions that are zero beyond a distance, as `COSINUS`: without it all the pairs are computed.

With more than one action the work on the GPU overlaps. For example, the COORDINATION with 512 atoms, the one with 34785 in one group, the DHENERGY
without a cutoff and the LENNARD_JONES took 2.6 ms together with CUDA, and 3.5 ms with `PLUMED_LAUNCH=no`.

These numbers are for the case in which the GPU and the CPU have nothing else to do: see
[PLUMED with GPU-resident MD codes](gpu-resident.md) for a simulation.

## COORDINATIONNUMBER, COORDINATION_MOMENTS, FCCUBIC, Q1, Q3, Q4, Q6 and LOCAL_Q1, LOCAL_Q3, LOCAL_Q4, LOCAL_Q6

````
c: COORDINATIONNUMBER SPECIES=1-20000 SWITCH={RATIONAL R_0=0.3 D_MAX=0.9} MEAN USEGPU GPU_BACKEND=CUDA
q6: Q6 SPECIES=1-20000 SWITCH={RATIONAL R_0=0.3 D_MAX=0.6} USEGPU GPU_BACKEND=CUDA
lq6: LOCAL_Q6 SPECIES=q6 SWITCH={RATIONAL R_0=0.3 D_MAX=0.6} MEAN USEGPU GPU_BACKEND=CUDA
````

The sums over the neighbors of each atom, of the switching function, of the spherical (or cubic) harmonics and of the scalar products of the vectors of
the atoms, are computed on the GPU without building the contact matrix. Everything else is computed on the CPU.

- `GPU_BACKEND=CUDA` is the name also on AMD GPUs. It can be omitted if the module [gpu_openacc](module_gpu_openacc.md) is not installed.
- The functions are those of the CPU (`src/symfunc/NeighborSums.h`), in double precision: the results are the same but for the last digits, with
  the same switching functions. The sums are always done in the same order, so they are the same in every run.
- The cells used to find the neighbors are built on the CPU at every step. Set `D_MAX` in the switching function: without it all the pairs are computed.
- The neighbors are kept on the GPU, in 4 bytes each: with 100000 atoms, and at most 100 neighbors for each, they take 40 MB.
  All the atoms have the room for the largest number of neighbors, up to 1 GB for each group, and 28 bytes more. The atoms with more neighbors than that are
  searched again when the forces are computed. If the GPU does not have enough memory, for the neighbors or for anything else in the calculation, those
  of all the atoms are no longer kept, and are searched again at each step. The results are the same, but the calculation is slower.
- With MPI the first process computes everything, on its GPU. With `MULTIGPU` the atoms are shared between the processes, each using its own GPU.
- With `MASK` only the sums of the atoms for which the mask is not zero are computed.
- If an input uses the matrix of a shortcut (e.g. `q6_mat`), it is computed on the CPU.
- [LOCAL_Q6](LOCAL_Q6.md) and the similar ones read the vectors computed by [Q6](Q6.md) from the memory of the CPU.
- [SIMPLECUBIC](SIMPLECUBIC.md), [TETRAHEDRAL](TETRAHEDRAL.md), [COORDINATION_SHELL_FUNCTION](COORDINATION_SHELL_FUNCTION.md), [COORDINATION_SHELL_AVERAGE](COORDINATION_SHELL_AVERAGE.md)
  and [LOCAL_AVERAGE](LOCAL_AVERAGE.md) compute on the GPU only the contact matrix (see below), and everything else on the CPU: the gain is small.

Time in ms of a step (value and forces) on an A100 with 8 CPU threads, and on 32 CPU cores (Xeon 8358), with `SWITCH={RATIONAL R_0=0.3 D_MAX=0.6}`
and `MEAN`, for atoms at random with the density of 70 to 75 atoms per nm$^3$:

| | CUDA | OpenACC | 32 CPU cores |
|---|---|---|---|
| COORDINATIONNUMBER, 20000 atoms | 1.0 | 2.5 | 3.4 |
| COORDINATIONNUMBER, 100000 atoms | 3.8 | 10.6 | 20.7 |
| Q6, 20000 atoms | 4.4 | 11.1 | 15.2 |
| Q6, 100000 atoms | 21.1 | 46.7 | 87.3 |

With fewer atoms the 32 cores are as fast as the GPU: Q6 of 2176 atoms of a protein, with neighbors among 8687, took 3.2 ms on the GPU and 3.4 on the cores.
With `MULTIGPU`, 2 or 4 GPUs were slower than one, with 100000 atoms too: adding the results of the processes takes more time than the GPUs save.

## CONTACT_MATRIX, HBOND_MATRIX, MATRIX_PRODUCT, volumes, and vectors of distances, angles, torsions...

````
d: DISTANCE ATOMS1=1,2 ATOMS2=3,4 ATOMS3=5,6 USEGPU GPU_BACKEND=CUDA
m: CONTACT_MATRIX GROUP=1-20000 SWITCH={RATIONAL R_0=0.3 D_MAX=0.6} USEGPU GPU_BACKEND=CUDA
````

[CONTACT_MATRIX](CONTACT_MATRIX.md), [HBOND_MATRIX](HBOND_MATRIX.md), [MATRIX_PRODUCT](MATRIX_PRODUCT.md), [AROUND](AROUND.md), [INCYLINDER](INCYLINDER.md), [INSPHERE](INSPHERE.md), [DISTANCE](DISTANCE.md) (and [DISTANCES](DISTANCES.md)), [ANGLE](ANGLE.md), [TORSION](TORSION.md),
[DIHEDRAL_CORRELATION](DIHEDRAL_CORRELATION.md), [PLANE](PLANE.md), [POSITION](POSITION.md) and [DIPOLE](DIPOLE.md) with more than one group of atoms.

- `GPU_BACKEND=CUDA` is the name also on AMD GPUs. It can be omitted if the module [gpu_openacc](module_gpu_openacc.md) is not installed.
- The calculation is that of the CPU and of the module gpu_openacc: in double precision, but for DISTANCE and TORSION, that are computed in single
  precision (a relative error of about 1e-6). All the switching functions can be used but `CUSTOM`.
- The forces on the atoms of the columns of a matrix are added by many GPU threads at the same time: their last digits can change from run to run.
- With MPI the first process computes everything, on its GPU. With `MULTIGPU` the calculation is shared between the processes, each using its own GPU.
- The results go back to the CPU after each action. The actions that use a matrix, such as [MATRIX_VECTOR_PRODUCT](MATRIX_VECTOR_PRODUCT.md), and the other
  actions of the module [gpu_openacc](module_gpu_openacc.md), do not have this backend yet.
- For this reason the gain is small: HBOND_MATRIX and the volumes are 3 to 20% faster than on 32 CPU cores, and most of the others are slower. Use the GPU if there
  are few cores for each GPU.

Time in ms of a step (value and forces) on the same A100 with 8 CPU threads, and on 8 and 32 cores of the CPU:

| Action | CUDA | OpenACC | CPU, 8 cores | CPU, 32 cores |
|---|---|---|---|---|
| CONTACT_MATRIX, 20000 atoms | 27.3 | 31.3 | 31.7 | 20.1 |
| CONTACT_MATRIX, 34785 oxygens of water | 17.4 | 19.4 | 21.4 | 13.2 |
| HBOND_MATRIX, 10000 molecules of water | 3.2 | 4.1 | 6.3 | 3.8 |
| AROUND, 34785 atoms | 1.32 | 1.60 | 2.55 | 1.52 |
| INCYLINDER, 34785 atoms | 1.34 | 1.68 | 2.51 | 1.51 |
| INSPHERE, 34785 atoms | 1.32 | 1.62 | 1.68 | 1.36 |
| DISTANCE, 100000 pairs | 5.5 | 6.3 | 6.7 | 4.9 |
| ANGLE, 50000 angles | 4.4 | 4.9 | 5.3 | 3.8 |
| TORSION, 50000 torsions | 6.5 | 7.0 | 7.6 | 5.3 |

[MATRIX_PRODUCT](MATRIX_PRODUCT.md) is faster on the GPU than on 32 cores only with a `MASK` and many columns. Time in ms of this action alone (value and forces):

| MATRIX_PRODUCT | CUDA | OpenACC | CPU, 8 cores | CPU, 32 cores |
|---|---|---|---|---|
| 20000 atoms with a mask, 26 columns | 48 | 58 | 98 | 79 |
| 20000 atoms with a mask, 3 columns | 13 | 18 | 15 | 11 |
| 2000x3 and 3x2000, dense | 47 | 59 | 31 | 21 |
| two contact matrices of 2000 atoms, with a mask | 198 | 217 | 134 | 41 |

## ALPHARMSD, ANTIBETARMSD and PARABETARMSD

````
b: ANTIBETARMSD RESIDUES=all STRANDS_CUTOFF=1 USEGPU GPU_BACKEND=CUDA
````

- `GPU_BACKEND=CUDA` is the name also on AMD GPUs. It can be omitted if the module [gpu_openacc](module_gpu_openacc.md) is not installed.
- Only `TYPE=DRMSD`, the default. The number of segments (the value, or `lessthan`) is computed with the functions of the CPU, in double precision,
  a GPU thread for each segment. The derivatives are added to the atoms by many threads at the same time: the last digits can change from run to run.
- The work on the GPU is queued as soon as the atoms are available, and overlaps with that of the other actions.
- The vector of the distances (the value with `LESS_THAN`) is computed on the CPU, and only if it is used elsewhere in the input.
- With MPI all the processes compute some of the segments, each on its GPU.

Time in ms of a step (value and forces) on the same A100 with 8 CPU threads, and on 8 and 32 cores of the CPU, for a protein of 8687 atoms with
`LESS_THAN={RATIONAL R_0=0.08 NN=8 MM=12}`:

| Action | CUDA | OpenACC | CPU, 8 cores | CPU, 32 cores |
|---|---|---|---|---|
| ALPHARMSD | 0.30 | 0.41 | 0.39 | 0.39 |
| ANTIBETARMSD, `STRANDS_CUTOFF=1` | 0.33 | 0.46 | 2.34 | 1.30 |
| PARABETARMSD, `STRANDS_CUTOFF=1` | 0.53 | 0.71 | 3.39 | 1.71 |
| the three together, `STRANDS_CUTOFF=1` | 0.65 | 1.48 | 5.81 | 2.86 |
| the three together, `STRANDS_CUTOFF=0` | 9.6 | 9.6 | 124 | 33 |

## KDE

````
d: DISTANCE ATOMS1=1,2 ATOMS2=3,4 ATOMS3=5,6
k: KDE ARG=d GRID_MIN=0 GRID_MAX=3 GRID_BIN=100 BANDWIDTH=0.05 USEGPU GPU_BACKEND=CUDA
````

- `GPU_BACKEND=CUDA` is the name also on AMD GPUs. It can be omitted if the module [gpu_openacc](module_gpu_openacc.md) is not installed.
- All the kernels of [KDE](KDE.md) can be used but `CUSTOM`, with at most 6 arguments. [SPHERICAL_KDE](SPHERICAL_KDE.md) does not have this backend.
- Each kernel is a thread of the GPU, or more than one if there are few kernels, that adds itself to its points of the grid: the results are those of the
  CPU, in double precision, but the kernels are added in an order that is not fixed, and the last digits can change from run to run.
- Only the parameters of the kernels, the density and the forces are copied. A GPU is useful with many kernels, or with kernels of many points.
- With MPI the first process computes everything, on its GPU. With `MULTIGPU` the kernels are shared between the processes, each using its own GPU.

Time in ms of a step (density and forces, and the calculation of the arguments on the CPU) on one A100 with 8 CPU threads, and on 8 and 32 cores of the CPU:

| Kernels | Grid | CUDA | OpenACC | CPU, 8 cores | CPU, 32 cores |
|---|---|---|---|---|---|
| 100000 distances and their squares | 100x100 | 19.6 | 20.8 | 420 | 188 |
| 100000 distances | 200 | 10.1 | 10.5 | 82 | 33 |
| distances of 2000 atoms, up to 1 nm (radial distribution function) | 200 | 47 | 49 | 320 | 143 |
| positions of 34785 atoms | 60x50x50 | 33 | 35 | 281 | 189 |
| positions of 562 atoms, wide kernels | 60x50x50 | 16.6 | 17.5 | 186 | 120 |

## SAXS and SANS

````
SAXS ...
  LABEL=saxs
  ATOMS=1-3708
  ATOMISTIC
  USEGPU GPU_BACKEND=CUDA PRECISION=FLOAT
  QVALUE1=0.03 QVALUE2=0.06 QVALUE3=0.09
... SAXS
````

The Debye sum, the expensive part of the calculation, is computed on the GPU. Everything else is computed by PLUMED as usual.

- `GPU_BACKEND=CUDA` is the name also on AMD GPUs. It can be omitted if the module [gpu_openacc](module_gpu_openacc.md) is not installed.
- In double precision the results are the same as those of the CPU but for the last digits. With `PRECISION=FLOAT` the intensities normally have
  a relative error of less than about 1e-5, and the error of the derivatives is less than about 1e-5 of the largest ones for the same q value.
  The error grows with the product of the q value and the size of the system.
- In single precision the intensities that are much smaller than the terms of their sum are less accurate: the error can be up to about 2e-8 times the
  square of the sum of the absolute values of the form factors. When the positive and negative form factors nearly cancel (e.g. SANS close to a contrast match),
  the calculation is done in double precision also with `PRECISION=FLOAT`, with a line in the log. Use the double precision also if the intensities at very deep
  minima matter, as those of a spherical shell.
- With MPI each process computes a part of the sum on its own GPU, or shares one with other processes (see below how the GPU is chosen).
  With `SERIAL` only the first process computes, on its GPU: use it to leave the other GPUs to the MD code.
- The kernel is the one of [gpu_openacc](module_gpu_openacc.md) (`src/isdb/DebyeKernel.h`): it is faster with evenly spaced q values,
  see the documentation of that module.

Time per step of SAXS (ms) on a Leonardo Booster node (4 A100), with 50 evenly spaced q values and `DOSCORE`:

| atoms | GPUs | `OPENACC` | `CUDA` | `CUDA`, `PRECISION=FLOAT` |
|---|---|---|---|---|
| 3960 | 1 | 5.2 | 4.8 | 3.8 |
| 3960 | 4 | 2.0 | 1.9 | 1.6 |
| 13464 | 1 | 55 | 50 | 40 |
| 13464 | 4 | 17 | 15 | 13 |
| 54648 | 1 | 920 | 820 | 608 |
| 54648 | 4 | 246 | 224 | 173 |

Without `DOSCORE` the derivatives of all the intensities are summed over the processes, and more GPUs help less:
one GPU takes 5.8, 55 and 840 ms, four take 4.0, 27 and 289 ms (double precision).
The page [PLUMED with GPU-resident MD codes](gpu-resident.md) has the speed of GROMACS with SAXS.

## Installation

Configure selects this module as a separate library when the CUDA or HIP
toolchain is usable. Use a named request to require it:

```bash
./configure --enable-modules=+gpu_cuda_hip
```

Configure tries nvcc first and can fall back to hipcc. Set `NVCC` to choose
a CUDA compiler or use `--enable-hip` to choose ROCm explicitly. Requesting a
CUDA or HIP action loads the installed module in `PLUMED_AUTOLOAD=AUTO` mode.
Use `LOAD MODULE=gpu_cuda_hip` for explicit loading. To link the module into the kernel, use
`--with-module-placement=gpu_cuda_hip=kernel`. Other configure options include:

- `NVCCFLAGS`: additional flags for nvcc, e.g. `NVCCFLAGS=-arch=sm_80` to compile for a given GPU (by default nvcc
  compiles for its default architecture, and the code is compiled at runtime for the GPU in use);
- `NVCC_CCBIN`: the host compiler of nvcc, by default the C++ compiler of PLUMED (ccache is removed);
- `--with-cudart=static|shared`: the CUDA runtime linked into the library
  containing the module. The static runtime is the native source-build default.
- `CUDA_LIBDIR`: the directory of the CUDA runtime library, if configure does not find it.

For AMD GPUs, with ROCm 6.2 or later (hipcc, rocThrust and hipCUB) installed, add `--enable-hip`:

```bash
./configure --enable-modules=+gpu_cuda_hip --enable-hip HIP_ARCHITECTURES="gfx90a gfx942"
```

`HIP_ARCHITECTURES` lists the GPU targets (by default the GPUs of the machine that compiles), `HIPCC` chooses the compiler.
The HIP runtime is a shared library. Loading the module requires ROCm.

With conda, this module is installed separately, in a package for each CUDA version, on top of the same `plumed` package.

## Tests

The tests are in `regtest/gpu_cuda_hip`. The tests in `nogpu` (input errors, the error when there is no GPU) run everywhere
the module is compiled. The others need a GPU. Use `plumed --load-module=gpu_cuda_hip cuda-devices` to check availability.
On a node with GPUs, `regtest/gpucheck` checks that the actions leave the GPU of the MD code alone.

## Code of the module

`PairSum.cuh` has the kernels, the cell lists and the transfers of the sum over the pairs, for any of the interactions of
`src/colvar/CoordinationPairs.h` and in both precisions. `CoordinationBackend.cu` (the backend) uses it.
`Coordination.cu` has the shortcuts `CUDACOORDINATION` and `CUDACOORDINATIONFLOAT`. `DebyeBackend.cu` has the backend of SAXS and SANS.

The loops on the CPU that use the OpenMP threads are in `HostCopies.cpp`, compiled as the rest of PLUMED, and not in the `.cu` files.

## Code shared with other modules

`cuda_to_hip.cuh` (the CUDA names mapped to HIP) and `cudaHelpers.cuh` (GPU choice, device guard, buffers, deterministic
reductions) are also used by other CUDA/HIP modules (e.g. [gpu_voronoi](module_gpu_voronoi.md)), which list
`include: [gpu_cuda_hip]` in their `module.yml`: they use these headers without enabling or linking this module, so they
must stay header-only (inline functions, templates and kernels, macros).

## CUDACOORDINATION and CUDACOORDINATIONFLOAT

They are shortcuts to [COORDINATION](COORDINATION.md), so that the old inputs still run. These two lines are the same:

````
c1: CUDACOORDINATIONFLOAT GROUPA=1-1000 GROUPB=1001-9000 R_0=0.3 D_MAX=0.9 NL_CUTOFF=1.0
c2: COORDINATION GROUPA=1-1000 GROUPB=1001-9000 SWITCH={RATIONAL R_0=0.3 D_MAX=0.9} USEGPU GPU_BACKEND=CUDA PRECISION=FLOAT
````

The keywords `NL_CUTOFF`, `NL_STRIDE` and `THREADS` are accepted and ignored: the results do not depend on them, and the lists and
the kernels are set up automatically. In new inputs use [COORDINATION](COORDINATION.md).

As each shortcut counts as two actions, the automatic labels of an input change: where the values of three `CUDACOORDINATION` without a label
were `@0`, `@1` and `@2`, now they are `@0`, `@2` and `@4`. If an input uses these labels, add explicit ones before updating.

## Which GPU is used

The GPU is chosen by PLUMED (`PLMD::GpuDevice`, in `src/core/GpuDevice.h`), with the same rules as the other actions that
run on a GPU: the GPU assigned to PLUMED by the MD code (with the `setGpuDeviceId` command, as the GROMACS and NAMD patches
do when GROMACS or NAMD use CUDA), otherwise the GPU the MD code is using (the one whose CUDA context is current when the
action is created), otherwise, with several GPUs, the rank of the process in its node modulo the number of GPUs, otherwise
the current one of the CUDA runtime (by default the first one; with `CUDA_VISIBLE_DEVICES` each rank can be given its own GPU).
It is written in the log with the rule that was applied (e.g. `c runs on GPU 1 (assigned by the MD code)` for an action
labelled `c`). With MPI only the first rank uses the GPU, except for SAXS and SANS. Every step runs on that GPU, and the MD code finds its own GPU as it
left it, also when it is using another one.
With HIP (AMD GPUs) the module shares the runtime with the MD code, and the GPU the MD code is using is the current one of
the HIP runtime: the rank is not used, unless `HIP_VISIBLE_DEVICES` gives each rank its own GPU. With `plumed driver` and
`plumed benchmark`, that do not use GPUs, the processes of a node share the GPUs in turn, as with CUDA.

## Performance notes

The code is designed to coexist with an MD code that keeps the GPU busy (e.g. GPU-resident GROMACS):

- all the work is enqueued on non-blocking, highest-priority streams, so it never implicitly synchronizes with the legacy
  default stream (and so with the other code's streams), and there are no device-wide synchronizations: each step waits
  only for its own work;
- device and pinned host buffers are persistent and grow-only, so there are no allocations (that synchronize the whole
  device) in the steady state;
- each step does one host-to-device copy (positions), the kernels, a deterministic two-stage reduction of the coordination
  and of the virial, and one device-to-host copy (derivatives, coordination and virial);
- the kernels use a warp per atom: the lanes split the candidate neighbours of the atom, and the atoms of a crowded cell
  are spread over several blocks, so that the GPU is fully used also with a few hundred atoms in a handful of cells;
- only the atoms that appear in the cell lists are moved to and from the GPU: with a small `GROUPA` in a large `GROUPB`
  (e.g. an ion in water) these are just the atoms within the cutoff (plus the 15%) of the `GROUPA` atoms. PLUMED itself still gathers the
  positions and scatters the forces of all the atoms in the groups at each step, so keeping the groups small is still the
  most effective optimization;
- the cell lists are built on the CPU, in a compact format with only the non-empty cells, and are uploaded only when the
  neighbor list is updated;
- always set `D_MAX`: the default cutoff of the rational switching function is very large (about 6.8 `R_0` for `NN=6 MM=12`).

Since PLUMED receives the positions and returns the forces through host memory, each step still pays for the data round
trip: for small groups [COORDINATION](COORDINATION.md) may be faster; see [PLUMED with GPU-resident MD codes](gpu-resident.md) for when a GPU action pays in a run with a GPU-resident MD code.
