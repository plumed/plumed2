This module allows you to use the USEGPU flag with certain actions in PLUMED. This flag turns on an experimental GPU parallized version of the 
command. GPU parallelism in PLUMED has been implemented using [openACC](https://www.openacc.org) and is currently experimental. We are actively working
on these features at the moment. __There is thus no guarantee that the GPU accelerated versions of actions are any faster than 
the CPU versions.__ If you have experimented with these features on your own calculations we would love to hear from you (even
if your experience was negative.) With an MD code that runs on the GPU, see [PLUMED with GPU-resident MD codes](gpu-resident.md) for when a GPU action pays in a run with a GPU-resident MD code.

Before PLUMED 2.11 was released these actions were in the `openaccPTM` plugin, loaded with
`LOAD FILE=plumedOpenACC.so`: replace that line with `LOAD MODULE=gpu_openacc` (see [Using the module](#using-the-module)).

## Installation

The module is compiled by `nvc++`, the C++ compiler of the [NVIDIA HPC SDK](https://developer.nvidia.com/hpc-sdk), and
only as an extension. Its separate library keeps NVIDIA's OpenMP runtime
apart from the kernel's runtime. A source build with a usable NVIDIA HPC SDK can build the extension alongside
the kernel. Building it needs Python 3.8 or later. To build it against PLUMED installed in `/path/to/plumed`:

```bash
ACCTARGET=gpu ./configure --with-extension-base=/path/to/plumed --enable-extension-modules=gpu_openacc
make
make install
```

`make install` puts the library in `/path/to/plumed/lib` and its registration in `/path/to/plumed/lib/plumed/plugins`,
where PLUMED finds it. With `--prefix=/other/path` they go to `/other/path/lib` and `/other/path/lib/plumed/plugins`: add the
latter to `PLUMED_MODULE_PATH` (e.g. `export PLUMED_MODULE_PATH=/other/path/lib/plumed/plugins`). A required
module missing from the installed base is built as an extension too. The default kernel includes `symfunc`.
The GPU versions of the actions of `adjmat` and `volumes` are
used only when these modules are installed. Options, as environment variables of `./configure`:

- `NVCXX`: the compiler (default `nvc++`). It must be the compiler and not an MPI wrapper: if PLUMED was compiled with
  MPI, the MPI wrapper of PLUMED is used, and it calls `NVCXX` (through `OMPI_CXX`, `MPICH_CXX` and `I_MPI_CXX` for
  OpenMPI, MPICH and Intel MPI; values already set in the environment are not overridden). With OpenMPI you can check
  what the wrapper calls with `OMPI_CXX=nvc++ mpic++ --showme`.
- `ACCTARGET`: where the OpenACC code runs: `gpu` (the default), `host` (serially on the CPU, without a GPU: the
  regression tests run in this way in the CI), or both (`gpu,host`, as in the conda package: the GPU when there is one).
  `multicore` uses NVIDIA's OpenMP runtime, which conflicts with a PLUMED compiled with GCC and OpenMP.
- `NVCXXFLAGS`: flags added to every compilation and link, e.g. `-gpu=cc80` to compile for one type of GPU.
  If PLUMED was compiled with a GCC that is not the default one known by `nvc++` (for example one loaded with
  `module load`), point `nvc++` to it, so that the same C++ standard library is used:
  `NVCXXFLAGS=--gcc-toolchain=$(dirname $(dirname $(which g++)))`.

The library is linked with the NVIDIA runtime included (`-static-nvidia`), so that it is private to the module. A few files of PLUMED (`tools/Pbc.cpp`,
`tools/SwitchingFunction.cpp`, `tools/HistogramBead.cpp`, `colvar/ColvarInput.cpp`, `gridtools/SumOfKernels.cpp`, listed
in `recompile` in `module.yml`) are compiled again by `nvc++` into the module, which needs the GPU version of their
functions.

We have tested this module with the following versions of the NVIDIA HPC SDK compiler and found that it works:

- 24.3;
- 24.5, on GPUs (Leonardo Booster nodes, A100);
- 25.11, on the CPU (`ACCTARGET=host`);
- 26.9, on the CPU (`ACCTARGET=host`), which is the version we use to run the regression tests in the GitHub Actions CI.

It currently does not work with NVHPC 26.5 compiler.

With conda, this module is the package `plumed-ext-gpu-openacc`, on top of the `plumed` package: one library with the
GPU and host targets.

## Tests

The tests are in `regtest/gpu_openacc`; we recommend running them after the installation, with the installed PLUMED
(e.g. after sourcing its `sourceme.sh`, or with its `bin` in the `PATH`):

```bash
make -C regtest/gpu_openacc
```

Most of them compare the actions with `USEGPU` with the same input without it; the `rt-GPU-saxs*` and `rt-GPU-sans*`
tests are the SAXS/SANS tests of `regtest/isdb` run with `USEGPU`, with their input files and CPU references.
On a node with GPUs, `regtest/gpucheck` checks that the actions run on the expected GPU and leave the GPU of the MD code
alone.

## Using the module

To compute an action on the GPU, add the `USEGPU` keyword. With the default
`PLUMED_AUTOLOAD=AUTO`, this loads the installed OpenACC extension when the
shortcut requests an OpenACC action, or when an action requests the OpenACC backend
(SAXS, SANS, COORDINATION, DHENERGY, LENNARD_JONES and GHBFIX).
For example, to calculate a contact matrix
using the GPU, use the following input:

```plumed
CONTACT_MATRIX GROUP=1-1000 SWITCH={EXP D_0=0.2 R_0=0.1 D_MAX=0.66} USEGPU
```

If the module [gpu_cuda_hip](module_gpu_cuda_hip.md) is installed too, `GPU_BACKEND=OPENACC` must be added to the actions that both modules
have, as in this case.

For explicit loading, put `LOAD MODULE=gpu_openacc` before the action.
PLUMED also activates separately installed hard dependencies, such as symfunc.
For command-line tools, use
`plumed --load-module=gpu_openacc driver ...`.

When PLUMED runs with MPI (e.g. an MD code with several MPI ranks, or `mpirun -np 4 plumed driver`), the actions with `USEGPU`
are computed by the first rank, on its GPU, and the results are sent to the other ranks. With `MULTIGPU` (accepted by the actions
and by the shortcuts that take `USEGPU`) the tasks are split in blocks between the ranks, each rank computes its block on its GPU
(see below), and the results are summed, as for the CPU version; `SERIAL` restores the default. `MULTIGPU` is not the default
because, for most actions, a call is dominated by work on the CPU (copies of the input, of the results and of the forces) that
does not decrease with the number of ranks, while the sums over the ranks add more: on Leonardo (A100) splitting
[COORDINATIONNUMBER](COORDINATIONNUMBER.md) or [Q6](Q6.md) of 20000 atoms or a [DISTANCES](DISTANCES.md) of 100000 between
2 or 4 GPUs was slower than using one (measured with the contact matrices, before the sums described below). It pays off when
the calculation on the GPU dominates.

The forces of the matrices are gathered in one pass, adding with atomics the forces that several rows touch. The low memory
version (`AVOID_THREAD_GATHER`), which computes the matrix again column by column, was the default on the GPU, but it makes the
backward pass about two times slower ([CONTACT_MATRIX](CONTACT_MATRIX.md) of 20000 atoms on an A100).

The derivatives of all the elements of a matrix stay on the GPU between the forward and the backward pass. For the matrices
with a list of third atoms ([HBOND_MATRIX](HBOND_MATRIX.md)) each element has
15+3*n3 of them, with n3 the length of the longest list of third atoms (the hydrogens within the `D_MAX` of `HSWITCH` of
the donor). Set `D_MAX` in the switching functions to keep the lists short. The log reports the memory taken by the derivatives and the workspaces of an action when it is above 1 GiB.

### Coordination numbers and Steinhardt parameters

With `USEGPU`, [COORDINATIONNUMBER](COORDINATIONNUMBER.md), [FCCUBIC](FCCUBIC.md) and [Q1](Q1.md), [Q3](Q3.md), [Q4](Q4.md), [Q6](Q6.md) (and so
[LOCAL_Q1](LOCAL_Q1.md), ..., [LOCAL_AVERAGE](LOCAL_AVERAGE.md) that use their output) compute the sums over the neighbours
of each atom on the GPU in a single pass, without building the contact matrix (see `src/gpu_openacc/NeighborSums.cpp`): only the positions and the linked cells go to the GPU, and only the sums and the forces on the atoms
come back. The functions are those that the CPU uses without `USEGPU` (`src/symfunc/NeighborSums.h` in PLUMED): the linked cells are built on the CPU and searched on the GPU, in any box, one GPU thread per atom. With up to 512
atoms in `SPECIESA` (e.g. one ion against all the water molecules) the cells are not built: the GPU threads share the atoms of
`SPECIESB` in blocks, and the partial sums of each atom are added in order by a second kernel. With `SPECIES` the force on each
atom is gathered from its own neighbours (no atomics); with `SPECIESA` and `SPECIESB` the forces on the second group are added
with atomics.
The scalar products of [LOCAL_Q1](LOCAL_Q1.md), ..., [LOCAL_Q6](LOCAL_Q6.md) are not among them: with this module they are computed from the matrices of the
contacts and of the products. The single pass of the CPU, used without `USEGPU`, and that of the module [gpu_cuda_hip](module_gpu_cuda_hip.md) do much less work.
For Q1, ..., Q6 the coordination numbers (the denominators) are computed in the same pass as the sums of the spherical harmonics,
and the forces of the spherical harmonics are contracted pair by pair, without storing the derivatives of the $2(2l+1)$ components.
The results are those of the CPU version (in double precision). On one A100 (8 CPU threads), ms per step:
COORDINATIONNUMBER 2.5 (20000 atoms) and 10.6 (100000), Q6 11.1 and 47; on 32 CPU cores 3.4, 21, 15.8 and 88.
`GPU_BACKEND=OPENACC` is needed only if the module [gpu_cuda_hip](module_gpu_cuda_hip.md) is installed too: its backend for these sums,
`GPU_BACKEND=CUDA`, works also on AMD GPUs and is faster (1.2, 3.9, 7.9 and 33 ms).
This is not used with `MASK`, and for [COORDINATION_MOMENTS](COORDINATION_MOMENTS.md): the contact matrix is then computed
on the GPU as before. The actions of the contact matrix (e.g. `q6_mat`, `q6_sh`) are still created, and are computed (on the GPU)
only when another action uses them.
For Q1, ..., Q6 the norm of the vector of the $2l+1$ sums (`Q6_NORM`, as [COMBINE](COMBINE.md) and the square root) is always
computed on the CPU, which is faster than moving the $2(2l+1)$ vectors to the GPU and back.

### Secondary structure

With `USEGPU` and `TYPE=DRMSD`, the number of segments that are similar to a helix or a sheet computed by [ALPHARMSD](ALPHARMSD.md),
[ANTIBETARMSD](ANTIBETARMSD.md) and [PARABETARMSD](PARABETARMSD.md) (the value, or the `lessthan` component) is computed on the GPU
(`src/gpu_openacc/SecondaryStructure.cpp`) with the functions that PLUMED uses on the CPU
(`src/secondarystructure/SecondaryStructureCount.h`): a first kernel lists the pairs of strands
within `STRANDS_CUTOFF` (1 nm by default) and whose switching function is not certainly zero (see the documentation of
ANTIBETARMSD), one GPU thread per listed segment computes its distance from the references, the switching function
and the derivatives, which are added to the atoms with atomics, and a last kernel sums the values and the virial. The forces
need no second pass. The vectors of the expanded input are computed (on the GPU) only when another action uses them.
`GPU_BACKEND=OPENACC` is needed only if the module [gpu_cuda_hip](module_gpu_cuda_hip.md) is installed too.

On one A100 (8 CPU threads), for 144 peptides of 8 residues (20160 atoms, 370800 pairs of strands, about 5000 of them
within `STRANDS_CUTOFF=1`), [ALPHARMSD](ALPHARMSD.md), ANTIBETARMSD and PARABETARMSD together take 1.8 ms per step
(6.1 ms on 32 CPU cores, 12.5 ms on 8). For a single protein,
with a few hundred residues, the CPU is faster: the time on the GPU is then set by the cost of starting the kernels and of
the transfers (about 0.3 ms per step for ALPHARMSD).

### Which GPU is used

All the actions of the module (SAXS and SANS included) use the same GPU as the MD code, so that they work on a node with
several GPUs and do not interfere with an MD code that keeps its data on the GPU:

1. the GPU assigned to PLUMED by the MD code (with the `setGpuDeviceId` command, as the GROMACS and NAMD patches do when
   GROMACS or NAMD use CUDA), otherwise
2. the GPU the MD code is using (the one whose CUDA context is current when PLUMED is called), otherwise
3. the one set with `ACC_DEVICE_NUM`, otherwise
4. with several GPUs on the node, GPU number (local rank % number of GPUs), where the local rank is the rank of the process within
   its node, as set by the MPI launcher (`OMPI_COMM_WORLD_LOCAL_RANK`, `MPI_LOCALRANKID`, `SLURM_LOCALID`, ...).
   This is what happens with [driver](driver.md), where there is no MD code, otherwise
5. the first GPU. With `CUDA_VISIBLE_DEVICES` (or `srun --gpus-per-task=1`) each rank can be given its own GPU.

The choice is made by PLUMED itself (`PLMD::GpuDevice`, in `src/core/GpuDevice.h`), so it is the same for all the actions that run on a GPU.
The GPU of an action is chosen the first time it is computed, and it does not change afterwards. It is written in the log,
in the same way for all the actions, with the rule that was applied, e.g. `d runs on GPU 1 (assigned by the MD code)` for an
action labelled `d` (or `d runs on the host` when OpenACC sees no GPU). After each call the MD code finds its own GPU
(its CUDA context) as it left it.

The actions of the [gpu_cuda_hip](module_gpu_cuda_hip.md) module choose their GPU with the same rule. On a node with GPUs,
`make -C regtest/gpucheck check` checks that the actions run on the expected GPU and that the MD code keeps its own
(see `regtest/gpucheck/Makefile`).

For developers: new actions should follow the same behaviour, as described in `src/gpu_openacc/ACCDevice.h`. The actions that use the
OpenACC task manager get it for free. Code that uses OpenACC outside of it (as the SAXS/SANS backend) keeps an `ACC::Device`,
chooses the GPU with `resolve(action)` before using it, and runs every use of OpenACC (kernels, transfers, allocations,
and the destructor that frees its device memory) inside an `ACC::DeviceScope`.

The next section contains a list of the actions that can take the USEGPU command in input and that can thus be run on the GPU using this module.

## List of actions that can be called with the USEGPU option:

 - module:
   - ACTION

 - colvar:
   - [ANGLE](ANGLE.md)
   - [DIPOLE](DIPOLE.md)
   - [DISTANCE](DISTANCE.md)
   - [PLANE](PLANE.md)
   - [POSITION](POSITION.md)
   - [TORSION](TORSION.md)
 - crystdistrib:
   - ~~[QUATERNION_BOND_PRODUCT_MATRIX](QUATERNION_BOND_PRODUCT_MATRIX.md)~~ setup, but deactivated
 - secondarystructure:
   - [SECONDARY_STRUCTURE_DRMSD](SECONDARY_STRUCTURE_DRMSD.md), and in particular:
     - [ALPHARMSD](ALPHARMSD.md) only with **TYPE=DRMSD** (see above)
     - [ANTIBETARMSD](ANTIBETARMSD.md) only with **TYPE=DRMSD** (see above)
     - [PARABETARMSD](PARABETARMSD.md) only with **TYPE=DRMSD** (see above)
 - volumes:
   - [AROUND](AROUND.md)
   - [INCYLINDER](INCYLINDER.md)
   - [INSPHERE](INSPHERE.md)
- adjmat
   - [CONTACT_MATRIX](CONTACT_MATRIX.md)
   - [HBOND_MATRIX](HBOND_MATRIX.md)
- function
   - [LESS_THAN](LESS_THAN.md)
   - [MORE_THAN](MORE_THAN.md)
   - [BETWEEN](BETWEEN.md)
   - [COMBINE](COMBINE.md)
- gridtools
   - [KDE](KDE.md) (each kernel is a GPU thread, see the module [gpu_cuda_hip](module_gpu_cuda_hip.md), that has the same calculation)
   - [SPHERICAL_KDE](SPHERICAL_KDE.md)
- matrixtools
   - [MATRIX_PRODUCT](MATRIX_PRODUCT.md)
   - [MATRIX_VECTOR_PRODUCT](MATRIX_VECTOR_PRODUCT.md)
- colvar (see below)
   - [COORDINATION](COORDINATION.md)
   - [DHENERGY](DHENERGY.md)
   - [LENNARD_JONES](LENNARD_JONES.md)
   - [GHBFIX](GHBFIX.md)
- isdb
   - [SAXS](SAXS.md) and [SANS](SANS.md), see below
- symfunc
   - [COORDINATIONNUMBER](COORDINATIONNUMBER.md)
   - [Q1](Q1.md)
   - [Q3](Q3.md)
   - [Q4](Q4.md)
   - [Q6](Q6.md)
   - [LOCAL_AVERAGE](LOCAL_AVERAGE.md)
   - [FCCUBIC](FCCUBIC.md)
   - [TETRAHEDRAL](TETRAHEDRAL.md)
   - [SIMPLECUBIC](SIMPLECUBIC.md)
   - [COORDINATION_SHELL_FUNCTION](COORDINATION_SHELL_FUNCTION.md)
   - [COORDINATION_SHELL_AVERAGE](COORDINATION_SHELL_AVERAGE.md)
   - [LOCAL_Q1](LOCAL_Q1.md)
   - [LOCAL_Q3](LOCAL_Q3.md)
   - [LOCAL_Q4](LOCAL_Q4.md)
   - [LOCAL_Q6](LOCAL_Q6.md)

## COORDINATION, DHENERGY, LENNARD_JONES and GHBFIX

These actions do not use the task manager: the module provides the `OPENACC` backend for their sum over the pairs, with the same
interactions as on the CPU.

````
LOAD MODULE=gpu_openacc
c: COORDINATION GROUPA=1-2000 GROUPB=2001-20000 SWITCH={RATIONAL R_0=0.3 D_MAX=0.9} USEGPU
````

(This example is not highlighted only because the manual is built without the module.)

- The keywords of the neighbor lists (`NLIST`, `NLISTCELLS`, `NL_CUTOFF` and `NL_STRIDE`) are accepted and ignored, with a line in the log:
  all the pairs within the cutoff are found at every step, with link cells built on the CPU and searched on the GPU.
  The cells are not used if one of the groups has at most 512 atoms, without a cutoff, or when the box is too small for them:
  then the distances of all the pairs are computed.
- [COORDINATION](COORDINATION.md) can use all the switching functions but `CUSTOM`.
- With MPI the first rank computes everything, on its GPU: there is no `MULTIGPU`.
- `GPU_BACKEND=OPENACC` is needed only if another backend for these actions is available too: that of the module
  [gpu_cuda_hip](module_gpu_cuda_hip.md), `GPU_BACKEND=CUDA`, that has only the rational switching functions but also the single precision.

Each GPU thread computes the pairs of one atom (or some of them, when there are few atoms), so each pair is computed twice, once from
each of its atoms, but there are no atomic operations. The positions are uploaded and the derivatives downloaded at every step, which
costs about as much as the calculation itself for small groups. The GPU is convenient when there are many
pairs: groups of tens of thousands of atoms, or a calculation without a cutoff (e.g. [DHENERGY](DHENERGY.md) without `CUTOFF`). In the other cases
the CPU with `NLISTCELLS` is normally faster. The page of the module [gpu_cuda_hip](module_gpu_cuda_hip.md) has a table with the times on
the CPU and with the two backends: CUDA is the faster one, when it can be used.

## SAXS and SANS

[SAXS](SAXS.md) and [SANS](SANS.md) do not use the task manager: the module provides the `OPENACC` backend for their Debye
sum, which is the expensive part of the calculation (it scales with the square of the number of atoms or beads). Form
factors, solvent accessible surface (ONEBEAD), deuteration (SANS), resolution function and metainference are computed by
PLUMED as usual.

````
LOAD MODULE=gpu_openacc
MOLINFO STRUCTURE=template.pdb
SAXS ...
  LABEL=saxs
  ATOMS=1-3708
  ATOMISTIC
  USEGPU
  QVALUE1=0.03 QVALUE2=0.06 QVALUE3=0.09
... SAXS
````

(This example is not highlighted only because the manual is built without the module.)

- The GPU is chosen as for the other actions (see above): there is no `DEVICEID` keyword.
- Differently from the other actions, which need `MULTIGPU` for this, with MPI the rows of the Debye sum are split over the ranks, each one using its own
  GPU (or sharing one), and the results are summed. With `SERIAL` only the first rank computes on its GPU and the results
  are shared with the others.
- With `DOSCORE` the derivatives of the intensities stay on the GPU and only the forces are copied back. Without it the
  derivatives of every intensity with respect to every particle are copied back, which costs more for many q values.
- `GPU_BACKEND=OPENACC` is needed only if another backend for SAXS/SANS is available too: that of the module
  [gpu_cuda_hip](module_gpu_cuda_hip.md), `GPU_BACKEND=CUDA`, that works also on AMD GPUs and in single precision.

The form factors and the q values are uploaded only when they change; the positions are uploaded at every step.
Each GPU thread computes the rows of particle i for a chunk of 8 q values, looping over all the other particles, so
each pair is computed twice, but there are no atomic operations and the derivative of particle i is complete in its thread.
For each pair the distance is computed once per chunk and sin(qr) and cos(qr) are obtained by angle addition along the
q values. This loop is in `src/isdb/DebyeKernel.h` (`DebyeSums`) and has three versions, chosen at each step from the q values:

- evenly spaced q values (at least 4, equal to a uniform grid to machine precision) are the cheapest: e.g. 0.01, 0.02, 0.03, ...,
  but not a grid with values rounded to a few decimals, such as 0.0133, 0.0267, 0.04, ...;
- when they are not far from a uniform grid sin(qr) and cos(qr) are corrected with a Taylor expansion, as on the CPU;
- otherwise sin and cos are computed for every q value, which is the slowest.

On one A100, for 54648 atoms and 50 q values, a step takes 919, 1331 and 1563 ms.

The results are equally accurate, so with many particles it is convenient to give evenly spaced q values.

For small systems the loop over the other particles is also split in tiles, whose results are summed in a fixed order,
to have enough threads. The result does not depend on the scheduling, and the rows are summed on the GPU for each q value.
The chunk size and the number of threads below which tiles are used can be changed at compile time with
`-DPLUMED_SAXS_ACC_QCHUNK=...` (default 8) and `-DPLUMED_SAXS_ACC_TARGET_THREADS=...` (default 131072).

### Performance

Time per step of SAXS (ms) on a Leonardo Booster node (Xeon 8358 with 32 cores, 4 A100), 50 q values, double precision.
The CPU reference uses the 32 cores (OpenMP); "score" is with `DOSCORE`, "comp" without it (the intensities are used by
another action, e.g. a bias):

| system | particles | CPU 32 cores | 1 GPU score | 1 GPU comp | 4 GPUs score | 4 GPUs comp |
|---|---|---|---|---|---|---|
| protein, `ATOMISTIC` | 3439 | 179 | 6.2 | 7.6 | 2.3 | 9.2 |
| 16 copies, `ATOMISTIC` | 55024 | 38400 | 1360 | 1390 | 383 | 508 |
| 48 lysozymes, `MARTINI` | 14592 | 2810 | 98 | 105 | 33 | 68 |
| 48 copies, `ONEBEAD` | 9888 beads, 165072 atoms | 1190 | 52 | 75 | 20 | 56 |

The results agree with the CPU to 1e-12 (relative).

- One GPU is 20-40 times faster than the 32 cores, more for small numbers of q values.
- Several ranks, each with its own GPU, pay off with `DOSCORE` for large systems (more than about 10000 particles).
  Without `DOSCORE` every rank needs the derivatives of all the intensities with respect to all the particles, which
  are summed over the ranks: the gain is smaller, e.g. from 62 to 28 ms with 4 GPUs for 13464 atoms and 50 evenly spaced q values,
  and from 942 to 311 ms for 54648 atoms.
- `ONEBEAD` without `DOSCORE` also stores the derivatives with respect to all the atoms, which is done on the CPU.
