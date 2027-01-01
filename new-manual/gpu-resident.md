# PLUMED with GPU-resident MD codes

In a GPU-resident MD code (GROMACS with `-update gpu`, NAMD 3 with `GPUresident on`) the whole step runs on the GPU
and the CPU is mostly idle. PLUMED runs on the CPU, at the point of the step where the MD code needs the forces.
This page explains what that costs and how to write an input that costs little.

## How PLUMED's time adds to the step

At every step PLUMED gets the positions of the atoms it needs from the GPU, computes, and sends its forces back.
While the GPU computes the MD code's own forces, the CPU is free: PLUMED's work fits in that window without slowing
the step. Beyond it, every microsecond of PLUMED adds a microsecond to the step.

With GROMACS 2026.4 on an A100 and 6846 atoms (a step of 106 µs, about 1620 ns/day), the window is about **33 µs**:
an input whose PLUMED time per step (the total of the PLUMED timers divided by the number of steps) stays below it
costs nothing, and an input that takes 100 µs costs about 67 µs per step. The window is expected to grow with the
system, as the GPU work does.

- A PLUMED that is never active (e.g. only a [PRINT](PRINT.md) every 100000 steps) costs nothing measurable
  (+0.3 µs per step).
- Reading the positions and sending the forces costs a few nanoseconds per atom: on 6846 atoms, about 10 µs for
  the positions of all of them, and about 20 µs more when forces are applied to all of them.

So, on GPU-resident runs, the cost of PLUMED is its own CPU time per step. The usual ways to reduce it matter more
than on CPU runs: compute the collective variables only as often as needed (`STRIDE`), use neighbor lists, and
check the PLUMED timers ([DEBUG](DEBUG.md) `DETAILED_TIMERS` gives the time of each action).

GROMACS passes its number of OpenMP threads (`-ntomp`) to PLUMED, so `PLUMED_NUM_THREADS` is not needed
(see [OpenMP](actions.md#openmp)).

## Light collective variables on the CPU, heavy ones on the GPU

Light collective variables (distances, angles, a few hundred contacts) are faster on the CPU, even in a
GPU-resident run: moving their data to a GPU and back costs more than computing them.

The actions of the GPU modules ([gpu_cuda_hip](module_gpu_cuda_hip.md), [gpu_openacc](module_gpu_openacc.md),
[gpu_voronoi](module_gpu_voronoi.md)) pay when the work is much larger than a round trip to the GPU (about 0.1 ms),
and when there is CPU work to do in the meantime: PLUMED starts these actions before the CPU actions of the same step
and collects their results when it reaches them in the input, so that the two overlap. For this reason write the actions
that use the GPU after the expensive ones that use the CPU: if the GPU action comes first, PLUMED waits for it and only then starts
the CPU ones. The actions that move the atoms, as [WHOLEMOLECULES](WHOLEMOLECULES.md), go before both, since what follows them starts only when they have
been calculated. Actions on the GPU overlap with each other in any order, unless one of them uses what another one calculates: then it starts
when that one has been calculated.

On the funnel input (three [COORDINATION](COORDINATION.md) between one atom and 2207 atoms) the CPU version ran at
600 ns/day and the CUDA version at 460 ns/day: here the CPU is the better choice. Without the overlap the CUDA version
ran at 317 ns/day.

The balance changes with large groups. With GROMACS 2026.4 on an A100 with 8 CPU threads, and 96267 atoms (a box of water, 382 ns/day
without PLUMED), a [COORDINATION](COORDINATION.md) and a [LENNARD_JONES](LENNARD_JONES.md) between 1000 and 31089 oxygens (1 nm) and a
[DHENERGY](DHENERGY.md) between 1500 and 4500 atoms (1.2 nm), at every step, ran at

| | ns/day |
|---|---|
| CPU, with `NLISTCELLS` | 56 |
| `USEGPU GPU_BACKEND=CUDA` | 169 |
| `USEGPU GPU_BACKEND=CUDA PRECISION=FLOAT` | 176 |
| `USEGPU GPU_BACKEND=OPENACC` | 21 |

With CUDA the three actions overlap, and the loops over the atoms that remain on the CPU use the 8 threads (`PLUMED_NUM_THREADS`).
Both are needed: the double precision run was at 97 ns/day without either of them, and at 129 with the overlap only.
The page of the module [gpu_cuda_hip](module_gpu_cuda_hip.md) has the times of these actions for groups of different size.

## SAXS and SANS

[SAXS](SAXS.md) and [SANS](SANS.md) are among the actions that gain the most from the GPU, but if all the atoms are used at every step they still take longer
than the MD step. These are the ns/day of GROMACS 2026.4 on an A100 with 8 CPU threads, for a protein of 206 residues (3142 atoms, 70757 with the water)
and for four copies of it (12568 atoms, 283346 with the water), with 15 q values and a bias on the `DOSCORE` score:

| | 1 protein, every step | 1 protein, `STRIDE=10` | 4 proteins, every step | 4 proteins, `STRIDE=10` |
|---|---|---|---|---|
| without PLUMED | 502 | | 134 | |
| `ATOMISTIC`, CPU | 1.6 | 16 | - | - |
| `ATOMISTIC`, `GPU_BACKEND=OPENACC` | 115 | 370 | 11 | 63 |
| `ATOMISTIC`, `GPU_BACKEND=CUDA` | 122 | 381 | 12 | 66 |
| `ATOMISTIC`, `GPU_BACKEND=CUDA PRECISION=FLOAT` | 145 | 397 | 16 | 78 |
| `ONEBEAD`, CPU | 200 | - | 20 | - |
| `ONEBEAD`, `GPU_BACKEND=OPENACC` | 341 | - | 101 | - |
| `ONEBEAD`, `GPU_BACKEND=CUDA` | 390 | - | 114 | - |

- Use `ONEBEAD` if it is accurate enough for the q values of interest, or apply the bias every few steps (`STRIDE` of [BIASVALUE](BIASVALUE.md), and of
  [WHOLEMOLECULES](WHOLEMOLECULES.md) if it is used, but only if no other action needs the whole molecules at the steps in between,
  e.g. another collective variable with `NOPBC` or a [DUMPATOMS](DUMPATOMS.md)).
- With a few hundred beads single precision is not faster than double.
- With replicas (Metainference) and a GPU for each of them the speed of each replica is almost the same as that of a single simulation:
  137 ns/day in place of 145 with four replicas of one protein.
- When one simulation uses more GPUs, SAXS is split among the processes that have atoms. With four proteins and 4 GPUs, one of them for PME, in single
  precision: 38 ns/day at every step and 170 with `STRIDE=10` (321 without PLUMED). With `SERIAL`, that uses one GPU, 16 ns/day.
- The order of the actions matters. With one protein, SAXS in single precision and a [COORDINATION](COORDINATION.md) computed on the CPU (0.42 ms), both at every step,
  ran at 118 ns/day with SAXS after the COORDINATION, at 96 with SAXS before it, and at 94 without the overlap (`PLUMED_LAUNCH=no`).

## Groups that span the box: NOPBC or PHASES

By default [CENTER](CENTER.md) and [COM](COM.md) make their atoms whole before computing the center: each atom is put
at the periodic image nearest to the atom before it. This is right for a molecule. For a group that is not a molecule,
e.g. all the water oxygens, the result depends on the order of the atoms, and it is the most expensive case.

For such groups use `NOPBC` (when the center of the coordinates as passed by the MD code is what you want) or `PHASES`.
On the funnel input with a CENTER of the 2206 water oxygens, NOPBC gave 1251 instead of 1004 ns/day.

## Energy at every step

When an action needs the potential energy (e.g. [ENERGY](ENERGY.md), or [OPES_EXPANDED](OPES_EXPANDED.md) with
[ECV_MULTITHERMAL](ECV_MULTITHERMAL.md)), GROMACS computes the energy on that step, which is slower, and calls PLUMED
after its own force calculation, with the GPU idle. On the funnel input with the energy at every step the run went
from 600 to 321 ns/day. Ask for the energy only on the steps where it is used (the `STRIDE` of the action that uses it),
if the method allows it.

## NAMD 3 GPU-resident

The NAMD 3 patch (`plumed patch -p -e namd-3.0.3`) also works with `GPUresident on`. NAMD copies the positions of the
atoms requested by PLUMED to the CPU at every step and adds PLUMED's forces on the GPU, through the same interface used by
Colvars. The same advice applies: the cost of PLUMED is its CPU time per step.
