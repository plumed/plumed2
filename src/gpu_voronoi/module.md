This module contains the GPU backend of the reactive Voronoi actions [VORONOI_COORDINATION](VORONOI_COORDINATION.md),
[VORONOI_ROLE](VORONOI_ROLE.md), [VORONOI_DISTANCE](VORONOI_DISTANCE.md) and [VORONOI_POSITION](VORONOI_POSITION.md): the soft assignment of the ASSIGNED
atoms to the CENTERS and its analytic derivatives, in double precision, on NVIDIA GPUs (CUDA) or AMD GPUs (HIP). The same
CUDA sources are compiled with nvcc for NVIDIA GPUs and with hipcc for AMD GPUs. The actions are in the colvar module,
and select the backend with their BACKEND keyword:

```text
LOAD MODULE=gpu_voronoi
q: VORONOI_COORDINATION CENTERS=1,2 ASSIGNED=3,4 KAPPA=5 REFERENCE=1 POWER=2 BACKEND=CUDA
PRINT ARG=q FILE=COLVAR
```

Use `BACKEND=CPU` for an independent host implementation or `BACKEND=CUDA`
to require the GPU backend (including HIP builds). `BACKEND=AUTO` tries the
GPU and logs a CPU fallback when the requested calculation supports one.
It does not time the alternatives. Without `KSV` the default is CPU.

GPU assignment requires one MPI rank per PLUMED instance and axis-aligned
orthorhombic PBC or `NOPBC`. Softmax can fall back to the CPU with multiple
ranks or a triclinic box. Entmax15 always requires one rank and excludes
`NLIST`. Certified Entmax15, including `KSV`, requires the same box geometry
on the CPU as on the GPU. An AUTO fallback keeps the requested certificate
settings. Individual distance reductions can impose further restrictions.

### Periodic geometry and backend selection

| Definition | Tilted periodic cell | Explicit CUDA request |
|---|---|---|
| Dense linear Softmax, including ordinary PAIR | CPU, or AUTO with CPU fallback | Rejected |
| GROUP monitor or BIASABLE scalar | CPU, or AUTO with CPU fallback | Rejected |
| Certified Entmax15 (including KSV) | Unsupported on both backends | Rejected |

Host calculations on a tilted cell use the PLUMED minimum-image search.
Rounding the three fractional components independently is insufficient
for global assignments. Unlike a finite-range coordination function, the
weights of distant centers can still affect the normalization. Do not use
NOPBC to bypass a backend restriction. It changes the observable.
The choice of Voronoi backend is independent of the MD force provider.
The regression in `regtest/gpu_voronoi/rt-auto-triclinic` checks scalar
values, Cartesian and box derivatives, and the fallback diagnostic.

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
on the CPU. The kernels go over the CENTERS for each ASSIGNED atom, with a shifted softmax for the normalization. All the
sums are done in a fixed order (no atomic additions of floating-point numbers), so the results are the same at every run.
PLUMED can start the assignment as soon as its dependencies are ready. Set `PLUMED_LAUNCH=no` to start it when the action
is reached (see [the page on actions](actions.md)). Both schedules use the same derivative requests.

For dense Softmax, CUDA can reuse the double-precision weight, distance and displacement of each
pair across derivative evaluations. The occupancy kernel refreshes these data on every forward pass.
This optional workspace is limited to 4 MiB per context. Larger assignments, unavailable workspace,
HIP and NLIST use direct evaluation. This optimization does not change the assignment or the cutoff.

To monitor extra observables, use PRINT with the same assignment settings as the biased actions.
All four actions skip assignment backpropagation for values alone.
For example, a VORONOI_DISTANCE used only by PRINT still evaluates the requested
distance metric without a separate assignment gradient transfer.
A bias or a derivative consumer still requests the full derivatives, including through a CUSTOM expression.

With cached dense Softmax on CUDA, VORONOI_ROLE can send up to eight independent sensitivity rows
together, using at most 4 MiB of additional device memory per context. Only roles launched on the
same assignment and atom snapshot participate. Each row retains its own atom and box derivatives.
No keyword is required. Disabling launch or sharing, using an older plugin or running out of
workspace leaves the single-row calculation available.

For large PAIR, SPARSE_PAIR and CHORD_PAIR groups, one warp per selected center evaluates its pair contributions to the value, defect
sensitivities, coordinate derivatives and virial. Small groups use the host pair loop.

For a distance used only as an observable, each pair contributes once.
The device returns one FP64 value per selected first-group center instead
of a full row of fourteen doubles per selected center. The kernel keeps
the lane order and image convention of the derivative calculation.
Readout requires no stripe workspace. The selection still includes sites
with derivative support so that geometry checks agree in both modes.
Small host reductions skip sensitivity, force and strain accumulation.
A downstream bias, a gradient request or numerical differentiation retains
the full calculation. Older plugins can still supply complete rows.

For a single group requiring derivatives, CUDA can reuse the length and opposite gradient across
stripes of 384 rows. Each lane accumulates its partners in the same order
as the direct kernel, including minimum-image ties. This changes neither
the selected sites nor the distance definition. It trades FP64 arithmetic
for memory traffic and is enabled for an advertised FP32 to FP64 throughput
ratio of at least 32 and at least 2048 selected rows. The optional buffer
stores 416 four-double entries per row, rounded up to chunks of 1024 rows
and capped at 256 MiB per backend. Larger selections, unavailable workspace,
two-group sums, fast FP64 devices and HIP use direct rows. The row count
for SPARSE_PAIR refers to the current active selection, not the full system.

For CHORD_PAIR, extensions without chord support and regularizers outside the
safe squaring range also use the CPU chord sum. OPES, coordination reductions
and direct position terms run on the CPU. PLUMED receives the positions
and returns the forces through host memory, so each step pays for a round trip of the data: for small selections the CPU
backend can be faster. Choose the backend with matched numerical checks and timings of the actual workload, and see [PLUMED with GPU-resident MD codes](gpu-resident.md) for when a GPU action pays in a run with a GPU-resident MD code.

## Experimental KSV Entmax15 backend

With a separately installed backend, load `gpu_voronoi` before the first
GPU-backed action, as in the example above. This also applies to the KSV
preset. To run unchanged inputs from a built-in installation, the upstream
`PLUMED_AUTOLOAD=1` setting loads installed extensions at startup. CPU-only
inputs do not require the GPU module.

The same actions also accept `ASSIGNMENT=ENTMAX15 SCORE=LINEAR BACKEND=CUDA`.
This is an explicit experimental choice: neither the default assignment nor the
default backend changes. `CERTIFIED CERTIFICATE_SKIN=0.08 CERTIFICATE_RADIUS=3`
enables exact candidate coverage and temporal reuse (lengths in the action's units).
`CERTIFICATE_BLOCK_LENGTH=3` additionally enables two-level block certificates;
zero (the default without `KSV`) retains individual certificates.

The GPU evaluates the Entmax threshold and compact support, occupancies,
derivative-support flags, block/per-assigned-atom certificates, and contracted
coordinate/box derivatives in double precision. Pair reduction receives compact
active center groups; its existing size threshold decides between CPU and GPU.
An active center has a nonzero defect **or** a nonzero assignment derivative
support. Ignoring the second condition is not valid.
For each derivative request the backend uploads sensitivities only for centers
sharing at least one assigned atom with another center. The same support map
is reused across requests until the next assignment. A weight rounded to one
does not exclude another positive weight.

The host builds a new candidate list at the start of each epoch. The radius
R is a search hint. A center farther than R plus a rounding guard from the
entire query cell can be skipped during this search. A local list is accepted
only if r_min + 2/kappa + 4s + guard < R, where s is the skin. Otherwise all
centers are scanned. For R > 0 both paths retain centers up to that same
bound, ordered by center index. Full fallback can require quadratic storage.

The maximum displacements of centers and assigned atoms are monitored each
step. Their sum bounds the change in any distance. When one maximum exceeds
s, reuse requires the guarded sum to stay below 2s, so a distance gap can
shrink by at most 4s. Changing the periodic box also forces a rebuild.
Block membership stays fixed within each epoch. With CERTIFICATE_EVENTS
the host tracks block expiry and only uploads the active column indices.

Within an epoch, singleton reuse requires a positive distance-gap margin greater
than twice the sum of center and assigned displacement bounds, with a rounding
guard. A separate separation bound prevents reuse across invalid coincident
geometry. Failed blocks descend to per-column tests and exact current support
evaluation. Active columns always recompute current weights and derivatives.

Noncertified CUDA Entmax is a complete-reference path and rebuilds topology each
evaluation; it is intended for qualification, not performance.
The current GPU path supports one MPI rank and orthorhombic PBC or NOPBC.
Gaussian scores remain CPU-only. NLIST is not accepted with Entmax: use the
certified coverage mechanism instead of a hard-cutoff probability map.

Entmax changes the observable relative to Softmax and can have exact
zero-gradient regions. Backend agreement does not establish sampling quality.
In particular, a larger kappa can increase sparsity while removing bias-force
response. Benchmark the full MD workload and validate physical state coverage.

### Displacement-budget events (optional)

Add CERTIFICATE_EVENTS with CERTIFIED to use the same exact event scheduler
on CPU and CUDA. Each epoch assigns a displacement budget
min((gap_margin-guard)/4, (owner_separation-guard-epsilon)/2).
A fully certifiable spatial block shares its minimum budget; mixed blocks descend
to individual events. Events are sorted once. The maximum observed epoch
displacement is monotone, and expired columns stay in a compact active work list
until the next epoch. GPU expensive assignment work is launched only for that list.
Frozen columns retain exact integer occupancies and zero assignment derivatives.

This is a queue in observed-displacement space, not a prediction of future MD
time. O(N) coordinate validity and displacement monitoring, occupancy gathering,
and output transfer remain. It does not imply that the whole MD step touches
only a reaction region. The option is experimental and enabled by the `KSV` preset;
compare against the independent full-reference and per-column paths.

### Exact broad-phase reuse

Assigned atoms in the same spatial cell reuse its sorted neighboring-cell query
within an epoch. After the epoch coverage bound passes, candidates outside the
radius sphere are removed as well: their distance is at least R at the epoch,
so the existing 4*skin bound proves zero support throughout that epoch.
This changes neither the normalization nor the candidate-fallback condition.
The CPU path similarly reuses cell queries within one coordinate evaluation;
its current-coordinate proof is applied before removing radial noncandidates.

### Opt-in KSV preset and device monitoring

`KSV` on `VORONOI_COORDINATION`, `VORONOI_ROLE`, `VORONOI_DISTANCE`, and
`VORONOI_POSITION` actions selects linear Entmax15, kappa 3 inverse Angstrom,
exact spatial certificates, block grouping, monotone expiry events, and CUDA
displacement monitoring when a CUDA backend is selected.
`VORONOI_DISTANCE` selects `SPARSE_PAIR` unless a reduction is supplied.
Supply `CENTERS`, `ASSIGNED`, `REFERENCE` and the action-specific groups.
For `VORONOI_COORDINATION`, `POWER=1` and unit coefficients are the defaults.
Choose the observable and the bias parameters for the reaction of interest.
Without `KSV`, existing Softmax/CPU/pair defaults are unchanged.

Choose the assignment on the Voronoi actions first. Compatible actions share
occupancies. Each action uses its own `REFERENCE` for defects. Choose a reduction on
`VORONOI_DISTANCE` to specify which function of those defects to measure.

| Distance reduction | Assignment | Geometry and purpose |
| --- | --- | --- |
| `PAIR` | Softmax or Entmax15 | Full signed sum of distances within one group or between two disjoint groups. |
| `SPARSE_PAIR` | Entmax15 | Same pair observable and derivatives, evaluated over force-active sites. |
| `CHORD_PAIR` | Softmax or Entmax15 | Grouped smooth periodic chord metric. Requires PBC. CUDA supports axis-aligned orthorhombic boxes. |
| `FOURIER` | Softmax or Entmax15 | First axial charge harmonics of a complete neutral periodic pool. Multiple ion pairs can cancel. |
| `DIPOLE` | Softmax or Entmax15 | Regularized dipole magnitude of a complete neutral pool. With NOPBC use consistent images. The orthorhombic circular-reference form can jump at an image change. |

A two-coordinate bias can take a solute protonation signal from
`VORONOI_COORDINATION` and a separation signal from `VORONOI_DISTANCE`.
To use a common proton assignment, give both the same assignment settings
and center/assigned atom lists.
For global linear KSV the distance reduction defaults to `SPARSE_PAIR`.
A switch from full to exact sparse evaluation at fixed Entmax settings preserves
the observable. A change of assignment or distance metric requires separate
bias calibration and a bias history for the new coordinates.

For example, two groups of periodic sites can share a KSV assignment with
a coordination action. In this small example use a box with orthogonal axes
and set BACKEND=CUDA on both actions to request GPU assignment explicitly.
AUTO also works without the optional GPU module.

```plumed
UNITS LENGTH=A
p: VORONOI_COORDINATION CENTERS=1-4 ASSIGNED=5-12 REFERENCE=2 KSV KAPPA=3 SELECT=1,2 BACKEND=AUTO
d: VORONOI_DISTANCE CENTERS=1-4 ASSIGNED=5-12 REFERENCE=2 KSV KAPPA=3 GROUP1=1,2 GROUP2=3,4 REDUCTION=CHORD_PAIR CHORD_EPS=0.01 BACKEND=AUTO
PRINT ARG=p,d FILE=COLVAR
```

Check the signed group sum on representative configurations before biasing.
The chord has zero axial slope at half a box. It does not confine a defect
or measure its unwrapped travel distance.

For larger systems, tune the execution controls (`BACKEND`, certificate radius
and skin) against the complete MD step at fixed assignment and reduction.
The radius controls candidate search with exact fallback. Changing `KAPPA`
or switching Softmax to Entmax15 changes the assignment and its derivatives.
CHORD_PAIR, FOURIER and DIPOLE each change the measured quantity; their cost
and sampling value need separate comparisons.

The provisional backend heuristic selects CPU below 4096 centers and AUTO
otherwise. AUTO checks capability, not measured speed. An explicit BACKEND
always wins. CPU uses skin 0.2 Angstrom and radius 2.5 Angstrom. CUDA/AUTO uses
0.35 and 3.5 Angstrom below 4096 centers; at 4096 or more centers it uses
1.0 and 6.0 Angstrom to amortize host epoch rebuilds. Block length is 3 Angstrom. These physical
values are converted to input length units; natural units require explicit
options instead of the preset. Explicit numerical parameters override the
preset and retain their usual units. Incompatible assignment/score fails.
These are water-calibrated candidate settings, not universal optimal defaults.

`CERTIFICATE_DEVICE` optionally moves displacement and coordinate-scale checks
to CUDA. All atoms are checked each evaluation; only block summaries return to
the host. The host still selects epoch rebuilds and advances the monotone event
queue, and builds topology on expiry. CPU ignores this device implementation
choice and retains the same exact native certificates. This option does not
change the CV or remove the host interface; its performance must be measured.

### Tutorial: biasing proton transfer between two waters

This five-frame driver example requires the OPES module. Oxygen atoms 1 and
4 each have a reference occupancy of two. Hydrogen 3 moves between them;
every hydrogen competes for both centers. Bias two scalar coordinates:
`activity` sums the squared defects, while `separation` sums the signed
pair contributions. In this example the oxygen separation is 4 angstroms.
When the hydrogen is shared equally, the defects are -0.5 and +0.5, giving
activity 0.5 and separation 1 angstrom. After transfer they are -1 and +1,
giving activity 2 and separation 4 angstroms.

```plumed
UNITS LENGTH=A
activity: VORONOI_COORDINATION CENTERS=1,4 ASSIGNED=2,3,5,6 REFERENCE=2 POWER=2 KSV
separation: VORONOI_DISTANCE CENTERS=1,4 ASSIGNED=2,3,5,6 REFERENCE=2 GROUP1=1,4 KSV
bias: OPES_METAD ARG=activity,separation TEMP=300 PACE=2 SIGMA=0.3,0.5 BARRIER=10
PRINT ARG=activity,separation,bias.nker FILE=COLVAR FMT=%12.6f STRIDE=1
```

Run the supplied input and XYZ trajectory from the source checkout:

```sh
cd regtest/opes/rt-voronoi-water
plumed driver --plumed plumed.dat --ixyz transfer.xyz --length-units A --box 20,20,20 --timestep 0.001
```

Read the first two CV columns of `COLVAR` on the outward and return legs.
The center distances and bias settings are chosen for this short replay.
Calibrate widths, deposition interval and barrier for the intended dynamics.

To verify exact sparse evaluation, use the same frames and add
`REDUCTION=PAIR` to the KSV distance action. To compare assignments, replace
`KSV` on **both** actions by `ASSIGNMENT=SOFTMAX SCORE=LINEAR KAPPA=3`;
use the full `PAIR` reduction and start a fresh bias. The five frames test the coordinate definitions and
bias wiring; free-energy estimates require sampled trajectories.

For a solute in water,
select the solute centers with `SELECT` and `POWER=1` to measure their net
defect. Use disjoint `GROUP1` and `GROUP2` for the solute-water distance term
and a separate within-solute pair sum if the intended coordinate includes it.
Keep the full competing center and transferable hydrogen pools on each action.

## Measured KSV execution selection

The center-count rule in the bare KSV preset is a fallback heuristic, not a
measurement of the current machine. BACKEND=AUTO discovers support; it does not
mean the fastest backend. For performance-sensitive runs, measure the complete
MD engine, including PLUMED, CV derivatives and bias application, before choosing
explicit execution options. A static-coordinate kernel benchmark omits epoch
rebuilds and engine data transfers.

The source-tree helper scripts/ksv_calibrate.py selects from a qualified,
paired measurement table and writes a separate plumed.dat, environment.sh and
selection.json. It does not launch MD or modify the original input. For example:

    python scripts/ksv_calibrate.py --measurements trials.json --plumed original.dat --output calibrated

Use schema 1 with an identity object containing chemical_signature,
hardware_signature, runtime_signature, input_sha256 (SHA-256 of original.dat),
and protocol. Each candidate repeats this identity and contains name, options,
environment, validation, and trials. Set baseline to the candidate retained when
differences are inconclusive. The only options accepted are BACKEND (CPU/CUDA),
CERTIFICATE_SKIN, CERTIFICATE_RADIUS, and CERTIFICATE_BLOCK_LENGTH. Environment
may set PLUMED_NUM_THREADS and OMP_WAIT_POLICY. Certificate lengths use the
measured input's units.

Each trials entry has a shared pair identifier and positive ms_per_step from
the complete engine. At least three matched pairs are required. Validation has
status=PASS, max_abs_cv_error and max_abs_derivative_virial_error against the
same complete CV definition; the selector rejects candidates above 1e-8 and
1e-7 respectively. Record the actual reference, frame selection, derivative
units and checks outside this small table as part of the measurement evidence.
These absolute limits are engineering gates, not scientific error estimates.
Only a gain in every pair and at least 5% median improvement changes the
baseline. This is a conservative finite screen, not a statistical proof of an
optimum. Write each Voronoi action on one line and use KSV on all of them.
The helper applies the same execution settings to every action, including
`VORONOI_ROLE`, and leaves the contact switches and anchors unchanged.

To measure overhead, optionally add an `engine_control` object with the same
`identity` and paired `trials`. Run the MD engine without PLUMED using the
same device, model, starting state, integration and output schedule in each
pair. The identity describes the experiment, including the original biased
input hash. The control is never a selectable candidate. For each qualified
configuration, `selection.json` reports the median of the paired step-time
ratios and the median extra milliseconds per step relative to the control.
These include changes in the MD engine and do not isolate transfer time.

Changing `PLUMED_NUM_THREADS` can change the order of reductions in the bias.
For a single-rank comparison with [OPES_METAD](OPES_METAD.md), put `SERIAL`
on the OPES action in both inputs to keep its loop order fixed while varying
the threads available to the CV. Check the per-step bias, deposited kernels
and forces as well as the coordinates. Repeat the timing with a representative
kernel history before choosing this setting for a long run.

Keep kappa, score, assignment, groups, distance reduction, OPES settings, model,
initial state, and timestep fixed throughout execution calibration. Increasing
kappa changes the chemical CV and can create zero-gradient plateaus; it must
not be used as an automatic speed adjustment during sampling. A new hardware,
model, shape/density, or chemistry regime warrants a new calibration. The
selected configuration is frozen before production and is reproducible from
the recorded identities. No in-trajectory controller or hidden bias adaptation
is introduced.

CUDA Entmax logs include inclusive host wall-time counters for forward,
monitoring, epoch construction, event scheduling, distance rows and backward
derivatives. Epoch, monitor and event times are parts of forward, and CUDA/API
wait times can overlap nested timers; do not add them as independent costs.
The `finish_seconds` counter measures the host call that waits for a queued
forward pass, copies occupancy and checks the device status. It can include
work that was launched earlier. Shared actions can print statistics for the
same backend. Count that backend once. The counters add no CUDA synchronization.


## Transforming a signed pair-distance observable

Do not assume that a charge-weighted pair reduction under periodic
minimum-image distances is nonnegative. A shifted logarithm such as
log((sd+a)/b) is undefined when sd is at or below -a. This can produce
non-finite bias inputs even while atomic coordinates are still finite.
Choose a smooth transform defined across the observable's actual range,
and validate its forces, rather than clipping negative values.

For example, with sd expressed in Angstrom:

    st: CUSTOM ARG=sd FUNC=asinh(x/0.10) PERIODIC=NO

Its derivative is 1/sqrt(0.10^2+sd^2). The scale is a physical sampling
choice, not an execution-tuning parameter. Changing the transform changes
the biased coordinate; start an appropriate new bias rather than reading
a state file built for a different transform. The rt-signed-asinh regression
checks values, bias energy and analytical forces on both sides of zero,
including negative values outside the domain of the shifted logarithm.

The Entmax CUDA backend prepares certified topology on the host. Independent
assigned columns can use the number of threads configured for PLUMED during
an epoch rebuild. Sorted neighborhoods and column ordering remain unchanged,
including for complete-support fallback. The first invalid column is reported
in input order. Thread settings apply to other PLUMED work as well; benchmark
whole MD steps within the CPUs allocated to the process before increasing them.

## Group competition and scalar derivatives

[VORONOI_GROUP](VORONOI_GROUP.md) has a separate backend for
disjoint groups and full linear scores. Its default outputs are for analysis.
It accepts orders 1 to 4, up to 1024 centers and up to 256 groups on the
device. For periodic distances use an axis-aligned orthorhombic box.
The monitor workspace contains one scalar per query and group, with no
center-by-query gradient array. The backend reuses its buffers across frames.
AUTO uses CPU for larger pools, unsupported orders or unsupported cells.
Use the matching kernel and plugin from the same build. The private
group-row layout includes results for multiple orders. For a triclinic
cell use AUTO or CPU to retain the full minimum-image search.
If positive scaling cannot resolve the partition, the whole frame is retried
on CPU even with explicit CUDA. The log identifies this retry.
For very small subset mismatch probabilities, individual queries use
the positive CPU recurrence after device readback to avoid cancellation.

Monitor actions through order four can reuse a single calculation when their
ordered group and query pools, score parameter, references, contact
settings, direction weights, LOCAL mode, periodicity and backend match.
They may request different orders and powers. The highest order also
provides the lower coefficients. Each action applies its own power before
any sum. Reuse is confined to the current geometry evaluation. No extra
input keyword is needed. Larger orders retain the general CPU path.

```text
LOAD MODULE=gpu_voronoi
v: VORONOI_GROUP CENTERS=1-6 ASSIGNED=7,8 GROUPS=1,1,2,2,3,3 KAPPA=50 REFERENCE=1,0,1 ORDER=2 BACKEND=CUDA
PRINT ARG=v.defect,v.sharing,v.between FILE=COLVAR
```

With LOCAL the group monitor retains the scalar defect and returns one
entry per assigned atom for the other observables. The environment uses
the same complete group pool and excludes the current atom from the
occupancies. CUDA reuses the device mass buffer and uploads reference
counts once. Only the per-atom results and group totals are returned.
The CPU path stores one probability per assigned atom and group in this
mode. LOCAL does not enable derivatives.

### Applying a bias to group competition

Use `BIASABLE` to request a single differentiable scalar. Its value is the
sum of the `between` contributions after applying `POWER` separately to
each query. A separate monitor can print the individual contributions.
Use the following input with the two frames in
`regtest/basic/rt-reactive-voronoi-recipes/trajectory.xyz` and
`plumed driver --ixyz trajectory.xyz --length-units A`.

```plumed
UNITS LENGTH=A
d: VORONOI_GROUP CENTERS=1-5 ASSIGNED=6,7 GROUPS=1,1,2,3,3 KAPPA=2 REFERENCE=0 ORDER=4 POWER=2 BIASABLE
r: RESTRAINT ARG=d AT=0 KAPPA=2
PRINT ARG=d,r.bias FILE=COLVAR
```

The scalar is dimensionless. Swapping the two queries leaves it invariant.
Use only the desired query to follow one tagged site. `REFERENCE` is
validated but has no effect on this scalar. Omit `LOCAL`, `CONTACT` and
`DIRECTION` in the differentiable action. Ordinary monitor outputs still
reject force consumers. Do not bias an angular or contact monitor indirectly.

The CPU supports all valid orders. For small orders, both backends
differentiate the group polynomial using products outside each group
and a reverse sweep within each group. The CUDA path stores one score
derivative per center and query, with four additional prefix coefficients
per pair when groups contain multiple sites. It returns the scalar,
Cartesian derivatives and nine box derivatives in one transfer.
A very small mismatch or unsafe normalization retries the differentiable
frame on CPU using a stable positive recurrence for sensitive queries.
The scalar path evaluates each requested order independently.

At periodic image switches the radial derivative can jump. Test the weight
and force at these surfaces for your geometry. Avoid biasing through a
switch with appreciable force. With NOPBC use consistent coordinate images.
An instantaneous competition is not a record of past or future exchange.

### Keeping the identity of each assigned atom

Consider five centers in three groups and two assigned atoms, 6 and 7.
With `ORDER=4`, `between` compares the group counts of two independently
drawn sets of four distinct centers. Subtract the single-center result
`sharing` for each atom before summing the differences. Keep the complete
`ASSIGNED` list for `environment`. These group outputs are for analysis only.

To measure how much one assigned atom weights distinct centers near
anchors 8 and 9, use [VORONOI_ROLE](VORONOI_ROLE.md) with zero references.
For atom 6, let $p_i$ be its assignment probability and $a_i,b_i$ the two
switch values at center $i$. The two-anchor term subtracts the contribution
from choosing the same center twice, even if both roles overlap there.

```plumed
UNITS LENGTH=A
g: VORONOI_GROUP CENTERS=1-5 ASSIGNED=6,7 GROUPS=1,1,2,3,3 KAPPA=2 REFERENCE=1,0,0 ORDER=4 LOCAL
delta: CUSTOM ARG=g.between,g.sharing FUNC=x-y PERIODIC=NO
change: SUM ARG=delta PERIODIC=NO
a6: VORONOI_ROLE CENTERS=1-5 ASSIGNED=6 KAPPA=2 REFERENCE=0 ANCHORS=8 SWITCH={RATIONAL R_0=2}
b6: VORONOI_ROLE CENTERS=1-5 ASSIGNED=6 KAPPA=2 REFERENCE=0 ANCHORS=9 SWITCH={RATIONAL R_0=2}
ab6: VORONOI_ROLE CENTERS=1-5 ASSIGNED=6 KAPPA=2 REFERENCE=0 ANCHORS=8,9 POWER=2 SWITCH={RATIONAL R_0=2}
x6: CUSTOM ARG=a6,b6,ab6 FUNC=x*y-z PERIODIC=NO
PRINT ARG=g.between,g.environment,change,x6 FILE=COLVAR
```

Thus `x6` is $\sum_{i\ne j}p_i p_j a_i b_j$ for two independent draws.
It can lose precision when nearly all weight is on one center.
Repeat the role calculation for atom 7 and add the results. Using
`ASSIGNED=6,7` in all three roles instead includes terms pairing different
assigned atoms. Compare `separate` and `pooled` in the supplied CPU example:

```sh
cd regtest/basic/rt-reactive-voronoi-recipes
plumed driver --plumed plumed.dat --ixyz trajectory.xyz --length-units A
```
