\page DeveloperPitfalls Pitfalls and checks for developers

This page collects problems that were found while revising the code for PLUMED 2.11, and the checks that found them.
Read it before changing an action or a tool that other actions use.

\section DeveloperPitfallsRegtests Regression tests

- **A test for a fix must fail without the fix.** Check it by reverting the change of the source file only
  (e.g. `git stash push src/module/File.cpp`), rebuilding and running the test, then restoring the fix.
- **Wrong inputs** are tested in `plumed_regtest_after` of the `config` file: each bad input is written to a file, run with the driver,
  and the exit code and the first `ERROR in input` line are appended to a file `errors`, which is compared with `errors.reference`
  (see e.g. `regtest/multicolvar/rt-multicolvar-errors` or `regtest/basic/rt-molinfo-errors`).
  Check the text of the message, not whether it comes from `error()` or from an assertion.
  Set `export PLUMED_STACK_TRACE=no` in such a `config`: the CI runs with the stack trace on, and for an error raised
  outside an action the stack dump is printed where the test expects the message.
- **Do not print full precision** in the reference files (use `FMT=%8.4f` or similar): the last digits change with the compiler,
  the optimization flags and the number of threads. Results that depend on `std::shuffle`, on the distributions of `<random>`
  or on cancellations that change with fused multiply-add are not portable either.
- **Forces.** Check new or changed forces with `driver --debug-forces`, and on inputs that are not trivial: sparse matrices,
  matrices that are not square, rows with no elements, two OpenMP threads, `AVOID_THREAD_GATHER`.
  For models computed in single precision (e.g. pytorch), compare with an equivalent input in double precision instead.
- **Actions that collect data** (`COLLECT`, `COLLECT_FRAMES`, `ACCUMULATE` and the actions built on them) must also be run
  on a real trajectory through to the end (the jobs at the end of the calculation run there) and with an output at step 0.
- **Memory errors.** `make valgrind` inside a regtest directory runs that test under valgrind (the summary is in `tmp/err`).
  Tests with `mpiprocs>1` are skipped without an MPI build.
- **Coverage.** The coverage report of master is in https://github.com/plumed/coverage-master
  (`git clone --depth 1`, an lcov html tree): use it to find the lines and the error branches that no test runs.
- **More ranks.** Running the serial tests again with `mpiprocs=2` against their own references finds bugs that
  appear only with MPI (it found one in PINES). Differences only in the names of per-rank files (`forces.0`) are expected.
- **Unit tests that compile against the headers** (`type=make`, e.g. `regtest/basic/rt65-rmsd2` and `regtest/tools/rt-make-grid`)
  use functions of the tools that no action calls. Run them when changing the interface of a tool.

\section DeveloperPitfallsDriver The driver

- `plumed driver --noatoms` without a trajectory runs forever: give a small trajectory with `--ixyz`.
  Inside a regtest use `--noatoms` only with an input that reads its data with READ.
- A `--trajectory-stride` larger than the number of frames is an error.
- Test a new trajectory reader with valid and corrupted files under valgrind before trusting its regtest
  (see regtest/basic/rt-trajectory-malformed).

\section DeveloperPitfallsInput Input errors and messages

- A wrong input must stop with `error()`, naming the action and the keyword, and never at a `plumed_assert`
  or with an exception from the standard library (e.g. `map::at`): the user cannot tell what to change.
- Existing messages are part of the interface (regtests, tutorials and scripts look for them): do not reword them without a reason.
- When a keyword is renamed, register the old name with `Keywords::addDeprecatedKeyword`. When a keyword is removed,
  keep it as a hidden keyword that stops with a message giving the replacement (see `CUTOFF` in RDF).
- After changing an example in the manual, check every keyword it uses with `plumed manual --action NAME`.
- `Action::keywords` refers to the keywords of the options the action was created with: use it only in the constructor
  (e.g. not in `checkRead()` or later), where those options may not exist any more. The same holds for the functions
  that use it, e.g. `getkBT()`, which stops with an assertion when it is called after the constructor: store its result.
- `.ci/audit-keywords.py` adds each registered keyword to an example of the manual that uses the action, and reports
  the keywords that are refused as not understood, and the crashes; `--static-only` lists the keywords read with `parse`
  that no action of the file registers. `.ci/audit-inputs.py` changes the values of the keywords of the examples.

\section DeveloperPitfallsCompat Back compatibility

- An input that ran with the previous release must still run, or stop with a message that says what to write instead.
  The inputs of PLUMED-NEST and of the PLUMED tutorials are a good test: the build of the NEST site stores the output of
  every input for the last release and for master.
- Code that users compile with LOAD uses the headers of `src/tools` and `src/core`. When a function is removed or changed,
  add a line to the list of changes on the manual page of LOAD.

\section DeveloperPitfallsMisc Other limits

- Random numbers come from `tools/Random`, so that runs are reproducible on every platform: do not use the
  distributions of `<random>` or `std::shuffle` in results that a test compares, as they differ between standard libraries.
- Third-party code copied into `src/` (lepton, asmjit, xdrfile, gemmi, blas, lapack) lives inside the `PLMD`
  namespace, so that it cannot clash with the copy linked by an MD code. Large libraries (HDF5, libtorch...)
  stay optional external dependencies found by configure, and are not copied into `src/`.
- GPU code: reductions give bitwise reproducible results (no floating-point `atomicAdd`), and GPU results are
  compared with the CPU ones within a tolerance, not bit for bit. An action takes the same keywords, has the same
  defaults and gives the same results on the CPU and on the GPU, and the GPU modules follow the same defaults.
  The headers of `src/gpu_cuda_hip` that other modules include stay header-only.
- The functions that an action runs for each task (`performTask`, `getForceIndices` and what they call) must also compile for a GPU.
  They are marked with `PLUMED_HOST_DEVICE` (`tools/HostDevice.h`) and defined in headers; they use plain data, without exceptions,
  virtual functions, containers or `std::complex`. `.ci/device-code.cu` lists the actions that the CI compiles with nvcc and hipcc:
  add the new ones there, and check them with `.ci/check-device-code nvcc` or `.ci/check-device-code hipcc` (no GPU is needed).
- No OpenMP regions in the `.cu` files (`OpenMP::parallelFor` included): `hipcc` is clang, whose regions call the LLVM runtime
  (`__kmpc_fork_call`), while a kernel compiled by GCC is linked to `libgomp`: it cannot be loaded. Write these loops in a `.cpp` file
  of the module, compiled as the kernel (e.g. `gpu_cuda_hip/HostCopies.cpp`).
- Do not add workarounds to the core for compilers that there is no reason to use for it (e.g. nvc++, which is
  needed only by `gpu_openacc`).
- The patches for the MD codes (`patches/`) target the most recent bugfix release of each series;
  critical fixes of a patch are applied to the maintained release branches too.

- Restarting with RESTART is exact only for the actions that store their whole state in their output files.
  CHECKPOINT gives an exact restart.
- The random number generator (`tools/Random.h`) has a period of about 2^31: the noise of `simplemd` or `pesmd`
  repeats after about 5.6e5 steps with 1000 atoms.


\section DeveloperPitfallsThreads Sums over threads and processes

- **Reproducible sums.** With an atomic, a lock, a critical section or a `reduction` clause, a floating-point sum
  follows the order in which the threads finish, so the last digits change from run to run with 3 threads or more.
  `ChunkedSum`/`chunkedSum` (`tools/OpenMP.h`) give a total that does not depend on the number of threads either;
  `addThreadBuffers` adds per-thread buffers in thread order, which is reproducible for a given number of threads.
  `ParallelTaskManager` and `ActionWithValue::checkForForces` add their per-thread force buffers in thread order too.
- **Chunk sizes** come from the measured serial cost per element, so that each thread gets about 10 µs of work
  (e.g. 8192 elements for a sum of 1-2 ns per element, 10 for 2 µs per element). Measure with one thread around the sum.
- **Exceptions that remain.** The actions that choose one thread or all of them by timing (`TimedLoop`: the task manager,
  `RMSD_VECTOR`) can choose differently in two runs near the threshold, and their forces then differ in the last digits.
- **Compilers.** With one chunk a `ChunkedSum` is the serial sum, unless the compiler reassociates floating-point sums
  or fuses multiply-adds (see the next section): bitwise tests compare the same code
  across thread counts, not against a hand-written sum.
- **Ties** between the results of threads or ranks are broken by the smallest index, as in the serial loop
  (see `regtest/opes/rt-opes-merge-tie`, 2 processes and 3 threads).

\section DeveloperPitfallsCompilers Compilers and floating point

- **Fused multiply-add (FMA).** `a+b*c` is computed with one rounding instead of two. gcc and clang do it by default wherever
  the target has the instruction: always on arm64 (Apple silicon, the macOS job of the CI), on x86 only with
  `-march=native` or similar. The point `min+i*dx` of a grid from -4 to 4 with 300 bins becomes 4.000000000000001, which is
  outside the grid. This and printed ties (below) broke 22 tests on arm64. `GridLattice::getPoint` switches the contraction off, for gcc and for
  clang: take the points of a grid from there.
- **Boundaries.** A number that is zero in exact arithmetic can be -1e-17: check it before `pow`, `sqrt` or `log`
  (`TD_GENERALIZED_EXTREME_VALUE` gave nan). Converting a negative double to unsigned is undefined: it gives a huge number
  on x86 and 0 on arm64. Check the double before converting it.
- **icpx** uses `-fp-model=fast` by default: it reassociates sums, folds expressions such as `(x+big)-big` to `x`, and flushes
  denormals to zero (an integer read as a double by mistake becomes 0). `std::isnan` and `std::isfinite` still work.
- **`-ffast-math`** removes the checks with `std::isnan` and `std::isfinite`, and several actions mark with NaN a keyword
  that was not given (e.g. `CUTOFF` in `DHENERGY`): do not use it, and do not rely on it for a speed-up.
- **Tests.** Do not print numbers that are exact decimal ties at the printed precision (0.6506875 with 6 decimals): one unit
  in the last place changes the digit. Move the points of the grid, print fewer digits, or set
  `plumed_tolerance=("file:1e-8")`. When comparing two code paths, compare the integers exactly and the rest within a tolerance.
- **A failure with one compiler only** is usually our bug: forces that were exactly half of the reference, only with icpx,
  came from a write outside a buffer. Run the test under valgrind, on any build, before blaming the compiler. A real
  miscompilation (icpx at `-O3`, in `MetainferenceCore.h`) needs a reproducer without PLUMED code and a comment at the
  workaround.
- To reproduce the FMA differences on x86, build with `CXXFLAGS="-O3 -march=haswell"`; to remove them on arm64,
  with `-ffp-contract=off`.

\section DeveloperPitfallsScratch Scratch buffers and library unloading

Reusable calculation buffers must have an explicit owner, such as an action,
a worker workspace, or the caller. Pass that workspace to the calculation.
Concurrent evaluations must use independent workspaces. Bounded small buffers
can live on the task's stack. Preserve buffer reuse in hot paths; removing TLS
must not introduce repeated heap allocation.

Do not introduce native `thread_local`, `__thread`, or equivalent storage into
PLUMED libraries. On macOS it prevents `dlclose` from unmapping the image, even
for trivial variables. Nontrivial TLS destructors can also delay unloading on
ELF systems. A pthread-key callback into PLUMED is unsafe if the host thread
outlives the library.

For a genuinely thread-scoped context, `ThreadContext` borrows a pointer to an
explicitly owned object and restores/removes it at scope exit. It does not own
calculation scratch or register thread-exit callbacks. Library unloading still
requires all PLUMED calls and clients to have finished. Optional third-party
runtimes may impose additional, separately documented retention requirements.


\section DeveloperPitfallsPerformance Performance measurements

- `plumed benchmark` generates its atoms, by default much sparser than a liquid. Set the density with
  `--atom-distribution 'sc|scale s|wiggle r'`: the simple cubic lattice has 1 atom/nm^3 and `scale s` gives 1/s^3
  atoms/nm^3 (`s=0.22` gives about 94, close to water), while a small `wiggle` (e.g. 0.002 nm) keeps each atom near
  its site. Use `--precision float` for a mixed-precision MD code (see the manual page of benchmark).
- Each generated frame is independent of the previous one, so neighbor lists and Verlet skins do not behave as in MD:
  replay a real trajectory for them (`--ixtc md.xtc`). The caches stay hot between steps and no energy is passed to
  PLUMED: confirm a change that depends on these with `plumed driver` on a real trajectory, or in the MD code.
- Examples where the time was not where expected: the setup of DISTANCES with many atoms was an O(n^2) copy of the
  input lines; offloading single matrix actions to the GPU could not beat the CPU, because the work around each kernel
  cost more than the whole CPU step; the place to save in a GPU run of SAXS was outside the part being optimized.
- Changes with no measurable gain were dropped (e.g. a vectorizable rounding in `Pbc::apply`), and a threshold was
  kept when the measurements showed no better one (indexed versus whole copies of the atoms).
- Last-digit changes of the results go in their own commit, with the reason in the PR.

\section DeveloperPitfallsCI Continuous integration

- Reproduce a failure with the toolchain of the CI job (compiler, flags, versions of ruff and cppcheck from
  `.ci/requirements-codecheck.txt` and the workflow files) before claiming that it is fixed.
- The job page of GitHub Actions shows only the end of a long step. The whole log of a job is at
  `https://github.com/plumed/plumed2/commit/<sha>/checks/<job id>/logs`.
- A workflow step runs with `bash -e`, but a command written as `! cmd` never stops it: check the result explicitly.
- CodeQL runs on `master` and on the PRs whose branch starts from `master` (there the job summary lists all the results on
  the changed lines), not on the PRs to a `v2.x` branch: see the next section.
- A push to the base branch of a PR does not run the CI of the PR again: push the branch of the PR.

\section DeveloperPitfallsCodeQL CodeQL alerts

The C++ code is built with `./configure --enable-modules=all --disable-asmjit` (the GPU modules are not analyzed), Python and
JavaScript are read without a build; the queries are `security-and-quality`. For a fix on a `v2.x` branch, look at the results of
the PR that merges it into `master`, or run the CodeQL CLI with `.github/codeql/codeql-config.yml` before
(with `CCACHE_DISABLE=1`, or ccache hides the compiler from the analysis).

Alerts that come back often, and what we do:

- **Size computed in 32 bits** (`integer-multiplication-cast-to-long`: `v.resize(n*n)` with `unsigned n`): declare `n` as
  `std::size_t`, or convert the first factor, `std::size_t(n)*n`.
- **Path injection, world-writable file**: opening the files named in the input is what PLUMED does. Open them with `fopenUTF8`
  (`tools/FileTools.h`, with `unique_FILE` to close them), not with `std::ifstream`: its `fopen` is the only one that
  `filter-sarif.py` accepts for path injection, and the names work on Windows. Do not set the permissions of the output files:
  they follow the umask.
- **Pointer used without a check** (`inconsistent-null-check`, often after a `dynamic_cast` or `getInputActionWithGrid`): `error()` if
  a wrong input can make it null, `plumed_assert` if it cannot be.
- **Equality of floating-point numbers**: if it breaks a tie, let the first element win; if it looks for a removed maximum, use
  `!(old<max)`. A comparison that is exact on purpose (a copied value) stays, with a comment. Do not add a tolerance only for CodeQL.
- **`x>=0` on an unsigned number** is always true: here CodeQL found a real out-of-bounds read. Test before subtracting.
- **Unused variable**: a structured binding can be reported even if all its fields are used: read the fields directly. In a
  template, call e.g. `getPbc()` where it is used, not before a branch that may ignore it. A function used only in `plumed_dbg_assert` is unused in a release build: write the check inside it.
- **Poorly documented large function**: split the constructor into named functions (as in `colvar/HBonds.cpp`).
- **Commented-out code**: delete it. A comment that is a formula or ends with `;` can look like code: write it as a sentence.
- **Large parameter**: pass it by const reference. **Rule of two**: define or default both the copy constructor and the assignment.
- **Python**: files opened with `with`, `tar.extractall(path, filter="data")`, no empty `except`.

A false positive, or something done by design, is dismissed on GitHub with the reason by a maintainer. A dismissal is tied to the
line, so it comes back when the line changes: if that is likely, add an exception to `.github/codeql/filter-sarif.py`, as narrow as
possible (rule, file and text of the line), with a test in `test-filter-sarif.py`. That script also removes the quality alerts of the
third-party code, but not the security ones.
