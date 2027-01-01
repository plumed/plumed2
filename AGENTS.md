# Notes for coding agents (and humans) working on PLUMED

Read this before changing the code. `CLAUDE.md` imports it for Claude Code.
Longer guides are in `developer-doc/` (start from `DeveloperPitfalls.md`).

## Where the work goes

- Bug fixes go to the oldest maintained release branch (`v2.x`) where the bug appears.
  Merge fixes forward so the newer branches retain the original fix commit in their history.
  New features go to `master`.
  If unsure, ask.
- Every change that a user can see gets a line in `CHANGES/v2.x.md` of the target release.
- Every fix or feature comes with a regression test (`regtest/<module>/rt-*`).
  A test for a fix must fail without the fix.
- Keep changes small and the code simple. Contributed modules (with their own `COPYRIGHT`)
  belong to their authors: change them as little as possible.

## Build

```bash
./configure                 # every module whose libraries are available; CXXFLAGS=-O1 builds faster
make -j4                    # library, python interface, syntax files
source sourceme.sh          # use the plumed of this tree (PATH, PLUMED_KERNEL, ...)
```

Which modules are there: `plumed config module NAME` (compiled into the kernel) and `plumed modules`
(available at run time, extensions included); `plumed config has NAME` is for features such as
`mpi`, `dlopen` or `zlib`.

`make lib` rebuilds only the library. A full build takes tens of minutes on a laptop:
rebuild incrementally and never `make clean` without a reason.

## Check your changes

```bash
src/maketools/check-changed.py                     # format, build, run the regtests the changes touch
src/maketools/check-changed.py --base origin/v2.11 # if the base branch is not guessed right
src/maketools/check-changed.py --list              # only show which tests would run
```

It finds the changed files (committed or not) since the branch left its base, formats them,
rebuilds, selects the regtests that use the changed actions and runs them in parallel.
Passing tests do not keep `tmp/`; for failing tests the differences are printed.
All results are written as JSON (the path is printed at the end).
The selection is a heuristic: run `make check` (or let the CI run) before asking for review.
When citing CI, link to the job that ran the relevant tests and record the revision it tested.
A push to the base branch of a PR does not run its CI again: push the PR's own branch (e.g. rebase it).

## Regression tests by hand

```bash
make check                          # every test (about 30 minutes on 2 cores), then a summary
make -C regtest/<module>            # the tests of one directory
make -C regtest/<module>/rt-name    # one test: outputs in tmp/, result in report.txt
make -C regtest/<module>/rt-name reset      # copy the new outputs onto the references
make -C regtest/<module>/rt-name testclean  # run, then remove tmp/
make -C regtest/<module>/rt-name valgrind   # run under valgrind
make -C regtest checkfail                   # summary of the last run
regtest/scripts/summary.py                  # the same summary as JSON (failures with their diffs)
make check_failed                           # run again only the tests that failed
```

`make -C regtest` also writes the summary to `regtest/summary.json`.

Run `source sourceme.sh` first when calling `make` inside `regtest/`.
After a focused run by hand, check the fresh `report.txt` for failures and skips.
On a build without native MPI, eligible command-line tests and `type=make` tests
with `plumed_mpi_harness=yes` can use internal thread-MPI. For changes to native MPI
behavior, test with a native MPI build and confirm which backend ran.
Tests with `plumed_long=yes` run only with `PLUMED_LONG_TESTS=yes`.
The `tmp/` directories of the whole suite take many GB: with `PLUMED_REGTEST_CLEAN=yes`
a test that passes removes its `tmp/` (`make reset` and `make valgrind` keep it);
`make -C regtest clean` removes them all.
See `developer-doc/AddingRegressionTests.md` for the `config` file.

## Disk space: worktrees, clones and sparse checkouts

A checkout takes about 420 MB on disk, and the full history about 210 MB more.

- The `checkout-size` check limits tracked non-gzip files to 2 MiB unless they
  have a documented exception. Compress large fixtures with gzip (set
  `plumed_gzip_inputs` for inputs) or share them with `extra_files`.
  [Regression test README](regtest/README)
- One worktree per branch, not one clone: `git worktree add ../wt-name -b name origin/v2.11`
  shares the history of the clone.
- A clone that does not download the history of all the files
  (`.git` is about 15 MB, files are fetched when they are checked out or diffed):
  `git clone --filter=blob:none https://github.com/plumed/plumed2.git`.
  To leave out directories as below, add `--no-checkout`, and run `git checkout` after `git sparse-checkout set`:
  a normal clone checks out (and downloads) all the files first.
- Leave out the regtest directories you do not need, e.g. `regtest/ves` (about 75 MB):
  `git sparse-checkout set --no-cone '/*' '!/regtest/ves/'`.
  In a new worktree: `git worktree add --no-checkout ...`, then `git sparse-checkout set ...`
  and `git checkout`. `make check` and `check-changed.py` run only the tests that are
  checked out. Tests may copy files from other directories (`../../isdb/...`): before
  leaving out `regtest/X`, check `grep -l '\.\./\.\./X/' regtest/*/rt*/config`.

## Format and lint

- C++: astyle with `.astyle.options` (version in `astyle/`). `check-changed.py` formats
  the changed files. `make astyle` formats the whole tree and `git add`s what it changes:
  check `git status` afterwards and revert files you did not mean to touch.
- Python: `ruff format` and `ruff check` with `ruff.toml`.
- Use the versions the CI uses, as other versions report other problems: ruff from
  `.ci/requirements-codecheck.txt` (`pip install -r` it), cppcheck from `.github/workflows/codecheckWF.yml`.
- CodeQL (`.github/workflows/codeql.yml`, queries `security-and-quality`, configuration in
  `.github/codeql/`) analyzes the C++ and the Python code on `master` and on the PRs of branches
  that start from `master`: a PR to a `v2.x` branch gets no CodeQL check, and its alerts appear when
  the fix is merged into `master`. New code must not add alerts. Third-party code listed in
  `codeql-config.yml` is kept as upstream: do not fix its quality alerts. Most alerts have a known
  answer, listed in `DeveloperPitfalls.md`: e.g. open files with `fopenUTF8`, compute sizes in
  `std::size_t`, assert a pointer that cannot be null. Do not make the code worse to silence a
  false positive: say in the PR that it should be dismissed.
- `make codecheck-local` runs cppcheck and plumedcheck on the files that differ from master
  (`PLMD_CODECHECK_REV=origin/v2.11` for another base); needs cppcheck and gawk.

## Documentation and input syntax

The manual page of an action is the `//+PLUMEDOC` block in its `.cpp` file.
The keywords of an action, without reading the C++ (after `source sourceme.sh`):

```bash
plumed manual --action METAD                     # the registered keywords, with their description
python3 -c 'import json; print(*json.load(open("json/syntax.json"))["METAD"]["syntax"])'
plumed driver --plumed plumed.dat --natoms 100 --parse-only   # check an input, no trajectory needed
```

`json/syntax.json` is written by `make` (target `json`). Two audits run in the `-doc-` CI job:
`.ci/audit-keywords.py` (keywords that are registered but never read, or read but not registered)
and `.ci/audit-inputs.py` (examples of the manual, and broken variants of them, that crash or stop
at an assertion instead of giving an error). A source file with more findings than its line in
`.ci/audit-keywords.allowed` or `.ci/audit-inputs.allowed` stops CI: when you fix a finding, lower
the line. Run them with `--only REGEX` (action or example names) and `--allowed` on those files;
both together take a few minutes on 2 cores.

## Practices

- Read the issue and the discussion of related PRs before writing code, and look for an
  existing mechanism (a function in `src/tools`, a keyword, a script) before adding one.
- Back compatibility: an input that ran with the last release must still run, or stop with a
  message that says what to write instead. Register a renamed keyword with
  `Keywords::addDeprecatedKeyword`. Error messages are part of the interface: tests, tutorials
  and scripts look for them.
- A wrong input stops with `error()` naming the action and the keyword, never at an assertion or
  with an exception of the standard library. For an input that can only be a user error, prefer
  a check of the input to a change of the formulas.
- Parallel code reuses the existing tools:
  - OpenMP (`src/tools/OpenMP.h`): a loop uses all the threads or one. Write it with
    `OpenMP::parallelFor` or `OpenMP::parallel`, with the number of threads from
    `getGoodNumThreads(array)` for a few operations per element, `getGoodNumThreads(n,minPerThread)`
    for costly elements, or a `TimedLoop` when the cost is not known. Use `OpenMPLock` and
    `OpenMP::getNumThreads()`/`getThreadNum()`, not the `omp_*` functions. No `thread_local`.
  - Floating-point sums over the threads must not follow the order in which the threads finish:
    no atomic, lock, critical section or `reduction` clause for them. Sum scalars (a value, an
    energy, a virial, a few derivatives) with `ChunkedSum` or `chunkedSum`, which also make them
    independent of the number of threads, and long arrays (the forces on the atoms) in per-thread
    buffers added with `addThreadBuffers`, in thread order. The loops that fill them use
    `schedule(static)`. The chunk size is fixed (never computed from the number of threads) and is
    also the minimum number of elements per thread: about 10 µs of serial work. Exact merges
    (integers, max, min, a logical or) can still use an atomic or a local `OpenMPLock`.
  - When the threads or the ranks each find a best element (the closest kernel, the minimum of a
    distance), break ties by the smallest index, as the serial loop does. "The lowest rank wins" is
    not the same when the elements are split cyclically among the ranks.
  - MPI: the ranks of a replica share the work through `comm` (`src/tools/Communicator.h`:
    `Sum`, `Bcast`, `Allgatherv`...), never with raw MPI calls (`comm` also works without MPI).
    Split a loop by rank (`for(i=rank; i<n; i+=stride)`, with `stride=1, rank=0` when the
    `SERIAL` flag is set), then `comm.Sum`, but not with `SERIAL`: each rank already has the whole
    sum, and it would be multiplied by the number of ranks.
  - OpenMP and MPI together: estimate the threads from the share of each rank
    (`getGoodNumThreads(n/stride,minPerThread)`, or `getNumThreads(n/stride)` of a `TimedLoop`),
    not from `n`. Call `comm` only outside the parallel regions (the MD code may start MPI without
    thread support), and on every rank the same collectives in the same order, also on a rank with
    no elements or with another number of threads. `PLUMED_NUM_THREADS` counts per rank (also with
    internal thread-MPI, where the ranks are threads of one process): in benchmarks, ranks times
    threads must fit the cores.
  - Replicas: `getNumberOfReplicas()` and `getReplicaIndex()`, not `multi_sim_comm.Get_size()`
    and `Get_rank()`; exchange data over `multi_sim_comm` on rank 0 of `comm` only, then
    `comm.Bcast` (see `src/core/Action.h`).
  - Actions on vectors and matrices get MPI, OpenMP and the GPU path of `gpu_openacc` from
    `ParallelTaskManager` (`src/core/ParallelTaskManager.h`): do not write their loops by hand.
- GPU code lives only in the GPU modules (`gpu_cuda_hip`, `gpu_voronoi`, `gpu_openacc`), built as
  extensions with their own toolchain: not in the core or in other modules. CUDA code is written
  once for CUDA and HIP, through `src/gpu_cuda_hip/cuda_to_hip.cuh` and the shared helpers there.
- The CI has no GPU: it compiles the GPU modules and runs only the tests that need no device.
  A PR that changes GPU code says on which machine the `plumed_needs_device` tests ran, or that
  they did not run.
- Replica exchange: at an exchange PLUMED evaluates the bias on the coordinates of another replica
  (GREX), and MD codes add other evaluations that must not change the state (shell relaxation,
  lambda moves). There `calculate()` leaves the state of the action unchanged (histories, adaptive
  widths, neighbor lists): change it only in `update()`, and check `isCalculationOnly()` and
  `isGeometryTrial()` (`src/core/Action.h`). Communication between replicas outside `update()`
  works only in ordinary evaluations: keep it in `update()` when possible. Test with
  `driver --multi 2 --debug-grex N` against a run without exchanges (see
  `regtest/basic/rt-neighbor-trials`); details in `developer-doc/explicit-auxiliary-context.md`.
- Results must not depend on the number of OpenMP threads or MPI processes, except in the last
  digits, and must be the same in every run with the same numbers. Tests of parallel code
  `export PLUMED_NUM_THREADS=2` (without `export` the setting is lost) or set `mpiprocs`. To check
  the order of a sum use 3 threads or more: with 2, `a+b==b+a` hides it (see
  `regtest/basic/rt-openmp-sum-order`, which compares 1, 2 and 3 threads at `%.17g`).
- Compilers round differently: a fused multiply-add (`a+b*c` with one rounding) is the default on
  arm64 with gcc and clang, and on x86 with `-march=native`; icpx also reorders sums and flushes
  denormals to zero. Do not let a last digit decide a branch, a `floor` or an index at a boundary
  (`x<=max`, `pow` or `sqrt` of a number that can become -1e-17): use a tolerance, or clamp. Compare
  two code paths within a tolerance, not bit by bit. Never build with `-ffast-math`: it removes the
  `std::isnan` and `std::isfinite` checks. A failure with one compiler only is first of all a bug of
  ours (run the test under valgrind). See `DeveloperPitfalls.md`.
- Tests of error messages run the bad inputs in `plumed_regtest_after` and compare a file of
  results with its reference (see `regtest/basic/rt-colvar-input-errors`): a nonzero exit
  of the main command fails the test.
- Do not change the last digits of existing references without a reason given in the PR.
- In the PR description, say what you ran (build, tests, machine) and what you did not run.

## Performance

We want the code faster, but not at all costs.

- Profile before optimizing (`DEBUG DETAILED_TIMERS` in the input, or `perf`): the time often goes
  somewhere else than expected, e.g. into the setup or into the work around a GPU kernel.
- Compare the old and the new code in the same run, on the same machine:
  `plumed-runtime benchmark --kernel old/libplumedKernel.so:new/libplumedKernel.so` (with `plumed` the
  versions can conflict). Runs in different
  jobs differ by a few percent, and a small virtual machine is too noisy to decide gains below
  about 10%. Put the absolute times, the number of runs and the noise in the PR.
- Measure more than the case you optimize: 1 thread, a few and many, MPI ranks, small inputs
  (where the overhead dominates) and large ones, and how the time grows with the size (10 times
  more pairs taking 90 times longer was an O(n^2) loop). A speed-up of one case must not slow
  down the general case. Look at the setup time too.
- No measurable gain means no change, unless the code is simpler. Results stay the same (byte for
  byte, or within a tolerance given in the PR, forces included), do not depend on the number of
  threads, and are the same on CPU and GPU. A new special-case path or tuning option needs numbers
  that justify it. See `DeveloperPitfalls.md` for how to make `plumed benchmark` closer to MD (density, precision,
  a real trajectory) and what it does not model.

## Pitfalls

`developer-doc/DeveloperPitfalls.md` has the full list. The ones agents hit most:

- Do not rebuild the library while regtests run: they use it. Do not edit sources or switch
  branches while `make` runs: the dependency files break (`make` then fails with
  "opening dependency file"); run `make` again.
- Wrong-input tests set `export PLUMED_STACK_TRACE=no` in their `config`.
- Do not print full precision in reference files (`FMT=%8.4f`): the last digits change
  with compiler, flags and number of threads.
- Do not compare the labels of the actions created by shortcuts (`@sNN`) in references.
- A test of the default build uses only default modules; otherwise set `plumed_modules=`.
- `config` files run on Linux and macOS: no GNU-only tools (`tac`, `sed -i`, `grep -P`, `readlink -f`).
- In the hooks of a test, run plumed on another number of ranks with `plumed_with_ranks N ...`,
  not by editing `$mpi`: with the internal thread-MPI launcher `$mpi` is `env`. A hook that
  fails writes FAILURE in the report.
- `Action::keywords` is valid only in the constructor.
- `type=make` tests use functions of `src/tools` that no action calls: run them before
  removing or changing a tool.
- In shell loops over tests, give `make` its input from `/dev/null`: `mpirun` reads the loop's input.
