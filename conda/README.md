# Conda packaging

These are PLUMED's own CI/channel recipes. They prototype optional extension
packages; they do not change conda-forge's recipes or existing package names.
Runtime selection, host compatibility, lifecycle rules and provider limits are
covered by the [MPI wrapper documentation](../src/mpiwrap/README.md).

| Package | Contents | External MPI dependency |
| --- | --- | --- |
| `plumed` | One serial-built kernel, wrappers, headers, CLI, and embedded thread-MPI | None |
| `plumed-mpi` (`mpi_mpich_*` variant) | MPICH provider library and `plumed-mpi` executable | MPICH |
| `plumed-mpi` (`mpi_openmpi_*` variant) | Open MPI provider library and `plumed-mpi` executable | Open MPI |
| `plumed-ext-<module>` | Separately loaded optional module and registration | None |
| `py-plumed` | Python wrapper, depending on the same `plumed` | None |
| `plumed-mklib` | Runtime C++ compiler and compilation scripts for the exact kernel | None |

`plumed` includes modules whose native dependencies are already part of the
base, including VES, OPES and symfunc. It is built once per platform, with the
embedded thread-MPI backend. Modules that need an additional library use
`plumed-ext-<module>` packages, with no MPI variant dimension. For example,
DRR owns Boost.Serialization, Fourier owns FFTW, and `plumed-ext-isdb-pytorch`
supplies EMMIVOX and owns its LibTorch requirement. ISDB remains in the kernel.
The base links to Conda's shared zlib runtime (`libzlib`) for gzip I/O and
compression in Chemfiles. Conda can install compatible zlib updates
without rebuilding PLUMED. Chemfiles is linked statically into the kernel
with private symbols. The recipes use the same Chemfiles version across
platforms, including Linux aarch64.

For HDF5 table I/O, install `plumed-ext-hdf5` when upgrading to PLUMED 2.12.
Conda selects its HDF5 1.14 or 2.x build to match the environment. Both builds
use the same base kernel and load on first HDF5 use with default autoload.

By default, requesting an action or command loads its installed extension. Use
`LOAD MODULE=<module>` in an input or `plumed --load-module=<module> ...`
on the command line for explicit loading. See
[extension builds and loading](../extensions/README.md).

Both MPI variants depend on the matching PLUMED version, use the installed
`Plumed.h`/standard main via `plumed mkmpi`, and install only:

- `lib/libplumed-mpi-provider.so` (`.dylib` on macOS);
- `bin/plumed-mpi`.

The two providers are variants of one package, so only one is installed at a
time. MPI variants follow the [conda-forge MPI recipe conventions](https://conda-forge.org/docs/maintainer/knowledge_base/#message-passing-interface-mpi).
The base recipe has no MPI variant dimension and the Python recipe does not
multiply its builds by MPI implementation.

## Usage

Select this CI/channel's packages when trying the prototype:

```sh
conda install -c CHANNEL plumed
# Optional: choose a provider to match the rest of the environment.
conda install -c CHANNEL plumed-mpi mpich
# Or select Open MPI instead:
conda install -c CHANNEL plumed-mpi openmpi
mpiexec -n 4 plumed-mpi driver --plumed plumed.dat --ixyz trajectory.xyz
```

The ordinary `plumed` executable keeps its serial/internal-thread launcher.
`plumed-mpi` is the standard PLUMED main rebuilt with MPI: it owns MPI startup
and injects the implementation. Hosts using older wrappers can instead pass
their native communicator; the kernel then discovers the prebuilt provider
beside itself. Neither route needs `PLUMED_MPI_WRAPPER` or a runtime compiler.
The matching MPI runtime still belongs to the host environment.

A provider file is not selected merely by constructing an ordinary PLUMED
object. Internal thread-MPI remains available through its explicit launcher.
Removing `plumed-mpi` removes its executable/provider while leaving the base
installation usable. This prototype does not make the serial `plumed`
executable initialize external MPI automatically.

## Building and checking

In a conda environment with `conda-build`, activate it and run:

```sh
export VERSION=none  # CI development builds; tags use their release version
make -C conda
make -C conda test
```

The build script generates the inventory and recipes, builds `plumed` once,
then builds matching Python/tooling, optional module (including the Python, CUDA
and OpenACC ones) and MPI provider variants, including opted-in empty compatibility packages. Module-local `module.yml` files declare
native conda requirements, variants, build options and tests; see the complete
[YAML option reference](module-options.md). Licenses come from module license files. Optional
libraries that are unavailable do not exclude modules during this proof of concept.
The base requirements are inherited from the `module.yml` files of the default
modules and their hard dependencies. LibTorch is supplied only by optional
outputs, including `plumed-ext-isdb-pytorch` for EMMIVOX.
To invoke conda-build directly on any recipe, first run
`python extensions/conda_recipe.py` from the repository root. Local packages take priority when building
and testing dependents. No packages are uploaded by these commands; the
existing upload target remains a separate, token-controlled release step.

Each MPI package's relocated test environment compiles a small native host
without injection. Both this host and the installed injecting executable run
a two-rank distance calculation. MPI compiler selection is then deliberately
set to `false`, so missing automatic discovery cannot be hidden by compilation
of another adapter. The same input also runs with explicit internal thread-MPI
while the provider file is installed. Compiler packages are test/build
requirements, not runtime requirements of `plumed-mpi`.

`make -C conda test` creates fresh environments from the local channel. For
each implementation it checks that the base has no external MPI dependency,
adds `plumed-mpi` plus the selected runtime, exercises the MPI executable,
removes the add-on, and checks that the kernel bytes stayed unchanged and
ordinary/internal-thread capabilities remain available. CI runs these checks
on Linux x86_64, native Linux aarch64 (`ubuntu-24.04-arm`), and macOS.
The workflow uses `conda-ci`'s `master` branch for the bootstrap on all platforms.

On macOS, the recipes mark the main executables as `no_link`: conda installs
copies instead of hardlinks to its package cache. Otherwise dyld can resolve
relative library paths through another hardlink, loading a kernel from the cache
instead of the selected environment. Library installation is unchanged.

## Optional runtime compilation

The main `plumed` package has no runtime compiler dependency. Install
`plumed-mklib` to use `plumed mklib` or `LOAD FILE=action.cpp`. It depends on
that exact kernel build and a compatible C++ compiler. Activate the environment
before compiling; `PLUMED_MKLIB_CXX` can override the compiler while preserving
the kernel ABI flags. Cache entries include the kernel build ID and compiler
flags, so a same-version kernel rebuild invalidates old compiled code.

For code calling an API supplied by a separate extension, link that extension's
library using `PLUMED_MKLIB_LDFLAGS`. APIs supplied by the kernel, including VES,
are available through the normal `plumed mklib` link.

## GPU validation and distribution handoff

[Open the self-contained notebook in Colab](https://colab.research.google.com/github/plumed/plumed2/blob/master/conda/gpu-validation.ipynb).

After merging and completing a manual test publication, open the
[GPU validation notebook](gpu-validation.ipynb), select a GPU runtime and choose
**Run all**. It installs from `plumed/label/test` (optionally a requested dated
version), reads the kernel's installed `conda-source.json`, and downloads the
exact matching source revision for its fixtures and test harness. GPU alternatives
come from that revision's module `module.yml` files. No laptop upload, GitHub token,
expiring CI artifact link or manually refreshed version list is needed.

The notebook bootstraps the current official Miniforge release with checksum
verification, pins the same exact kernel build for each alternative and exports
logs, package checksums, provenance and a structured summary in a small ZIP.
Environments and binaries are excluded. Only clean Git-derived package snapshots
can supply reproducible source; older packages without provenance report a clear
setup error. The numerical harness rejects skips and enforces GPU execution.
A driver too old for an alternative is a failed/incomplete validation.

The maintained runner also accepts a local indexed artifact channel: run
`run-gpu-test.sh` with `VERSION`, `GPU_CONDA_CHANNEL` and `GPU_TEST_ROOT` set.
`GPU_KERNEL_SPEC` can pin an explicit `plumed=VERSION=BUILD`; otherwise the first
successful installation pins the exact build for subsequent alternatives.
The notebook needs a user-owned GPU session; CPU CI checks orchestration using
stubs and does not establish GPU numerical correctness.

Generated recipes/catalogs are build products. Curate module requirements and
compatibility-package choices in their `module.yml` files, regenerate with
`python extensions/conda_recipe.py`, and build the main package before its
outputs. Publish the exact base and dependent outputs together. The current
prototype is available as local/fork CI artifacts; public channel/feedstock
publication and the upstream merge are separate maintainer actions. OpenACC
release builders must provision the documented NVHPC SDK; users need no SDK.

Separate build jobs must reuse the exact kernel archive rather than rebuilding
another kernel with the same conda version/build label: native module build IDs
also capture the configured build. The focused CI shares one Linux kernel
artifact between CPU/CUDA and OpenACC jobs. After restoring and indexing that
archive, `PLUMED_CONDA_SKIP_BASE=yes` makes the build script use it; the script
requires the matching local archive and `CONDA_BLD_PATH`/`VERSION` settings.

## Dated test-channel publication

Open the repository's **Actions** tab and select **Publish Conda test packages** in the left sidebar,
click **Run workflow**, select **Branch: master**, then click the green
**Run workflow** button. You need permission to run Actions, available Linux
and macOS hosted runners, and the existing repository secret
`CONDA_UPLOAD_TOKEN` with upload access to the `plumed` Anaconda account.
No additional credentials are passed to the reusable packaging workflow.
A lightweight policy job rejects other branches before package builds start.

This starts fresh builds from the selected master revision; it does not publish
packages from an existing completed CI run. It invokes only the reusable Conda
workflow with all four platforms (Linux x86-64/ARM and macOS ARM/Intel), without
the native, Python, Docker or MD integration CI jobs. Expect several hours and
substantial hosted-runner usage: a recent full matrix took roughly 45–65 minutes
per Linux/macOS ARM job and 3.5 hours for Intel macOS, before queue time and the
additional NVHPC/OpenACC work. Timings vary with runners and dependencies.
Publication runs are serialized and an in-progress run is never automatically
canceled by a newer request.

The workflow builds every package with the UTC date as its conda version, for example
`2026.11.12`, validates the installation, then uploads to `plumed/label/test`
using the existing `CONDA_UPLOAD_TOKEN` secret. Ordinary builds do not publish;
tag uploads keep their `tag` label. Ordinary **CI** has no test-publication
checkbox.

Each platform uploads only after its own package builds and installed-package
validation succeed. Publication is per-platform, not atomic across the matrix:
one platform can publish successfully while another fails. Inspect every job
before using the snapshot; a failed job does not roll back earlier uploads.

A separate run/attempt build number makes repeated snapshots on one date
distinct, including their exact kernel dependency pins. Test uploads do not
overwrite earlier archives. `PLUMED_CONDA_BUILD_NUMBER` defaults to zero for
ordinary/local builds and can be set explicitly by other snapshot builders.
The optional libraries retain their existing package revision offsets.

```sh
conda create -n plumed-test -c plumed/label/test -c conda-forge \
  plumed=2026.11.12 plumed-ext-isdb-pytorch=2026.11.12
```

The hosted workflow builds the supported CPU, MPI, Python and CUDA variants.
Manual test publication also provisions the declared NVHPC SDK versions in an
isolated Linux x86-64 directory, builds OpenACC against that job's exact kernel,
and runs its host tests before upload. GPU hardware validation is performed
separately after installation from the test channel. Other OpenACC builders
must supply the documented NVHPC SDK through `NVHPC_HOME`. Uploads include
only archives for the selected version from `CONDA_BLD_PATH` (or the default
conda-build directory). The upload helper reads its token from the environment.
