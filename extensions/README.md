# Optional native modules

One `plumed` base supports separately installed `plumed-ext-<module>` packages.
Each extension is rebuilt for every base update and pinned to its exact version
and conda build. Serial, MPICH and Open MPI use the same extension through mpiw.
Only hard native dependencies are honored; shortcut dependencies are not tracked.

## Source builds

Without a module option, `./configure` selects `default-on` modules whose
libraries and toolchain are usable. The keyword
`all` also considers `default-off` modules. Missing requirements are reported
and automatic candidates are skipped. A named request such as
`--enable-modules=+fourier` fails if its requirements are unavailable.
Use `--enable-modules=-fourier` to omit that module, or start with
`--enable-modules=none` to select only the mandatory modules and add others by
name. Automatic selection and `all` discover existing dependencies.
KEnRef defaults to `--enable-kenref=auto`, which uses an existing library when
the module is selected. `--enable-kenref` requires the module and permits
fetching its library. `--disable-kenref` excludes the module.

Automatic toolchain detection tries CUDA first and can fall back to HIP.
Use `--enable-hip` to require HIP, or `--disable-hip` to use only CUDA for
modules that support either backend.
Both build modes follow the same backend preference and honor an explicit CUDA
compiler or library directory in automatic mode. A native build tries to compile
and link with each allowed backend. An extension-only configuration selects an
available compiler, and the extension build uses the installed base's C++ and
linker settings.

Modules that require additional libraries or runtimes are placed in separate
libraries by default. Conda uses the same placement declarations. To change placement without changing which modules configure selects,
use `--with-module-placement=fourier=kernel`, or list more than one assignment
as `--with-module-placement=fourier=kernel,drr=extension`.
A compatible kernel placement keeps the dependency in its native link.

## Build against an installed base

Use the same source version and a compatible compiler/toolchain as the base.
Pass an installed prefix containing `bin/plumed`, or pass the absolute path to
the installed executable if its name or binary directory is customized. The
builder queries that executable for the location of the shared kernel and
headers. The prefix form also supports a standard-layout base without the
`info` command.

```sh
./configure --with-extension-base=/path/to/base \
  --enable-extension-modules=ves:pamm --prefix=/path/to/extensions
make
make install
```

For example, to add an extension to a base configured with a program suffix
and custom library directory, run:

```sh
./configure --with-extension-base=/site/plumed/bin/plumed-2.11 \
  --enable-extension-modules=ves
make
make install
```

By default, the extension installs alongside the selected kernel, using that
installation's header and library directories. With a distinct `--prefix`, it
installs under that prefix's `lib` and `include` directories, and uses the selected
base's program name for libraries, headers and registration paths.
For package staging, use `make install DESTDIR=/path/to/staging`. The stage
contains the configured extension prefix, and the extension's links and headers
refer to their final installation paths.

The first example builds VES, PAMM and its hard adjmat dependency without
rebuilding the kernel. A hard dependency already installed as an extension of
the same base build is reused unless explicitly selected. Configure and build
require Python 3.8 or later. Once `make` succeeds, `make install` publishes the
prepared files using Bash and system file utilities. Run `make` again to refresh
the prepared files after source or build-option changes. If the installed base
changes between build and install, reconfigure and build the extensions again.

A source build can also build a selected C++ module declared with
`placement: extension` alongside the kernel. OpenACC uses this route when the
NVIDIA compiler and dynamic loading are available. The extension
build uses Python 3.8 or later. Set `EXTENSION_PYTHON` to choose that interpreter. For HPC
packaging, exclude the modules you plan to ship separately with
`--enable-modules=-NAME`, install the base, and use the installed-base
build above with separate prefixes. The source build keeps extension files in
`_extensions/native` for use from the build tree. The top-level `make` also
prepares the kernel and extensions for installation. If publication fails,
`make install` restores the previous files. Source the generated `sourceme.sh`
to expose these registrations through `PLUMED_MODULE_PATH` when running PLUMED
from the build tree. The regression targets set the search path automatically.
When shared libraries or dynamic loading are unavailable, modules that support
kernel placement go into the kernel if their dependencies are usable and no
explicit extension placement was requested. OpenACC requires shared extension support.
The installed base supplies its compiler flags and public headers. An explicitly
set CXX/CXXFLAGS/CPPFLAGS can adapt paths/toolchain activation for a package build;
it remains the builder's responsibility to preserve C++ ABI compatibility.
Pass overrides to the build as Make command-line assignments, for example
`make CXX=/path/to/compatible-c++`. Assignments in `Makefile.conf` take
precedence over ordinary shell environment variables.
Modules with `toolchain: python` (pycv) embed a Python interpreter: they are
built for one Python version, the one given by `PYTHON_BIN` (by default, the
`python3` running configure), which must have pybind11 >= 3.0 and a shared
libpython. Build them once for each Python version, with separate prefixes:

```sh
./configure --with-extension-base=/path/to/base --enable-extension-modules=pycv \
  PYTHON_BIN=python3.12 --prefix=/path/to/pycv-python3.12
make
make install
```

The registration declares the variant `python3.12`; at runtime the embedded
interpreter is that Python, which must also provide numpy. Native configure
builds pycv as an extension when Python support is enabled and the chosen
interpreter has usable embedding headers and libraries. Use
`--with-module-placement=pycv=kernel` for a native single-version kernel build. See the pycv documentation
for selecting the interpreter and controlling module selection.
Each extension checks its declared native requirements with compile and link
probes. A missing required library prevents the build. Optional features
declared by the module may still be disabled when unavailable.

Each package owns its library in the selected library directory and a small
`.plumed` registration under `PROGRAM/plugins` in that directory. The file
declares `module`, exact `build`,
`library` (relative to the registration directory), optional `variant`, and
`requires` (direct hard module dependencies). Compatibility of the complete
selected dependency closure is checked before loading it. Each generated
extension also imports a data symbol specific to that build identity. A native
loader must resolve that import before it runs extension constructors. The
extension's resolved kernel identity is checked again on the selected handle.
The public runtime wrapper and Python bindings retain their separate ABI.
With a native `--program-suffix` build, the installed program name replaces
`plumed` in the extension library name and registration directory.

### Removing a separately installed extension

Use the package manager to remove packaged extensions. For an extension
installed from source, remove its `libPROGRAM-ext-NAME.so` (or `.dylib` on
macOS), its `NAME.plumed` and `NAME.json` files in `PROGRAM/plugins` under the
library directory, and its `PROGRAM/NAME` header directory under the include
directory, if present. For `pycv`, also remove `libPROGRAM-ext-pycv-python.dylib`
if present. Keep any hard dependencies still used by other extensions. The base
`make uninstall` preserves separately installed extensions.

## Loading

The directory beside the actual loaded kernel is discovered automatically.
`PLUMED_MODULE_PATH` adds colon-separated registration directories (semicolons
on Windows), including separate HPC installations. Sites can use their
environment modulefiles to expose the registration directories of an extension
and its hard dependencies.
For example, a site can write a Tcl modulefile for a Fourier extension built
against its `plumed/2.11` installation:

```tcl
#%Module1.0
prereq plumed/2.11
prepend-path PLUMED_MODULE_PATH /site/plumed/fourier/lib/plumed/plugins
```

Empty elements do not search the current directory.
Discovery is cached for this kernel; install/remove changes take effect in a new
process. A missing directory is normal. Broken selected registrations or failed
loads are errors. Recursive extension activation from library initialization
is rejected with the name of the module being loaded.

To select a module explicitly, use `LOAD MODULE` in the input or
`--load-module` on the command line:

```plumed
LOAD MODULE=fourier
```

```sh
plumed --load-module=fourier driver --plumed plumed.dat --noatoms
plumed --load-module=fourier modules --has fourier
plumed modules --list
```

Explicit loading affects only the requesting object or CLI context. Hard
dependencies become available silently in that context. Repeated loads, including
already-built-in modules, succeed without changing visibility elsewhere.
With `PLUMED_AUTOLOAD=AUTO` (the default when unset), requesting an action
listed in PLUMED's source action map loads its installed extension and hard
dependencies in the requesting PLUMED instance. Invoking a mapped command, such
as `plumed drr_tool`, also loads its installed extension. Actions that are already
visible take precedence. If multiple
extensions can provide the action, select the intended module explicitly.
Extensions outside the source action map and backends such as CUDA Voronoi can
be enabled with `LOAD MODULE=...`. Use `PLUMED_AUTOLOAD=0` for explicit loading or
`PLUMED_AUTOLOAD=1` for eager loading of all registered extensions. Eagerly
loaded modules share handles while kernel clients are alive. Unrecognized
`PLUMED_AUTOLOAD` values produce a startup error.
`plumed modules --list` reports built-in and successfully loaded modules.
`plumed --load-module=fourier modules --library fourier` prints the path of a
separately built Fourier library.
`plumed modules --has ves opes` checks all requested modules and returns 0 only
when all are visible; `-q` suppresses output. Runtime native feature checks use
`plumed modules --has-feature libtorch`; they combine the base features with
features exported by visible extension libraries. This reports availability in
this invocation, including silently loaded dependencies, rather than installation
alone.

`plumed manual --action NAME` loads the provider of the requested action or
command in `AUTO` mode. Bulk metadata commands such as `gentemplate --list`,
`gen_json`, and `gen_vim` report the visible registrations. To include all
registered extensions, run them with `PLUMED_AUTOLOAD=1`. For example,
`plumed --load-module=fourier gentemplate --list` lists the base
and Fourier actions, with their logical names. Installed Bash completion also
forwards explicit global `--load-module` selections into its inquiry, so commands
provided by optional modules can be completed. The installed JSON and Vim files
are build-time snapshots; use `gen_json` for a fresh JSON snapshot. Interactive
Vim support updates its own cache as described in `new-manual/vim.md`.

Both `plumed config` and standalone `plumed-config` describe the static base
build, including module and library features. The standalone script can be used
when cross compiling without executing the target kernel. For example, installing
PyTorch allows `plumed --load-module=pytorch modules --has-feature libtorch` while
`plumed config has libtorch` still describes a base built without Torch.

Loading a module is ambiguous when two variants of it are registered. HPC
modulefiles should expose only the selected variant's directory. For troubleshooting,
`PLUMED_MODULE_OVERRIDE='name=/absolute/library:other=/absolute/library'` selects
exact libraries among registrations. Like `PLUMED_MODULE_PATH`, it uses semicolons
on Windows. It does not bypass compatibility checks or
make mutually incompatible variants usable together. Native dependency search
paths remain the responsibility of the library build and HPC modulefile.

## Plugins built outside the PLUMED sources

A library built outside the PLUMED sources can use the same registration format
and loading contract as the modules. Generate an
identity translation unit and registration file before the plugin's own build:

```sh
python3 extensions/register.py --plumed /path/to/base/bin/plumed \
  --module myplugin --library ../../libMyPlugin.so --output plugin-registration
```

Compile `plugin-registration/module_identity.cpp` into the plugin library, link
to the selected base kernel and its native dependencies, then install the library
and `.plumed` file at the declared locations. Use the platform library suffix.
Separate conda recipes provide the Python, CUDA and OpenACC modules described
below. Ordinary CI validates compilation, loading and OpenACC host execution;
GPU numerical validation uses the channel-based Colab notebook after publication.

## Dependency inventory

The inventory and conda recipes, including `conda/plumed/meta.yaml`, are generated files and are not tracked. Run
`python3 extensions/conda_recipe.py` before invoking conda-build directly;
`conda/run-conda-build.sh` does this automatically. Configure and extension builds
regenerate the inventory themselves. The generators read `type`, direct native `use` dependencies and `conda` policy
from `module.yml`, source `__PLUMED_HAS_*` guards and module license files.
Install the metadata tools with `python -m pip install -r extensions/requirements.txt`. See the complete
[configuration reference](../conda/module-options.md) for build tools, supported
platforms, variants, flags, feature policy and tests:

```yaml
conda:
  requirements:
    host: [libboost-devel]
    run: [libboost]
  unavailable_libraries: [example-library]
```

Use explicit `spec`/`selector` mappings for conditional requirements. These files
are manually curated inputs and are never overwritten by the
generators. They declare package policy;
compiler probes only decide which feature macros and native links to enable.
The base recipe is generated from `conda/plumed/meta.yaml.in` and the
requirements of modules placed in the kernel. The package layout follows the
shared placement declarations and their hard dependencies. Separate outputs
preserve their own platform selectors and version/build constraints. DRR
declares Boost, Fourier declares non-MPI FFTW, and `isdb-pytorch` (EMMIVOX)
and PyTorch declare CPU LibTorch. The recipes omit TT-Sketch, KEnRef and
metatomic while their dependencies are unavailable as Conda packages.
Each package gets the license and notices from its own module directory, with
the root license used only when a module has no notice.

The build inspects undefined object symbols for BLAS/LAPACK calls emitted by
public inline matrix helpers and links the matching numerical provider from
the base. Installed JSON reports beside each registration list enabled optional
features, native libraries and direct hard module dependencies. The full report
is `_extensions/native-dependencies.json`. No shortcut dependencies are inferred.

`isdb` stays enabled in the default kernel without LibTorch. Its Torch-dependent
EMMIVOX action lives in the separate `isdb-pytorch` module, installed with
`conda install plumed-ext-isdb-pytorch`. It can also be enabled in a source build
with `./configure --enable-modules=reset:+isdb-pytorch --enable-libtorch`, or built
separately with `--enable-extension-modules=isdb-pytorch`. Autoloading,
`LOAD MODULE=isdb-pytorch` and per-module feature queries follow the same
contract as other extensions. It does not depend on the PLUMED `pytorch` module.

The Python, CUDA and OpenACC modules have their own generated recipes, described below.

## Installed numerical checks

`conda/plumed-extensions/regtests.json` maintains the required numerical cases
and the extension packages that supply their native dependencies. The conda
harness installs those packages at the base version before running the cases.
The current selection covers VES static bias/forces, Fourier grids, DRR
checkpoint/restart, PyTorch strided tensors/derivatives and EMMIVOX
fixed-B-factor forces/derivatives and B-factor checkpoint/restart.
The full EMMIVOX fixture is retained for native tests; its sampled B-factor
derivatives can differ across LibTorch backends because of single-precision
cancellation near zero density residuals. The conda selection keeps strict
reference checks for the stable calculation and bitwise restart checks for sampling. Symfunc is declared
only for the Fourier test input, without becoming a Fourier package dependency.

The selection can explicitly assert its prerequisites with `force_requirements`.
The runner sets `PLUMED_REGTEST_FORCE_REQUIREMENTS=yes` only for those cases,
bypassing module/library eligibility checks in the ordinary regression harness.
Actual calculations, hooks and reference comparisons still run unchanged; a
missing action, numerical mismatch or remaining skip fails the package check.
Ordinary regression runs keep their normal eligibility checks. This curated
validation does not depend on choosing a per-module feature-query syntax.

Plugin builders can pass `--features LIBRARY_MACRO` to `extensions/register.py`.
The identity translation unit exports those `__PLUMED_HAS_LIBRARY_MACRO` flags
only when enabled by its compile flags, following the same runtime inquiry
contract as source modules.

### Python collective variables (pycv, `toolchain: python`)

`conda install plumed-ext-pycv` installs the pycv module for the environment's
Python minor version. The recipe, generated by `extensions/conda_recipe.py` from
`src/pycv/module.yml`, builds the Python 3.11–3.15 variants with the generic
extension route (`PYTHON_BIN=$PYTHON`, registration variant `python<version>`).
Every variant links to and pins the same main `plumed` package, without bundling
another kernel. Python and NumPy are runtime requirements; pybind11 is needed only
to build. The module `plumedCommunications`, imported by the user's Python code,
is part of the library and is registered in `sys.modules` when pycv starts the
interpreter or runs inside a Python process.

Requesting a pycv action loads the installed extension in `AUTO` mode.
`LOAD MODULE=pycv` and `plumed --load-module=pycv ...` also work.
`plumed --load-module=pycv modules --has pycv` checks runtime availability.

On macOS the module is linked with `-undefined dynamic_lookup`, and the build
installs a private `libplumed-ext-pycv-python.dylib` dependency that links
libpython (`extensions/python_runtime.cpp`), so Python-hosted and standalone runs
share the right interpreter symbols. It is not registered as a module:
`plumed modules --list` shows only `pycv`. No extra kernel or compiler is
required at runtime. The package tests run the Python-hosted suite and numerical
driver fixtures for both autoloading and explicit module loading.

### Modules compiled with CUDA (`toolchain: cuda`)

The modules with `toolchain: cuda` in their `module.yml` (`gpu_cuda_hip`) are built
against an installed base like the other modules. Their `.cu` files are compiled
by nvcc (`NVCC`, or `CUDACXX`, default `nvcc`), or by hipcc with `--enable-hip`
(`HIPCC`, `HIP_ARCHITECTURES`), with the compiler flags of the base translated by
`src/maketools/cuda-flags`, the same script used by the native configure.
`NVCCFLAGS` adds flags (e.g. `-gencode` options). The library is linked by the C++
compiler with the shared CUDA runtime (`--with-cudart=static` for the static one)
or the HIP runtime, and with `-z nodelete`. The registration declares the variant
`cuda<version of nvcc>` (or `rocm<version>`), and the library exports the feature
`cuda` (or `hip`). Such modules are built only when named: `--enable-extension-modules=all`
skips them.

```sh
./configure --with-extension-base=/path/to/base \
  --enable-extension-modules=gpu_cuda_hip --prefix=/path/to/extensions
make
make install
```

`plumed-ext-gpu-cuda-hip` has CUDA 12.9 and 13.0 builds on Linux. Select one
with `cuda-version=12.9` or `cuda-version=13.0`; they are variants of the same
package, so conda installs one at a time. Each links to the exact main `plumed`
version/build and the shared CUDA runtime. The kernel has no CUDA compiler or
runtime dependency. Compiler tools and CCCL headers are build requirements only.
Up to PLUMED 2.10 these actions were in the `cudaCoord` plugin.

Requesting a CUDA/HIP action loads the installed extension in `AUTO` mode.
`LOAD MODULE=gpu_cuda_hip` and `plumed --load-module=gpu_cuda_hip ...` also work.
The loader rejects multiple variants exposed through `PLUMED_MODULE_PATH`,
including variants outside the active conda prefix.

Package tests without a GPU verify native loading, both action registrations,
feature exports and explicit loading. The install/remove harness switches CUDA
variants and checks that the main kernel bytes stay unchanged. Driver metadata
is overridden only for those CPU-only CI checks. Actual GPU numerical validation
can be requested with `python extensions/tests/gpu_cuda_hip.py --prefix
"$CONDA_PREFIX" --cuda-version 12.9 --gpu`; it runs existing double/float value
and derivative fixtures in autoload and explicit module modes and rejects skips.
Passing loading checks alone does not validate GPU calculations.

`plumed-ext-gpu-voronoi` (module `gpu_voronoi`, the GPU backend of the reactive
Voronoi actions, `BACKEND=CUDA`) has the same CUDA variants. It uses only the
headers of gpu_cuda_hip (`include: [gpu_cuda_hip]` in its `module.yml`), so it
neither links nor requires `plumed-ext-gpu-cuda-hip`. Its package tests also run
the regression test without a GPU (AUTO falls back to the CPU, `BACKEND=CUDA`
stops with an error); `python extensions/tests/gpu_voronoi.py --prefix
"$CONDA_PREFIX" --cuda-version 12.9 --gpu` compares the GPU with the CPU on a GPU,
and also needs `plumed-ext-gpu-cuda-hip` (for `plumed cuda-devices`).

### Modules compiled with nvc++ (`toolchain: openacc`)

The modules with `toolchain: openacc` (always with `placement: extension`) are
compiled and linked by nvc++ of the NVIDIA HPC SDK, against a base built by
another C++ compiler (e.g. GCC): mixing objects of the two compilers in one library
would mean two OpenMP runtimes. `NVCXX` is the compiler (default `nvc++`, not an
MPI wrapper: with an MPI base the MPI wrapper of the base is used, calling
`NVCXX`). `ACCTARGET` lists the OpenACC targets (default `gpu`; `host` runs the
kernels serially on the CPU, without a GPU, as the CI does; `gpu,host` builds
both in one library). `NVCXXFLAGS` is added to every compile and link (e.g.
`-gpu=ccall,cuda13.0`). Of the compiler flags of the base only the language
standard (`-std=`), the optimization level (`-O`, `-O0` to `-O4`), `-g`, `-fPIC`,
the macros (`-D`, `-U`) and the include paths (`-I`, `-isystem`, `-include`) are
passed to nvc++: the other flags of the base compiler (e.g. `-g0`, `-ffp-contract=off`,
`-march=native`, the warnings and the OpenMP flags) are left out.
The library is linked with `-acc -static-nvidia` (the NVIDIA runtime stays
private to the library), `-z nodelete` and `-Bsymbolic`. The registration declares
the variant `nvhpc<version>_cuda<version>` (the CUDA version when it is chosen
with `-gpu=...,cudaX.Y`, otherwise `nvhpc<version>`; `nvhpc<version>_host`
without the gpu target), and the library exports the feature `openacc`.
Building these modules needs Python 3.8 or later, as every extension.

```sh
ACCTARGET=gpu ./configure --with-extension-base=/path/to/base \
  --enable-extension-modules=gpu_openacc --prefix=/path/to/extensions
make
make install
```

The core sources listed in `recompile` in the `module.yml` (e.g. `tools/Pbc.cpp`)
are compiled again by nvc++ into the module library, which needs the device code
of the functions they define. The kernel keeps its own copies; `-Bsymbolic` makes
the module always call its own ones, and the build stops if the library has a
dynamic relocation against one of them.

### OpenACC module

`plumed-ext-gpu-openacc` (module `gpu_openacc`, `toolchain: openacc`) is built
against the exact main kernel with an external NVHPC SDK, through the extension
route above (`conda/plumed-gpu-openacc/build.sh`). The initial recipe targets
Linux x86-64 with NVHPC 25.11/CUDA 13.0. It produces one library containing
NVIDIA GPU and serial-host targets (`ACCTARGET=gpu,host`), with machine code for
multiple GPU architectures. These are runtime choices within one package, not
alternative device-specific packages. AMD and Apple GPUs are not supported by
this compiler backend. The module needs `symfunc`, which is not in the main
kernel: PLUMED resolves a separately installed symfunc when that layout is used.
The Conda kernel already includes symfunc.
Before PLUMED 2.11 was released these actions were in the `openaccPTM`
plugin (package `plumed-ext-openacc-ptm`, never released).

In `AUTO` mode, `USEGPU` loads the installed extension when the shortcut
requests an OpenACC action. You can also use `LOAD MODULE=gpu_openacc`
or `plumed --load-module=gpu_openacc ...`.
`plumed --load-module=gpu_openacc modules --has-feature openacc` checks the compiled feature.

Select the execution target with `NVCOMPILER_ACC_DEVICE_TYPE=HOST` or `NVIDIA`.
The recipe statically links the NVIDIA runtime, includes its license notices,
and adds no SDK dependency to the main kernel. A compatible NVIDIA driver is
needed only for GPU execution; the package can install and run host tests on a
machine without one. Multicore execution is not included because its NVIDIA
OpenMP runtime needs separate compatibility validation with the GCC-built base.

To build, provide an isolated SDK installation, generate the recipes and build
against a locally available main package:

```sh
bash conda/fetch-nvhpc.sh 25.11 /path/to/private-sdk
export NVHPC_HOME=/path/to/private-sdk/opt/nvidia/hpc_sdk
export VERSION=2.11.0dev0
python extensions/conda_recipe.py
conda-build -c local -c conda-forge conda/plumed-gpu-openacc
```

The fetch helper downloads the official SDK, verifies its published SHA256 and
extracts compiler/CUDA components without root or system installation changes.
An existing matching SDK can be used instead. The compiler is a build tool only.
The ordinary conda build script also builds this recipe when `NVHPC_HOME` is set.

The package test runs existing DISTANCE value/force and SAXS/SANS chi-squared derivative references on the installed
multi-target binary with host execution, testing both autoload and explicit
loading. To require GPU execution of those same comparisons, run:

```sh
python extensions/tests/gpu_openacc.py --prefix "$CONDA_PREFIX" --device nvidia
```

GPU mode requires `nvidia-smi` and checks NVIDIA runtime kernel-launch messages,
so CPU fallback cannot count as a GPU test. Host results do not validate device
code or transfers. `bash conda/run-gpu-openacc-test.sh` separately checks fresh
installation/removal, absence of runtime compiler dependencies, and unchanged
main kernel bytes.

### Modules moved into the kernel

Set `conda: {dummy_package: true}` in a kernel-built module's `module.yml` to retain
its historical `plumed-ext-<name>` package as an empty compatibility output.
The generated package pins the exact main kernel and installs no module library
or registration. Its test requires the module in the static kernel config.

### Per-module build features and regression prerequisites

`plumed --load-module=drr modules --module drr --has-feature boost_serialization -q` tests a
feature in DRR's build. Kernel-built modules report the kernel feature vector;
separate modules report their own final enabled compile-time features. Features
from other modules or dependencies are not unioned into a scoped query. Without
`--module`, the existing aggregate inquiry remains available. `--module NAME
--list` lists that visible module's enabled features. Queries do not activate a
module: pass `--load-module=NAME` before the query.

Regression configs declare `plumed_needs="drr:boost_serialization"`.
The runner
uses scoped inquiries when supported, otherwise checks both static module
presence and the feature through `plumed config`. A false modern inquiry never
falls back to kernel-wide flags. Requirements are checked before reading the
input, so a `LOAD MODULE` only inside that input cannot satisfy a prerequisite.
The canonical feature is `boost_serialization`; there is no `boost` alias.

### Optional runtime C++ tools

`conda install plumed-mklib` adds the runtime compiler toolchain, `plumed mklib`
and `LOAD FILE=MyAction.cpp` support to the exact main package. The base keeps
its development headers/build settings but does not ship the mklib script or
launcher. The tooling package adds no PLUMED module. Activate the environment
to select its compiler/SDK, or use `PLUMED_MKLIB_CXX` for an explicit compatible
compiler. Additional native module/library links use `PLUMED_MKLIB_LDFLAGS`.

Generated libraries link the kernel and compiler runtimes; imported inline
BLAS/LAPACK calls additionally link their actual provider. Other private kernel
libraries do not require development linker files just to compile a basic
action. C++ LOAD cache filenames include the kernel build ID; direct mklib -n
also records kernel identity, compiler/link flags and the compiler helper content. Existing atomic publication
and simultaneous-builder handling are retained.

LibTorch's static registry can outlive the last PLUMED object. metatomic-core
never unloads the plugin of metatomic-torch that owns those callbacks (see the
[metatomic module](../src/metatomic/module.md)), so PLUMED still closes its
extension and kernel.
