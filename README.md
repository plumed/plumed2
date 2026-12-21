[![Homepage](https://img.shields.io/badge/Home-plumed.org-green.svg)](https://www.plumed.org)
[![Google group](https://img.shields.io/badge/Google_group-plumed--users-green.svg)](https://groups.google.com/g/plumed-users)
[![codecov](https://codecov.io/gh/plumed/plumed2/branch/master/graph/badge.svg)](https://codecov.io/gh/plumed/plumed2)
[![License: LGPL v3](https://img.shields.io/badge/License-LGPL%20v3-blue.svg)](https://www.gnu.org/licenses/lgpl-3.0)
[![Github Releases](https://img.shields.io/github/release/plumed/plumed2.svg)](https://github.com/plumed/plumed2/releases)
[![MacPorts package](https://repology.org/badge/version-for-repo/macports/plumed.svg)](https://repology.org/project/plumed/versions)
[![Anaconda-Server Badge](https://anaconda.org/conda-forge/plumed/badges/version.svg)](https://anaconda.org/conda-forge/plumed)
[![AUR package](https://repology.org/badge/version-for-repo/aur/plumed.svg)](https://repology.org/project/plumed/versions)
[![FreeBSD port](https://repology.org/badge/version-for-repo/freebsd/plumed.svg)](https://repology.org/project/plumed/versions)
[![Spack package](https://repology.org/badge/version-for-repo/spack/plumed.svg)](https://repology.org/project/plumed/versions)
[![Bluesky](https://img.shields.io/bluesky/followers/plumed.org?label=Follow)](https://bsky.app/profile/plumed.org)

Branches and releases
---------------------

Several branches and tags are stored on the git repository.

Branches named `v2.X` correspond to release branches.

Master branch may contain non tested features and is not expected to be used by non-developers.
It typically contains features that will be available on the next release.

Tags named `v2.XbY` correspond to beta releases, use it with care.
Tags named `v2.X.Y` correspond to official releases, use the latest available.

In addition, the repository contains a number of other branches related to specific features.
Please contact the developers that are committing on those branches before basing your work
there, since they might contain temporary work and might be rebased later.
For instance, branch `testdoc` is setup so as to push a test copy of the manual
and is often force pushed.

To report problems found on beta or official releases, use the normal
[plumed-users@googlegroups.com](mailto:plumed-users@googlegroups.com)
mailing list. Please state exactly which version you are using.
To report problems found on `master` branch, use the
[plumed2-git@googlegroups.com](mailto:plumed2-git@googlegroups.com) mailing list.
This is also the correct place for discussions about new features etc.
When reporting please provide the git hash (you can obtain it with `git rev-parse HEAD`).

Status
------

Below you find the status on [GitHub Actions](https://github.com/plumed/plumed2/actions) for the release branches.

| Branch   |      Status   | First stable release (year) | Still supported |
|:--------:|:-------------:|:--------:|:------:|
| master   | [![CI](https://github.com/plumed/plumed2/actions/workflows/ci.yml/badge.svg?branch=master)](https://github.com/plumed/plumed2/actions/workflows/ci.yml) | 2027 (expected) | / |
| v2.11    | [![CI](https://github.com/plumed/plumed2/actions/workflows/ci.yml/badge.svg?branch=v2.11)](https://github.com/plumed/plumed2/actions/workflows/ci.yml)| 2026 | yes |
| v2.10    | [![CI](https://github.com/plumed/plumed2/actions/workflows/ci.yml/badge.svg?branch=v2.10)](https://github.com/plumed/plumed2/actions/workflows/ci.yml)| 2025 | yes |
| v2.9     | [![CI](https://github.com/plumed/plumed2/actions/workflows/ci.yml/badge.svg?branch=v2.9)](https://github.com/plumed/plumed2/actions/workflows/ci.yml)   | 2023 | yes |
| v2.8     | [![CI](https://github.com/plumed/plumed2/actions/workflows/ci.yml/badge.svg?branch=v2.8)](https://github.com/plumed/plumed2/actions/workflows/ci.yml) | 2022 | no |
| v2.7     | [![CI](https://github.com/plumed/plumed2/actions/workflows/ci.yml/badge.svg?branch=v2.7)](https://github.com/plumed/plumed2/actions/workflows/ci.yml) | 2020 | no |
| v2.6     | [![CI](https://github.com/plumed/plumed2/actions/workflows/ci.yml/badge.svg?branch=v2.6)](https://github.com/plumed/plumed2/actions/workflows/ci.yml) | 2019 | no |
| v2.5     | [![CI](https://github.com/plumed/plumed2/actions/workflows/ci.yml/badge.svg?branch=v2.5)](https://github.com/plumed/plumed2/actions/workflows/ci.yml) | 2018 | no |
| v2.4     | [![CI](https://github.com/plumed/plumed2/actions/workflows/ci.yml/badge.svg?branch=v2.4)](https://github.com/plumed/plumed2/actions/workflows/ci.yml) | 2017 | no |
| v2.3     | Not available | 2016 | no |
| v2.2     | Not available | 2015 | no |
| v2.1     | Not available | 2014 | no |
| v2.0     | Not available | 2013 | no |

Content
-------

Here's a description of the content of each file and directory in the root PLUMED directory.

    .ci              : helper scripts used by continuous integration
    AGENTS.md        : instructions for coding agents (build, tests, practices)
    CHANGES          : change log
    CLAUDE.md        : points Claude Code to AGENTS.md
    CMakeLists.txt   : experimental CMake build for MSVC/Windows (not the official build system)
    COPYING.LESSER   : license
    Makefile         : makefile
    Makefile.conf.in : template configuration makefile
    PEOPLE           : list of authors
    PLATFORMS.md     : features available on each platform and in the Python package
    README.md        : this file
    VERSION.txt      : version file
    astyle           : a local version of astyle, used to format code
    cmake-msvc       : support files for the experimental CMake build
    conda            : conda packaging scripts
    configure        : configuration script
    configure.ac     : configuration script (autoconf)
    developer-doc    : developer documentation
    docker           : directory where Docker is generated
    extensions       : tools to build modules separately, against an installed PLUMED
    fortran          : Fortran interfaces
    json             : tools to generate the JSON syntax file
    macports         : directory where Portfiles are generated
    new-manual       : user manual (MkDocs)
    patches          : patch scripts
    python           : python package (wrappers and pip packaging)
    pythonformatter.sh : formats the python code (as astyle for C++)
    regtest          : regression tests, including reference results
    release.sh       : developer utility to publish releases
    ruff.toml        : configuration for the ruff Python linter
    scripts          : shell tools
    sourceme.sh.in   : template configuration script
    src              : source code
    stamp-h.in       : timestamp file used by autoconf
    vim              : directory where vim syntax is generated

Required software
-----------------

The following applies to the standard build from the sources. The features
available on each platform, and with the Python and conda packages, are
described in [PLATFORMS.md](PLATFORMS.md).

Required software on Linux and macOS:

* GNU make.
* C/c++ compiler (c++17 support is required as of version 2.10).
* A modern version of the `patch` command line tool.

Compiler warnings are nonfatal by default. Use `./configure --enable-werror`
to make C++ warnings fatal in the modules that opt in, or `--disable-werror`
to select the default explicitly.

Required software on Windows (experimental CMake build):

* [CMake](https://cmake.org) 3.18 or later.
* Visual Studio 2022, or the Build Tools for Visual Studio, with the
  "Desktop development with C++" workload (MSVC with C++17 support).

No other library is needed on Windows: BLAS and LAPACK are replaced by the
internal version, and parallel runs use the embedded thread-MPI. Running the
regression tests also needs a bash shell (e.g. Git Bash).

Suggested software on Linux and macOS (libraries are checked by `./configure`
and enabled if available):

* An external MPI library for distributed-memory parallel simulations, matching the MPI implementation used by your MD code. Serial builds can instead use embedded thread-MPI for local ranks; see [MPI runtime selection](src/mpiwrap/README.md).
* Optimized blas and lapack libraries (e.g. OpenBLAS or MKL). They are automatically replaced by an internal version if not available. They only make a difference for actions working on large matrices (e.g. DIAGONALIZE, INVERT_MATRIX or dimensionality reduction): the internal version is as fast as an optimized library for small matrices and faster than the reference netlib implementation.
* [Zlib library](https://zlib.net/) to use compressed data files.
* [HDF5 library](https://www.hdfgroup.org/solutions/hdf5/) to read and write tables in HDF5 files (archives `.hpa` or `.h5.tar`, and single `.h5` files).
* [FFTW library](https://www.fftw.org/) for FOURIER_TRANSFORM (`fourier` module).
* [Chemfiles library](https://chemfiles.org/) to read more file formats in `plumed driver` and in the MOLINFO action (only used if requested with `--enable-libchemfiles`).
* [MkDocs](https://www.mkdocs.org) to build the user manual (Python requirements are listed in `new-manual/requirements.txt`).
* [Doxygen](https://www.doxygen.nl) to build the developer manual. Doxygen might need:
  * [Graphviz](https://www.graphviz.org) to show class hierarchy in
    developer manual.
* For the modules that run on GPUs (Linux only): the CUDA toolkit (nvcc), or ROCm 6.2 or later (hipcc),
  for `gpu_cuda_hip` and `gpu_voronoi`; the NVIDIA HPC SDK (nvc++) for `gpu_openacc`.
* Python 3.8 or later for building separate extensions during a source build or against
  an installed PLUMED.

MPI runtimes and optional packages
---------------------------------

A serial-built PLUMED kernel can use the MD code's MPI through injection or a
runtime provider, without rebuilding PLUMED. Embedded thread-MPI is available
through the explicit `--tmpi-threads N` launcher. See the
[MPI wrapper documentation](src/mpiwrap/README.md) for runtime selection,
`plumed mkmpi`, compatibility requirements and current limitations.

This also allows one base `plumed` conda package with small optional
`plumed-mpi` variants for MPICH and Open MPI, rather than separate full PLUMED
builds. Our [conda recipes](conda/README.md) prototype and test that layout;
this does not change conda-forge's current packages.

Modules and plugins
-------------------

The source code is organized in modules, one for each directory of `src`.
The `type:` field in each module's `module.yml` says when it is compiled:

* `always` covers the basic infrastructure, such as `core` and `tools`.
* `default-on` modules are selected when their declared requirements are usable
  and they have not been disabled.
* `default-off` modules are considered under `all`, when explicitly requested,
  or when required by another selected module. This category is available for
  future opt-in modules.

The current source tree has no `default-off` modules, so plain
`./configure` selects the same modules as `./configure --enable-modules=all`.

The same YAML file declares native module dependencies in `use:`, required
library features in `requires:`, and separate build placement in `placement:`.
See the [declaration reference](conda/module-options.md).

    ./configure --enable-modules=+pycv         # keep defaults and require pycv
    ./configure --enable-modules=-kenref       # keep other defaults and omit KEnRef
    ./configure --enable-modules=all           # consider every module
    ./configure --enable-modules=none:+pycv    # always-enabled modules, pycv and its dependencies
    ./configure --with-module-placement=fourier=kernel

A plain source build and the Conda packages use the same default split.
Modules with additional external libraries use separate extensions, such as
`plumed-ext-fourier` in Conda. Native toolchain checks select usable CUDA, HIP,
OpenACC and Python modules. OpenACC always needs a separate library, and the
Python extension is built for one interpreter version.

Use `plumed config module fourier` to check if Fourier is built into the
kernel. Check a separately installed copy with
`plumed --load-module=fourier modules --has fourier`. By default
(`PLUMED_AUTOLOAD=AUTO`), requesting an action or command loads its installed extension.
Use `LOAD MODULE=fourier` in the input or pass `plumed --load-module=fourier`
before the command-line tool to load it explicitly. Set `PLUMED_AUTOLOAD=0`
for explicit loading only or `PLUMED_AUTOLOAD=1` to load all installed
extensions at startup.
See [extension builds and loading](extensions/README.md).

Plugins are your own actions, compiled separately and loaded at run time with the
`LOAD` action: a C++ file with an action can be compiled with `plumed mklib MyCV.cpp`
and loaded with `LOAD FILE=MyCV.so` (or `plumed --load MyCV.so` for the command line
tools), or loaded directly with `LOAD FILE=MyCV.cpp`, which compiles it when PLUMED
starts (a C++ compiler is needed in both cases). This also works with the Python
wheels on Linux and macOS, but not on Windows.

Python package and other packages
---------------------------------

The Python package, including a basic PLUMED kernel and the `plumed` command,
can be installed with

    python -m pip install plumed

Wheels are available for Linux (x86_64 and aarch64), macOS (Intel and Apple
Silicon) and Windows (x86_64). They are compiled without MPI libraries and
OpenMP, and include HDF5 and chemfiles; see [PLATFORMS.md](PLATFORMS.md) for the features
available on each platform and [python/README.rst](python/README.rst) for the
package itself.
PLUMED is also distributed by several package managers (see the badges above),
e.g. `conda install -c conda-forge plumed` on Linux and macOS; the features of
the conda packages are also described in [PLATFORMS.md](PLATFORMS.md).

Quick compilation instructions
------------------------------

See the [installation tutorial](https://www.plumed-tutorials.org/lessons/20/001/data/NAVIGATION.html) for the full guide.
Quick instructions for Linux and macOS (for Windows, see [below](#windows)):

    umask 022
    ./configure --prefix=$HOME/opt
    make
    make doc # optional
    make test # optional

After `make doc`, the next `make install` copies the generated documentation.

User documentation can be found at `new-manual/site/index.html`.
Developer documentation can be found at `developer-doc/html/index.html`.
[Pre-compiled documentation](https://www.plumed.org/doc) is available online, so this is only required
if you are working with a modified version of the code!

On Linux, `configure` enables `--enable-rpath` by default: the installed library
directory and the nonempty directories in `LIBRARY_PATH` are recorded in the
executables and shared libraries, so installations in nonstandard prefixes can
run without setting `LD_LIBRARY_PATH`. Use `--disable-rpath` to opt out.
`RUNPATH` is preferred, so `LD_LIBRARY_PATH` can override the installed libraries
when testing a build with `source sourceme.sh`. Older linkers that only support
`RPATH` instead give the installed libraries precedence; `configure` warns in
that case. This option remains disabled on macOS.

In order to run PLUMED without installing it you should type `source sourceme.sh`. However,
we recommend installing PLUMED.
To install it in `$HOME/opt` (directory should be set during `./configure`):

    make install

For a system-wide prefix, run `make` as your normal user. Once it succeeds,
`sudo make install` copies the prepared files using standard system utilities.
The compiler, Python and any extension toolchains only need to be available for
the build. Rerun `make` after source or build-option changes to refresh the
prepared files. For packages, use `make install DESTDIR=/absolute/staging/path`
with the final prefix already set by `./configure`.

Now you will be able to run plumed using e.g.

    plumed help

If you compiled your own documentation, paths to the installed documentation can be found with command `plumed info --user-doc`.

A sample modulefile with environment variable will be placed in
`$HOME/opt/lib/plumed/modulefile`. This can be useful if you want to
install multiple PLUMED versions side by side and select them with env modules.

### Windows

On Windows, PLUMED is compiled with the experimental CMake build
(`CMakeLists.txt`), from a command prompt or PowerShell where `cmake` is
available (e.g. the Developer PowerShell for Visual Studio):

    cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
    cmake --build build --config Release --parallel
    cmake --install build --prefix <prefix>

Then `<prefix>\bin\plumed.exe help` runs PLUMED. Useful options, passed to the
first command:

* `-DPLUMED_SHARED_KERNEL=ON`: build a shared kernel (`plumedKernel.dll`) that
  can be loaded at run time (`PLUMED_KERNEL`, Python package), instead of a
  static one to be linked into an MD code;
* `-DPLUMED_MODULES=...`: the modules to compile, with the syntax of
  `./configure --enable-modules` (e.g. `+ves:+funnel`, or `all`). The modules
  that need a library or toolchain unsupported by this build are skipped
  during automatic selection. An explicit request for one reports the
  missing capability;
* `-DPLUMED_MSVC_DEBUG_INFO=ON`: function names in the stack trace of error
  messages.

A subset of the regression tests is run from Git Bash with
`.ci/windows-regtests serial` (and `mpi`, with the embedded thread-MPI, and
`modules`, for optional modules in a build with `-DPLUMED_MODULES=all`). The
script expects `build/plumed.exe`, as produced by the Ninja generator (add
`-G Ninja` to the first command, in the Developer PowerShell). If you only need
PLUMED from Python or the `plumed` command line tools, `python -m pip install plumed`
is simpler.
