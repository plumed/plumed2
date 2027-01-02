Platforms and features
======================

PLUMED can be installed in three ways:

* a **standard build** from the sources, compiled with `./configure` and `make`
  on Linux and macOS (the official build system), or with CMake and Visual Studio
  on Windows (experimental);
* the **Python package** (`pip install plumed`), whose wheels bundle a PLUMED
  kernel and the `plumed` command;
* the **conda packages**.

The tables below summarize which features are available in each case. A feature
marked as "no" is not compiled in, and the related actions or command line tools
report an error when they are used. The features of an installed PLUMED are
listed by `plumed config show`. How to install PLUMED is explained in
[README.md](README.md#quick-compilation-instructions) and the
[installation tutorial](https://www.plumed-tutorials.org/lessons/20/001/data/NAVIGATION.html).

Standard builds
---------------

| | Linux | macOS | Windows |
|---|---|---|---|
| Build system | `./configure` and `make` | `./configure` and `make` | CMake and Visual Studio (experimental) |
| Libraries | shared kernel, static archive, wrapper library | same | static kernel (to be linked into an MD code), or shared kernel with `-DPLUMED_SHARED_KERNEL=ON` |
| Modules (see [README.md](README.md#modules-and-plugins)) | any (`--enable-modules`) | any, except the GPU ones | C++ modules with supported dependencies and kernel placement (`-DPLUMED_MODULES`) |
| Separate extensions (built with the kernel or with `--with-extension-base`, activated with `LOAD MODULE`; building them needs Python 3.8 or later) | yes | yes | no |
| GPU modules `gpu_cuda_hip` and `gpu_voronoi` (CUDA with nvcc, or HIP with hipcc and `--enable-hip`), in the kernel or as extensions | yes | no | no |
| GPU module `gpu_openacc` (OpenACC, nvc++ of the NVIDIA HPC SDK), as an extension only | yes | no | no |
| `pycv` (Python collective variables), for one Python version, as an extension or in the kernel | yes | yes | no |
| MPI | external MPI library, or embedded thread-MPI | same | embedded thread-MPI only |
| OpenMP | yes | yes (with Apple clang, needs libomp) | no |
| Expressions compiled with asmjit | yes (x86_64 and 64 bit ARM) | yes | yes |
| Optional libraries (BLAS/LAPACK, zlib, HDF5, FFTW, chemfiles, LibTorch, metatomic, ...) | yes, if found or requested | same | HDF5 and chemfiles (`-DPLUMED_ENABLE_HDF5=ON`, `-DPLUMED_ENABLE_CHEMFILES=ON`); internal BLAS and LAPACK |
| Plugins, i.e. your own actions (`LOAD`, `plumed --load`, `plumed mklib`), `PLUMED` action with `KERNEL` | yes | yes | no |
| Shared kernel loaded at run time (`PLUMED_KERNEL`, Python package) | yes | yes | yes, with `-DPLUMED_SHARED_KERNEL=ON` |
| Patching MD codes (`plumed patch`) | yes | yes | no |
| Tools written as shell scripts | yes | yes | no |
| Running external programs | yes | yes | no |
| Python package compiled from the sources | yes | yes | yes |
| Stack trace in error messages | yes | yes | yes (function names need the debug information, e.g. `-DPLUMED_MSVC_DEBUG_INFO=ON`) |
| File names with non-ASCII characters | yes | yes | yes (passed to the kernel as UTF-8; some contributed modules only support the system code page) |
| Regression tests (`make test`) | all | all | a subset, run with a script (`.ci/windows-regtests`) |

The modules with a `toolchain:` field in their `module.yml` (the GPU modules, compiled by another compiler, and `pycv`,
compiled for one Python version) are selected when configure finds their dependencies.
The continuous integration,
whose machines have no GPU, compiles `gpu_cuda_hip` and `gpu_voronoi` with CUDA 12.9 and 13.5 (in the kernel and as
extensions) and with ROCm 6.2.4 and 7.2.4 (in the kernel), and runs their tests that do not need a GPU; it compiles
`gpu_openacc` with the NVIDIA HPC SDK 26.9 for the CPU (`ACCTARGET=host`) and runs its tests there. The results on
GPUs are checked by hand; the module pages list the versions that were tested.


Python wheels
-------------

All the wheels are built from the same sources with the same choice of modules
and libraries (HDF5, chemfiles and zlib are linked statically and their symbols are
not exported, so that they do not interfere with other copies of them loaded in
the same process, e.g. by h5py or by an MD code), so that a simulation input gives the same results on every
platform. They are meant to analyze data from Python and to run small
simulations; for production runs coupled to an MD code, use a standard build
(or a conda package) configured for your machine.

| | Linux x86_64, aarch64 | macOS x86_64, arm64 | Windows x86_64 |
|---|---|---|---|
| Minimum OS | glibc 2.17 (manylinux2014) | macOS 10.15 (Intel), 11.0 (Apple Silicon) | 64 bit Windows |
| Python | CPython 3.11 and later | CPython 3.11 and later | CPython 3.11 and later |
| Kernel built with | `./configure` and `make`, GCC | `./configure` and `make`, Apple clang | CMake, Visual Studio (static C/C++ runtime) |
| Modules (see [README.md](README.md#modules-and-plugins)) | supported `always` and `default-on` modules | same | same |
| GPU modules, `pycv`, modules built separately (extensions) | no | no | no |
| Expressions compiled with asmjit | yes | yes | yes |
| Parallelism | embedded thread-MPI (`--tmpi-threads N`); no MPI library, no OpenMP | same | same |
| BLAS and LAPACK | internal | internal | internal |
| HDF5 tables (`.hpa`, `.h5`), more trajectory formats with chemfiles (driver `--itraj`, GROMACS `.tpr` files) | yes | yes | yes |
| Compressed files (zlib) | yes | yes | yes |
| FFTW | no | no | no |
| Python interface (`Plumed`, `InputBuilder`, I/O helpers) | yes | yes | yes |
| `plumed` command line tools written in C++ (`driver`, `sum_hills`, ...) | yes | yes | yes |
| Tools written as shell scripts (`plumed patch`, `config`, `mklib`, `newcv`, ...) | yes | yes | no |
| Plugins, i.e. your own actions (`LOAD`, `plumed mklib`; compiling them needs a C++ compiler) | yes | yes | no |
| Running external programs (e.g. `MOLINFO` selections with `PYTHON_BIN`) | yes | yes | no |
| Stack trace in error messages | yes | yes | without function names (no debug information) |
| File names with non-ASCII characters | yes | yes | yes |
| Linking C/C++ programs to the bundled kernel | yes (headers, `compile_options.sh`, pkg-config) | same | C interface only (`plumedKernel.lib`, pkg-config) |

Windows on ARM, 32 bit systems and Linux distributions based on musl (e.g.
Alpine) have no wheels: there, `pip` builds the package from the sources.
The Python package can also be installed without its kernel and used with a
kernel from a standard build (see [python/README.rst](python/README.rst)).

Conda packages
--------------

The recipes in the [conda](conda/README.md) directory build these packages
from the same sources, for the `plumed` channel:

* `plumed`: the kernel, the wrappers, the headers and the `plumed` command;
* `plumed-mpi` (optional): an MPICH or Open MPI provider for the same kernel,
  and the `plumed-mpi` executable;
* `py-plumed`: the Python interface, using the kernel of `plumed`;
* `plumed-mklib` (optional): a C++ compiler and the scripts to compile your own actions;
* `plumed-ext-<module>` (optional): a separately built module for that kernel,
  such as `plumed-ext-fourier`, `plumed-ext-gpu-cuda-hip` or `plumed-ext-pycv`.
  Request an action to load its installed extension on demand, or activate
  the module explicitly with `LOAD MODULE=...`.

The `plumed` package is the same with or without the optional packages: installing or removing one of them
does not change the kernel.

| | Linux x86_64, aarch64 | macOS x86_64, arm64 | Windows |
|---|---|---|---|
| Packages | `plumed`, `plumed-mpi`, `py-plumed`, `plumed-mklib`, `plumed-ext-<module>` | same | none (use the Python wheels or a standard build) |
| Kernel built with | `./configure` and `make`, conda compilers | same | |
| Libraries | shared kernel, wrapper library (no static archive) | same | |
| Modules (see [README.md](README.md#modules-and-plugins)) | kernel-placed modules in `plumed`; separately placed modules as `plumed-ext-<module>` | same | |
| GPU modules | `plumed-ext-gpu-cuda-hip` and `plumed-ext-gpu-voronoi` (NVIDIA GPUs, CUDA 12.9 or 13.0, one at a time); `plumed-ext-gpu-openacc` (x86_64 only; NVIDIA GPUs, or the CPU) | no | |
| `pycv` | `plumed-ext-pycv`, for Python 3.11 to 3.15 | same | |
| MPI | embedded thread-MPI; MPICH or Open MPI with `plumed-mpi`, without rebuilding the kernel | same | |
| OpenMP | yes | yes (llvm-openmp) | |
| Expressions compiled with asmjit | yes | yes | |
| BLAS and LAPACK | from conda (`libblas`, `liblapack`) | same | |
| Compressed files (zlib) | shared Conda `libzlib` | same | |
| HDF5 files | `plumed-ext-hdf5` (HDF5 1.14 and 2.x builds) | same | |
| Fourier (FFTW) | `plumed-ext-fourier` | same | |
| Chemfiles (`plumed driver --itraj`), including GROMACS TPR files | private, statically linked Chemfiles | same | |
| Python interface | `py-plumed`, CPython 3.11 and later | same | |
| Plugins, i.e. your own actions (`LOAD`, `plumed mklib`; compiling them needs a C++ compiler, e.g. from `plumed-mklib`) | yes | yes | |
| Patching MD codes (`plumed patch`) and tools written as shell scripts | yes | yes | |
| Linking C/C++ programs and MD codes | yes, as with a standard build | same | |

The packages on [conda-forge](https://anaconda.org/conda-forge/plumed)
(`conda install -c conda-forge plumed`) are built from a separate recipe, and
their features can differ: at the moment, each MPI implementation (`nompi`,
`mpich`, `openmpi`) has its own build of the whole kernel, and HDF5 and
chemfiles are not included.
