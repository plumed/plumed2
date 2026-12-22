# Fortran MPI provider

Compile [plumed_mpiw_provider.f90](plumed_mpiw_provider.f90) with the
application's MPI Fortran compiler. The file embeds the MPIW provider and
the legacy external injection routines. It uses the installation's standard
`mpi_f08` module and compiles without a C or C++ MPI compiler, vendor headers,
or source generation.

```sh
mpifort -c fortran/mpiw/plumed_mpiw_provider.f90
```

Link that object with the application and its existing PLUMED wrapper. The
provider uses Fortran 2008 with TS 29113, which is part of Fortran 2018, to
pass MPI choice buffers and interoperate with the kernel. The source requires
the usual 32-bit default integers and Fortran MPI handles supported by
`setMPIFComm`. Compile the provider with default integer kinds so the MPI
module interfaces match. The application controls MPI initialization and finalization.
Construct the provider on the application's initialization thread.
Keep the provider code loaded throughout the lifetime of the PLUMED objects
that use it.

The descriptor's MPIW functions and constants come from the same manifest as
the native adapter. It translates
MPI handles, statuses, and sentinels through `mpi_f08`. Pass application
communicators with `setMPIFComm` using an integer handle from `use mpi` or
`mpif.h`, or the `MPI_VAL` component of an `mpi_f08` communicator. Use the C
provider and `setMPIComm` for application communicators obtained through the C
bindings. The Fortran provider leaves process startup and finalization to
the application and supports the same callback-free surface as the C
injection adapter.

## Compiler and MPI compatibility

Use the provider with the same Fortran compiler and MPI installation as the
host. The MPI installation must supply `mpi_f08` for that compiler, even when
the host gets its communicator through `use mpi` or `mpif.h`. The legacy PLUMED
callers and the typed procedural interface can still compile as Fortran 2003.
The MPIW status layout uses byte offsets on platforms with the usual flat
C address space.

| GNU Fortran | Open MPI | Verified |
| --- | --- | --- |
| 9.4 | 4.0.3 | Linux ARM64 provider tests on one and four ranks. Amber bundle compilation in serial and MPI modes. |
| 11.4 | 4.1.2 | Linux ARM64 provider tests on one and four ranks. Amber bundle compilation in serial and MPI modes. |
| 13.5 | 4.1.6 | Linux ARM64 compilation of the provider, both PLUMED interfaces and the test programs. |
| 15.3 | 5.0.10 / 5.0.11 | Linux and macOS ARM64 provider tests on one and four ranks. AmberTools 26 rc7 MPI build and numerical checks on macOS with one, two and four ranks. |

These are tested toolchain combinations. The earliest compiler tested is
GNU Fortran 9.4. The provider has no GNU-specific source directives.

The provider copies MPI request and status arrays using the size of one
interoperable element and the number of elements. This works with compilers
that still apply the earlier rules for the argument to `c_sizeof`.
[GCC PR 106500](https://github.com/gcc-mirror/gcc/commit/ded646c91d2c0fb908faf6fa8fe1df0d7df49d16)

## Legacy and object callers

For an external legacy caller, call `plumed_f_inject_mpi_provider(handle, status)`
after `plumed_f_create` or `plumed_f_ginject_mpi_provider(status)` after
`plumed_f_gcreate`. The helpers have an integer output argument. They check
command API 13 before injection. Status 1 means the command succeeded.
Statuses -1, -2, and -3 indicate an older kernel API, an invalid PLUMED
object, and a provider construction failure, respectively. Continue with
the existing `setMPIFComm` and initialization calls. Native-MPI PLUMED
kernels accept the command and keep using their linked MPI.

Module callers can import `plumed_f_mpi_implementation` from
`plumed_mpiw_provider` and pass its result to the same command as in C.
After creating the global handle or the F08 object and checking the
command API version, use the matching overload.

```fortran
call plumed_f_gcmd('injectMPIImplementation'//c_null_char, plumed_f_mpi_implementation())
call pl%cmd('injectMPIImplementation', plumed_f_mpi_implementation())
```

`plumed_f_cmd` provides the equivalent overload for a procedural handle.
The F08 `cmd` accepts an optional `plumed_error`. To diagnose provider
construction errors before calling PLUMED, pass a character argument to
`plumed_f_mpi_implementation` and use `c_associated(provider%ptr)` on its result.
The module overloads supply the provider type to the kernel's type check.
When using both interface modules in one scope, use an `ONLY` clause to import
`plumed_mpi_provider_ptr` from a single module.
The [Fortran interface reference](../README.md) covers object lifetime and
retained arguments.

## Run the checks

Use the kernel and `libplumedWrapper.a` from an MPI-independent PLUMED build.
Set `MPIFC` and `MPIEXEC` to select the matching compiler and launcher if needed.
Set `FCFLAGS` to choose compiler options. The default is `-O2`.
Arguments after the wrapper archive are passed to the launcher.

```sh
bash regtest/basic/rt-mpiwrap-api/check-fortran-provider.sh \
  /path/to/libplumedKernel.so /path/to/libplumedWrapper.a
```

The checks compile and link the provider and all hosts with `mpifort`, disable
runtime provider discovery, and run on one and four ranks. The four-rank inputs
split the world into two communicators with different coordinates and verify
the resulting bias and forces. The legacy checks exercise direct array
passing, explicit `c_loc` calls, and module overloads. The transport check uses
the provider's `MPI_Sendrecv` and `MPI_Get_count` callbacks.

The public MPIW regression uses a Fortran host and a C++ test driver compiled
with the ordinary C++ compiler. A test module supplies `MPI_ERR_IN_STATUS`
and a per-request truncation error after native MPI completes the requests.
This checks both conversion layers even on MPI releases whose Fortran bindings
drop outputs after an actual truncation. It also checks the `Reduce_scatter`
count-array extent for groups of two and three ranks and compares the results
against native Fortran MPI.

```sh
bash regtest/basic/rt-mpiwrap-api/check-fortran-provider-completion.sh \
  /path/to/libplumedKernel.so /path/to/libplumedWrapper.a
```

## AmberTools 26 rc7 example

The [sander patch](sander.patch) is the typed Fortran alternative to the C
injection patch used by the [MD integration test](../../.ci/md-integration/README.md#ambertools-sander).
When preparing the vendor copy, take both `Plumed_f90.F90` and `Plumed.h` from
the same PLUMED revision. The Fortran file contains the typed `plumed_module`
and the optional provider. The header supplies the safe-pointer entry points
used by the typed module. Keep these files in `AmberTools/src/sander`.

```sh
python3 fortran/mpiw/generate_fortran_provider.py --with-procedural-interface \
  /path/to/amber/AmberTools/src/sander/Plumed_f90.F90
cp src/wrapper/Plumed.h /path/to/amber/AmberTools/src/sander/Plumed.h
patch -d /path/to/amber -p1 < fortran/mpiw/sander.patch
```

The Amber build compiles the vendored `.F90` with its existing Fortran
compiler and preprocessing flags. Python is used only to prepare the vendor
copy.

The patch imports the typed `plumed_f_gcmd` overloads in `runmd.F90`. It passes
positions and forces with their `3 × N` shape via Fortran sequence association,
bounded mass and charge sections, and the scalar `ener%pot%tot`.
Configure Amber with `-DPLUMED_MPIW_FORTRAN=ON` to enable provider injection just
after `plumed_f_gcreate` and before `setMPIFComm` in MPI builds. Sander keeps
ownership of MPI initialization and finalization. Injection through the
Fortran provider requires PLUMED command API 13. With the option off, the
patched code uses the typed PLUMED interface and the kernel's usual MPI
selection. Amber's CMake configuration can use explicit MPI include and
library paths with `MPI_SKIP_COMPILER_WRAPPER=TRUE`.

## Regenerate the provider

When changing the MPIW manifest or the Fortran template, regenerate the
checked-in file from the PLUMED source tree.

```sh
make -B -C fortran
```
