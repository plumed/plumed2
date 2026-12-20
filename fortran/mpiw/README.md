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
When using both interface modules in one scope, import
`plumed_mpi_provider_ptr` from only one of them with `use, only:`.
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

## AmberTools 26 rc7 example

Apply [sander.patch](sander.patch) as the typed Fortran alternative to the C
injection patch used by the [MD integration test](../../.ci/md-integration/README.md#ambertools-sander).
Prepare one Fortran source file containing both the typed `plumed_module` and
the optional provider. Vendor that source along with the PLUMED `Plumed.h`
as directed by the integration test. The bundle generation is only needed
when preparing or updating the vendor copy.

```sh
python3 fortran/mpiw/generate_fortran_provider.py --with-procedural-interface \
  /path/to/amber/AmberTools/src/sander/Plumed_f90.F90
patch -d /path/to/amber -p1 < fortran/mpiw/sander.patch
```

The patch imports the typed `plumed_f_gcmd` overloads in `runmd.F90`. It passes
positions and forces with their `3 × N` shape via Fortran sequence association,
bounded mass and charge sections, and the scalar `ener%pot%tot`. The updated
wrapper header supplies the safe-pointer entry points used by the typed module.
Configure Amber with `-DPLUMED_MPIW_FORTRAN=ON` to enable provider injection just
after `plumed_f_gcreate` in MPI builds. With the option off, the patched code
uses the typed PLUMED interface and the kernel's usual MPI selection. Amber's
CMake configuration can use explicit MPI include and library paths with
`MPI_SKIP_COMPILER_WRAPPER=TRUE`.

## Regenerate the provider

When changing the MPIW manifest or the Fortran template, regenerate the
checked-in file from the PLUMED source tree.

```sh
make -B -C fortran
```
