/* +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
   Copyright (c) 2011-2026 The plumed team
   (see the PEOPLE file at the root of the distribution for a list of names)

   See http://www.plumed.org for more information.

   This file is part of plumed, version 2.

   plumed is free software: you can redistribute it and/or modify
   it under the terms of the GNU Lesser General Public License as published by
   the Free Software Foundation, either version 3 of the License, or
   (at your option) any later version.

   plumed is distributed in the hope that it will be useful,
   but WITHOUT ANY WARRANTY; without even the implied warranty of
   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
   GNU Lesser General Public License for more details.

   You should have received a copy of the GNU Lesser General Public License
   along with plumed.  If not, see <http://www.gnu.org/licenses/>.
+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++ */
// PLUMED_NO_HEADER_GUARD
// The separately gated implementation can be included after the declarations.
#ifndef __PLUMED_wrapper_Plumed_h
#define __PLUMED_wrapper_Plumed_h

/*
  This header might be included more than once in order to provide
  the declarations and the definitions. The guard is thus closed before the end of the file
  (match this brace) {
  and a new guard is added for the definitions.
*/

/**
\page ReferencePlumedH Reference for interfacing MD codes with PLUMED

  Plumed.h and Plumed.c contain the external plumed interface, which is used to
  integrate it with MD engines. This interface is very general, and is expected
  not to change across plumed versions. Plumed.c also implements a dummy version
  of the interface, so as to allow a code to be fully linked even if the plumed
  library is not available yet. These files could be directly included in the official
  host MD distribution. In this manner, it will be sufficient to link the plumed
  library at link time (on all systems) or directly at runtime (on systems where
  dynamic loading is enabled) to include plumed features.

  Notice that in PLUMED 2.5 this interface has been rewritten in order to allow
  more debugging features and a better behavior in multithread environments.
  The interface is almost perfectly backward compatible, although it implements
  a few additional functions. See more details below.

  A further improvement has been made in PLUMED 2.8, where the interface has
  been modified to allow dynamic type checking. See more details below.

  Why is Plumed.c written in C and not C++? The reason is that the resulting Plumed.o
  needs to be linked with the host MD code immediately (whereas the rest of plumed
  could be linked a posteriori). Imagine the MD code is written in FORTRAN: when we
  link the Plumed.o file we would like not to need any C++ library linked. In this
  manner, we do not need to know which C++ compiler will be used to compile plumed.
  The C++ library is only linked to the "rest" of plumed, which actually uses it.
  Anyway, Plumed.c is written in such a manner to allow its compilation also in C++
  (C++ is a bit stricter than C). This will
  allow e.g. MD codes written in C++ to just incorporate Plumed.c (maybe renamed into
  Plumed.cpp), without the need of configuring a plain C compiler.

  Plumed interface can be used from C, C++ and FORTRAN. Everything concerning plumed
  is hidden inside a single object type, which is described in C by a structure
  (struct \ref plumed), in C++ by a class (PLMD::Plumed) and in FORTRAN by a
  fixed-length string (CHARACTER(LEN=32)). Obviously C++ can use both struct
  and class interfaces, but the second should be preferred since it will automatically take
  care of objects constructions and destructions. The reference interface
  is the C one, whereas FORTRAN and C++ interfaces are implemented as wrappers
  around it.
  In the C++ interface, all the routines are implemented as methods of PLMD::Plumed.
  In the C and FORTRAN interfaces, all the routines are named plumed_*, to
  avoid potential name clashes. Notice that the entire plumed library
  is implemented in C++, and it is hidden inside the PLMD namespace.

  Handlers to the plumed object can be converted among different representations,
  to allow inter-operability among languages. In C, there are tools to convert
  to/from FORTRAN, whereas in C++ there are tools to convert to/from FORTRAN and C.

  These handlers only contain a pointer to the real structure, so that
  when a plumed object is brought from one language to another,
  it brings a reference to the same environment.

  Moreover, to simplify life in all cases where a single Plumed object is
  required for the entire simulation (which covers many of the practical
  applications with conventional MD codes) it is possible to take advantage
  of a global interface, which is implicitly referring to a unique global instance.
  The global object should still be initialized and finalized properly.
  This global object is obviously not usable in a multithread context. In addition,
  it is difficult to use it in an exception-safe manner, so its usage in C++ is
  allowed but discouraged.

  As of PLUMED 2.5, the interface contains a reference counter that allows
  for a better control of plumed initializations and deallocations.
  This is particularly useful for the C++ interface that now
  behaves similarly to a primitive shared pointer and can be thus copied.
  In other languages, to use the reference counter correctly it is sufficient to
  remember the following rule: for any `plumed_create*` call, there should be a corresponding
  `plumed_finalize` call. More examples can be found below.

  Notice that up to PLUMED 2.8 the reference counter was not thread safe. This is fixed
  when using PLUMED>=2.9 wrappers with a PLUMED>=2.9 kernel.

  The basic method to send a message to plumed is
\verbatim
  (C) plumed_cmd
  (C++) PLMD::Plumed::cmd
  (FORTRAN)  PLUMED_F_CMD
\endverbatim

  To initialize a plumed object, use:
\verbatim
  (C)        plumed_create
  (C++)      (constructor of PLMD::Plumed)
  (FORTRAN)  PLUMED_F_CREATE
\endverbatim

  As of PLUMED 2.5, you can also initialize a plumed object using the following functions,
  that load a specific kernel. The function plumed_create_dlopen2 allows to specify options
  for dlopen. The C++ version accepts an optional argument to this aim.
\verbatim
  (C)        plumed_create_dlopen or plumed_create_dlopen2
  (C++)      PLMD::Plumed::dlopen
  (FORTRAN)  PLUMED_F_CREATE_DLOPEN
\endverbatim

  As of PLUMED 2.8, you can also initialize a plumed object using the following function,
  that loads a kernel from an already loaded shared library. It accepts a handler
  returned by `dlopen`:
\verbatim
  (C)        plumed_create_dlsym
  (C++)      PLMD::Plumed::dlsym
  (FORTRAN not allowed)
\endverbatim

  To finalize a plumed object, use
\verbatim
  (C)        plumed_finalize
  (C++)      (destructor of PLMD::Plumed)
  (FORTRAN)  PLUMED_F_FINALIZE
\endverbatim

  To access to the global-object, use
\verbatim
  (C)        plumed_gcreate, plumed_gfinalize, plumed_gcmd
  (C++)      PLMD::Plumed::gcreate, PLMD::Plumed::gfinalize, PLMD::Plumed::gcmd
  (FORTRAN)  PLUMED_F_GCREATE, PLUMED_F_GFINALIZE, PLUMED_F_GCMD
\endverbatim

  To check if the global object has been initialized, use
\verbatim
  (C)        plumed_ginitialized
  (C++)      PLMD::Plumed::ginitialized
  (FORTRAN)  PLUMED_F_GINITIALIZED
\endverbatim

  Notice that when using runtime binding the plumed library might be not available.
  In this case, plumed_create (and plumed_gcreate) will still succeed, but a subsequent
  call to plumed_cmd (or plumed_gcmd) would exit. In order to avoid this
  unpleasant situation you have two options.

  First, you can check if plumed library is available before actually creating an object
  using this function:
\verbatim
  (C)        plumed_installed
  (C++)      PLMD::Plumed::installed
  (FORTRAN)  PLUMED_F_INSTALLED
\endverbatim

  Alternatively, as of PLUMED 2.5, you can interrogate the just created plumed
  object using the following function:
\verbatim
  (C)        plumed_valid
  (C++)      PLMD::Plumed::valid
  (FORTRAN)  PLUMED_F_VALID
\endverbatim

  If you want to create on purpose an invalid Plumed object (useful in C++ to postpone
  the loading of the library) you can use `Plumed p(Plumed::makeInvalid());`.

  To know if the global object is valid instead you should use the following function:
\verbatim
  (C)        plumed_gvalid
  (C++)      PLMD::Plumed::gvalid
  (FORTRAN)  PLUMED_F_GVALID
\endverbatim

  To convert handlers between different languages, use
\verbatim
  (C)        plumed_c2f                 (C to FORTRAN)
  (C)        plumed_f2c                 (FORTRAN to C)
  (C++)      Plumed(plumed) constructor (C to C++)
  (C++)      operator plumed() cast     (C++ to C)
  (C++)      Plumed(char*)  constructor (FORTRAN to C++)
  (C++)      toFortran(char*)           (C++ to FORTRAN)
\endverbatim

  As of PLUMED 2.5, when using C or C++ we allow a user to explicitly store a plumed object as
  a void pointer (indeed: that's the only thing contained in a plumed object).
  This might be useful in case you do not want to include the Plumed.h header in some
  of your headers. In order to convert to/from void pointers you can use the following functions
\verbatim
  (C)        plumed_v2c                 (void* to C)
  (C)        plumed_c2v                 (C to void*)
  (C++)      Plumed(void*) constructor  (void* to C++)
  (C++)      toVoid()                   (C++ to void*)
\endverbatim
  Using the functions above is much safer than accessing directly the pointer contained in the \ref plumed struct
  since, when compiling with debug options, it will check if the void pointer actually points to a plumed object.

  As of PLUMED 2.5, we added a reference count. It is in practice possible
  to create multiple `plumed` objects that refer to the same environment.
  This is done using the following functions
\verbatim
  (C)        plumed_create_reference     (from a C object)
  (C)        plumed_create_reference_f   (from a FORTRAN object)
  (C)        plumed_create_reference_v   (from a void pointer)
  (FORTRAN)  plumed_f_create_reference   (from a FORTRAN object)
\endverbatim
  In C++ references are managed automatically by constructors and destructor.
  In addition, you can manually manage them (with care!) using incref() and decref().

  The interface of the FORTRAN functions is very similar to that of the C functions
  and is listed below:

\verbatim
  FORTRAN interface
    SUBROUTINE PLUMED_F_CREATE(p)
      CHARACTER(LEN=32), INTENT(OUT)   :: p
    SUBROUTINE PLUMED_F_CREATE_DLOPEN(path,p)
      CHARACTER(LEN=*),  INTENT(IN)    :: path
      CHARACTER(LEN=32), INTENT(OUT)   :: p
    SUBROUTINE PLUMED_F_CREATE_REFERENCE(r,p)
      CHARACTER(LEN=32), INTENT(IN)    :: r
      CHARACTER(LEN=32), INTENT(OUT)   :: p
    SUBROUTINE PLUMED_F_CREATE_INVALID(p)
      CHARACTER(LEN=32), INTENT(OUT)   :: p
    SUBROUTINE PLUMED_F_CMD(p,key,val)
      CHARACTER(LEN=32), INTENT(IN)    :: p
      CHARACTER(LEN=*),  INTENT(IN)    :: key
      UNSPECIFIED_TYPE,  INTENT(INOUT) :: val(*)
    SUBROUTINE PLUMED_F_FINALIZE(p)
      CHARACTER(LEN=32), INTENT(IN)    :: p
    SUBROUTINE PLUMED_F_INSTALLED(i)
      INTEGER,           INTENT(OUT)   :: i
    SUBROUTINE PLUMED_F_VALID(p,i)
      CHARACTER(LEN=32), INTENT(IN)    :: p
      INTEGER,           INTENT(OUT)   :: i
    SUBROUTINE PLUMED_F_USE_COUNT(p,i)
      CHARACTER(LEN=32), INTENT(IN)    :: p
      INTEGER,           INTENT(OUT)   :: i
    SUBROUTINE PLUMED_F_GLOBAL(p)
      CHARACTER(LEN=32), INTENT(OUT)   :: p
    SUBROUTINE PLUMED_F_GINITIALIZED(i)
      INTEGER,           INTENT(OUT)   :: i
    SUBROUTINE PLUMED_F_GCREATE()
    SUBROUTINE PLUMED_F_GCMD(key,val)
      CHARACTER(LEN=*), INTENT(IN)     :: key
      UNSPECIFIED_TYPE, INTENT(INOUT)  :: val(*)
    SUBROUTINE PLUMED_F_GFINALIZE()
    SUBROUTINE PLUMED_F_GVALID(i)
      INTEGER,           INTENT(OUT)   :: i
\endverbatim

  Almost all C functions have a corresponding FORTRAN function.
  As a simple mnemonic, if you know the name of the C function you can obtain the
  corresponding FORTRAN subroutine by adding `F_` after the `PLUMED_` prefix.
  In addition, all `plumed` objects are replaced by `CHARACTER(LEN=32)` objects
  holding the same information. These pointers basically contain a text representation
  of the stored pointer, that is suitable to be contained in a string.
  Finally, whenever a C function returns a value,
  the corresponding FORTRAN subroutine will have an additional `INTENT(OUT)` parameter
  passed as the its last argument.

  When you compile the FORTRAN interface, wrapper functions are added with several possible
  name manglings, so you should not experience problems linking the plumed library with a FORTRAN file.

\section ReferencePlumedH-exceptions Error handling

  In case an error is detected by PLUMED, either because of some user error, some internal bug,
  or some mistake in using the library, an exception will be thrown. The behavior is different depending if you use
  PLUMED from C/FORTRAN or from C++.

  First of all, notice that access to PLUMED goes through three functions:
  - plumed_create: this, as of PLUMED 2.5, is guaranteed not to throw any exception. If there is a problem, it will
    just return a plumed object containing a NULL pointer
  - plumed_cmd: this function might throw exceptions.
  - plumed_finalize: this is a destructor and is guaranteed not to throw any exception.

  The following discussion concerns all the exceptions thrown by plumed_cmd.

  If you use C/FORTRAN, you will basically have no way to intercept the exception and the program will just terminate.

  If you use C++ and you are calling the C++ interface (e.g. \ref Plumed::cmd), as of PLUMED 2.5 we implemented a complete
  remapping of the exceptions thrown by PLUMED.  This solves both the problems mentioned above. In particular:
  - Instead of throwing an exception, PLUMED will return (using a \ref plumed_nothrow_handler) the details about the occurred error.
  - An equivalent exception will be thrown within the inline PLUMED interface compiled with your MD code.

  As a consequence, you will be able to combine different compilers and avoid stack unwinding in the C layer.
  The host and the kernel still need C++ runtimes that can coexist in the same process.
  On macOS, use the same C++ standard library for both when using exception handling.
  macOS hosts using libstdc++ receive nested exception messages in a single exception by default.

  If you use C++ but you are calling the C interface (e.g. \ref plumed_cmd), then you might be
  able to catch the exceptions thrown by PLUMED. Notice that all the exceptions thrown by PLUMED inherit from std::exception,
  so you might want to catch it by reference. By default, as of PLUMED 2.8 \ref plumed_cmd is redefined as a macro and directly calls
  the \ref Plumed::cmd interface, and thus behaves in an equivalent manner. With previous versions of this header
  one could have encountered problems with stack unwinding performed during exception handling in the C layer.

  Notice that, even if you use \ref Plumed::cmd, if you are loading a kernel <=2.4 any exception generated by PLUMED will
  leak through the C layer. This might lead to undefined behavior. If you are lucky (with some compiler it works!) and
  the exception arrives to C, PLUMED will catch it and rethrow it as it would do if you were using a kernel >=2.5.

  The remapping of exceptions takes care of all the standard C++ exceptions plus all the exceptions raised within
  PLUMED. Unexpected exceptions that are derived from std::exception will be rethrown as std::exception.
  Notice that this implies some loss of information, since the original exception might have been of a different type.
  However, it also implies that the virtual table of the original exception won't be needed anymore. This allows to
  completely decouple the MD code from the PLUMED library.

\section ReferencePlumedH-typesafe Typesafe interface

  Starting with PLUMED 2.8, the `cmd` function of the C++ interface, and the similar function `gcmd`, can be called
  with several interfaces and can perform a typechecking on the passed argument. In particular, the following
  forms are now possible:
\verbatim
  cmd("string",value);        // by value
  cmd("string",&value);       // by pointer
  cmd("string",&value,nelem); // by pointer, specifying the number of elements of the passed array
  cmd("string",&value,shape); // by pointer, specifying the shape of the passed array
\endverbatim
  The `nelem` and `shape` arguments are used by PLUMED to check that the user
  provided enough elements. If nelem is provided, the check is done on the flatten array, whereas if shape
  is passed a more thorough check is performed controlling each of the dimensions of the array.
  In addition to this, the type of the pointer (or of the value) is checked at runtime.

  All these checks are only implemented if the PLUMED library is recent (>=2.8). However, it will still be
  possible to load at runtime an older PLUMED library (<=2.7). For this reason, it is still compulsory
  to pass the correct types to the `cmd` function, also when the argument is passed by value.
  Type conversions are only performed between pointers and only in ways compatible with
  what is allowed in C++ (e.g., `const void*` cannot be converted to `void*`, but `void*` can
  be converted to `const void*`).

  Type checks can be disabled by setting `export PLUMED_TYPESAFE_IGNORE=yes` at runtime.

  Typechecks are also enabled in the C interface (plumed_cmd). This function is replaced with a macro by default.
  In particular:
  - If the C interface is used in C++ code, it calls the C++ interface. Can be disabled with `-D__PLUMED_WRAPPER_CXX_BIND_C=0`.
  - If the C interface is used in C code and compiled with a C11 compiler, it uses _Generic to pass type information.
    Can be disabled using `-D__PLUMED_WRAPPER_C_TYPESAFE=0`.

\section ReferencePlumedH-2-11 New in PLUMED 2.11

  A kernel built without a direct MPI dependency can use the MPI implementation
  supplied by its host. The host adapter is opt-in and uses the existing command
  interface: command API version 13 adds `injectMPIImplementation`, while the
  kernel symbol table remains version 4. Query `getApiVersion` before sending
  this command to an older kernel.

  Command API version 14 adds `setEvaluationMode` for context before preparation:
  0 is normal, 1 requests auxiliary forces with the normal force STRIDE, and 2
  requests a full auxiliary potential including off-stride biases. Modes 1/2
  freeze model history and never denote a coordinate exchange. Set the mode
  before preparation and restore mode 0 after evaluation (also on failure).
  Mode 1 uses `performCalcNoUpdate`; mode 2 uses `performCalcNoForces`.
  Ordinary commands in mode 0 retain their existing semantics. This optional
  capability is not a marker for action fixes backported to older releases.

  Command API version 15 adds `getWork`, used after `calc` like `getBias`: it
  returns the work done on the system by the time dependence of the biases,
  accumulated since the start of the simulation (the sum of the `work` components
  of the actions). A conserved energy is then the energy of the MD code, plus the
  kinetic energy, plus `getBias`, minus `getWork` (plus the thermostat terms).

\verbatim
  #define __PLUMED_WRAPPER_MPI_HOST_ADAPTER 1
  #include <mpi.h>
  #include "Plumed.h"

  // The host owns MPI initialization and finalization.
  plumed p = plumed_create();
  int api = 0;
  plumed_cmd(p, "getApiVersion", &api);
  if (api >= 13) {
    plumed_cmd(p, "injectMPIImplementation", plumed_mpi_implementation());
  }
  MPI_Comm comm = MPI_COMM_WORLD;
  plumed_cmd(p, "setMPIComm", &comm);
\endverbatim

  Inject after creating the object and before communicator setup or other MPI
  use. Selection applies to every object in that loaded kernel, including rank
  threads. Inject for each new object because destroying the last object may
  unload the kernel. A directly MPI-linked kernel ignores injection and must
  already use a compatible MPI runtime.

  The returned `plumed_mpi_provider` descriptor and its data are copied during
  installation; the provider's functions and constant-accessor code are borrowed
  and must remain loaded while the kernel uses them. C++ ABI types have stable
  identity in `PLMD::mpiwrap`. Each host accessor is always static inline,
  independent of `__PLUMED_WRAPPER_EXTERN`, so multiple host translation units
  may enable it. Private adapter helpers honor the optional anonymous namespace.

  The first installed provider is retained, including its functions, constants
  and metadata. Every repeated descriptor is validated and accepted unless its
  ABI major or known native representation conflicts: execution as processes
  or threads, handle sizes, status size/offsets, or Fortran integer representation.
  Accepted additive ABI minor differences, different shim addresses, function
  sets and optional metadata do not replace or extend that first table. A
  missing function remains unavailable. Matching representations do not prove
  shared MPI runtime identity; the caller must supply compatible communicators.

  MPI adapter build controls are numeric:
  - `__PLUMED_WRAPPER_MPI_HOST_ADAPTER` defaults to 0; set it to 1 for the local
    `plumed_mpi_implementation()` accessor. Explicit 0 disables it.
  - `__PLUMED_WRAPPER_MPI_PROVIDER_ADAPTER` defaults to 0; set it to 1 for a
    standalone provider with an exported, unmangled factory. It uses the same
    generated adapter and requires no PLUMED library dependency.
  - `__PLUMED_WRAPPER_MPI_GROMACS_VERSION` overrides the numeric host `GMX_VERSION`
    for GROMACS thread-MPI (2026.0 is 20260000). The host bindings must be included
    first; an unknown version or one older than 2026.0 is rejected.

  Communicators retain their pointer-only interface: pass `&comm`, preserving
  const storage where appropriate. Local communicator classification is separate
  from the existing generic type checks and dedicated provider type tag:
  - `__PLUMED_WRAPPER_C_MPI_COMM_CHECK` defaults to 1 within the existing C11
    typesafe interface, and classifies when MPI declarations are visible.
  - `__PLUMED_WRAPPER_CXX_MPI_COMM_CHECK` defaults to
    `__PLUMED_WRAPPER_CXX_ANONYMOUS_NAMESPACE`. Shared public C++ classes thus
    default to unchecked communicator classification, allowing MPI-aware and
    MPI-unaware translation units to coexist. Anonymous wrappers default to
    checking when MPI declarations are visible.
  - Explicit shared C++ checking requires MPI declarations before this header
    and consistent declarations/options throughout the application. Missing
    declarations are diagnosed. This control is inactive when the C++ wrapper
    is disabled with `__PLUMED_WRAPPER_CXX=0`. Set either numeric control to 0 to
    disable its communicator classification; generic and provider type checks
    remain active.

  C99, explicitly erased void pointers, and legacy callers without communicator
  annotations remain unchecked. Old kernels ignore the new annotations; new
  kernels still accept correct legacy communicator pointers. Python marks
  ordinary values as incompatible communicator storage, retaining its recognized
  `mpi4py.MPI.Comm` and null paths. No MPI build dependency is added to Python.

\section ReferencePlumedH-2-5 New in PLUMED 2.5

  The wrappers in PLUMED 2.5 have been completely rewritten with several improvements.
  The interface is almost perfectly backward compatible, although the behavior of C++ constructors
  has been modified slightly.
  In addition, a few new functions are introduced (explicitly marked in the documentation).
  As a consequence, if your code uses some of the new functions, you will not be able
  to link it directly with an older PLUMED library (though you will still be able to load
  an older PLUMED library at runtime). In addition, the reference counter changes slightly
  the behavior of the C++ methods used to interoperate with C and FORTRAN.

  An important novelty is in the way the runtime loader is implemented.
  In particular, the loader works also if the symbols of the main executable are not exported.
  The proper functions from the kernel are indeed searched explicitly now using `dlsym`.

  Some additional features can be enabled using suitable environment variables. In particular:
  - `PLUMED_LOAD_DEBUG` can be set to report more information about the loading process.
  - Since version 2.10, the runtime wrapper (including `libplumedWrapper.a`) opens
    the kernel with `RTLD_LOCAL` by default so multiple PLUMED versions can coexist
    in one process. Set `PLUMED_LOAD_NAMESPACE=GLOBAL` before creating a runtime
    wrapper client if the kernel's symbols need to be globally visible.
  - `PLUMED_LOAD_NODEEPBIND` can be set to load the PLUMED kernel in not-deepbind mode. Deepbind
    mode implies that the symbols defined in the library are preferred to other symbols with the same name.
    Only works on systems supporting `RTLD_DEEPBIND` and is mostly for debugging purposes.

  Another difference is that the implementation of the wrappers is now completely contained in the `Plumed.h`
  file. You can see that the `Plumed.c` is much simpler now and just includes `Plumed.h`. With a similar
  procedure you could compile the wrappers directly into your code making it unnecessary to link
  the libplumedWrapper.a library. The corresponding macros are still subject to change and are not documented here.

  As written above, the plumed object now implements a reference counter.  Consider the following example
\verbatim
  plumed p=plumed_create();
  plumed_cmd(p,"init",NULL);
  plumed q=plumed_create_reference(p);
  plumed_finalize(p);
// at this stage, object q still exists
  plumed_cmd(q,"whatever",NULL);
  plumed_finalize(q);
// now plumed has been really finalized
\endverbatim

  In other words, every \ref plumed_create, \ref plumed_create_dlopen, \ref plumed_create_reference,
  \ref plumed_create_reference_f, and \ref plumed_create_reference_v call must be matched by a \ref plumed_finalize.
  Notice that in C++ whenever an object goes out of scope the reference counter
  will be decreased. In addition, consider that conversion from C/FORTRAN/void* to C++ implies calling a C++ constructor, that
  is increases the number of references by one. Converting from C++ to C/FORTRAN/void* instead does not call any constructor,
  that is the number of references is unchanged.

  The change in the behavior of C++ constructors means that the following code will behave in a backward incompatible manner:
\verbatim
  plumed p=plumed_create();
  plumed_cmd(p,"init",NULL);
  Plumed q(p);
  plumed_finalize(p);
// at this stage, object q still exists with PLUMED 2.5
// on the other hand, with PLUMED 2.4 object q refers to an
// already finalized object
  q.cmd("whatever",NULL);
\endverbatim

  Another difference is that the value of the variable `PLUMED_KERNEL` is read every time a new
  plumed object is instantiated. So, you might even use it to load different plumed versions
  simultaneously, although the preferred way to do this is using the function \ref plumed_create_dlopen.
  Notice that if you want to load multiple versions simultaneously you should load them in a local namespace.
  \ref plumed_create_dlopen does it automatically, whereas loading through env var `PLUMED_KERNEL` only does it if
  you also set env var `PLUMED_NAMESPACE=LOCAL`.

  Finally, a few functions have been added, namely:
  - Functions to find if a plumed object is valid
    (\ref plumed_valid(), \ref plumed_gvalid(), \ref PLMD::Plumed::valid(), and \ref PLMD::Plumed::gvalid()).
  - Functions to create a plumed object based on the path of a specific kernel
    (\ref plumed_create_dlopen() and \ref PLMD::Plumed::dlopen()).
  - Functions to create a plumed object referencing to another one, implementing a reference counter
    (\ref plumed_create_reference(), \ref plumed_create_reference_v(), \ref plumed_create_reference_f().

*/


/* BEGINNING OF DECLARATIONS */

/* SETTING DEFAULT VALUES FOR CONTROL MACROS */

/*
  1: make the C wrapper functions extern (default)
  0: make the C wrapper functions static (C) or inline (C++)

  If set to zero, it disables all functions that only make sense as extern, such as
  Fortran wrappers, global objects, and plumed_kernel_register.

  It can be set to zero to include multiple copies of the wrapper implementation without worrying
  about duplicated symbols.

  Notice that C++ wrappers are always inline. What this function controls is if the C wrappers
  (called by the C++ wrappers) is inline or not. Also consider that if this header is compiled
  with C++ and inline C wrappers, the C wrappers will be actually compiled with C++ linkage
  in the root namespace.

  Used both in declarations (to know which functions to declare) and definitions (to know which functions to define).
*/

#ifndef __PLUMED_WRAPPER_EXTERN
#define __PLUMED_WRAPPER_EXTERN 1
#endif

/*
  1: emit global plumed object and related functions (default)
  0: do not emit global plumed object and related functions

  Used both in declarations (to know which functions to declare) and definitions (to know which functions to define).
*/

#ifndef __PLUMED_WRAPPER_GLOBAL
#define __PLUMED_WRAPPER_GLOBAL 1
#endif

/*
  1: Enable typesafe C interface (default)
  0: Disable typesafe C interface

  Only used in declarations. Requires C11 _Generic and variadic macros, and so it is
  disabled by default with C++ and pre C11 compilers.

  https://mort.coffee/home/c-compiler-quirks/
*/

#ifndef __PLUMED_WRAPPER_C_TYPESAFE
#  if defined(__STDC_VERSION__)
#    if ! defined(__cplusplus) && __STDC_VERSION__ >= 201112L
#      if defined(__GNUC__) && !defined(__clang__)
#        if (__GNUC__ >= 5 || (__GNUC__ == 4 && __GNUC_MINOR__ >= 9))
#          define __PLUMED_WRAPPER_C_TYPESAFE 1
#        endif
#      else
#        define __PLUMED_WRAPPER_C_TYPESAFE 1
#      endif
#    endif
#  endif
#  ifndef __PLUMED_WRAPPER_C_TYPESAFE
#    define __PLUMED_WRAPPER_C_TYPESAFE 0
#  endif
#endif

/*
  1: Enable RTLD_DEEPBIND when possible (default)
  0: Disable RTLD_DEEPBIND
*/

#ifndef __PLUMED_WRAPPER_ENABLE_RTLD_DEEPBIND
#define __PLUMED_WRAPPER_ENABLE_RTLD_DEEPBIND 1
#endif

/*
  1: enable C++ wrapper (default)
  0: disable C++ wrapper

  Only used in declarations, but affects the scope of the C interface also in definitions.
*/

#ifndef __PLUMED_WRAPPER_CXX
#define __PLUMED_WRAPPER_CXX 1
#endif

/* Optional generated MPI adapters. Explicit zero disables each adapter. */
#ifndef __PLUMED_WRAPPER_MPI_HOST_ADAPTER
#define __PLUMED_WRAPPER_MPI_HOST_ADAPTER 0
#endif
#ifndef __PLUMED_WRAPPER_MPI_PROVIDER_ADAPTER
#define __PLUMED_WRAPPER_MPI_PROVIDER_ADAPTER 0
#endif

/*
  1: new headers such as cstdlib are included in C++ (default)
  0: old headers such as stdlib.h are included in C++

  Should only be set to zero when including the Plumed.h file in a file using the
  old (stdlib.h) convention.

  Used both in declarations and definitions.
*/

#ifndef __PLUMED_WRAPPER_CXX_STD
#define __PLUMED_WRAPPER_CXX_STD 1
#endif

/*
  1: place C++ wrappers in an anonymous namespace
  0: place C++ wrappers in the PLMD namespace (default)

  It will make PLMD::Plumed a different class (though with the same name)
  in each of the translation units in which `Plumed.h` is included.

  Can be used to completey separate C++ implementations. However, it will make
  it impossible to transfer Plumed objects between different translation units
  without converting to a void* or plumed object.

  Only used in declarations, but affects the scope of the C interface also in definitions.
*/

#ifndef __PLUMED_WRAPPER_CXX_ANONYMOUS_NAMESPACE
#define __PLUMED_WRAPPER_CXX_ANONYMOUS_NAMESPACE 0
#endif

/* Communicator classification affects C++ inline definitions. Shared wrapper
   classes default to unchecked so MPI-aware and MPI-unaware TUs can coexist. */
#ifndef __PLUMED_WRAPPER_C_MPI_COMM_CHECK
#define __PLUMED_WRAPPER_C_MPI_COMM_CHECK 1
#endif
#ifndef __PLUMED_WRAPPER_CXX_MPI_COMM_CHECK
#define __PLUMED_WRAPPER_CXX_MPI_COMM_CHECK __PLUMED_WRAPPER_CXX_ANONYMOUS_NAMESPACE
#endif
#if defined(__cplusplus) && __PLUMED_WRAPPER_CXX && __PLUMED_WRAPPER_CXX_MPI_COMM_CHECK && !__PLUMED_WRAPPER_CXX_ANONYMOUS_NAMESPACE
#if !defined(MPI_VERSION) && !defined(MPI_Comm) && !defined(__PLUMED_mpiwrap_mpi_h) && !defined(__PLUMED_mpiwrap_mpi_types_h)
#error "C++ MPI communicator checking in shared wrappers requires MPI declarations before Plumed.h and consistent options in every translation unit"
#endif
#endif


/*
  1: throw exceptions such as PLMD::Exception
  0: throw exceptions such as PLMD::Plumed::Exception (default)

  This is useful when including Plumed.h within the plumed library
  in anonymous mode, to make sure that the exception types from the
  library are used.
*/
#ifndef __PLUMED_WRAPPER_CXX_ANONYMOUS_NAMESPACE_PLMD_EXCEPTIONS
#define __PLUMED_WRAPPER_CXX_ANONYMOUS_NAMESPACE_PLMD_EXCEPTIONS 0
#endif

/*
  1: make PLMD::Plumed class polymorphic (default)
  0: make PLMD::Plumed class non-polymorphic

  Only used in declarations.
*/

#ifndef __PLUMED_WRAPPER_CXX_POLYMORPHIC
#define __PLUMED_WRAPPER_CXX_POLYMORPHIC 1
#endif

/*
  1: Forces strict mode for vector shapes
  0: Enable backward compatible sloppy mode for vector shapes (default)

  Only used in declarations.

*/
#ifndef __PLUMED_WRAPPER_CXX_DETECT_SHAPES_STRICT
#define __PLUMED_WRAPPER_CXX_DETECT_SHAPES_STRICT 0
#endif

/*
  1: Enable typesafe interface (default)
  0: Disable typesafe interface

  Only used in declarations.
*/

#ifndef __PLUMED_WRAPPER_CXX_BIND_C
#define __PLUMED_WRAPPER_CXX_BIND_C 1
#endif

/*
  1: Enable passing long long int
  0: Disable passing long long int

  Only used in declarations. Default is 0 in C++<11 and 1 in C++>=11
*/

#ifndef __PLUMED_WRAPPER_CXX_LONGLONG
#if __cplusplus > 199711L
#define __PLUMED_WRAPPER_CXX_LONGLONG 1
#else
#define __PLUMED_WRAPPER_CXX_LONGLONG 0
#endif
#endif

/*
  1: make the default constructor create an invalid object
  0: make the default constructor create a valid object

  Only for internal usage.
*/
#ifndef __PLUMED_WRAPPER_CXX_DEFAULT_INVALID
#define __PLUMED_WRAPPER_CXX_DEFAULT_INVALID 0
#endif

/*
  Size of a buffer used to store message for exceptions with noexcept constructor.
  Should typically hold short messages. Anyway, as long as the stack size stays within the correct
  limits it does not seem to affect efficiency. Notice that there cannot be recursive calls of
  PLMD::Plumed::cmd, so that it should be in practice irrelevant.
*/
#ifndef __PLUMED_WRAPPER_CXX_EXCEPTION_BUFFER
#define __PLUMED_WRAPPER_CXX_EXCEPTION_BUFFER 512
#endif

/*
 By default, assume C++11 compliant library is not available.
*/

#ifndef __PLUMED_WRAPPER_LIBCXX11
#define __PLUMED_WRAPPER_LIBCXX11 0
#endif

/*
 By default, assume C++17 compliant library is not available.
*/

#ifndef __PLUMED_WRAPPER_LIBCXX17
#define __PLUMED_WRAPPER_LIBCXX17 0
#endif

/*
 A C++17 compliant library is also C++11 compliant.
*/

#if __PLUMED_WRAPPER_LIBCXX17 && ! __PLUMED_WRAPPER_LIBCXX11
#undef __PLUMED_WRAPPER_LIBCXX11
#define __PLUMED_WRAPPER_LIBCXX11 1
#endif

/* The following macros are just to define shortcuts */

/* This is needed to use non c-style cast when working in c++ */
#ifdef __cplusplus
#define __PLUMED_WRAPPER_STATIC_CAST(to,what) static_cast<to>(what)
#define __PLUMED_WRAPPER_REINTERPRET_CAST(to,what) reinterpret_cast<to>(what)
#else
#define __PLUMED_WRAPPER_STATIC_CAST(to,what) ((to) what)
#define __PLUMED_WRAPPER_REINTERPRET_CAST(to,what) __PLUMED_WRAPPER_STATIC_CAST(to,what)
#endif

/* Simplify addition of extern "C" blocks.  */
#ifdef __cplusplus
#define __PLUMED_WRAPPER_EXTERN_C_BEGIN extern "C" {
#define __PLUMED_WRAPPER_EXTERN_C_END }
#else
#define __PLUMED_WRAPPER_EXTERN_C_BEGIN
#define __PLUMED_WRAPPER_EXTERN_C_END
#endif

/* Without C++, stdlib functions should not be prepended with ::std:: */
#ifndef __cplusplus
#undef __PLUMED_WRAPPER_CXX_STD
#define __PLUMED_WRAPPER_CXX_STD 0
#endif

/* Set prefix for stdlib functions */
#if __PLUMED_WRAPPER_CXX_STD
#define __PLUMED_WRAPPER_STD ::std::
#else
#define __PLUMED_WRAPPER_STD
#endif

/* Allow using noexcept, explicit, and override with C++11 compilers */
#ifdef __cplusplus /*{*/
#if __cplusplus > 199711L
#define __PLUMED_WRAPPER_CXX_NOEXCEPT noexcept
#define __PLUMED_WRAPPER_CXX_NORETURN [[ noreturn ]]
#define __PLUMED_WRAPPER_CXX_EXPLICIT explicit
#define __PLUMED_WRAPPER_CXX_OVERRIDE override
#define __PLUMED_WRAPPER_CXX_NULLPTR  nullptr
#else
#define __PLUMED_WRAPPER_CXX_NOEXCEPT throw()
#define __PLUMED_WRAPPER_CXX_NORETURN
#define __PLUMED_WRAPPER_CXX_EXPLICIT
#define __PLUMED_WRAPPER_CXX_OVERRIDE
#define __PLUMED_WRAPPER_CXX_NULLPTR  NULL
#endif
#else
#define __PLUMED_WRAPPER_CXX_NOEXCEPT
#define __PLUMED_WRAPPER_CXX_NORETURN
#define __PLUMED_WRAPPER_CXX_EXPLICIT
#define __PLUMED_WRAPPER_CXX_OVERRIDE
#define __PLUMED_WRAPPER_CXX_NULLPTR  NULL
#endif /*}*/

/* static inline, for to avoid compiler warnings */
#if defined(__cplusplus) || __STDC_VERSION__>=199901L
#define __PLUMED_WRAPPER_STATIC_INLINE static inline
#else
#define __PLUMED_WRAPPER_STATIC_INLINE static
#endif

/* Macros for anonymous namespace */
#if __PLUMED_WRAPPER_CXX_ANONYMOUS_NAMESPACE && defined(__cplusplus) /*{*/
#define __PLUMED_WRAPPER_ANONYMOUS_BEGIN namespace {
#define __PLUMED_WRAPPER_ANONYMOUS_END }
#else
#define __PLUMED_WRAPPER_ANONYMOUS_BEGIN
#define __PLUMED_WRAPPER_ANONYMOUS_END
#endif /*}*/

#if __PLUMED_WRAPPER_EXTERN /*{*/

#define __PLUMED_WRAPPER_C_BEGIN __PLUMED_WRAPPER_EXTERN_C_BEGIN extern
#define __PLUMED_WRAPPER_C_END __PLUMED_WRAPPER_EXTERN_C_END
#define __PLUMED_WRAPPER_INTERNALS_BEGIN __PLUMED_WRAPPER_EXTERN_C_BEGIN static
#define __PLUMED_WRAPPER_INTERNALS_END __PLUMED_WRAPPER_EXTERN_C_END

#else

#ifdef __cplusplus
#define __PLUMED_WRAPPER_C_BEGIN  __PLUMED_WRAPPER_ANONYMOUS_BEGIN inline
#define __PLUMED_WRAPPER_C_END __PLUMED_WRAPPER_ANONYMOUS_END
#else
#define __PLUMED_WRAPPER_C_BEGIN __PLUMED_WRAPPER_STATIC_INLINE
#define __PLUMED_WRAPPER_C_END
#endif

#define __PLUMED_WRAPPER_INTERNALS_BEGIN __PLUMED_WRAPPER_C_BEGIN
#define __PLUMED_WRAPPER_INTERNALS_END __PLUMED_WRAPPER_C_END

/* with an not-external interface, it does not make sense to define global functions */
#undef __PLUMED_WRAPPER_GLOBAL
#define __PLUMED_WRAPPER_GLOBAL 0

#endif /*}*/

#if __PLUMED_WRAPPER_CXX_STD
#include <cstddef> /* size_t */
#include <cstring> /* memcpy */
#include <cstdio> /* fprintf */
#include <cstdlib> /* abort */
#include <cassert> /* assert */
#else
#include <stddef.h>
#include <string.h>
#include <stdio.h> /* FILE and fprintf */
#include <stdlib.h> /* abort */
#include <limits.h> /* CHAR_MIN */
#include <assert.h> /* assert */
#endif

/**
  This is an internal tool, to make sure that all malloc calls inside the
  plumed library refer to the same implementation. When compiling with
  __PLUMED_WRAPPER_DEBUG_REFCOUNT=1 it is possible to log
  allocations and deallocations, so as to debug the wrappers.
*/
__PLUMED_WRAPPER_C_BEGIN
void* plumed_malloc(__PLUMED_WRAPPER_STD size_t size);
__PLUMED_WRAPPER_C_END

/**
  This is an internal tool, to make sure that all free calls inside the
  plumed library refer to the same implementation. When compiling with
  __PLUMED_WRAPPER_DEBUG_REFCOUNT=1 it is possible to log
  allocations and deallocations, so as to debug the wrappers.
*/
__PLUMED_WRAPPER_C_BEGIN
void plumed_free(void* ptr);
__PLUMED_WRAPPER_C_END

/**
  \brief Main plumed object

  This is an object containing a Plumed instance, which should be used in
  the MD engine. It should first be initialized with plumed_create(),
  then it communicates with the MD engine using plumed_cmd(). Finally,
  before the termination, it should be deallocated with plumed_finalize().
  Its interface is very simple and general, and is expected
  not to change across plumed versions. See \ref ReferencePlumedH.
  Use the handle with the wrapper implementation that created it.
*/
typedef struct {
  /**
    \private
    \brief Void pointer holding the real PlumedMain structure

    To maintain binary compatibility, we should not add members to this structure.
    As of PLUMED 2.5, in order to add new components we do not store the pointer
    to \ref PlumedMain here but rather a pointer to an intermediate private structure
    that contains all the details.
  */
  void*p;
} plumed;

typedef struct {
  void* ptr;
  /** Receives borrowed error data for the duration of the call and must not throw. */
  void (*handler)(void*,int,const char*,const void*);
} plumed_nothrow_handler;

/** \relates plumed
    \brief Structure holding a typesafe pointer.
*/

typedef struct {
  /** Pointer to data */
  /* C API aggregate initialized by callers. Preserve C compatibility. */
  /* cppcheck-suppress uninitMemberVarNoCtor */
  const void* ptr;
  /** Number of elements (in case pointing to an array) */
  __PLUMED_WRAPPER_STD size_t nelem;
  /** Shape (scanned up to a zero value is found) */
  /* cppcheck-suppress uninitMemberVarNoCtor */
  const __PLUMED_WRAPPER_STD size_t* shape;
  /**
    sum of:
    sizeof(pointed data), up to 0x10000 (65536). 0 means size not checked
    0x10000    * data type, up to 0xff (255)
               0 not typechecked
               1 void
               2 nullptr
               3 integral
               4 floating point
               5 FILE (size will not be computed as it might be incomplete)
               6 MPI provider descriptor (size not checked)
               >6 not typechecked, reserved for future extensions
    0x1000000  * 1 for unsigned (ignored)
    0x2000000  * pointer/const type, up to 8
               0 not typechecked
               1 T (pass-by-value)
               2 T       *
               3 T const *
               4 T       *       *
               5 T       * const *
               6 T const *       *
               7 T const * const *
    0x10000000 * 1 to forbid pointer copy (pointer copy is also forbidden for pass-by-value)
    0x20000000 * 1 when the argument cannot be a pointer to the caller's MPI_Comm
    0x40000000 and higher bits are ignored, reserved for future extensions
  */
  __PLUMED_WRAPPER_STD size_t flags;
  /** Optional information, not used yet  */
  /* cppcheck-suppress uninitMemberVarNoCtor */
  const void* opt;
} plumed_safeptr;

/* local structure */
typedef struct plumed_error_filesystem_path {
  __PLUMED_WRAPPER_STD size_t numbytes;
  /* C API aggregate initialized by callers. Preserve C compatibility. */
  /* cppcheck-suppress uninitMemberVarNoCtor */
  void* ptr;
} plumed_error_filesystem_path;

/**
  Small structure that is only defined locally to retrieve errors.

  It is supposed to be used in the C11/C++ plumed_cmd interface as follows:
\verbatim
  plumed p;
  plumed_error error;

  p=plumed_create();

  plumed_cmd(p,"setNatoms",10,&error);
  if(error.code) {
    fprintf(errors,"%d\n",error.code);
    plumed_error_finalize(error); // make sure the error object is finalized!
  }
  // if no error was raised (error.code==0), it is not necessary to call plumed_error_finalize.
  // but doing it is harmless

  // no need to initialize error, it is written in the plumed_cmd function
  plumed_cmd(p,"init",&error);
  if(error.code) {
    fprintf(errors,"%d\n",error.code);
    plumed_error_finalize(error); // make sure the error object is finalized!
  }
\endverbatim

  The layout of this structure is subject to change, thus all the functions manipulating it
  are defined as inline/static functions. In the future, we might reach some form
  of ABI stability, and these functions might be moved below to the implementation
  file.

  Notice that there is a macro plumed_error() defined in the PLUMED source code
  (at tools/Exception.h). There is no conflict with this type since C preprocessor
  distinguishes macros and function-like macros.
*/
typedef struct plumed_error {
  /** code used for translating messages */
  int code;
  /** error code for system_error */
  int error_code;
  /** category - for errors */
  int error_category;
  /** path1 - for filesystem_error */
  plumed_error_filesystem_path path1;
  /** path2 - for filesystem_error */
  plumed_error_filesystem_path path2;
  /** message */
  const char* what;
  /** the buffer containing the message to be deallocated */
  char* what_buffer;
  /** pointer to nested exception */
  struct plumed_error* nested;
  /** owned missing registry key */
  char* missing_key;
} plumed_error;

/** Initialize error (for internal usage) */
__PLUMED_WRAPPER_STATIC_INLINE void plumed_error_init(plumed_error* error) __PLUMED_WRAPPER_CXX_NOEXCEPT {
  assert(error);
  error->code=0;
  error->error_code=0;
  error->error_category=0;
  error->path1.numbytes=0;
  error->path1.ptr=__PLUMED_WRAPPER_CXX_NULLPTR;
  error->path2.numbytes=0;
  error->path2.ptr=__PLUMED_WRAPPER_CXX_NULLPTR;
  error->what=__PLUMED_WRAPPER_CXX_NULLPTR;
  error->what_buffer=__PLUMED_WRAPPER_CXX_NULLPTR;
  error->nested=__PLUMED_WRAPPER_CXX_NULLPTR;
  error->missing_key=__PLUMED_WRAPPER_CXX_NULLPTR;
}

/** Finalize error - should be called when an error is raised to avoid leaks */
/* cppcheck-suppress passedByValue */
__PLUMED_WRAPPER_STATIC_INLINE void plumed_error_finalize(plumed_error error) __PLUMED_WRAPPER_CXX_NOEXCEPT {
  while(error.code) {
    plumed_error* nested=error.nested;
    if(error.path1.ptr) {
      plumed_free(error.path1.ptr);
    }
    if(error.path2.ptr) {
      plumed_free(error.path2.ptr);
    }
    if(error.what_buffer) {
      plumed_free(error.what_buffer);
    }
    if(error.missing_key) {
      plumed_free(error.missing_key);
    }
    if(!nested) {
      break;
    }
    error=*nested;
    plumed_free(nested);
  }
}

/** Access message - more robust than directly accessing what ptr, for future extensibility */
/* cppcheck-suppress passedByValue */
__PLUMED_WRAPPER_STATIC_INLINE const char* plumed_error_what(plumed_error error) __PLUMED_WRAPPER_CXX_NOEXCEPT {
  return error.what;
}

/** Set error to bad_alloc (for internal usage).
    At variance with plumed_error_init, it also finalizes the error, possibly
    deallocating any buffer.
*/
__PLUMED_WRAPPER_STATIC_INLINE void plumed_error_set_bad_alloc(plumed_error*error) {
  assert(error);
  plumed_error_finalize(*error);
  plumed_error_init(error);
  error->what="[msg erased due to allocation failure]";
  error->code=11400;
}

/** Merge with nested exceptions */
__PLUMED_WRAPPER_STATIC_INLINE void plumed_error_merge_with_nested(plumed_error* error) __PLUMED_WRAPPER_CXX_NOEXCEPT {
  __PLUMED_WRAPPER_STD size_t len=1; /* include the terminator */
  char* new_buffer;
  const char* join="\n\nThe above exception was the direct cause of the following exception:\n";
  const __PLUMED_WRAPPER_STD size_t len_join=__PLUMED_WRAPPER_STD strlen(join);
  const __PLUMED_WRAPPER_STD size_t max_size=__PLUMED_WRAPPER_STATIC_CAST(__PLUMED_WRAPPER_STD size_t,-1);
  const plumed_error*e;

  if(!error->nested) {
    return;
  }

  for(e=error; e && e->code; e=e->nested) {
    const __PLUMED_WRAPPER_STD size_t bytes=__PLUMED_WRAPPER_STD strlen(plumed_error_what(*e));
    const __PLUMED_WRAPPER_STD size_t separator=e==error ? 0 : len_join;
    if(bytes>max_size-len || separator>max_size-len-bytes) {
      plumed_error_set_bad_alloc(error);
      return;
    }
    len+=bytes+separator;
  }

  new_buffer=__PLUMED_WRAPPER_STATIC_CAST(char*, plumed_malloc(len));
  if(!new_buffer) {
    plumed_error_set_bad_alloc(error);
    return;
  }

  /* The chain runs outer to inner, so fill the buffer from its end. */
  new_buffer[--len]='\0';
  for(e=error; e && e->code; e=e->nested) {
    const char* message=plumed_error_what(*e);
    const __PLUMED_WRAPPER_STD size_t bytes=__PLUMED_WRAPPER_STD strlen(message);
    if(e!=error) {
      len-=len_join;
      __PLUMED_WRAPPER_STD memcpy(new_buffer+len,join,len_join);
    }
    len-=bytes;
    __PLUMED_WRAPPER_STD memcpy(new_buffer+len,message,bytes);
  }
  assert(len==0);
  if(error->what_buffer) {
    plumed_free(error->what_buffer);
  }
  error->what=new_buffer;
  error->what_buffer=new_buffer;
  plumed_error_finalize(*error->nested);
  plumed_free(error->nested);
  error->nested=__PLUMED_WRAPPER_CXX_NULLPTR;
}

/** Rethrow error (calling abort) */
__PLUMED_WRAPPER_CXX_NORETURN __PLUMED_WRAPPER_STATIC_INLINE void plumed_error_rethrow(plumed_error h) {
  if(h.nested) {
    plumed_error_merge_with_nested(&h);
  }
  __PLUMED_WRAPPER_STD fprintf(stderr,"Terminate due to exception. Code: %d\n%s\n",h.code,plumed_error_what(h));
  __PLUMED_WRAPPER_STD abort();
}

/** Callback (for internal usage) */
__PLUMED_WRAPPER_STATIC_INLINE void plumed_error_set(void*ptr,int code,const char*what,const void* opt) __PLUMED_WRAPPER_CXX_NOEXCEPT {
  plumed_error* error;
  __PLUMED_WRAPPER_STD size_t len;
  const void*const* options;
  plumed_error_filesystem_path path;

  error=__PLUMED_WRAPPER_STATIC_CAST(plumed_error*, ptr);

  if(!code) {
    return;
  }
  error->code=code;
  error->error_code=0;
  if(!what) {
    what="";
  }
  len=__PLUMED_WRAPPER_STD strlen(what);
  error->what_buffer=__PLUMED_WRAPPER_STATIC_CAST(char*, plumed_malloc(len+1));
  if(!error->what_buffer) {
    plumed_error_set_bad_alloc(error);
    return;
  }

  __PLUMED_WRAPPER_STD memcpy(error->what_buffer,what,len+1);
  error->what=error->what_buffer;

  /* interpret optional arguments */
  if(opt) {
    options=__PLUMED_WRAPPER_STATIC_CAST(const void*const*, opt);
    while(*options) {
      /* c: error code */
      if(*(__PLUMED_WRAPPER_STATIC_CAST(const char*,*options))=='c' && *(options+1)) {
        error->error_code=*(__PLUMED_WRAPPER_STATIC_CAST(const int*,*(options+1)));
        break;
      }
      options+=2;
    }

    options=__PLUMED_WRAPPER_STATIC_CAST(const void*const*,opt);
    while(*options) {
      /* C: error_category */
      if(*(__PLUMED_WRAPPER_STATIC_CAST(const char*, *options))=='C' && *(options+1)) {
        error->error_category=*(__PLUMED_WRAPPER_STATIC_CAST(const int*,*(options+1)));
        break;
      }
      options+=2;
    }

    options=__PLUMED_WRAPPER_STATIC_CAST(const void*const*, opt);
    while(*options) {
      /* path 1 */
      if(*(__PLUMED_WRAPPER_STATIC_CAST(const char*, *options))=='p' && *(options+1)) {
        __PLUMED_WRAPPER_STD memcpy(&path,*(options+1),sizeof(path));
        if(!path.ptr || !path.numbytes) {
          break;
        }
        error->path1.ptr=plumed_malloc(path.numbytes);
        if(!error->path1.ptr) {
          plumed_error_set_bad_alloc(error);
          return;
        }
        error->path1.numbytes=path.numbytes;
        __PLUMED_WRAPPER_STD memcpy(error->path1.ptr,path.ptr,path.numbytes);
        break;
      }
      options+=2;
    }

    options=__PLUMED_WRAPPER_STATIC_CAST(const void*const*, opt);
    while(*options) {
      /* path 2 */
      if(*(__PLUMED_WRAPPER_STATIC_CAST(const char*, *options))=='q' && *(options+1)) {
        __PLUMED_WRAPPER_STD memcpy(&path,*(options+1),sizeof(path));
        if(!path.ptr || !path.numbytes) {
          break;
        }
        error->path2.ptr=plumed_malloc(path.numbytes);
        if(!error->path2.ptr) {
          plumed_error_set_bad_alloc(error);
          return;
        }
        error->path2.numbytes=path.numbytes;
        __PLUMED_WRAPPER_STD memcpy(error->path2.ptr,path.ptr,path.numbytes);
        break;
      }
      options+=2;
    }

    options=__PLUMED_WRAPPER_STATIC_CAST(const void*const*, opt);
    while(*options) {
      /* k: missing registry key */
      if(*(__PLUMED_WRAPPER_STATIC_CAST(const char*, *options))=='k' && *(options+1)) {
        const char* key=__PLUMED_WRAPPER_STATIC_CAST(const char*,*(options+1));
        len=__PLUMED_WRAPPER_STD strlen(key)+1;
        error->missing_key=__PLUMED_WRAPPER_STATIC_CAST(char*, plumed_malloc(len));
        if(!error->missing_key) {
          plumed_error_set_bad_alloc(error);
          return;
        }
        __PLUMED_WRAPPER_STD memcpy(error->missing_key,key,len);
        break;
      }
      options+=2;
    }

    options=__PLUMED_WRAPPER_STATIC_CAST(const void*const*, opt);
    while(*options) {
      /* n: nested exception */
      if(*(__PLUMED_WRAPPER_STATIC_CAST(const char*, *options))=='n' && *(options+1)) {
        void* nested_slot;
        /* notice that once this is allocated it is guaranteed to be deallocated by the recursive destructor */
        error->nested=__PLUMED_WRAPPER_STATIC_CAST(plumed_error*, plumed_malloc(sizeof(plumed_error)));
        /* this is if malloc fails */
        if(!error->nested) {
          plumed_error_set_bad_alloc(error);
          break;
        }
        plumed_error_init(__PLUMED_WRAPPER_STATIC_CAST(plumed_error*,error->nested));
        /* plumed will make sure to only use this if it is not null */
        /* The kernel supplies a writable pointer slot for this option. */
        __PLUMED_WRAPPER_STD memcpy(&nested_slot, options+1, sizeof(nested_slot));
        *__PLUMED_WRAPPER_STATIC_CAST(void**,nested_slot)=error->nested;
        break;
      }
      options+=2;
    }
  }
}

/** \relates plumed
    \brief Constructor

    Constructs a plumed object.

    Notice that if you are linking against libplumedWrapper.a, if you are
    using a code patched in runtime mode, or if you are including the `Plumed.c`
    file directly in your code, this constructor might return an invalid plumed
    object. In particular, this could happen if the `PLUMED_KERNEL` environment
    variable is not set or set incorrectly. In order to detect an incorrect
    plumed object you might use \ref plumed_valid() on the resulting object.
    Alternatively, if you use \ref plumed_cmd() on an invalid plumed object the code will exit.
    Also notice that to avoid memory leaks you should call \ref plumed_finalize()
    to finalize a plumed object even if it is invalid:
\verbatim
  plumed p=plumed_create();
  if(!plumed_valid(p)) {
// this will happen if the PLUMED_KERNEL variable is not set correctly
    plumed_finalize(p);
    return whatever;
  }
\endverbatim

    \return The constructed plumed object
*/
__PLUMED_WRAPPER_C_BEGIN
plumed plumed_create(void);
__PLUMED_WRAPPER_C_END

/** \relates plumed
    \brief Constructor from path. Available as of PLUMED 2.5

    It tries to construct a plumed object loading the kernel located at path.
    Notice that it could leave the resulting object in an invalid state.
    In order to detect an invalid
    plumed object you might use \ref plumed_valid() on the resulting object.
    Alternatively, if you use \ref plumed_cmd() on an invalid plumed object the code will exit.

    Also notice that to avoid memory leaks you should call \ref plumed_finalize()
    to finalize a plumed object even if it is invalid.
\verbatim
  plumed p=plumed_create(path);
  if(!plumed_valid(p)) {
// this will happen if the path argument is not set correctly
    plumed_finalize(p);
    return whatever;
  }
\endverbatim

    \return The constructed plumed object
*/
__PLUMED_WRAPPER_C_BEGIN
plumed plumed_create_dlopen(const char*path);
__PLUMED_WRAPPER_C_END


/**
  \brief Constructor from path. Available as of PLUMED 2.5

  Same as \ref plumed_create_dlopen, but also allows to specify the mode for dlopen.

  \warning
  Use with care, since not all the possible modes work correctly with PLUMED.
*/
__PLUMED_WRAPPER_C_BEGIN
plumed plumed_create_dlopen2(const char*path,int mode);
__PLUMED_WRAPPER_C_END

/**
  \brief Constructor from dlopen handle. Available as of PLUMED 2.8

  Same as  \ref plumed_create_dlopen, but it acts on an already loaded library.
  This allows to separate the library loading from the construction of the
  plumed object. By using this function, the caller takes the responsibility
  to later use dlclose on this handle.
*/
__PLUMED_WRAPPER_C_BEGIN
plumed plumed_create_dlsym(void* dlhandle);
__PLUMED_WRAPPER_C_END

#if __PLUMED_WRAPPER_MPI_HOST_ADAPTER
#if !defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)
#include <mpi.h>
#endif
#endif

/* A forward declaration is sufficient for transporting a provider pointer. */
#ifdef __cplusplus
namespace PLMD {
namespace mpiwrap {
struct plumed_mpi_provider;
#if __PLUMED_WRAPPER_MPI_HOST_ADAPTER
__PLUMED_WRAPPER_ANONYMOUS_BEGIN
extern "C" {
/**
 * \brief Native MPI provider descriptor for host injection. Available as of PLUMED 2.11.
 * \return Pointer to this translation unit's static provider descriptor.
 *
 * Define __PLUMED_WRAPPER_MPI_HOST_ADAPTER to 1 in each host translation unit to provide
 * plumed_mpi_implementation(), using that host's MPI declarations. Pass its
 * result directly (not its address) to the existing command interface:
 *
 *     plumed_cmd(p, "injectMPIImplementation", plumed_mpi_implementation());
 *
 * See \ref ReferencePlumedH-2-11 for command API compatibility, kernel-wide
 * selection, provider code lifetime and communicator-check defaults.
 * The returned descriptor pointer is passed directly, not by pointer-to-pointer.
 */
__PLUMED_WRAPPER_STATIC_INLINE const plumed_mpi_provider *plumed_mpi_implementation(void);
}
__PLUMED_WRAPPER_ANONYMOUS_END
#endif
}
}
#if __PLUMED_WRAPPER_MPI_HOST_ADAPTER
using PLMD::mpiwrap::plumed_mpi_implementation;
#endif
#else
struct plumed_mpi_provider;
#if __PLUMED_WRAPPER_MPI_HOST_ADAPTER
/**
 * \brief Native MPI provider descriptor for host injection. Available as of PLUMED 2.11.
 * \return Pointer to this translation unit's static provider descriptor.
 *
 * See \ref ReferencePlumedH-2-11 for adapter configuration and provider lifetime.
 */
__PLUMED_WRAPPER_STATIC_INLINE const struct plumed_mpi_provider *plumed_mpi_implementation(void);
#endif
#endif

/** \relates plumed
    Create a new reference to an existing object, increasing its reference count. Available as of PLUMED 2.5

    Use it to increase by one the reference count of a plumed object.
    The resulting pointer might be identical to the one passed as an
    argument, but the reference count will be incremented by one.
    Notice that you should finalize the resulting object.
\verbatim
  plumed p1;
  plumed p2;
  p1=plumed_create();
  p2=plumed_create_reference(p1);
  plumed_finalize(p1);
// now you can still use p2
  plumed_cmd(p2,"init",NULL);
  plumed_finalize(p2);
// now the underlying object is destroyed.
\endverbatim

    If the `p` object is invalid, also the returned object will be invalid.

    \param p The plumed object that will be referenced to.
    \return The constructed plumed object
*/

__PLUMED_WRAPPER_C_BEGIN
plumed plumed_create_reference(plumed p);
__PLUMED_WRAPPER_C_END

/** \relates plumed
    \brief Create a new reference to an existing object passed as a void pointer, increasing its reference count. Available as of PLUMED 2.5

  \return The constructed plumed object
*/

__PLUMED_WRAPPER_C_BEGIN
plumed plumed_create_reference_v(void*v);
__PLUMED_WRAPPER_C_END

/** \relates plumed
    \brief Create a new reference to an existing object passed as a fortran string, increasing its reference count. Available as of PLUMED 2.5

  \return The constructed plumed object
*/

__PLUMED_WRAPPER_C_BEGIN
plumed plumed_create_reference_f(const char*f);
__PLUMED_WRAPPER_C_END

/** \relates plumed
    \brief Constructor as invalid. Available as of PLUMED 2.5

   Can be used to create an object in the same state as if it was returned by
   plumed_create_dlopen with an incorrect path (or plumed_create using runtime binding
   and an incorrect PLUMED_KERNEL).

   Can be used to initialize a plumed object to a well-defined state without explicitly
   creating it. The resulting object can be checked later with \ref plumed_valid.
   Consider the following example
\verbatim
    plumed p;
    p=plumed_create_invalid();
// at this point p is initialized to a well-defined (invalid) state.
    setenv("PLUMED_KERNEL","/path/to/kernel/libplumedKernel.so",1);
    plumed_finalize(p);
    p=plumed_create();
\endverbatim

    \return The constructed plumed object
*/

__PLUMED_WRAPPER_C_BEGIN
plumed plumed_create_invalid(void);
__PLUMED_WRAPPER_C_END

/** \relates plumed
    \brief Tells p to execute a command.

    If the object is not valid (see \ref plumed_valid), this command will exit.

    \param p The plumed object on which command is acting
    \param key The name of the command to be executed
    \param val The argument. It is declared as const to allow calls like plumed_cmd(p,"A","B"),
               but for some choice of key it can change the content.

    Notice that within PLUMED we use a const_cast to remove any const qualifier from the second
    argument of \ref plumed_cmd.

    In some cases val can be omitted: just pass a NULL pointer (in C++, val is optional and can be omitted,
    or you can equivalently pass NULL or nullptr).
    The set of possible keys is the real API of the plumed library, and will be expanded with time.
    New commands will be added, but backward compatibility will be retained as long as possible.
*/

__PLUMED_WRAPPER_C_BEGIN
void plumed_cmd(plumed p,const char*key,const void*val);
__PLUMED_WRAPPER_C_END

/**
  \relates plumed
  \brief Same as \ref plumed_cmd, but does not throw exceptions.

  This function is meant to be used when errors should be handled explicitly.
  if an exception is raised within PLUMED, the function nothrow.handler() will
  be called with arguments (nothrow.ptr,code,message,opt). This allows the C++ interface
  to correctly rethrow exceptions, but might be used from C as well. opt can be used
  to pass further information (not used yet).
*/

__PLUMED_WRAPPER_C_BEGIN
void plumed_cmd_nothrow(plumed p,const char*key,const void*val,plumed_nothrow_handler nothrow);
__PLUMED_WRAPPER_C_END

__PLUMED_WRAPPER_C_BEGIN
void plumed_cmd_safe_nothrow(plumed p,const char*key,plumed_safeptr,plumed_nothrow_handler nothrow);
__PLUMED_WRAPPER_C_END

__PLUMED_WRAPPER_C_BEGIN
void plumed_cmd_safe(plumed p,const char*key,plumed_safeptr);
__PLUMED_WRAPPER_C_END

/** \relates plumed
    \brief Destructor.

    It must be used for any object created using \ref plumed_create(),
    even if the created object is not valid.

    \param p The plumed object to be deallocated
*/

__PLUMED_WRAPPER_C_BEGIN
void plumed_finalize(plumed p);
__PLUMED_WRAPPER_C_END

/** \relates plumed
    \brief Check whether the PLUMED kernel is available.

    With runtime binding, this opens the kernel library and checks for the required
    entry points. The library handle is closed unless PLUMED_LOAD_DLCLOSE=no.
    No PLUMED object is created. To check whether an object can be created
    successfully, use \ref plumed_create() followed by \ref plumed_valid().

    \return 1 if the kernel entry points are available, 0 otherwise
*/

__PLUMED_WRAPPER_C_BEGIN
int plumed_installed(void);
__PLUMED_WRAPPER_C_END

/** \relates plumed
    \brief Check if plumed object is valid. Available as of PLUMED 2.5

    Returns false for an empty handle, an unavailable kernel, or failed construction.

    \return 1 if plumed is valid, 0 otherwise
*/

__PLUMED_WRAPPER_C_BEGIN
int plumed_valid(plumed p);
__PLUMED_WRAPPER_C_END

/** \relates plumed
    \brief Check validity and report the construction error through a callback.

    On an invalid object, calls the handler with the original error when
    available, or a generic error otherwise. The handler may be NULL.
    \return 1 if the object is valid, 0 otherwise
*/
__PLUMED_WRAPPER_C_BEGIN
int plumed_check_valid_nothrow(plumed p,plumed_nothrow_handler nothrow);
__PLUMED_WRAPPER_C_END

/** \relates plumed
    \brief Returns the number of references to the underlying object. Available as of PLUMED 2.5.
*/

__PLUMED_WRAPPER_C_BEGIN
int plumed_use_count(plumed p);
__PLUMED_WRAPPER_C_END


/* routines to convert char handler from/to plumed objects */

/** \related plumed
    \brief Converts a C handler to a FORTRAN handler

    \param p The C handler
    \param c The FORTRAN handler (a char[32])

    This function can be used to convert a plumed object created in C to
    a plumed handler that can be used in FORTRAN. Notice that the reference counter
    is not incremented. In other words, the FORTRAN object will be a weak reference.
    If you later finalize the C handler, the FORTRAN handler will be invalid.
\verbatim
#include <plumed/wrapper/Plumed.h>
int main(int argc,char*argv[]){
  plumed p;
  p=plumed_create();
  char fortran_handler[32];
  plumed_c2f(p,fortran_handler);
  printf("DEBUG: this is a string representation for the plumed handler: %s\n",fortran_handler);
  fortran_routine(fortran_handler);
  plumed_finalize(p);
  return 0;
}
\endverbatim
  Here `fortran_routine` is a routine implemented in FORTRAN that manipulates the
  fortran_handler.
*/

__PLUMED_WRAPPER_C_BEGIN
void   plumed_c2f(plumed p,char* c);
__PLUMED_WRAPPER_C_END

/** \related plumed
    \brief Converts a FORTRAN handler to a C handler
    \param c The FORTRAN handler (a char[32])
    \return The C handler

    This function can be used to convert a plumed object created in FORTRAN
    to a plumed handler that can be used in C.  Notice that the reference counter
    is not incremented. In other words, the C object will be a weak reference.
    If you later finalize the FORTRAN handler, the C handler will be invalid.
\verbatim
void c_routine(char handler[32]){
  plumed p;
  p=plumed_f2c(handler);
  plumed_cmd(p,"init",NULL);
}
\endverbatim
  Here `c_routine` is a C function that can be called from FORTRAN
  and interact with the provided plumed handler.
*/

__PLUMED_WRAPPER_C_BEGIN
plumed plumed_f2c(const char* c);
__PLUMED_WRAPPER_C_END

/** \related plumed
    \brief Converts a plumed object to a void pointer. Available as of PLUMED 2.5.

    It returns a void pointer that can be converted back to a plumed object using \ref plumed_v2c.
    When compiling without NDEBUG, it checks the implementation of nonempty handles.
    An empty handle converts to NULL. An invalid object (see \ref plumed_valid)
    can also be converted to void* and back.

    Can be used to store a reference to a plumed object without including the Plumed.h header.
*/

__PLUMED_WRAPPER_C_BEGIN
void* plumed_c2v(plumed p);
__PLUMED_WRAPPER_C_END


/** \related plumed
    \brief Converts a void pointer to a plumed object. Available as of PLUMED 2.5.

    It returns a plumed object from a void pointer obtained with \ref plumed_c2v.
    A NULL pointer produces an empty handle. When compiling without NDEBUG, it
    checks the implementation of nonempty handles.

    Can be used to store a reference to a plumed object without including the Plumed.h header.
*/

__PLUMED_WRAPPER_C_BEGIN
plumed plumed_v2c(void*);
__PLUMED_WRAPPER_C_END

#if ! defined( __cplusplus) /*{*/

#if __PLUMED_WRAPPER_C_TYPESAFE /*{*/

/* Only classify MPI arguments when the local MPI type is visible. Explicit
   void pointers carry no type information and remain accepted. */
#if __PLUMED_WRAPPER_C_MPI_COMM_CHECK && (defined(MPI_VERSION) || defined(MPI_Comm) || defined(__PLUMED_mpiwrap_mpi_h) || defined(__PLUMED_mpiwrap_mpi_types_h))
#define __PLUMED_WRAPPER_C_MPI_COMM_FLAG(val) _Generic((val), \
  MPI_Comm*: 0u, const MPI_Comm*: 0u, \
  void*: 0u, const void*: 0u, default: 0x20000000u)
#define __PLUMED_WRAPPER_C_MPI_DEFAULT(flavor,val) _Generic((val), \
  MPI_Comm*: plumed_ ## flavor ## _void_c, \
  const MPI_Comm*: plumed_ ## flavor ## _void_c, \
  default: plumed_ ## flavor ## _not_mpi_comm)
#else
#define __PLUMED_WRAPPER_C_MPI_COMM_FLAG(val) 0u
#define __PLUMED_WRAPPER_C_MPI_DEFAULT(flavor,val) plumed_ ## flavor ## _void_c
#endif

#define __PLUMED_WRAPPER_C_TYPESAFE_INNER(type_,typen_,flags_) \
  static inline void plumed_cmdnse_ ## typen_(plumed p,const char*key,type_*ptr, size_t nelem, const size_t* shape,plumed_error* error) { \
    plumed_safeptr safe; \
    plumed_nothrow_handler nothrow; \
    safe.ptr=ptr; \
    safe.nelem=nelem; \
    safe.shape=__PLUMED_WRAPPER_STATIC_CAST(const size_t*, shape); \
    safe.flags=(flags_) | __PLUMED_WRAPPER_C_MPI_COMM_FLAG(ptr); \
    safe.opt=NULL; \
    if(error) { \
      plumed_error_init(error); \
      nothrow.ptr=error; \
      nothrow.handler=plumed_error_set; \
      plumed_cmd_safe_nothrow(p,key,safe,nothrow); \
    } else { \
      plumed_cmd_safe(p,key,safe); \
    } \
  } \
  static inline void plumed_cmdne_ ## typen_(plumed p,const char*key,type_*ptr, size_t nelem, plumed_error* error) { \
    plumed_cmdnse_ ## typen_(p,key,ptr,nelem,NULL,error); \
  } \
  static inline void plumed_cmdse_ ## typen_(plumed p,const char*key,type_*ptr, const size_t* shape, plumed_error* error) { \
    plumed_cmdnse_ ## typen_(p,key,ptr,0,shape,error); \
  } \
  static inline void plumed_cmdn_ ## typen_(plumed p,const char*key,type_*ptr, size_t nelem) { \
    plumed_cmdnse_ ## typen_(p,key,ptr,nelem,NULL,NULL); \
  } \
  static inline void plumed_cmds_ ## typen_(plumed p,const char*key,type_*ptr, const size_t* shape) { \
    plumed_cmdnse_ ## typen_(p,key,ptr,0,shape,NULL); \
  } \
  static inline void plumed_cmde_ ## typen_(plumed p,const char*key,type_*ptr, plumed_error* error) { \
    plumed_cmdnse_ ## typen_(p,key,ptr,0,NULL,error); \
  }

#define __PLUMED_WRAPPER_C_TYPESAFE_OUTER(type,type_,code,size) \
  __PLUMED_WRAPPER_C_TYPESAFE_INNER(type,             type_ ## _p,  size | (0x10000*(code)) | (0x2000000*2)) \
  __PLUMED_WRAPPER_C_TYPESAFE_INNER(type const,       type_ ## _c,  size | (0x10000*(code)) | (0x2000000*3)) \
  __PLUMED_WRAPPER_C_TYPESAFE_INNER(type*,            type_ ## _pp, size | (0x10000*(code)) | (0x2000000*4)) \
  __PLUMED_WRAPPER_C_TYPESAFE_INNER(type*const,       type_ ## _pc, size | (0x10000*(code)) | (0x2000000*5)) \
  __PLUMED_WRAPPER_C_TYPESAFE_INNER(type const*,      type_ ## _cp, size | (0x10000*(code)) | (0x2000000*6)) \
  __PLUMED_WRAPPER_C_TYPESAFE_INNER(type const*const, type_ ## _cc, size | (0x10000*(code)) | (0x2000000*7))

#define __PLUMED_WRAPPER_C_TYPESAFE_EMPTY(type,type_,code) __PLUMED_WRAPPER_C_TYPESAFE_OUTER(type,type_,code,0)

#define __PLUMED_WRAPPER_C_TYPESAFE_SIZED(type,type_,code) \
  __PLUMED_WRAPPER_C_TYPESAFE_OUTER(type,type_,code,sizeof(type)) \
  static inline void plumed_cmdnse_ ## type_ ## _v(plumed p,const char*key,type val, size_t nelem, const size_t* shape, plumed_error* error) { \
    plumed_safeptr safe; \
    plumed_nothrow_handler nothrow; \
    (void) nelem; \
    (void) shape; \
    safe.ptr=&val; \
    safe.nelem=1; \
    safe.shape=NULL; \
    safe.flags=sizeof(type) | (0x10000*(code)) | (0x2000000*1) | __PLUMED_WRAPPER_C_MPI_COMM_FLAG(val); \
    safe.opt=NULL; \
    if(error) { \
      plumed_error_init(error); \
      nothrow.ptr=error; \
      nothrow.handler=plumed_error_set; \
      plumed_cmd_safe_nothrow(p,key,safe,nothrow); \
    } else { \
      plumed_cmd_safe(p,key,safe); \
    } \
  } \
  static inline void plumed_cmdne_ ## type_ ## _v(plumed p,const char*key,type val, size_t nelem, plumed_error* error) {  \
    plumed_cmdnse_ ## type_ ## _v(p,key,val,nelem,NULL,error); \
  } \
  static inline void plumed_cmdse_ ## type_ ## _v(plumed p,const char*key,type val, const size_t* shape, plumed_error* error) {  \
    plumed_cmdnse_ ## type_ ## _v(p,key,val,0,shape,error); \
  } \
  static inline void plumed_cmdn_ ## type_ ## _v(plumed p,const char*key,type val, size_t nelem) {  \
    plumed_cmdnse_ ## type_ ## _v(p,key,val,nelem,NULL,NULL); \
  } \
  static inline void plumed_cmds_ ## type_ ## _v(plumed p,const char*key,type val, const size_t* shape) {  \
    plumed_cmdnse_ ## type_ ## _v(p,key,val,0,shape,NULL); \
  } \
  static inline void plumed_cmde_ ## type_ ## _v(plumed p,const char*key,type val, plumed_error* error) {  \
    plumed_cmdnse_ ## type_ ## _v(p,key,val,0,NULL,error); \
  }

#define __PLUMED_WRAPPER_C_GENERIC1(flavor,type,typen_) \
    type: plumed_ ## flavor ## _ ## typen_,

#define __PLUMED_WRAPPER_C_GENERIC_EMPTY(flavor,type,type_) \
  __PLUMED_WRAPPER_C_GENERIC1(flavor,type*,             type_ ## _p) \
  __PLUMED_WRAPPER_C_GENERIC1(flavor,type const*,       type_ ## _c) \
  __PLUMED_WRAPPER_C_GENERIC1(flavor,type**,            type_ ## _pp) \
  __PLUMED_WRAPPER_C_GENERIC1(flavor,type*const*,       type_ ## _pc) \
  __PLUMED_WRAPPER_C_GENERIC1(flavor,type const**,      type_ ## _cp) \
  __PLUMED_WRAPPER_C_GENERIC1(flavor,type const*const*, type_ ## _cc)

#define __PLUMED_WRAPPER_C_GENERIC2(flavor,type,type_) \
  __PLUMED_WRAPPER_C_GENERIC_EMPTY(flavor,type,type_) \
  __PLUMED_WRAPPER_C_GENERIC1(flavor,type,             type_ ## _v)

/// Here we create all the required instances
/// 1: void
/// 3: integral
/// 4: floating
/// 5: FILE
/// 0x100: unsigned
__PLUMED_WRAPPER_C_TYPESAFE_EMPTY(void,void,1)
__PLUMED_WRAPPER_C_TYPESAFE_SIZED(char,char,(CHAR_MIN==0)*0x100+3)
__PLUMED_WRAPPER_C_TYPESAFE_SIZED(unsigned char,unsigned_char,0x100+3)
__PLUMED_WRAPPER_C_TYPESAFE_SIZED(signed char,signed_char,3)
__PLUMED_WRAPPER_C_TYPESAFE_SIZED(short,short,3)
__PLUMED_WRAPPER_C_TYPESAFE_SIZED(unsigned short,unsigned_short,0x100+3)
__PLUMED_WRAPPER_C_TYPESAFE_SIZED(int,int,3)
__PLUMED_WRAPPER_C_TYPESAFE_SIZED(unsigned int,unsigned_int,0x100+3)
__PLUMED_WRAPPER_C_TYPESAFE_SIZED(long,long,3)
__PLUMED_WRAPPER_C_TYPESAFE_SIZED(unsigned long,unsigned_long,0x100+3)
__PLUMED_WRAPPER_C_TYPESAFE_SIZED(long long,long_long,3)
__PLUMED_WRAPPER_C_TYPESAFE_SIZED(unsigned long long,unsigned_long_long,0x100+3)
__PLUMED_WRAPPER_C_TYPESAFE_SIZED(float,float,4)
__PLUMED_WRAPPER_C_TYPESAFE_SIZED(double,double,4)
__PLUMED_WRAPPER_C_TYPESAFE_SIZED(long double,long_double,4)
__PLUMED_WRAPPER_C_TYPESAFE_EMPTY(FILE,FILE,5)
__PLUMED_WRAPPER_C_TYPESAFE_EMPTY(struct plumed_mpi_provider,mpi_provider,6)
__PLUMED_WRAPPER_C_TYPESAFE_INNER(void const,not_mpi_comm,0x20010000u | (0x2000000*3))

static inline void plumed_cmd_null_e(plumed p,const char*key,plumed_error* error,int ignore) {
(void) ignore;
plumed_cmde_void_p(p,key,NULL,error);
}

#define plumed_cmdnse_inner(flavor,val) _Generic((val), \
    __PLUMED_WRAPPER_C_GENERIC_EMPTY(flavor,void,void) \
    __PLUMED_WRAPPER_C_GENERIC2(flavor,char,char) \
    __PLUMED_WRAPPER_C_GENERIC2(flavor,unsigned char,unsigned_char) \
    __PLUMED_WRAPPER_C_GENERIC2(flavor,signed char,signed_char) \
    __PLUMED_WRAPPER_C_GENERIC2(flavor,short,short) \
    __PLUMED_WRAPPER_C_GENERIC2(flavor,unsigned short,unsigned_short) \
    __PLUMED_WRAPPER_C_GENERIC2(flavor,int,int) \
    __PLUMED_WRAPPER_C_GENERIC2(flavor,unsigned int,unsigned_int) \
    __PLUMED_WRAPPER_C_GENERIC2(flavor,long,long) \
    __PLUMED_WRAPPER_C_GENERIC2(flavor,unsigned long,unsigned_long) \
    __PLUMED_WRAPPER_C_GENERIC2(flavor,long long,long_long) \
    __PLUMED_WRAPPER_C_GENERIC2(flavor,unsigned long long,unsigned_long_long) \
    __PLUMED_WRAPPER_C_GENERIC2(flavor,float,float) \
    __PLUMED_WRAPPER_C_GENERIC2(flavor,double,double) \
    __PLUMED_WRAPPER_C_GENERIC2(flavor,long double,long_double) \
    __PLUMED_WRAPPER_C_GENERIC_EMPTY(flavor,FILE,FILE) \
    __PLUMED_WRAPPER_C_GENERIC_EMPTY(flavor,struct plumed_mpi_provider,mpi_provider) \
    default: __PLUMED_WRAPPER_C_MPI_DEFAULT(flavor,val))

#define plumed_cmd_2args(p,key) plumed_cmdnse_inner(cmdn,NULL) (p,key,NULL,0)

#define plumed_cmd_3args(p,key,X) _Generic((X), \
    plumed_error*: plumed_cmd_null_e, \
    default:       plumed_cmdnse_inner(cmdn,X)) (p,key,X,0)

/* ((X)+(size_t)0): for pointers, no op; for integers, convert to size_t */
#define plumed_cmd_4args(p,key,val,X) _Generic(((X)+(size_t)0), \
    const size_t *: plumed_cmdnse_inner(cmds,val), \
    size_t *: plumed_cmdnse_inner(cmds,val), \
    size_t: plumed_cmdnse_inner(cmdn,val), \
    plumed_error*: plumed_cmdnse_inner(cmde,val) \
    ) (p,key,val,X)

/* ((X)+(size_t)0): for pointers, no op; for integers, convert to size_t */
#define plumed_cmd_5args(p,key,val,X,error) _Generic(((X)+(size_t)0), \
    const size_t *: plumed_cmdnse_inner(cmdse,val), \
    size_t *: plumed_cmdnse_inner(cmdse,val), \
    size_t: plumed_cmdnse_inner(cmdne,val) \
    ) (p,key,val,X,error)

#define __PLUMED_WRAPPER_C_GET_MACRO(_1,_2,_3,_4,_5,NAME,...) NAME
#define plumed_cmd_c11(...) __PLUMED_WRAPPER_C_GET_MACRO(__VA_ARGS__, plumed_cmd_5args, plumed_cmd_4args, plumed_cmd_3args, plumed_cmd_2args)(__VA_ARGS__)

#define plumed_gcmd_c11(...) plumed_cmd(plumed_global(),__VA_ARGS__)

#define __PLUMED_WRAPPER_REDEFINE_CMD plumed_cmd_c11
#define __PLUMED_WRAPPER_REDEFINE_GCMD plumed_gcmd_c11

#endif /*}*/

#endif /*}*/


#if __PLUMED_WRAPPER_GLOBAL /*{*/

/* Global C functions are always extern */
__PLUMED_WRAPPER_EXTERN_C_BEGIN /*{*/

/** \relates plumed
    \brief Retrieves an handler to the global structure.

  You can use this if you work on a code that uses the global structure and you want to
  pass to a generic routine an handler to the same structure. E.g.

\verbatim
  plumed p=plumed_global();
  some_routine(p);
\endverbatim
*/
extern
plumed plumed_global(void);

/** \relates plumed
    \brief Check if the global interface has been initialized.

    \return 1 if plumed has been initialized, 0 otherwise
*/
extern
int plumed_ginitialized(void);

/** \relates plumed
    \brief Constructor for the global interface.

    \note Equivalent to plumed_create(), but initialize the static global plumed object
*/
extern
void plumed_gcreate(void);

/** \relates plumed
    \brief Tells to the global interface to execute a command.

    \param key The name of the command to be executed
    \param val The argument. It is declared as const to allow calls like plumed_gcmd("A","B"),
               but for some choice of key it can change the content

    `plumed_gcmd(a,b);` is equivalent to `plumed_cmd(plumed_global(),a,b);`.
*/
extern
void plumed_gcmd(const char* key,const void* val);

/** \relates plumed
    \brief Tells to the global interface to execute a command.

    \param key The name of the command to be executed
    \param safe A safe pointer

    `plumed_gcmd_safe(a,b);` is equivalent to `plumed_cmd_safe(plumed_global(),a,b);`.
*/
extern
void plumed_gcmd_safe(const char* key,plumed_safeptr);

/** \relates plumed
    \brief Destructor for the global interface.

    `plumed_gfinalize(a,b);` is similar to `plumed_finalize(plumed_global(),a,b);`, but not completely
    equivalent. In particular, plumed_gfinalize() also makes sure that the global object
    is reset to its initial status. After calling it, \ref plumed_ginitialized() will thus return 0.
*/
extern
void plumed_gfinalize(void);

/** \relates plumed
    \brief Check if global plumed object is valid. Available as of PLUMED 2.5

    It might return zero if plumed is not available at runtime.

    \return 1 if plumed is valid, 0 otherwise.
*/
extern
int plumed_gvalid(void);

__PLUMED_WRAPPER_EXTERN_C_END /*}*/

#endif /*}*/

#if defined( __cplusplus) && __PLUMED_WRAPPER_CXX /*{*/

#if __PLUMED_WRAPPER_CXX_STD
#include <cstdlib> /* NULL getenv */
#include <cstddef> /* nullptr_t */
#include <cstring> /* strncat strlen */
#include <cassert> /* assert */
#include <climits> /* CHAR_MIN */
#else
#include <stddef.h>
#include <stdlib.h>
#include <string.h>
#include <assert.h>
#include <limits.h>
#endif

#include <exception> /* exception bad_exception */
#include <stdexcept> /* runtime_error logic_error invalid_argument domain_error length_error out_of_range range_error overflow_error underflow_error */
#include <string> /* string */
#include <ios> /* iostream_category (C++11) ios_base::failure (C++11 and C++<11) */
#include <new> /* bad_alloc bad_array_new_length (C++11) */
#include <typeinfo> /* bad_typeid bad_cast */
#include <limits> /* numeric_limits */
//C++11 functionalities
#if __cplusplus > 199711L
#include <array> /* array */
#include <initializer_list> /* initializer_list */
#include <type_traits> /* std::enable_if */
#include <memory> /* unique_ptr */
#endif
#if __cplusplus > 199711L && __PLUMED_WRAPPER_LIBCXX11
#include <system_error> /* system_error generic_category system_category */
#include <future> /* future_category */
#include <functional> /* bad_function_call */
#include <regex> /* regex_error */
#endif

//C++17 functionalities
#if __cplusplus >= 201703L
#include <string_view> /* string_view */
#endif
#if __cplusplus >= 201703L && __PLUMED_WRAPPER_LIBCXX17
#include <any> /* bad_any_cast */
#include <variant> /* bad_variant_access */
#include <optional> /* bad_optional_access */
#include <filesystem> /* filesystem_error */
#endif

/*
  Use native nested exceptions with C++11 by default. On macOS, libstdc++
  callers can bind std::nested_exception methods to libc++ and fail to
  rethrow the child. Keep the full diagnostic as a single exception there.
*/
#ifndef __PLUMED_WRAPPER_CXX_ENABLE_NESTED_EXCEPTIONS
#if defined(__APPLE__) && defined(__GLIBCXX__)
#define __PLUMED_WRAPPER_CXX_ENABLE_NESTED_EXCEPTIONS 0
#else
#define __PLUMED_WRAPPER_CXX_ENABLE_NESTED_EXCEPTIONS 1
#endif
#endif

/* C++ interface is hidden in PLMD namespace (same as plumed library) */
namespace PLMD {

/* Optionally, it is further hidden in an anonymous namespace */

__PLUMED_WRAPPER_ANONYMOUS_BEGIN /*{*/

/**
  Retrieve PLUMED_EXCEPTIONS_DEBUG (internal utility).

  This function should not be used by external programs. It is defined
  as inline static so that it can store a static variable (for quicker access)
  without adding a unique global symbol to a library including this header file.
*/
inline static bool PlumedGetenvExceptionsDebug() __PLUMED_WRAPPER_CXX_NOEXCEPT {
  static const char* res=__PLUMED_WRAPPER_STD getenv("PLUMED_EXCEPTIONS_DEBUG");
  return res;
}

#if __cplusplus > 199711L

/**

We use a separate namespace here instead of hiding these classes in the Plumed
class, because some of these structs might be specialized by the user.

*/
namespace wrapper {

/// This is to replace c++17 std::void_t
template<typename... Ts>
struct make_void {
  using type = void;
};
template<typename... Ts>
using void_t = typename make_void<Ts...>::type;

/// Primary template, assumes T does not have both size() and data() methods
template<typename T, typename = void>
struct has_size_and_data : std::false_type {};

/// Specialization for types T that do have both size() and data() methods
template<typename T>
struct has_size_and_data<T, void_t<decltype(std::declval<T&>().size()), decltype(std::declval<T&>().data())>> : std::true_type {};

/// Primary template, assumes T is not a custom structure.
/// Can be specialized to inform about custom structures
template<typename T>
struct is_custom_array : std::false_type {
  typedef void value_type;
};

/// Template specialization for std::array
template<typename T, std::size_t N>
struct is_custom_array<std::array<T,N>> : std::true_type {
  using value_type = typename std::array<T,N>::value_type;
};

/// Template specialization for C arrays.
/// Note: we have to use it as wrapper::is_custom_array<typename std::remove_reference<T>::type>::value
/// because C arrays are only passed by reference!
template<typename T, std::size_t N>
struct is_custom_array<T[N]> : std::true_type {
  using value_type = typename std::remove_reference<decltype(std::declval<T[N]>()[0])>::type;
};

/// Const custom arrays retain the unqualified customization. Exact user
/// specializations (including false_type) still take precedence.
template<typename T>
struct is_custom_array<const T> : is_custom_array<T> {};

/// Disambiguate const C arrays from the two partial specializations above.
template<typename T, std::size_t N>
struct is_custom_array<const T[N]> : std::true_type {
  using value_type = const T;
};

/// std::array<T,0> has nonzero sizeof but no elements.
template<typename T>
struct custom_array_bytes : std::integral_constant<std::size_t,sizeof(T)> {};
template<typename T, std::size_t N>
struct custom_array_bytes<std::array<T,N>> : std::integral_constant<std::size_t,N*sizeof(T)> {};
template<typename T>
struct custom_array_bytes<const T> : custom_array_bytes<T> {};

/// Generic utility to retrieve the size of a container
template<typename T>
inline std::size_t size(T&obj) {
  return obj.size();
}

/// Specialization for std::string, which returns size()+1, which includes the terminating null character
inline std::size_t size(const std::string &obj) {
  return obj.size()+1;
}
inline std::size_t size(std::string &obj) {
  return obj.size()+1;
}

/// Report the size of a custom_array.
/// typename std::remove_reference<T>::type is needed because C arrays are passed by reference
template<typename T, typename std::enable_if<wrapper::is_custom_array<typename std::remove_reference<T>::type>::value, int>::type = 0>
inline std::size_t custom_array_size() {
  using value_type = typename wrapper::is_custom_array<typename std::remove_reference<T>::type>::value_type;
  constexpr std::size_t value_size=sizeof(value_type);
  static_assert(value_size>0,"cannot use custom arrays of void types");
  constexpr std::size_t bytes=custom_array_bytes<typename std::remove_reference<T>::type>::value;
  static_assert(bytes%value_size==0,"custom array has incorrect size");
  return bytes/value_size;
}

/// Cast a pointer to a custom_array to a pointer of its value_type.
/// typename std::remove_reference<T>::type is needed because C arrays are passed by reference
template<typename T, typename std::enable_if<wrapper::is_custom_array<typename std::remove_reference<T>::type>::value, int>::type = 0>
inline typename std::conditional<std::is_const<T>::value,
       const typename wrapper::is_custom_array<T>::value_type,
typename wrapper::is_custom_array<T>::value_type>::type* custom_array_cast(T* val) {
  using value_type = typename wrapper::is_custom_array<T>::value_type;
  using qualified_type = typename std::conditional<std::is_const<T>::value,const value_type,value_type>::type;
  return reinterpret_cast<qualified_type*>(val);
}

/// Use the actual element buffer, including for empty arrays and null pointers.
template<typename T, std::size_t N>
inline typename wrapper::is_custom_array<std::array<T,N>>::value_type* custom_array_cast(std::array<T,N>* val) {
  using value_type = typename wrapper::is_custom_array<std::array<T,N>>::value_type;
  return val ? reinterpret_cast<value_type*>(val->data()) : nullptr;
}
template<typename T, std::size_t N>
inline const typename wrapper::is_custom_array<const std::array<T,N>>::value_type* custom_array_cast(const std::array<T,N>* val) {
  using value_type = typename wrapper::is_custom_array<const std::array<T,N>>::value_type;
  return val ? reinterpret_cast<const value_type*>(val->data()) : nullptr;
}

}

#endif


/**
  C++ wrapper for \ref plumed.

  This class provides a C++ interface to PLUMED.
  It only containts a \ref plumed object, but wraps it with a number of useful methods.
  All methods are inlined so as to avoid the compilation of an extra c++ file.

*/

class Plumed {
  /**
    C structure.
  */
  plumed main;

private:

  /**
    This is an internal utility to dispatch exceptions based on the plumed_error object.

    It takes information about the exception to be thrown by the passed h object
    and use it to call function f() on the resulting exception. Notice that:
    - this function does not consider if the error is nested.
    - f should be a callable object, so that it can store information
    - f operator() should be a template function so as to act based on the
      type of its argument

    New exceptions added here should be kept in sync with core/PlumedMainInitializer.cpp

    The caller owns the error while this function dispatches it.
  */
  template<typename F>
  __PLUMED_WRAPPER_CXX_NORETURN static void exception_dispatch(const plumed_error&h,F f) {
    /* grab the message */
    const char* msg=plumed_error_what(h);
    if(h.code==1) {
      f(Plumed::Invalid(msg));
    }
    /* logic errors */
    if(h.code>=10100 && h.code<10200) {
      if(h.code>=10105 && h.code<10110) {
        f(::std::invalid_argument(msg));
      }
      if(h.code>=10110 && h.code<10115) {
        f(::std::domain_error(msg));
      }
      if(h.code>=10115 && h.code<10120) {
        f(::std::length_error(msg));
      }
      if(h.code>=10120 && h.code<10125) {
        f(::std::out_of_range(msg));
      }
#if __cplusplus >= 201703L && __PLUMED_WRAPPER_LIBCXX17
      if(h.code==10125) {
        f(add_buffer_to< ::std::future_error>(::std::future_error(::std::future_errc::broken_promise),msg));
      }
      if(h.code==10126) {
        f(add_buffer_to< ::std::future_error>(::std::future_error(::std::future_errc::future_already_retrieved),msg));
      }
      if(h.code==10127) {
        f(add_buffer_to< ::std::future_error>(::std::future_error(::std::future_errc::promise_already_satisfied),msg));
      }
      if(h.code==10128) {
        f(add_buffer_to< ::std::future_error>(::std::future_error(::std::future_errc::no_state),msg));
      }
#endif
      f(::std::logic_error(msg));
    }
    /* runtime errors */
    if(h.code>=10200 && h.code<10300) {
      if(h.code>=10205 && h.code<10210) {
        f(::std::range_error(msg));
      }
      if(h.code>=10210 && h.code<10215) {
        f(::std::overflow_error(msg));
      }
      if(h.code>=10215 && h.code<10220) {
        f(::std::underflow_error(msg));
      }
#if __cplusplus > 199711L && __PLUMED_WRAPPER_LIBCXX11
      if(h.code==10220) {
        f(::std::system_error(h.error_code,::std::generic_category(),msg));
      }
      if(h.code==10221) {
        f(::std::system_error(h.error_code,::std::system_category(),msg));
      }
      if(h.code==10222) {
        f(::std::system_error(h.error_code,::std::iostream_category(),msg));
      }
      if(h.code==10223) {
        f(::std::system_error(h.error_code,::std::future_category(),msg));
      }
#endif
#if __cplusplus >= 201703L && __PLUMED_WRAPPER_LIBCXX17
      if(h.code==10229) {
        ::std::error_code error_code;
        if(h.error_category==1) {
          error_code=::std::error_code(h.error_code,::std::generic_category());
        }
        if(h.error_category==2) {
          error_code=::std::error_code(h.error_code,::std::system_category());
        }
        if(h.error_category==3) {
          error_code=::std::error_code(h.error_code,::std::iostream_category());
        }
        if(h.error_category==4) {
          error_code=::std::error_code(h.error_code,::std::future_category());
        }

        if(!h.path1.ptr) {
          f(::std::filesystem::filesystem_error(msg,error_code));
        } else if(!h.path2.ptr) {
          /*
             In principle native_format is a possible value of an enum,
             so should be accessible as ::std::filesystem::path::native_format
             However, some clang versions declare it as enum class. Thus,
             ::std::filesystem::path::format::native_format is more portable.
          */
          f(::std::filesystem::filesystem_error(msg,
                                                ::std::filesystem::path(::std::filesystem::path::string_type(
                                                    reinterpret_cast<::std::filesystem::path::value_type*>(h.path1.ptr),
                                                    h.path1.numbytes/sizeof(::std::filesystem::path::value_type)
                                                    ),
                                                    ::std::filesystem::path::format::native_format),
                                                error_code));
        } else {
          f(::std::filesystem::filesystem_error(msg,
                                                ::std::filesystem::path(::std::filesystem::path::string_type(
                                                    reinterpret_cast<::std::filesystem::path::value_type*>(h.path1.ptr),
                                                    h.path1.numbytes/sizeof(::std::filesystem::path::value_type)
                                                    ),
                                                    ::std::filesystem::path::format::native_format),
                                                ::std::filesystem::path(::std::filesystem::path::string_type(
                                                    reinterpret_cast<::std::filesystem::path::value_type*>(h.path2.ptr),
                                                    h.path2.numbytes/sizeof(::std::filesystem::path::value_type)
                                                    ),
                                                    ::std::filesystem::path::format::native_format),
                                                error_code));
        }
      }
#endif
      if(h.code>=10230 && h.code<10240) {
#if __cplusplus > 199711L && __PLUMED_WRAPPER_LIBCXX11
// These cases are probably useless as it looks like this should always be std::iostream_category
        if(h.code==10230) {
          f(::std::ios_base::failure(msg,::std::error_code(h.error_code,::std::generic_category())));
        }
        if(h.code==10231) {
          f(::std::ios_base::failure(msg,::std::error_code(h.error_code,::std::system_category())));
        }
        if(h.code==10232) {
          f(::std::ios_base::failure(msg,::std::error_code(h.error_code,::std::iostream_category())));
        }
        if(h.code==10233) {
          f(::std::ios_base::failure(msg,::std::error_code(h.error_code,::std::future_category())));
        }
#endif
        f(::std::ios_base::failure(msg));
      }
#if __cplusplus > 199711L && __PLUMED_WRAPPER_LIBCXX11
      if(h.code==10240) {
        f(add_buffer_to< ::std::regex_error>(::std::regex_error(::std::regex_constants::error_collate),msg));
      }
      if(h.code==10241) {
        f(add_buffer_to< ::std::regex_error>(::std::regex_error(::std::regex_constants::error_ctype),msg));
      }
      if(h.code==10242) {
        f(add_buffer_to< ::std::regex_error>(::std::regex_error(::std::regex_constants::error_escape),msg));
      }
      if(h.code==10243) {
        f(add_buffer_to< ::std::regex_error>(::std::regex_error(::std::regex_constants::error_backref),msg));
      }
      if(h.code==10244) {
        f(add_buffer_to< ::std::regex_error>(::std::regex_error(::std::regex_constants::error_brack),msg));
      }
      if(h.code==10245) {
        f(add_buffer_to< ::std::regex_error>(::std::regex_error(::std::regex_constants::error_paren),msg));
      }
      if(h.code==10246) {
        f(add_buffer_to< ::std::regex_error>(::std::regex_error(::std::regex_constants::error_brace),msg));
      }
      if(h.code==10247) {
        f(add_buffer_to< ::std::regex_error>(::std::regex_error(::std::regex_constants::error_badbrace),msg));
      }
      if(h.code==10248) {
        f(add_buffer_to< ::std::regex_error>(::std::regex_error(::std::regex_constants::error_range),msg));
      }
      if(h.code==10249) {
        f(add_buffer_to< ::std::regex_error>(::std::regex_error(::std::regex_constants::error_space),msg));
      }
      if(h.code==10250) {
        f(add_buffer_to< ::std::regex_error>(::std::regex_error(::std::regex_constants::error_badrepeat),msg));
      }
      if(h.code==10251) {
        f(add_buffer_to< ::std::regex_error>(::std::regex_error(::std::regex_constants::error_complexity),msg));
      }
      if(h.code==10252) {
        f(add_buffer_to< ::std::regex_error>(::std::regex_error(::std::regex_constants::error_stack),msg));
      }
#endif
      f(::std::runtime_error(msg));
    }
    /* "bad" errors */
    /* "< ::" space required in C++ < 11 */
    if(h.code>=11000 && h.code<11100) {
      f(add_buffer_to< ::std::bad_typeid>(msg));
    }
    if(h.code>=11100 && h.code<11200) {
#if __cplusplus >= 201703L && __PLUMED_WRAPPER_LIBCXX17
      if(h.code>=11150) {
        f(add_buffer_to< ::std::bad_any_cast>(msg));
      }
#endif
      f(add_buffer_to< ::std::bad_cast>(msg));
    }
#if __cplusplus > 199711L && __PLUMED_WRAPPER_LIBCXX11
    if(h.code>=11200 && h.code<11300) {
      f(add_buffer_to< ::std::bad_weak_ptr>(msg));
    }
    if(h.code>=11300 && h.code<11400) {
      f(add_buffer_to< ::std::bad_function_call>(msg));
    }
#endif
    if(h.code>=11400 && h.code<11500) {
#if __cplusplus > 199711L && __PLUMED_WRAPPER_LIBCXX11
      if(h.code>=11410 && h.code<11420) {
        f(add_buffer_to< ::std::bad_array_new_length>(msg));
      }
#endif
      f(add_buffer_to< ::std::bad_alloc>(msg));
    }
    if(h.code>=11500 && h.code<11600) {
      f(add_buffer_to< ::std::bad_exception>(msg));
    }
#if __cplusplus >= 201703L && __PLUMED_WRAPPER_LIBCXX17
    if(h.code>=11600 && h.code<11700) {
      f(add_buffer_to< ::std::bad_optional_access>(msg));
    }
    if(h.code>=11700 && h.code<11800) {
      f(add_buffer_to< ::std::bad_variant_access>(msg));
    }
#endif
    /* lepton error */
    if(h.code>=19900 && h.code<20000) {
      f(Plumed::LeptonException(msg));
    }
    /* plumed exceptions */
    if(h.code>=20000 && h.code<30000) {
      /* debug - only raised with debug options */
      if(h.code>=20100 && h.code<20200) {
        f(Plumed::ExceptionDebug(msg));
      }
      /* error - runtime check */
      if(h.code>=20200 && h.code<20300) {
        f(Plumed::ExceptionError(msg));
      }
      /* error - type error */
      if(h.code>=20300 && h.code<20400) {
        f(Plumed::ExceptionTypeError(msg));
      }
#if __PLUMED_WRAPPER_CXX_ANONYMOUS_NAMESPACE_PLMD_EXCEPTIONS
      if(h.code==20400) {
        PLMD::ExceptionRegisterError e(msg);
        if(h.missing_key) {
          e.setMissingKey(h.missing_key);
        }
        f(e);
      }
#endif
      f(Plumed::Exception(msg));
    }
    /* fallback for any other exception */
    f(add_buffer_to< ::std::exception>(msg));
  }

#if __cplusplus > 199711L && __PLUMED_WRAPPER_CXX_ENABLE_NESTED_EXCEPTIONS
  /** Internal class used by exception_dispatch. */
  class rethrow_nested {
  public:
    template<typename E>
    __PLUMED_WRAPPER_CXX_NORETURN void operator()(const E&e) {
      std::throw_with_nested(e);
    }
  };
#endif

  /** Internal class used by exception_dispatch. */
  class rethrow_not_nested {
  public:
    template<typename E>
    __PLUMED_WRAPPER_CXX_NORETURN void operator()(const E&e) {
      throw e;
    }
  };

  /** Internal class to simplify plumed_error finalization */
  class finalize_plumed_error {
    plumed_error&error;
    finalize_plumed_error(const finalize_plumed_error&); //not implemented
  public:
    __PLUMED_WRAPPER_CXX_EXPLICIT finalize_plumed_error(plumed_error&e):
      error(e)
    {}
    ~finalize_plumed_error() {
      plumed_error_finalize(error);
    }
  };

  /**
    Recursive function that rethrows an exception with all the nested ones.

    In order to do so, we start throwing from the first exception that was originally thrown
    and recursively throw the others using throw_with_nested.

    The caller keeps the error chain alive until dispatch is complete.
  */
  __PLUMED_WRAPPER_CXX_NORETURN static void rethrow(plumed_error&h) {
#if __cplusplus > 199711L && __PLUMED_WRAPPER_CXX_ENABLE_NESTED_EXCEPTIONS
    /*
      When using C++11 nested exceptions, we need to rethrow recursively
    */
    if(h.nested && h.nested->code) {
      try {
        rethrow(*h.nested);  /* recursive throw */
      } catch(...) {
        /* Some runtime combinations cannot capture the active exception in
           std::nested_exception. Preserve the messages in that case, since
           rethrowing an empty nested exception would terminate the process. */
        if(std::nested_exception().nested_ptr()) {
          exception_dispatch(h,rethrow_nested());
        }
        plumed_error_merge_with_nested(&h);
      }
    }
    exception_dispatch(h,rethrow_not_nested());
#else
    /*
      When using C++<11 exceptions, we merge the message and then throw the resulting exception
    */
    if(h.nested) {
      plumed_error_merge_with_nested(&h);
    }
    exception_dispatch(h,rethrow_not_nested());
#endif
  }

public:
  /**
    This is a tool to rethrow an error as an exception and finalize the error.

    In practice, this makes it possible to write a code like this:
    ```
    Plumed p;
    plumed_error e;
    // store error in e if something wrong happes
    // notice that Plumed (C++) is implicitly converted to plumed (C) when calling plumed_cmd
    plumed_cmd(p,"init",&e);
    // do other things here
    // then throw the exception
    if(e.code) plumed_error_rethrow(e);

    It should be used through the macro plumed_error_rethrow.
    ```
  */
  __PLUMED_WRAPPER_CXX_NORETURN static void plumed_error_rethrow_cxx(plumed_error h) {
    finalize_plumed_error finalize(h);
    rethrow(h);
  }

private:
  /**
    Rethrow the current exception.

    This is useful in order to handle an exception thrown by a kernel <=2.4.
    Only std exceptions are handled, though some of them are thrown as special
    Plumed exceptions in order to be attached a message.
  */
  __PLUMED_WRAPPER_CXX_NORETURN static void rethrow() {
    try {
      throw;
    } catch(const ::std::bad_exception & e) {
      throw add_buffer_to< ::std::bad_exception>(e.what());
#if __cplusplus > 199711L && __PLUMED_WRAPPER_LIBCXX11
    } catch(const ::std::bad_array_new_length & e) {
      throw add_buffer_to< ::std::bad_array_new_length>(e.what());
#endif
    } catch(const ::std::bad_alloc & e) {
      throw add_buffer_to< ::std::bad_alloc>(e.what());
#if __cplusplus > 199711L && __PLUMED_WRAPPER_LIBCXX11
    } catch(const ::std::bad_function_call & e) {
      throw add_buffer_to< ::std::bad_function_call>(e.what());
    } catch(const ::std::bad_weak_ptr & e) {
      throw add_buffer_to< ::std::bad_weak_ptr>(e.what());
#endif
    } catch(const ::std::bad_cast & e) {
      throw add_buffer_to< ::std::bad_cast>(e.what());
    } catch(const ::std::bad_typeid & e) {
      throw add_buffer_to< ::std::bad_typeid>(e.what());
      // not implemented yet: std::regex_error
      // we do not allow regex yet due to portability problems with gcc 4.8
      // as soon as we transition to using <regex> it should be straightforward to add
    } catch(const ::std::ios_base::failure & e) {
#if __cplusplus > 199711L && __PLUMED_WRAPPER_LIBCXX11
      throw ::std::ios_base::failure(e.what(),e.code());
#else
      throw ::std::ios_base::failure(e.what());
#endif
#if __cplusplus > 199711L && __PLUMED_WRAPPER_LIBCXX11
    } catch(const ::std::system_error & e) {
      throw ::std::system_error(e.code(),e.what());
#endif
    } catch(const ::std::underflow_error &e) {
      throw ::std::underflow_error(e.what());
    } catch(const ::std::overflow_error &e) {
      throw ::std::overflow_error(e.what());
    } catch(const ::std::range_error &e) {
      throw ::std::range_error(e.what());
    } catch(const ::std::runtime_error & e) {
      throw ::std::runtime_error(e.what());
      // not implemented yet: std::future_error
      // not clear how useful it would be.
    } catch(const ::std::out_of_range & e) {
      throw ::std::out_of_range(e.what());
    } catch(const ::std::length_error & e) {
      throw ::std::length_error(e.what());
    } catch(const ::std::domain_error & e) {
      throw ::std::domain_error(e.what());
    } catch(const ::std::invalid_argument & e) {
      throw ::std::invalid_argument(e.what());
    } catch(const ::std::logic_error & e) {
      throw ::std::logic_error(e.what());
    } catch(const ::std::exception & e) {
      throw add_buffer_to< ::std::exception>(e.what());
    } catch(...) {
      throw add_buffer_to< ::std::bad_exception>("plumed could not translate exception");
    }
  }

public:

#if __PLUMED_WRAPPER_CXX_ANONYMOUS_NAMESPACE_PLMD_EXCEPTIONS
  using Exception = PLMD::Exception;
#else
  /**
    Base class used to rethrow PLUMED exceptions.
  */
  class Exception :
    public ::std::exception {
    ::std::string msg;
  public:
    __PLUMED_WRAPPER_CXX_EXPLICIT Exception(const char* extMsg): msg(extMsg) {}
    const char* what() const __PLUMED_WRAPPER_CXX_NOEXCEPT __PLUMED_WRAPPER_CXX_OVERRIDE {
      return msg.c_str();
    }
#if ! (__cplusplus > 199711L)
    /* Destructor should be declared in order to have the correct throw() before C++11 */
    /* see https://stackoverflow.com/questions/50025862/why-is-the-stdexception-destructor-not-noexcept */
    ~Exception() throw() {}
#endif
  };
#endif

#if __PLUMED_WRAPPER_CXX_ANONYMOUS_NAMESPACE_PLMD_EXCEPTIONS
  using ExceptionError = PLMD::ExceptionError;
#else
  /**
    Used to rethrow a PLMD::ExceptionError
  */
  class ExceptionError :
    public Exception {
  public:
    __PLUMED_WRAPPER_CXX_EXPLICIT ExceptionError(const char* extMsg): Exception(extMsg) {}
#if ! (__cplusplus > 199711L)
    /* Destructor should be declared in order to have the correct throw() before C++11 */
    /* see https://stackoverflow.com/questions/50025862/why-is-the-stdexception-destructor-not-noexcept */
    ~ExceptionError() throw() {}
#endif
  };
#endif

#if __PLUMED_WRAPPER_CXX_ANONYMOUS_NAMESPACE_PLMD_EXCEPTIONS
  using ExceptionDebug = PLMD::ExceptionDebug;
#else
  /**
    Used to rethrow a PLMD::ExceptionDebug
  */
  class ExceptionDebug :
    public Exception {
  public:
    __PLUMED_WRAPPER_CXX_EXPLICIT ExceptionDebug(const char* extMsg): Exception(extMsg) {}
#if ! (__cplusplus > 199711L)
    /* Destructor should be declared in order to have the correct throw() before C++11 */
    /* see https://stackoverflow.com/questions/50025862/why-is-the-stdexception-destructor-not-noexcept */
    ~ExceptionDebug() throw() {}
#endif
  };
#endif

  /**
    Thrown when trying to access an invalid plumed object
  */

  class Invalid :
    public Exception {
  public:
    __PLUMED_WRAPPER_CXX_EXPLICIT Invalid(const char* extMsg): Exception(extMsg) {}
#if ! (__cplusplus > 199711L)
    /* Destructor should be declared in order to have the correct throw() before C++11 */
    /* see https://stackoverflow.com/questions/50025862/why-is-the-stdexception-destructor-not-noexcept */
    ~Invalid() throw() {}
#endif
  };

#if __PLUMED_WRAPPER_CXX_ANONYMOUS_NAMESPACE_PLMD_EXCEPTIONS
  using ExceptionTypeError = PLMD::ExceptionTypeError;
#else
  /**
    Thrown when a wrong pointer is passed to the PLUMED interface.
  */
  class ExceptionTypeError:
    public Exception {
  public:
    __PLUMED_WRAPPER_CXX_EXPLICIT ExceptionTypeError(const char* extMsg): Exception(extMsg) {}
#if ! (__cplusplus > 199711L)
    /* Destructor should be declared in order to have the correct throw() before C++11 */
    /* see https://stackoverflow.com/questions/50025862/why-is-the-stdexception-destructor-not-noexcept */
    ~ExceptionTypeError() throw() {}
#endif
  };
#endif

#if __PLUMED_WRAPPER_CXX_ANONYMOUS_NAMESPACE_PLMD_EXCEPTIONS
  using LeptonException = PLMD::lepton::Exception;
#else
  /**
    Class used to rethrow Lepton exceptions.
  */

  class LeptonException :
    public ::std::exception {
    ::std::string msg;
  public:
    __PLUMED_WRAPPER_CXX_EXPLICIT LeptonException(const char* extMsg): msg(extMsg) {}
    const char* what() const __PLUMED_WRAPPER_CXX_NOEXCEPT __PLUMED_WRAPPER_CXX_OVERRIDE {
      return msg.c_str();
    }
#if ! (__cplusplus > 199711L)
    /* Destructor should be declared in order to have the correct throw() before C++11 */
    /* see https://stackoverflow.com/questions/50025862/why-is-the-stdexception-destructor-not-noexcept */
    ~LeptonException() throw() {}
#endif
  };
#endif

private:
  /*
    These exceptions are declared as private as they are not supposed to be
    catched by value. they only exist to allow a buffer to be attached to
    the std::exceptions that do not contain it already.
    Notice that these exceptions are those whose constructor should never throw, and as
    such they use a fixed size buffer.
  */

  template<typename T>
  class add_buffer_to:
    public T {
    char message[__PLUMED_WRAPPER_CXX_EXCEPTION_BUFFER];
    void init(const char* msg) __PLUMED_WRAPPER_CXX_NOEXCEPT {
      message[0]='\0';
      __PLUMED_WRAPPER_STD strncpy(message,msg,__PLUMED_WRAPPER_CXX_EXCEPTION_BUFFER-1);
      message[__PLUMED_WRAPPER_CXX_EXCEPTION_BUFFER-1]='\0';
      if(PlumedGetenvExceptionsDebug() && __PLUMED_WRAPPER_STD strlen(msg) > __PLUMED_WRAPPER_CXX_EXCEPTION_BUFFER-1) {
        __PLUMED_WRAPPER_STD fprintf(stderr,"+++ WARNING: message will be truncated\n");
      }
    }
  public:
    __PLUMED_WRAPPER_CXX_EXPLICIT add_buffer_to(const char * msg) __PLUMED_WRAPPER_CXX_NOEXCEPT {
      init(msg);
    }
  add_buffer_to(const T& base,const char * msg) __PLUMED_WRAPPER_CXX_NOEXCEPT:
    T(base) {
      init(msg);
    }
  add_buffer_to(const add_buffer_to & other) __PLUMED_WRAPPER_CXX_NOEXCEPT:
    T(other) {
      __PLUMED_WRAPPER_STD memcpy(message,other.message,__PLUMED_WRAPPER_CXX_EXCEPTION_BUFFER);
    }
    add_buffer_to & operator=(const add_buffer_to & other) __PLUMED_WRAPPER_CXX_NOEXCEPT {
      if(this==&other) {
        return *this;
      }
      __PLUMED_WRAPPER_STD memcpy(message,other.message,__PLUMED_WRAPPER_CXX_EXCEPTION_BUFFER);
      return *this;
    }
    const char* what() const __PLUMED_WRAPPER_CXX_NOEXCEPT __PLUMED_WRAPPER_CXX_OVERRIDE {
      return message;
    }
#if ! (__cplusplus > 199711L)
    /* Destructor should be declared in order to have the correct throw() before C++11 */
    /* see https://stackoverflow.com/questions/50025862/why-is-the-stdexception-destructor-not-noexcept */
    ~add_buffer_to() throw() {}
#endif
  };

private:
  /// Small class that wraps plumed_safeptr in order to make its initialization easier
  class SafePtr {
    /// non copyable (copy would require managing buffer, could be added in the future if needed)
    SafePtr(const SafePtr&);
    /// non assignable (assignment would require managing buffer, could be added in the future if needed)
    SafePtr& operator=(SafePtr const&);
  public:
    // sizeof selects the compatible-pointer overload without evaluating it.
    // This also works in C++98, without MPI-specific duplicate overloads for int.
#if __PLUMED_WRAPPER_CXX_MPI_COMM_CHECK && (defined(MPI_VERSION) || defined(MPI_Comm) || defined(__PLUMED_mpiwrap_mpi_h) || defined(__PLUMED_mpiwrap_mpi_types_h))
    static char mpiCommPointer(const MPI_Comm*);
    struct NotMPICommPointer {
      char data[2];
    };
    static NotMPICommPointer mpiCommPointer(...);
#endif
    template<typename T>
    static __PLUMED_WRAPPER_STD size_t mpiCommExclusionFlag(T val) {
#if __PLUMED_WRAPPER_CXX_MPI_COMM_CHECK && (defined(MPI_VERSION) || defined(MPI_Comm) || defined(__PLUMED_mpiwrap_mpi_h) || defined(__PLUMED_mpiwrap_mpi_types_h))
      return sizeof(mpiCommPointer(val))==sizeof(char) ? 0 : 0x20000000u;
#else
      (void) val;
      return 0;
#endif
    }
    static __PLUMED_WRAPPER_STD size_t mpiCommExclusionFlag(void*) {
      return 0;
    }
    static __PLUMED_WRAPPER_STD size_t mpiCommExclusionFlag(const void*) {
      return 0;
    }

    template<typename T> static unsigned pointerCategory(T*) {
      return 2;
    }
    template<typename T> static unsigned pointerCategory(const T*) {
      return 3;
    }

    plumed_safeptr safeptr;
    /// This buffer holds a copy of the data when they are passed by value.
    /// The size is sufficient to hold any primitive type.
    /// Notice that the buffer is required to enable conversions (e.g., passing a class that can be converted to int)
    /// and, at the same time, allow the object to exist after SafePtr constructor has completed.
    /// A perhaps cleaner implementation would require a base class containing
    /// the plumed_safeptr object, derived classes depending on the
    /// argument type as a template parameter, and overloaded functions
    /// returning this derived class.
    /// The byte array supplies capacity; long double supplies the alignment
    /// required by the supported arithmetic types on our target ABIs.
    /// A union keeps this compatible with C++98, where alignas is unavailable.
    /// Scalar constructors use placement new in buffer to create the object.
    /// They never read the alignment member.
    union {
      char buffer[32];
      long double buffer_alignment;
    };
    /// Default constructor, nullptr
    SafePtr() __PLUMED_WRAPPER_CXX_NOEXCEPT {
      safeptr.ptr=__PLUMED_WRAPPER_CXX_NULLPTR;
      safeptr.nelem=0;
      safeptr.shape=__PLUMED_WRAPPER_CXX_NULLPTR;
      safeptr.flags=0x10000*2;
      safeptr.opt=__PLUMED_WRAPPER_CXX_NULLPTR;
      buffer[0]='\0';
    }

    __PLUMED_WRAPPER_CXX_EXPLICIT SafePtr(const plumed_safeptr & safe,
                                          __PLUMED_WRAPPER_STD size_t nelem=0,
                                          const __PLUMED_WRAPPER_STD size_t* shape=__PLUMED_WRAPPER_CXX_NULLPTR) __PLUMED_WRAPPER_CXX_NOEXCEPT
  :
    safeptr(safe) {
      buffer[0]='\0';
      if(nelem>0) {
        safeptr.nelem=nelem;
      }
      if(shape) {
        safeptr.shape=const_cast<__PLUMED_WRAPPER_STD size_t*>(shape);
      }
    }

#if __cplusplus > 199711L
    /// Construct from null
    SafePtr(__PLUMED_WRAPPER_STD nullptr_t,__PLUMED_WRAPPER_STD size_t nelem, const __PLUMED_WRAPPER_STD size_t* shape) noexcept {
      safeptr.ptr=nullptr;
      safeptr.nelem=0;
      safeptr.shape=nullptr;
      safeptr.flags=0x10000*2;
      safeptr.opt=nullptr;
      buffer[0]='\0';
      (void) nelem;
      (void) shape;
    }
#endif

/// Macro that generate a constructor with given type and flags
#define __PLUMED_WRAPPER_SAFEPTR_INNER(type_,flags_) \
  SafePtr(type_*ptr, __PLUMED_WRAPPER_STD size_t nelem, const __PLUMED_WRAPPER_STD size_t* shape) __PLUMED_WRAPPER_CXX_NOEXCEPT { \
    safeptr.ptr=ptr; \
    safeptr.nelem=nelem; \
    safeptr.shape=const_cast<__PLUMED_WRAPPER_STD size_t*>(shape); \
    safeptr.flags=(flags_) | mpiCommExclusionFlag(ptr); \
    safeptr.opt=__PLUMED_WRAPPER_CXX_NULLPTR; \
    buffer[0]='\0'; \
  }

/// Macro that uses __PLUMED_WRAPPER_SAFEPTR_INNER to generate constructors with
/// all possible pointer-const combinations
#define __PLUMED_WRAPPER_SAFEPTR(type,code,size) \
  __PLUMED_WRAPPER_SAFEPTR_INNER(type,             size | (0x10000*(code)) | (0x2000000*2)) \
  __PLUMED_WRAPPER_SAFEPTR_INNER(type const,       size | (0x10000*(code)) | (0x2000000*3)) \
  __PLUMED_WRAPPER_SAFEPTR_INNER(type*,            size | (0x10000*(code)) | (0x2000000*4)) \
  __PLUMED_WRAPPER_SAFEPTR_INNER(type*const,       size | (0x10000*(code)) | (0x2000000*5)) \
  __PLUMED_WRAPPER_SAFEPTR_INNER(type const*,      size | (0x10000*(code)) | (0x2000000*6)) \
  __PLUMED_WRAPPER_SAFEPTR_INNER(type const*const, size | (0x10000*(code)) | (0x2000000*7))

/// Macro that generates the constructors from empy types (those of which sizeof cannot be computed)
#define __PLUMED_WRAPPER_SAFEPTR_EMPTY(type,code) __PLUMED_WRAPPER_SAFEPTR(type,code,0)

/// Macro that generates the constructors from sized types (those of which sizeof can be computed).
/// In addition to generating constructors with all pointer types, it generates a constructor to
/// allow pass-by-value
#define __PLUMED_WRAPPER_SAFEPTR_SIZED(type,code) \
  __PLUMED_WRAPPER_SAFEPTR(type,code,sizeof(type)) \
  SafePtr(type val, __PLUMED_WRAPPER_STD size_t nelem, const __PLUMED_WRAPPER_STD size_t* shape) __PLUMED_WRAPPER_CXX_NOEXCEPT { \
    assert(sizeof(type)<=32); \
    (void) nelem; \
    (void) shape; \
    safeptr.ptr=buffer; \
    safeptr.nelem=1; \
    safeptr.shape=__PLUMED_WRAPPER_CXX_NULLPTR; \
    safeptr.flags=sizeof(type) | (0x10000*(code)) | (0x2000000*1) | mpiCommExclusionFlag(val); \
    safeptr.opt=__PLUMED_WRAPPER_CXX_NULLPTR; \
    /* Construct the scalar in aligned storage, also with C++98 wrappers. */ \
    ::new (static_cast<void*>(buffer)) type(val); \
  }

/// Here we create all the required instances
/// 1: void
/// 3: integral
/// 4: floating
/// 5: FILE
/// 0x100: unsigned
    __PLUMED_WRAPPER_SAFEPTR_EMPTY(void,1)
    __PLUMED_WRAPPER_SAFEPTR_SIZED(char,(CHAR_MIN==0)*0x100+3)
    __PLUMED_WRAPPER_SAFEPTR_SIZED(unsigned char,0x100+3)
    __PLUMED_WRAPPER_SAFEPTR_SIZED(signed char,3)
    __PLUMED_WRAPPER_SAFEPTR_SIZED(short,3)
    __PLUMED_WRAPPER_SAFEPTR_SIZED(unsigned short,0x100+3)
    __PLUMED_WRAPPER_SAFEPTR_SIZED(int,3)
    __PLUMED_WRAPPER_SAFEPTR_SIZED(unsigned int,0x100+3)
    __PLUMED_WRAPPER_SAFEPTR_SIZED(long,3)
    __PLUMED_WRAPPER_SAFEPTR_SIZED(unsigned long,0x100+3)
#if __PLUMED_WRAPPER_CXX_LONGLONG
    __PLUMED_WRAPPER_SAFEPTR_SIZED(long long,3)
    __PLUMED_WRAPPER_SAFEPTR_SIZED(unsigned long long,0x100+3)
#endif
    __PLUMED_WRAPPER_SAFEPTR_SIZED(float,4)
    __PLUMED_WRAPPER_SAFEPTR_SIZED(double,4)
    __PLUMED_WRAPPER_SAFEPTR_SIZED(long double,4)
    __PLUMED_WRAPPER_SAFEPTR_EMPTY(FILE,5)
    __PLUMED_WRAPPER_SAFEPTR_EMPTY(::PLMD::mpiwrap::plumed_mpi_provider,6)

    // Retain the original type of opaque MPI handles before converting to void*.
    template<typename T>
    SafePtr(T* ptr, __PLUMED_WRAPPER_STD size_t nelem, const __PLUMED_WRAPPER_STD size_t* shape) __PLUMED_WRAPPER_CXX_NOEXCEPT {
      safeptr.ptr=ptr;
      safeptr.nelem=nelem;
      safeptr.shape=shape;
      safeptr.flags=0x10000 | (0x2000000*(pointerCategory(ptr))) | mpiCommExclusionFlag(ptr);
      safeptr.opt=__PLUMED_WRAPPER_CXX_NULLPTR;
      buffer[0]='\0';
    }

    /// Return the contained plumed_safeptr
    // Preserve this by-value wrapper API.
    // cppcheck-suppress returnByReference
    plumed_safeptr get_safeptr() const __PLUMED_WRAPPER_CXX_NOEXCEPT {
      return safeptr;
    }

  };

#if __cplusplus > 199711L
  /// Small structure used to pass elements of a shape initializer_list.
  /// We use simple conversions, without sign checks, which implicitly means that size=-1 is a very large size
  struct SizeLike {
    std::size_t size;
    SizeLike(short unsigned dim): size(dim) {}
    SizeLike(unsigned dim): size(dim) {}
    SizeLike(long unsigned dim): size(dim) {}
    SizeLike(long long unsigned dim): size(dim) {}
    SizeLike(short dim): size(std::size_t(dim)) {}
    SizeLike(int dim): size(std::size_t(dim)) {}
    SizeLike(long int dim): size(std::size_t(dim)) {}
    SizeLike(long long int dim): size(std::size_t(dim)) {}
  };
#endif

public:

  /**
     Check if plumed is installed (for runtime binding)
     \return true if plumed is installed, false otherwise
     \note Equivalent to plumed_installed() but returns a bool
  */
  static bool installed() __PLUMED_WRAPPER_CXX_NOEXCEPT {
    return plumed_installed();
  }
  /**
     Check if Plumed object is valid. Available as of PLUMED 2.5
     \return true if plumed is valid, false otherwise
     \note Equivalent to plumed_valid() but returns a bool
  */
  bool valid() const __PLUMED_WRAPPER_CXX_NOEXCEPT {
    return plumed_valid(main);
  }

  /**
     Throw if the object is invalid. Reports the construction exception when
     available, or throws \ref Invalid otherwise.
  */
  void checkValid() const {
    plumed_error error;
    plumed_error_init(&error);
    plumed_nothrow_handler nothrow= {&error,plumed_error_set};
    plumed_check_valid_nothrow(main,nothrow);
    if(error.code) {
      plumed_error_rethrow_cxx(error);
    }
  }

#if __cplusplus > 199711L
  /**
     Same as \ref valid(). Available as of PLUMED 2.5.

  Allow code such as
  \verbatim
  Plumed p;
  if(!p) raise_error();
  p.cmd("init");
  \endverbatim

  In order to avoid ambiguous conversions, this is only allowed when compiling with C++11
  where it is marked as explicit.
  */
  explicit
  operator bool() const __PLUMED_WRAPPER_CXX_NOEXCEPT {
    return plumed_valid(main);
  }
#endif

  /**
     Returns the number of references to this object. Available as of PLUMED 2.5.
    \note Equivalent to plumed_use_count()
  */
  int useCount() const __PLUMED_WRAPPER_CXX_NOEXCEPT {
    return plumed_use_count(main);
  }

#if __PLUMED_WRAPPER_GLOBAL /*{*/
  /**
     Check if global-plumed has been initialized
     \return true if global plumed object (see global()) is initialized (i.e. if gcreate() has been
             called), false otherwise.
     \note Equivalent to plumed_ginitialized() but returns a bool
  */
  static bool ginitialized() __PLUMED_WRAPPER_CXX_NOEXCEPT {
    return plumed_ginitialized();
  }
  /**
     Check if global-plumed is valid
     \return true if global plumed object (see global()) is valid.
     \note Equivalent to plumed_gvalid() but returns a bool
  */
  static bool gvalid() __PLUMED_WRAPPER_CXX_NOEXCEPT {
    return plumed_gvalid();
  }
  /**
     Initialize global-plumed.
     \warning Using the global objects in C++ is not recommended since they are difficult to use in
              an exception safe manner. In particular, one should explicitly catch exceptions to
              properly call gfinalize()
     \note Equivalent to plumed_gcreate()
  */
  static void gcreate() __PLUMED_WRAPPER_CXX_NOEXCEPT {
    plumed_gcreate();
  }
  /**
     Send a command to global-plumed
      \param key The name of the command to be executed
     \note Equivalent to plumed_gcmd()
  */
  static void gcmd(const char*key) {
    global().cmd(key);
  }

#if __cplusplus > 199711L

  /**
     Send a command to global-plumed.
  */
  template<typename T>
  static void gcmd(const char*key,T&& val) {
    global().cmd(key,std::forward<T>(val));
  }

  /**
     Send a command to global-plumed.
     This version detects passing size or shape as a pointer.
  */
  template<typename T,typename M>
  static void gcmd(const char*key,T* val, M&& more) {
    global().cmd(key,val,std::forward<M>(more));
  }

  /**
     Send a command to global-plumed.
     This version detects passing shape as an initializer_list.
  */
  template<typename T>
  static void gcmd(const char*key,T* val, std::initializer_list<SizeLike> shape) {
    global().cmd(key,val,shape);
  }

#else

  /**
     Send a command to global-plumed
      \param key The name of the command to be executed
      \param val The argument.
     \note Equivalent to plumed_gcmd()
  */
  template<typename T>
  static void gcmd(const char*key,T val) {
    global().cmd(key,val);
  }
  /**
     Send a command to global-plumed
      \param key The name of the command to be executed
      \param val The argument.
      \param nelem Number of elements in the passed array, for typechecking.
     \note Equivalent to plumed_gcmd()
  */
  template<typename T>
  static void gcmd(const char*key,T* val,__PLUMED_WRAPPER_STD size_t nelem) {
    global().cmd(key,val,nelem);
  }

  /**
     Send a command to global-plumed
      \param key The name of the command to be executed
      \param val The argument.
      \param shape The shape of the argument.
     \note Equivalent to plumed_gcmd()
  */
  template<typename T>
  static void gcmd(const char*key,T* val, const __PLUMED_WRAPPER_STD size_t* shape) {
    global().cmd(key,val,shape);
  }

#endif

  /**
     Finalize global-plumed
  */
  static void gfinalize() __PLUMED_WRAPPER_CXX_NOEXCEPT {
    plumed_gfinalize();
  }
  /**
     Returns the Plumed global object

     Notice that the object is copied, thus increasing the reference counter of the
     global object. In this manner, the global object will survive after a call to
     \ref gfinalize() if the resulting object is still in scope.

     \return The Plumed global object
  */
  static Plumed global() __PLUMED_WRAPPER_CXX_NOEXCEPT {
    return Plumed(plumed_global());
  }
#endif /*}*/
  /**
     Constructor.

    Notice that when using runtime binding the constructed object might be
    invalid. One might check it using the \ref valid() method.

    \note Performs the same task a plumed_create()
  */
Plumed()__PLUMED_WRAPPER_CXX_NOEXCEPT :
#if __PLUMED_WRAPPER_CXX_DEFAULT_INVALID
  main(plumed_create_invalid())
#else
  main(plumed_create())
#endif
  {
  }

  /**
     Clone a Plumed object from a FORTRAN char* handler.

     \param c The FORTRAN handler (a char[32]).

     The reference counter for the corresponding object will be increased
     to make sure that the object will be available after plumed_f_finalize is called
     if the created object is still in scope.
  */
__PLUMED_WRAPPER_CXX_EXPLICIT Plumed(const char*c)__PLUMED_WRAPPER_CXX_NOEXCEPT :
  main(plumed_create_reference_f(c)) {
  }

  /**
    Create a reference from a void* pointer. Available as of PLUMED 2.5.
  */
__PLUMED_WRAPPER_CXX_EXPLICIT Plumed(void*v)__PLUMED_WRAPPER_CXX_NOEXCEPT :
  main(plumed_create_reference_v(v)) {
  }

  /**
     Clone a Plumed object from a C plumed structure

     \param p The C plumed structure.

     The reference counter for the corresponding object will be increased
     to make sure that the object will be available after plumed_finalize is called
     if the created object is still in scope.
  */
__PLUMED_WRAPPER_CXX_EXPLICIT Plumed(plumed p)__PLUMED_WRAPPER_CXX_NOEXCEPT :
  main(plumed_create_reference(p)) {
  }

  /** Copy constructor.

    Takes a reference, incrementing the reference counter of the corresponding object.
  */
Plumed(const Plumed& p)__PLUMED_WRAPPER_CXX_NOEXCEPT :
  main(plumed_create_reference(p.main)) {
  }

  /** Assignment operator. Available as of PLUMED 2.5.

    Takes a reference,incrementing the reference counter of the corresponding object.
  */
  Plumed&operator=(const Plumed&p) __PLUMED_WRAPPER_CXX_NOEXCEPT {
    if(this != &p) {
// the check is needed to avoid calling plumed_finalize on moved objects
      if(main.p) {
        plumed_finalize(main);
      }
      main=plumed_create_reference(p.main);
    }
    return *this;
  }

  /*
    PLUMED >= 2.4 requires a C++11 compiler.
    Anyway, since Plumed.h file might be redistributed with other codes
    and it should be possible to combine it with earlier PLUMED versions,
    we here explicitly check if C+11 is available before enabling move semantics.
  */
#if __cplusplus > 199711L
  /** Move constructor. Available as of PLUMED 2.5.
    Only if move semantics is enabled.
  */
Plumed(Plumed&&p)__PLUMED_WRAPPER_CXX_NOEXCEPT :
  main(p.main) {
    p.main.p=nullptr;
  }
  /** Move assignment. Available as of PLUMED 2.5.
    Only if move semantics is enabled.
  */
  Plumed& operator=(Plumed&&p)__PLUMED_WRAPPER_CXX_NOEXCEPT  {
    if(this != &p) {
// the check is needed to avoid calling plumed_finalize on moved objects
      if(main.p) {
        plumed_finalize(main);
      }
      main=p.main;
      p.main.p=nullptr;
    }
    return *this;
  }
#endif
  /**
    Create a PLUMED object loading a specific kernel. Available as of PLUMED 2.5.

    It returns an object created with \ref plumed_create_dlopen. The object is owned and
    is then finalized in the destructor. It can be used as follows:
  \verbatim
    PLMD::Plumed p = PLMD::Plumed::dlopen("/path/to/libplumedKernel.so");
  // or, equivalenty:
  //    PLMD::Plumed p(PLMD::Plumed::dlopen("/path/to/libplumedKernel.so"));
    p.cmd("init");
  \endverbatim
    or, equivalently, as
  \verbatim
    auto p = PLMD::Plumed::dlopen("/path/to/libplumedKernel.so");
    p.cmd("init");
  \endverbatim
  */
  static Plumed dlopen(const char* path)__PLUMED_WRAPPER_CXX_NOEXCEPT  {
    plumed p=plumed_create_dlopen(path);
    Plumed pp(p);
    plumed_finalize(p);
    return pp;
  }

  /**
    Create a PLUMED object loading a specific kernel. Available as of PLUMED 2.5.

    Same as \ref dlopen(const char* path), but allows a dlopen mode to be chosen explicitly.
  */
  static Plumed dlopen(const char* path,int mode)__PLUMED_WRAPPER_CXX_NOEXCEPT  {
    plumed p=plumed_create_dlopen2(path,mode);
    Plumed pp(p);
    plumed_finalize(p);
    return pp;
  }
  /**
    Create a PLUMED object loading from an already opened shared library. Available as of PLUMED 2.8.

    Same as \ref dlopen(const char* path), but searches functions in an already loaded library.
    See \ref plumed_create_dlsym.
  */
  static Plumed dlsym(void* dlhandle)__PLUMED_WRAPPER_CXX_NOEXCEPT  {
    plumed p=plumed_create_dlsym(dlhandle);
    Plumed pp(p);
    plumed_finalize(p);
    return pp;
  }

  /** Invalid constructor. Available as of PLUMED 2.5.

    Can be used to initialize an invalid object. It might be useful to postpone
    the initialization of a Plumed object. Consider the following case
  \verbatim
    Plumed p;
    setenv("PLUMED_KERNEL","/path/to/kernel/libplumedKernel.so",1);
    p.cmd("init")
  \endverbatim
    Here the `p` object will be initialized *before* the `PLUMED_KERNEL` env var has been set.
    This can be particularly problematic if `p` is stored in some high level class.
    The following case would do the job
  \verbatim
    Plumed p;
    setenv("PLUMED_KERNEL","/path/to/kernel/libplumedKernel.so",1);
    p=Plumed();
    p.cmd("init")
  \endverbatim
    However, there will be some error reported related to the attempt to load the kernel
    when `p` is initialized. The following solution is the optimal one:
  \verbatim
    Plumed p(Plumed::makeInvalid());
    setenv("PLUMED_KERNEL","/path/to/kernel/libplumedKernel.so",1);
    p=Plumed();
    p.cmd("init")
  \endverbatim
  */
  static Plumed makeInvalid() __PLUMED_WRAPPER_CXX_NOEXCEPT  {
    plumed p=plumed_create_invalid();
    Plumed pp(p);
    plumed_finalize(p);
    return pp;
  }

  /**
    Create a valid PLMD::Plumed object.

    Can be used to create a valid object e.g. when Plumed.h was compiled with
    `-D__PLUMED_WRAPPER_CXX_DEFAULT_INVALID`. For internal usage.
  */

  static Plumed makeValid()__PLUMED_WRAPPER_CXX_NOEXCEPT  {
    plumed p=plumed_create();
    Plumed pp(p);
    plumed_finalize(p);
    return pp;
  }


  /**
     Retrieve the C plumed structure for this object.

     Notice that the resulting plumed structure is a weak reference and
     should NOT be finalized, unless a new reference is explicitly added
  \verbatim
  Plumed p;
  plumed c=p;
  plumed_finalize(c); // <- this is wrong
  \endverbatim
  \verbatim
  Plumed p;
  plumed c=plumed_create_reference(p);
  plumed_finalize(c); // <- this is right
  \endverbatim
  */
  operator plumed()const __PLUMED_WRAPPER_CXX_NOEXCEPT {
    return main;
  }

  /**
     Retrieve a FORTRAN handler for this object
      \param c The FORTRAN handler (a char[32]).
    Notice that the resulting plumed structure is a weak reference and
    should NOT be finalized, unless a new reference is explicitly added.
  */
  void toFortran(char*c)const __PLUMED_WRAPPER_CXX_NOEXCEPT {
    plumed_c2f(main,c);
  }

  /**
     Retrieve a void* handler for this object. Available as of PLUMED 2.5.
    Notice that the resulting plumed structure is a weak reference and
    should NOT be finalized, unless a new reference is explicitly added.
  */
  void* toVoid()const __PLUMED_WRAPPER_CXX_NOEXCEPT {
    return plumed_c2v(main);
  }

  /**
    Increase reference counter. Available as of PLUMED 2.5.

    Using this method improperly might interfere with correct object construction
    and destruction.
    If you want to play with this, also try to compile using `-D__PLUMED_WRAPPER_DEBUG_REFCOUNT=1` and see what happens.

    A possible usage is to transfer the ownership of a temporary
    object when it is converted
  \verbatim
  plumed p=Plumed::dlopen(path).incref()
  // without incref(), the just constructed object will be destroyed
  // when the temporary object is deleted.
  ... do stuff ...
  plumed_finalize(p);
  \endverbatim

  */
  Plumed& incref() __PLUMED_WRAPPER_CXX_NOEXCEPT {
    plumed_create_reference(main);
    return *this;
  }

  /**
    Decrease reference counter. Available as of PLUMED 2.5.

    Using this method improperly might interfere with correct object construction
    and destruction.
    If you want to play with this, also try to compile using `-D__PLUMED_WRAPPER_DEBUG_REFCOUNT=1` and see what happens.
  */
  Plumed& decref() __PLUMED_WRAPPER_CXX_NOEXCEPT {
// calling decref on a moved plumed object should give an error, so we do not check if main.p!=NULL here:
    plumed_finalize(main);
    return *this;
  }

private:

  /**
    Private version of cmd. It is used here to avoid duplication of code between typesafe and not-typesafe versions
  */
  static void cmd_priv(plumed main,const char*key, SafePtr& safe, plumed_error*error=__PLUMED_WRAPPER_CXX_NULLPTR) {

    plumed_error error_cxx;
    plumed_error_init(&error_cxx);

    plumed_nothrow_handler nothrow;
    if(error) {
      plumed_error_init(error);
      nothrow.ptr=error;
    } else {
      nothrow.ptr=&error_cxx;
    }
    nothrow.handler=plumed_error_set;

    try {
      plumed_cmd_safe_nothrow(main,key,safe.get_safeptr(),nothrow);
    } catch (...) {
      assert(error_cxx.code==0); /* no need to plumed_error_finalize here */
      /*
        When loading a kernel <=2.4, plumed_cmd_nothrow could throw an exception.
        If the exception is transmitted through the C interface and arrives here,
        we translate it so as to free the virtual tables of the loaded kernel.
      */
      rethrow();
    }
    /* plumed_error_rethrow is finalizing */
    if(!error && error_cxx.code!=0) {
      plumed_error_rethrow_cxx(error_cxx);
    }
  }

public:

#if __cplusplus > 199711L

private:

  // Small class to manage termination of string_view.
  // The class has a SSO with size 128, so that most messages should fit without
  // any allocation
  class CString {
    /// local buffer (fast)
    char static_buffer[128];
    /// dynamic buffer (requires allocation)
    std::unique_ptr<char[]> dynamic_buffer;
    /// actual pointer
    const char * data;
    /// Move constructor is deleted
    CString(CString&&) = delete;
    /// Move assignment operator is deleted
    CString& operator=(CString&&) = delete;
  public:
    /// Initialize from a const char*, copying the address
    CString(const char* str) noexcept {
      data=str;
      static_buffer[0]='\0';
    }
    /// Initialize from a std:string, taking the address of the corresponding c_str
    CString(const std::string & str) noexcept {
      data=str.c_str();
      static_buffer[0]='\0';
    }
#if __cplusplus >= 201703L
    /// Initialize from a std::string_view, only C++17
    /// Add a null terminator. If possible, use a local buffer, other wise allocate one.
    CString(std::string_view str) {
      std::size_t len=str.length();
      char* buffer;
      if(sizeof(static_buffer)>=len+1) {
        // in this case, the string_view fits in the local buffer
        buffer=static_buffer;
      } else {
        // in this case, the string_view does not fit in the local buffer
        // hence we allocate a unique_ptr
        dynamic_buffer=std::make_unique<char[]>(len+1);
        buffer=dynamic_buffer.get();
      }
      // at this point, buffer is guaranteed to have size >= len+1
      str.copy(buffer,len);
      buffer[len]='\0'; // ensure null termination
      data=buffer;
      // Notice that static_buffer must not be touched here: it might be the buffer that has just been filled.
    }
#endif
    operator const char* () const noexcept {
      return data;
    }
  };

  /// Internal tool to convert initializer_list to shape
  /// This is just taking an initializer list and making a std::array
  std::array<std::size_t,5>  make_shape(std::initializer_list<SizeLike> shape) {
    if(shape.size()>4) {
      throw Plumed::ExceptionTypeError("Maximum shape size is 4");
    }
    std::array<std::size_t,5> shape_;
    unsigned j=0;
    for(auto i : shape) {
      shape_[j]=i.size;
      j++;
    }
    shape_[j]=0;
    return shape_;
  }

  /// Internal utility to append a shape.
  /// Create a new shape where newindex has been appended to the last non zero element.
  std::array<std::size_t,5> append_size(std::size_t* shape,std::size_t newindex) {
    std::array<std::size_t,5> shape_ {};
    // A zero extent terminates the metadata. Do not replace an empty outer
    // dimension with a nonzero inner one during recursive flattening.
    if(shape[0]==0 || newindex==0) {
      return shape_;
    }
    unsigned i;
    for(i=0; i<4; i++) {
      shape_[i]=shape[i];
      if(shape[i]==0) {
        break;
      }
    } // one less because we need to append another number!
    if(i==4) {
      throw Plumed::ExceptionTypeError("Maximum shape size is 4");
    }
    shape_[i]=newindex;
    shape_[i+1]=0;
    return shape_;
  }

/// Helper functions for interpreting commands. **They are all internals**.
/// cmd_helper is called when we have no shape information associated.
/// cmd_helper_with_shape is called when we have shape information associated.
/// cmd_helper_with_nelem is called when we have size information associated.
/// The nocopy bool tells us if this pointer is pointing to a temporary variable, it is propagated by the cmd_helper_with_shape version
/// It makes sure PLUMED will not keep a copy.
/// The variants below change for the type of the val argument
/// There is a chain of SFINAE conditions. This would be better implement with if constexpr, but we avoid doing so
/// to keep this compatible with C++11.

/// cmd_helper with custom array val (includes std::array)
/// temporaries are detected and the information is propragated
  template<typename Key,typename T, typename std::enable_if<wrapper::is_custom_array<typename std::remove_reference<T>::type>::value, int>::type = 0>
  void cmd_helper(Key && key,T&& val) {
    std::size_t shape[] { wrapper::custom_array_size<T>(), 0 };
    auto ptr=wrapper::custom_array_cast(std::addressof(val));
    cmd_helper_with_shape(std::forward<Key>(key),shape[0] ? ptr : decltype(ptr)(),shape, std::is_rvalue_reference<T&&>::value);
  }

/// cmd_helper with size/data val (typically, std::vector, std::string, small_vector, etc)
/// temporaries are detected and the information is propragated
  template<typename Key,typename T, typename std::enable_if<!wrapper::is_custom_array<typename std::remove_reference<T>::type>::value && wrapper::has_size_and_data<T>::value, int>::type = 0>
  void cmd_helper(Key && key,T&& val) {
    std::size_t shape[] { wrapper::size(val), 0 };
    // Zero cannot distinguish empty storage from an unknown capacity in the ABI.
    auto ptr=val.data();
    cmd_helper_with_shape(std::forward<Key>(key),shape[0] ? ptr : decltype(ptr)(),shape, std::is_rvalue_reference<T&&>::value);
  }

/// cmd_helper with raw pointer val
/// temporaries are not detected. The pointer can be saved even for a temporary pointer value such as cmd("a",&a)
/// here we use std::remove_reference to detect properly pointers to arrays
  template<typename Key,typename T, typename std::enable_if<!wrapper::is_custom_array<typename std::remove_reference<T>::type>::value && !wrapper::has_size_and_data<T>::value && std::is_pointer<typename std::remove_reference<T>::type>::value, int>::type = 0>
  void cmd_helper(Key && key,T&& val) {
#if __PLUMED_WRAPPER_CXX_DETECT_SHAPES_STRICT
    // this would be strict checking
    // "a pointer without a specified size is meant to be pointing to a size 1 object"
    std::size_t shape[] {  0, 0 };
    if(val) {
      shape[0]=1;
    }
    cmd_helper_with_shape(std::forward<Key>(key),val,shape);
#else
    if(wrapper::is_custom_array<typename std::remove_pointer<typename std::remove_reference<T>::type>::type>::value) {
      // if we are passing a pointer to a fixed sized array, we make sure to retain the information related to
      // the rank of the array and the following (fixed) dimensions
      std::size_t shape[] {  0, 0 };
      if(val) {
        shape[0]=std::numeric_limits<std::size_t>::max();
      }
      cmd_helper_with_shape(std::forward<Key>(key),val,shape);
    } else {
      // otherwise, for backward compatibility, the pointer is assumed with no shape information
      SafePtr s(val,0,nullptr);
      cmd_priv(main,CString(key),s);
    }
#endif
  }

/// cmd_helper in remaining cases, that is when val is passed by value
/// temporaries are not detected. However, the argument is passed by value and its address is not copyable anyway
  template<typename Key,typename T, typename std::enable_if<!wrapper::is_custom_array<typename std::remove_reference<T>::type>::value && !wrapper::has_size_and_data<T>::value && !std::is_pointer<typename std::remove_reference<T>::type>::value, int>::type = 0>
  void cmd_helper(Key && key,T&& val) {
    SafePtr s(val,0,nullptr);
    cmd_priv(main,CString(key),s);
  }

/// cmd_helper_with_shape with custom array val (includes std::array and C arrays)
/// nocopy information is propagated
  template<typename Key,typename T, typename std::enable_if<wrapper::is_custom_array<T>::value, int>::type = 0>
  void cmd_helper_with_shape(Key && key,T* val, __PLUMED_WRAPPER_STD size_t* shape,bool nocopy=false) {
    auto newptr=wrapper::custom_array_cast(val);
    if(wrapper::custom_array_size<T>()==0) {
      newptr=nullptr;
    }
    auto newshape=append_size(shape,wrapper::custom_array_size<T>());
    cmd_helper_with_shape(std::forward<Key>(key),newptr,newshape.data(),nocopy);
  }

/// cmd_helper_with_shape with pointer to simple type val.
/// nocopy information is used to pass the proper flags to plumed
  template<typename Key,typename T, typename std::enable_if<!wrapper::is_custom_array<T>::value, int>::type = 0>
  void cmd_helper_with_shape(Key && key,T* val, __PLUMED_WRAPPER_STD size_t* shape,bool nocopy=false) {
    static_assert(!wrapper::has_size_and_data<T>::value,
                  "cmd cannot flatten nested dynamic containers");
    // Explicit shape metadata may be unknown; inferred empties were nulled above.
    SafePtr s(val,0,shape);
    if(nocopy) {
      s.safeptr.flags |= 0x10000000;
    }
    cmd_priv(main,CString(key),s);
  }

#if ! __PLUMED_WRAPPER_CXX_DETECT_SHAPES_STRICT
/// cmd_helper_with_nelem with custom array val (includes std::array)
/// this helper is only used for backward compatibility, so it does not need to take into account
/// the copyability of the pointer
  template<typename Key,typename T, typename std::enable_if<wrapper::is_custom_array<T>::value, int>::type = 0>
  void cmd_with_nelem(Key && key,T* val, __PLUMED_WRAPPER_STD size_t nelem) {
    std::size_t shape[] {  0, 0 };
    if(val) {
      shape[0]=nelem;
    }
    cmd_helper_with_shape(std::forward<Key>(key),val,shape);
  }

/// cmd_helper_with_nelem with pointer to simple type val.
/// this helper is only used for backward compatibility, so it does not need to take into account
/// the copyability of the pointer
  template<typename Key,typename T, typename std::enable_if<!wrapper::is_custom_array<T>::value, int>::type = 0>
  void cmd_with_nelem(Key && key,T* val, __PLUMED_WRAPPER_STD size_t nelem) {
    // pointer, directly managed by SafePtr
    SafePtr s(val,nelem,nullptr);
    cmd_priv(main,CString(key),s);
  }
#endif

public:

  /**
     Send a command to this plumed object
      \param key The name of the command to be executed
      \note Similar to \ref plumed_cmd(). It actually called \ref plumed_cmd_nothrow() and
            rethrow any exception raised within PLUMED.
  */
  template<typename Key>
  void cmd(Key && key) {
    SafePtr s;
    cmd_priv(main,CString(key),s);
  }

  /**
     Send a command to this plumed object
      \param key The name of the command to be executed
      \param val The argument.
  */
  template<typename Key,typename T>
  void cmd(Key && key,T&& val) {
    cmd_helper(std::forward<Key>(key),std::forward<T>(val));
  }

  /**
     Send a command to this plumed object
      \param key The name of the command to be executed
      \param val The argument.
      \note This overload accepts a pointer and corresponding size
            information. It's usage is discouraged:
            the overload accepting shape information should be preferred.
  */

  template<typename Key,typename T, typename I, typename std::enable_if<std::is_integral<I>::value, int>::type = 0>
  void cmd(Key && key,T* val, I nelem) {
#if __PLUMED_WRAPPER_CXX_DETECT_SHAPES_STRICT
    // the condition depends on T so that the assertion only fires when this overload is instantiated
    static_assert(!std::is_same<T,T>::value,"in strict mode you cannot pass nelem, please pass full shape instead");
#else
    cmd_with_nelem(std::forward<Key>(key),val,__PLUMED_WRAPPER_STD size_t(nelem));
#endif
  }

  /**
     Send a command to this plumed object
      \param key The name of the command to be executed
      \param val The argument.
      \note This overload accepts a pointer and corresponding shape
            information. Shape is passed a size_t pointer,
            but the overload accepting an initializer_list
            has a more friendly syntax.
  */
  template<typename Key,typename T>
  void cmd(Key && key,T* val, __PLUMED_WRAPPER_STD size_t* shape) {
    unsigned i;
    for(i=0; i<5; i++)
      if(shape[i]==0) {
        break;
      }
    if(i==5) {
      throw Plumed::ExceptionTypeError("Maximum shape size is 4");
    }
    cmd_helper_with_shape(std::forward<Key>(key),val,shape);
  }

  /**
     Send a command to this plumed object
      \param key The name of the command to be executed
      \param val The argument.
      \note This overload accepts a pointer and corresponding shape
            information. Shape is passed a size_t pointer,
            but the overload accepting an initializer_list
            has a more friendly syntax.
  */
  template<typename Key,typename T>
  void cmd(Key && key,T* val, std::initializer_list<SizeLike> shape) {
    auto shape_=make_shape(shape);
    cmd_helper_with_shape(std::forward<Key>(key),val,shape_.data());
  }

public:

#else

  /**
     Send a command to this plumed object
      \param key The name of the command to be executed
      \note Similar to \ref plumed_cmd(). It actually called \ref plumed_cmd_nothrow() and
            rethrow any exception raised within PLUMED.
  */
  void cmd(const char*key) {
    plumed_cmd_cxx(main,key);
  }


  /**
     Send a command to this plumed object
      \param key The name of the command to be executed
      \param val The argument, passed by value.
      \note Similar to \ref plumed_cmd(). It actually called \ref plumed_cmd_nothrow() and
            rethrow any exception raised within PLUMED.
      \note Unless PLUMED library is <=2.7,
             the type of the argument is checked.
  */
  template<typename T>
  void cmd(const char*key,T val) {
    plumed_cmd_cxx(main,key,val);
  }

  /**
     Send a command to this plumed object
      \param key The name of the command to be executed
      \param val The argument, passed by pointer.
      \param shape A zero-terminated array containing the shape of the data.
      \note Similar to \ref plumed_cmd(). It actually called \ref plumed_cmd_nothrow() and
            rethrow any exception raised within PLUMED.
      \note Unless PLUMED library is <=2.7,
             the type of the argument is checked. If shape is passed, it is also
             checked that PLUMED access only compatible indexes.
  */
  template<typename T>
  void cmd(const char*key,T* val, const __PLUMED_WRAPPER_STD size_t* shape) {
    unsigned i;
    for(i=0; i<5; i++)
      if(shape[i]==0) {
        break;
      }
    if(i==5) {
      throw Plumed::ExceptionTypeError("Maximum shape size is 4");
    }
    plumed_cmd_cxx(main,key,val,shape);
  }

  /**
     Send a command to this plumed object
      \param key The name of the command to be executed
      \param val The argument, passed by pointer.
      \param nelem The number of elements passed.
      \note Similar to \ref plumed_cmd(). It actually called \ref plumed_cmd_nothrow() and
            rethrow any exception raised within PLUMED.
      \note Unless PLUMED library is <=2.7,
             the type of the argument is checked.  nelem is used to check
             the maximum index interpreting the array as flattened.
  */
  template<typename T>
  void cmd(const char*key,T* val, __PLUMED_WRAPPER_STD size_t nelem) {
    plumed_cmd_cxx(main,key,val,nelem);
  }

#endif


  /**
     Destructor

     It calls \ref plumed_finalize(). Notice that this is done also if the
     constructor failed (that is, if it returned an invalid object). This allows
     declaring Plumed objects also if PLUMED is actually not available, provided
     one does not use the \ref cmd method.

     Destructor is virtual so as to allow correct inheritance from Plumed object.
  */
#if __PLUMED_WRAPPER_CXX_POLYMORPHIC
  virtual
#endif
  ~Plumed() __PLUMED_WRAPPER_CXX_NOEXCEPT {
// the check is needed to avoid calling plumed_finalize on moved objects
    if(main.p) {
      plumed_finalize(main);
    }
  }

  /**
    These functions can be used to make plumed_cmd behave as the C++ wrapper PLMD::Plumed::cmd,
    namely implement typechecks and rethrowing exception.
    To be used through the macro plumed_cmd (defined when __PLUMED_WRAPPER_CXX_BIND_C==1).
    They are also used by the Plumed::cmd functions to avoid code duplication.
    Available as of PLUMED 2.8.
  */
  static void plumed_cmd_cxx(plumed p,const char*key,plumed_error* error=__PLUMED_WRAPPER_CXX_NULLPTR) {
    SafePtr s;
    cmd_priv(p,key,s,error);
  }

  /**
    These functions can be used to make plumed_cmd behave as the C++ wrapper PLMD::Plumed::cmd,
    namely implement typechecks and rethrowing exception.
    To be used through the macro plumed_cmd (defined when __PLUMED_WRAPPER_CXX_BIND_C==1).
    They are also used by the Plumed::cmd functions to avoid code duplication.
    Available as of PLUMED 2.8.
  */
  template<typename T>
  static void plumed_cmd_cxx(plumed p,const char*key,T val,plumed_error* error=__PLUMED_WRAPPER_CXX_NULLPTR) {
    SafePtr s(val,0,__PLUMED_WRAPPER_CXX_NULLPTR);
    cmd_priv(p,key,s,error);
  }

  /**
    These functions can be used to make plumed_cmd behave as the C++ wrapper PLMD::Plumed::cmd,
    namely implement typechecks and rethrowing exception.
    To be used through the macro plumed_cmd (defined when __PLUMED_WRAPPER_CXX_BIND_C==1).
    They are also used by the Plumed::cmd functions to avoid code duplication.
    Available as of PLUMED 2.8.
  */
  template<typename T>
  static void plumed_cmd_cxx(plumed p,const char*key,T* val,plumed_error* error=__PLUMED_WRAPPER_CXX_NULLPTR) {
    SafePtr s(val,0,__PLUMED_WRAPPER_CXX_NULLPTR);
    cmd_priv(p,key,s,error);
  }

  /**
    These functions can be used to make plumed_cmd behave as the C++ wrapper PLMD::Plumed::cmd,
    namely implement typechecks and rethrowing exception.
    To be used through the macro plumed_cmd (defined when __PLUMED_WRAPPER_CXX_BIND_C==1).
    They are also used by the Plumed::cmd functions to avoid code duplication.
    Available as of PLUMED 2.8.
  */
  template<typename T>
  static void plumed_cmd_cxx(plumed p,const char*key,T* val, __PLUMED_WRAPPER_STD size_t nelem,plumed_error* error=__PLUMED_WRAPPER_CXX_NULLPTR) {
    SafePtr s(val,nelem,__PLUMED_WRAPPER_CXX_NULLPTR);
    cmd_priv(p,key,s,error);
  }

  /**
    These functions can be used to make plumed_cmd behave as the C++ wrapper PLMD::Plumed::cmd,
    namely implement typechecks and rethrowing exception.
    To be used through the macro plumed_cmd (defined when __PLUMED_WRAPPER_CXX_BIND_C==1).
    They are also used by the Plumed::cmd functions to avoid code duplication.
    Available as of PLUMED 2.8.
  */
  template<typename T>
  static void plumed_cmd_cxx(plumed p,const char*key,T* val, const __PLUMED_WRAPPER_STD size_t* shape,plumed_error* error=__PLUMED_WRAPPER_CXX_NULLPTR) {
    unsigned i;
    for(i=0; i<5; i++)
      if(shape[i]==0) {
        break;
      }
    if(i==5) {
      throw Plumed::ExceptionTypeError("Maximum shape size is 4");
    }
    SafePtr s(val,0,shape);
    cmd_priv(p,key,s,error);
  }


#if __PLUMED_WRAPPER_GLOBAL /*{*/
  /**
    \related Plumed
    This function can be used to make plumed_gcmd behave as the C++ wrapper PLMD::Plumed::gcmd,
    namely implement typechecks and rethrowing exception.
    To be used through the macro plumed_gcmd (defined when __PLUMED_WRAPPER_CXX_BIND_C==1).
    Available as of PLUMED 2.8.
  */

  /**
    These functions can be used to make plumed_cmd behave as the C++ wrapper PLMD::Plumed::cmd,
    namely implement typechecks and rethrowing exception.
    To be used through the macro plumed_cmd (defined when __PLUMED_WRAPPER_CXX_BIND_C==1).
    They are also used by the Plumed::cmd functions to avoid code duplication.
    Available as of PLUMED 2.8.
  */
  static void plumed_gcmd_cxx(const char*key,plumed_error* error=__PLUMED_WRAPPER_CXX_NULLPTR) {
    plumed_cmd_cxx(plumed_global(),key,error);
  }

  /**
    These functions can be used to make plumed_cmd behave as the C++ wrapper PLMD::Plumed::cmd,
    namely implement typechecks and rethrowing exception.
    To be used through the macro plumed_cmd (defined when __PLUMED_WRAPPER_CXX_BIND_C==1).
    They are also used by the Plumed::cmd functions to avoid code duplication.
    Available as of PLUMED 2.8.
  */
  template<typename T>
  static void plumed_gcmd_cxx(const char*key,T val,plumed_error* error=__PLUMED_WRAPPER_CXX_NULLPTR) {
    plumed_cmd_cxx(plumed_global(),key,val,error);
  }

  /**
    These functions can be used to make plumed_cmd behave as the C++ wrapper PLMD::Plumed::cmd,
    namely implement typechecks and rethrowing exception.
    To be used through the macro plumed_cmd (defined when __PLUMED_WRAPPER_CXX_BIND_C==1).
    They are also used by the Plumed::cmd functions to avoid code duplication.
    Available as of PLUMED 2.8.
  */
  template<typename T>
  static void plumed_gcmd_cxx(const char*key,T val, __PLUMED_WRAPPER_STD size_t nelem,plumed_error* error=__PLUMED_WRAPPER_CXX_NULLPTR) {
    plumed_cmd_cxx(plumed_global(),key,val,nelem,error);
  }

  /**
    These functions can be used to make plumed_cmd behave as the C++ wrapper PLMD::Plumed::cmd,
    namely implement typechecks and rethrowing exception.
    To be used through the macro plumed_cmd (defined when __PLUMED_WRAPPER_CXX_BIND_C==1).
    They are also used by the Plumed::cmd functions to avoid code duplication.
    Available as of PLUMED 2.8.
  */
  template<typename T>
  static void plumed_gcmd_cxx(const char*key,T val, const __PLUMED_WRAPPER_STD size_t* shape,plumed_error* error=__PLUMED_WRAPPER_CXX_NULLPTR) {
    unsigned i;
    for(i=0; i<5; i++)
      if(shape[i]==0) {
        break;
      }
    if(i==5) {
      throw Plumed::ExceptionTypeError("Maximum shape size is 4");
    }
    plumed_cmd_cxx(plumed_global(),key,val,shape,error);
  }

#endif /*}*/

#if __PLUMED_WRAPPER_CXX_BIND_C /*{*/

#define __PLUMED_WRAPPER_REDEFINE_CMD ::PLMD::Plumed::plumed_cmd_cxx

#if __PLUMED_WRAPPER_GLOBAL /*{*/
#define __PLUMED_WRAPPER_REDEFINE_GCMD ::PLMD::Plumed::plumed_gcmd_cxx
#endif /*}*/

#define __PLUMED_WRAPPER_REDEFINE_ERROR_RETHROW ::PLMD::Plumed::plumed_error_rethrow_cxx

#endif /*}*/

};

/**
  \related Plumed
  Comparison operator. Available as of PLUMED 2.5.
*/
inline
bool operator==(const Plumed&a,const Plumed&b) __PLUMED_WRAPPER_CXX_NOEXCEPT {
  return a.toVoid()==b.toVoid();
}

/**
  \related Plumed
  Comparison operator. Available as of PLUMED 2.5.
*/
inline
bool operator!=(const Plumed&a,const Plumed&b) __PLUMED_WRAPPER_CXX_NOEXCEPT {
  return a.toVoid()!=b.toVoid();
}

/**
  \related Plumed
  Comparison operator. Available as of PLUMED 2.5.
*/
inline
bool operator<=(const Plumed&a,const Plumed&b) __PLUMED_WRAPPER_CXX_NOEXCEPT {
  return a.toVoid()<=b.toVoid();
}

/**
  \related Plumed
  Comparison operator. Available as of PLUMED 2.5.
*/
inline
bool operator<(const Plumed&a,const Plumed&b) __PLUMED_WRAPPER_CXX_NOEXCEPT {
  return a.toVoid()<b.toVoid();
}

/**
  \related Plumed
  Comparison operator. Available as of PLUMED 2.5.
*/
inline
bool operator>=(const Plumed&a,const Plumed&b) __PLUMED_WRAPPER_CXX_NOEXCEPT {
  return a.toVoid()>=b.toVoid();
}

/**
  \related Plumed
  Comparison operator. Available as of PLUMED 2.5.
*/
inline
bool operator>(const Plumed&a,const Plumed&b) __PLUMED_WRAPPER_CXX_NOEXCEPT {
  return a.toVoid()>b.toVoid();
}

__PLUMED_WRAPPER_ANONYMOUS_END /*}*/

}

#endif /*}*/

#endif /*}*/

/* END OF DECLARATIONS */

/*

  1: emit implementation
  0: do not emit implementation

  Allows an implementation to be emitted together with the declarations.

  Used to decide if definitions should be emitted. This macro could have a different
  value when Plumed.h is reincluded. As a consequence, we map it to a local
  macro (__PLUMED_WRAPPER_IMPLEMENTATION_) that is reset at the end of this file.
*/

#ifdef __PLUMED_WRAPPER_IMPLEMENTATION
#define __PLUMED_WRAPPER_IMPLEMENTATION_ __PLUMED_WRAPPER_IMPLEMENTATION
#else
#define __PLUMED_WRAPPER_IMPLEMENTATION_ 0
#endif

/* BEGINNING OF DEFINITIONS */

#if __PLUMED_WRAPPER_IMPLEMENTATION_  /*{*/
#ifndef __PLUMED_wrapper_Plumed_implementation /*{*/
#define __PLUMED_wrapper_Plumed_implementation

/*
  the following macros only control the implementation
*/

/*
  1: enable the definition of plumed_symbol_table_reexport
  0: does not enable the definition of plumed_symbol_table_reexport

  This is only needed in the official plumed library to make
  the symbol table available. This is a hack to reexport the function table
  and is only needed when creating the library libplumed.so.
*/

#ifndef __PLUMED_WRAPPER_REEXPORT_SYMBOL_TABLE
#define __PLUMED_WRAPPER_REEXPORT_SYMBOL_TABLE 0
#endif

/*
  1: write on stderr changes in reference counters
  0: do not write changes in reference counters

  Used for debugging.

  Only used in definitions.
*/

#ifndef __PLUMED_WRAPPER_DEBUG_REFCOUNT
#define __PLUMED_WRAPPER_DEBUG_REFCOUNT 0
#endif

/*
  1: emit plumed_kernel_register function (default)
  0: do not emit plumed_kernel_register function

  This function is only needed to avoid an extra warning when loading old (<=2.4) kernels.
  We might change its default in the future.

  Used only in definitions.
*/

#ifndef __PLUMED_WRAPPER_KERNEL_REGISTER
#define __PLUMED_WRAPPER_KERNEL_REGISTER 1
#endif

/*
  1: emit Fortran wrappers
  0: do not emit Fortran wrappers (default)

  Used only in definitions.
*/

#ifndef __PLUMED_WRAPPER_FORTRAN
#define __PLUMED_WRAPPER_FORTRAN 0
#endif

/*
  With internal interface, it does not make sense to emit kernel register or fortran interfaces
*/

#if ! __PLUMED_WRAPPER_EXTERN /*{*/
#undef __PLUMED_WRAPPER_KERNEL_REGISTER
#define __PLUMED_WRAPPER_KERNEL_REGISTER 0
#undef __PLUMED_WRAPPER_FORTRAN
#define __PLUMED_WRAPPER_FORTRAN 0
#endif /*}*/

#ifdef __PLUMED_HAS_DLOPEN /*{*/
#ifdef _WIN32 /*{*/
/*
  Windows has no dlopen: plumed_dlopen, plumed_dlsym, plumed_dlclose and plumed_dlerror
  (see below) are implemented with LoadLibrary. windows.h is included without its min and
  max macros, which would break std::min and std::max in the code including this file.
*/
#ifndef NOMINMAX
#define NOMINMAX
#define __PLUMED_WRAPPER_UNDEF_NOMINMAX
#endif
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#define __PLUMED_WRAPPER_UNDEF_WIN32_LEAN_AND_MEAN
#endif
#include <windows.h> /* LoadLibraryExW GetProcAddress FreeLibrary FormatMessageA */
#ifdef __PLUMED_WRAPPER_UNDEF_NOMINMAX
#undef NOMINMAX
#undef __PLUMED_WRAPPER_UNDEF_NOMINMAX
#endif
#ifdef __PLUMED_WRAPPER_UNDEF_WIN32_LEAN_AND_MEAN
#undef WIN32_LEAN_AND_MEAN
#undef __PLUMED_WRAPPER_UNDEF_WIN32_LEAN_AND_MEAN
#endif
/* dlopen modes have no equivalent with LoadLibrary and are ignored */
#define __PLUMED_WRAPPER_RTLD_NOW 0
#define __PLUMED_WRAPPER_RTLD_LOCAL 0
#define __PLUMED_WRAPPER_RTLD_GLOBAL 0
#else /*}{*/
#include <dlfcn.h> /* dlopen dlerror dlsym */
#define __PLUMED_WRAPPER_RTLD_NOW RTLD_NOW
#define __PLUMED_WRAPPER_RTLD_LOCAL RTLD_LOCAL
#define __PLUMED_WRAPPER_RTLD_GLOBAL RTLD_GLOBAL
#endif /*}*/
#endif /*}*/

#if __PLUMED_WRAPPER_CXX_STD
#include <cstdio>  /* fprintf */
#include <cstring> /* memcpy strlen strncpy memcmp memmove strcmp memcpy */
#include <cassert> /* assert */
#include <cstdlib> /* getenv malloc free abort */
#include <climits> /* CHAR_BIT */
#else
#include <stdio.h>
#include <string.h>
#include <assert.h>
#include <stdlib.h>
#include <limits.h>
#endif

/**
  Function pointer to plumed_create
*/

typedef void*(*plumed_create_pointer)(void);
/**
  Function pointer to plumed_cmd
*/
typedef void(*plumed_cmd_pointer)(void*,const char*,const void*);

/**
  Function pointer to plumed_finalize
*/
typedef void(*plumed_finalize_pointer)(void*);

/**
   Holder for plumedmain function pointers.
*/
typedef struct {
  plumed_create_pointer create;
  plumed_cmd_pointer cmd;
  plumed_finalize_pointer finalize;
} plumed_plumedmain_function_holder;

/**
  Holder for plumed symbol table.

  The table contains pointers to function exported from plumed. Functions can be added increasing the version number.
  Notice that the default way to extend functionalities is by adding cmd strings. This is a last resort, and all new
  functions should be explicitly motivated. Here's the addition:

  version=2, cmd_nothrow.

  This function accepts an extra argument `plumed_nothrow_handler*handler`.
  In case an exception is thrown within plumed, it just calls `handler->handler(handler->ptr,code,message,opt)` and return.
  An alternative would have been to install an error handler (with a call to cmd("setErrorHandler")). However, the cost
  of doing it everytime Plumed::cmd is called is too high. On the other hand, installing it only at object construction
  is very risky since and object created in that way would not report any error if manipulated from the C interface.
  So, it looks like this is the only possibility.

  version=3, cmd_safe and cmd_safe_nothrow

  These are functions that accept a plumed_safeptr object, which can carry information about the passed type and size.
  Since new information should be passed at every cmd call, this can only be obtained by adding new cmd calls.

  version=4, thread-safe reference counter

  These functions allow to access a thread-safe reference counter that is stored within the PlumedMain object.
  This allows avoiding to enable atomic access also the C compiler used build Plumed.c. It's added here and not as a new
  cmd since this is a very low-level functionality.
*/
typedef struct {
  /**
    Version number.

    Minimum value is 1.
  */
  int version;
  /**
    Pointers to standard plumed functions (create/cmd/finalize).

    Always available.
  */
  plumed_plumedmain_function_holder functions;
  /**
    Pointer to a cmd function guaranteed not to throw exceptions.

    Available with version>=2.
  */
  void (*cmd_nothrow)(void*plumed,const char*key,const void*val,plumed_nothrow_handler);
  /**
    Pointer to a cmd function that accepts typeinfos.

    Available with version>=3.
  */
  void (*cmd_safe)(void*plumed,const char*key,plumed_safeptr);

  /**
    Pointer to a cmd function guaranteed not to throw exceptions and that accepts typeinfos.

    Available with version>=3.
  */
  void (*cmd_safe_nothrow)(void*plumed,const char*key,plumed_safeptr,plumed_nothrow_handler);

  /**
    Pointer to a function that increments the internal reference counter.

    Available with version>=4.
  */
  unsigned (*create_reference)(void*);
  /**
    Pointer to a function that decrements the internal reference counter.

    Available with version>=4.
  */
  unsigned (*delete_reference)(void*);
  /**
    Pointer to a function that returns the internal reference counter.

    Available with version>=4.
  */
  unsigned (*use_count)(void*);

  /**
    Pointer to a constructor that reports exceptions through a callback.

    Available with version>=5.
  */
  void* (*create_nothrow)(plumed_nothrow_handler);
} plumed_symbol_table_type;

/* Utility to convert function pointers to pointers, just for the sake of printing them */
#define __PLUMED_CONVERT_FPTR(ptr,fptr) { ptr=__PLUMED_WRAPPER_CXX_NULLPTR; __PLUMED_WRAPPER_STD memcpy(&ptr,&fptr,(sizeof(fptr)>sizeof(ptr)?sizeof(ptr):sizeof(fptr))); }

#define __PLUMED_GETENV __PLUMED_WRAPPER_STD getenv
#define __PLUMED_FPRINTF __PLUMED_WRAPPER_STD fprintf

/**
  Historically (PLUMED<=2.4) register for plumedmain function pointers.
  As of PLUMED>=2.5, this function does not do anything except for reporting the attempt to register
  something. It always returns NULL. The function should be here anyway to allow an incomplete
  libplumedKernel (<=2.4), expecting this function to be present, to be loaded correctly.
*/
#if __PLUMED_WRAPPER_KERNEL_REGISTER
/* Since it is only called from outside, it must be hardcoded to be extern */
__PLUMED_WRAPPER_EXTERN_C_BEGIN /*{*/
extern plumed_plumedmain_function_holder* plumed_kernel_register(const plumed_plumedmain_function_holder*);
plumed_plumedmain_function_holder* plumed_kernel_register(const plumed_plumedmain_function_holder* f) {
  void* tmpptr;
  if(f) {
    if(__PLUMED_GETENV("PLUMED_LOAD_DEBUG")) {
      __PLUMED_FPRINTF(stderr,"+++ Ignoring registration at %p (",__PLUMED_WRAPPER_STATIC_CAST(const void*,f));
      __PLUMED_CONVERT_FPTR(tmpptr,f->create);
      __PLUMED_FPRINTF(stderr,"%p,",tmpptr);
      __PLUMED_CONVERT_FPTR(tmpptr,f->cmd);
      __PLUMED_FPRINTF(stderr,"%p,",tmpptr);
      __PLUMED_CONVERT_FPTR(tmpptr,f->finalize);
      __PLUMED_FPRINTF(stderr,"%p) +++\n",tmpptr);
    }
  }
  return __PLUMED_WRAPPER_CXX_NULLPTR;
}
__PLUMED_WRAPPER_EXTERN_C_END /*}*/
#endif

#if defined( __PLUMED_HAS_DLOPEN) /*{*/

/*
  Functions used to load the kernel: dlopen, dlsym, dlclose and dlerror,
  or their equivalents on Windows.
  They are declared static (internal linkage) so that they are not visible from outside.
*/
#ifdef _WIN32 /*{*/

/**
  Load a library with LoadLibraryExW. The path is interpreted as UTF-8 (as passed by
  the python interface) and, if it is not valid UTF-8, in the ANSI code page (as
  returned by getenv). mode is ignored.
*/
__PLUMED_WRAPPER_INTERNALS_BEGIN
void* plumed_dlopen(const char*path,int mode) {
  HMODULE handle;
  wchar_t* wpath;
  wchar_t* fullpath;
  int n;
  int i;
  int separator;
  DWORD length;
  DWORD written;
  DWORD flags;
  DWORD error;
  __PLUMED_WRAPPER_STD size_t bytes;
  (void) mode;
  SetLastError(0);
  n=MultiByteToWideChar(CP_UTF8,MB_ERR_INVALID_CHARS,path,-1,__PLUMED_WRAPPER_CXX_NULLPTR,0);
  if(n<=0) {
    return __PLUMED_WRAPPER_STATIC_CAST(void*, LoadLibraryA(path));
  }
  bytes=n*sizeof(wchar_t);
  if(bytes/sizeof(wchar_t)!=__PLUMED_WRAPPER_STATIC_CAST(__PLUMED_WRAPPER_STD size_t,n)) {
    SetLastError(ERROR_NOT_ENOUGH_MEMORY);
    return __PLUMED_WRAPPER_CXX_NULLPTR;
  }
  wpath=__PLUMED_WRAPPER_STATIC_CAST(wchar_t*, plumed_malloc(bytes));
  if(!wpath) {
    SetLastError(ERROR_NOT_ENOUGH_MEMORY);
    return __PLUMED_WRAPPER_CXX_NULLPTR;
  }
  if(!MultiByteToWideChar(CP_UTF8,MB_ERR_INVALID_CHARS,path,-1,wpath,n)) {
    error=GetLastError();
    plumed_free(wpath);
    SetLastError(error);
    return __PLUMED_WRAPPER_CXX_NULLPTR;
  }
  /* LoadLibraryEx requires backslashes */
  separator=0;
  for(i=0; i<n; i++) {
    if(wpath[i]==L'/') {
      wpath[i]=L'\\';
    }
    if(wpath[i]==L'\\' || wpath[i]==L':') {
      separator=1;
    }
  }
  /*
    As with dlopen, a path containing a directory is a file, and a relative one is relative
    to the current directory: LoadLibraryEx would look for it in the DLL search path instead,
    which might not contain the current directory. The path is thus made absolute, which also
    allows using LOAD_WITH_ALTERED_SEARCH_PATH, so that the libraries the kernel depends on are
    searched in its directory. A name without directory is searched in the standard order.
  */
  flags=0;
  if(separator) {
    length=GetFullPathNameW(wpath,0,__PLUMED_WRAPPER_CXX_NULLPTR,__PLUMED_WRAPPER_CXX_NULLPTR);
    if(length>0) {
      bytes=length*sizeof(wchar_t);
      fullpath=__PLUMED_WRAPPER_CXX_NULLPTR;
      if(bytes/sizeof(wchar_t)==length) {
        fullpath=__PLUMED_WRAPPER_STATIC_CAST(wchar_t*, plumed_malloc(bytes));
      }
      if(!fullpath) {
        plumed_free(wpath);
        SetLastError(ERROR_NOT_ENOUGH_MEMORY);
        return __PLUMED_WRAPPER_CXX_NULLPTR;
      }
      written=GetFullPathNameW(wpath,length,fullpath,__PLUMED_WRAPPER_CXX_NULLPTR);
      if(written>0 && written<length) {
        plumed_free(wpath);
        wpath=fullpath;
        flags=LOAD_WITH_ALTERED_SEARCH_PATH;
      } else {
        plumed_free(fullpath);
      }
    }
  }
  handle=LoadLibraryExW(wpath,__PLUMED_WRAPPER_CXX_NULLPTR,flags);
  /* keep the error of LoadLibraryExW for plumed_dlerror */
  error=GetLastError();
  plumed_free(wpath);
  SetLastError(error);
  return __PLUMED_WRAPPER_STATIC_CAST(void*, handle);
}
__PLUMED_WRAPPER_INTERNALS_END

__PLUMED_WRAPPER_INTERNALS_BEGIN
void* plumed_dlsym(void*handle,const char*name) {
  FARPROC function;
  void* pointer;
  function=GetProcAddress(__PLUMED_WRAPPER_STATIC_CAST(HMODULE, handle),name);
  /* GetProcAddress returns a function pointer also for data (e.g. plumed_symbol_table) */
  __PLUMED_WRAPPER_STD memcpy(&pointer,&function,sizeof(pointer));
  return pointer;
}
__PLUMED_WRAPPER_INTERNALS_END

__PLUMED_WRAPPER_INTERNALS_BEGIN
int plumed_dlclose(void*handle) {
  return FreeLibrary(__PLUMED_WRAPPER_STATIC_CAST(HMODULE, handle)) ? 0 : 1;
}
__PLUMED_WRAPPER_INTERNALS_END

/**
  Message describing the last error, using caller-owned storage on Windows.
*/
__PLUMED_WRAPPER_INTERNALS_BEGIN
const char* plumed_dlerror(char* message,__PLUMED_WRAPPER_STD size_t capacity) {
  DWORD error;
  DWORD length;
  char digits[16];
  int ndigits;
  error=GetLastError();
  length=FormatMessageA(FORMAT_MESSAGE_FROM_SYSTEM|FORMAT_MESSAGE_IGNORE_INSERTS,__PLUMED_WRAPPER_CXX_NULLPTR,
                        error,0,message,__PLUMED_WRAPPER_STATIC_CAST(DWORD, capacity),__PLUMED_WRAPPER_CXX_NULLPTR);
  while(length>0 && (message[length-1]=='\n' || message[length-1]=='\r' || message[length-1]==' ')) {
    message[--length]='\0';
  }
  if(length==0) {
    /* "error code N", without sprintf (deprecated with MSVC) */
    __PLUMED_WRAPPER_STD memcpy(message,"error code ",11);
    ndigits=0;
    do {
      digits[ndigits++]=__PLUMED_WRAPPER_STATIC_CAST(char, '0'+error%10);
      error/=10;
    } while(error>0);
    for(length=0; ndigits>0; length++) {
      message[11+length]=digits[--ndigits];
    }
    message[11+length]='\0';
  }
  return message;
}
__PLUMED_WRAPPER_INTERNALS_END

#else /*}{*/

__PLUMED_WRAPPER_INTERNALS_BEGIN
void* plumed_dlopen(const char*path,int mode) {
  return dlopen(path,mode);
}
__PLUMED_WRAPPER_INTERNALS_END

__PLUMED_WRAPPER_INTERNALS_BEGIN
void* plumed_dlsym(void*handle,const char*name) {
  return dlsym(handle,name);
}
__PLUMED_WRAPPER_INTERNALS_END

__PLUMED_WRAPPER_INTERNALS_BEGIN
int plumed_dlclose(void*handle) {
  return dlclose(handle);
}
__PLUMED_WRAPPER_INTERNALS_END

__PLUMED_WRAPPER_INTERNALS_BEGIN
const char* plumed_dlerror(char* message,__PLUMED_WRAPPER_STD size_t capacity) {
  (void) message;
  (void) capacity;
  return dlerror();
}
__PLUMED_WRAPPER_INTERNALS_END

#endif /*}*/

#if defined(__PLUMED_HAS_DLOPEN) && (__PLUMED_WRAPPER_LINK_RUNTIME || defined(__PLUMED_WRAPPER_SHARED_DLOPEN))
/* Both wrappers default to local visibility. */
__PLUMED_WRAPPER_INTERNALS_BEGIN
int plumed_load_global(void) {
  const char* load_namespace=__PLUMED_GETENV("PLUMED_LOAD_NAMESPACE");
  return load_namespace && !__PLUMED_WRAPPER_STD strcmp(load_namespace,"GLOBAL");
}
__PLUMED_WRAPPER_INTERNALS_END
#endif

/**
Try to dlopen a path with a given mode.
If the dlopen command fails, it tries to strip the `Kernel` part of the name.

This function is declared static (internal linkage) so that it is not visible from outside.
It is first declared then defined to make sure it is a regular C static function.
*/

__PLUMED_WRAPPER_INTERNALS_BEGIN
void* plumed_attempt_dlopen(const char*path,int mode) {
  char* pathcopy;
  char error_message[512];
  void* p;
  char* pc;
  __PLUMED_WRAPPER_STD size_t strlenpath;
  __PLUMED_WRAPPER_STD size_t pos;
  int found;
  p=__PLUMED_WRAPPER_CXX_NULLPTR;
  pc=__PLUMED_WRAPPER_CXX_NULLPTR;
  strlenpath=0;
  pos=0;
  found=0;
  plumed_dlerror(error_message,sizeof(error_message));
  p=plumed_dlopen(path,mode);
  if(!p) {
    /*
      Something went wrong. We try to remove "Kernel" string from the PLUMED_KERNEL variable
      and load directly the shared library. Notice that this particular path is only expected
      to be necessary when using PLUMED<=2.4 and the symbols in the main executable are
      not visible. All the other cases (either PLUMED>=2.5 or symbols in the main executable visible)
      should work correctly without entering here.
    */
    __PLUMED_FPRINTF(stderr,"+++ An error occurred. Message from dlopen(): %s +++\n",plumed_dlerror(error_message,sizeof(error_message)));
    strlenpath=__PLUMED_WRAPPER_STD strlen(path);
    /* search the last occurrence of "Kernel" using indexes, so that no pointer outside the buffer is ever formed */
    if(strlenpath>=6) {
      pos=strlenpath-5;
      while(pos>0) {
        pos--;
        if(!__PLUMED_WRAPPER_STD memcmp(path+pos,"Kernel",6)) {
          found=1;
          break;
        }
      }
    }
    if(found) {
      pathcopy=__PLUMED_WRAPPER_STATIC_CAST(char*, plumed_malloc(strlenpath+1));
      if(!pathcopy) {
        __PLUMED_FPRINTF(stderr,"+++ Allocation error while preparing the legacy kernel path +++\n");
        return __PLUMED_WRAPPER_CXX_NULLPTR;
      }
      __PLUMED_WRAPPER_STD memcpy(pathcopy,path,strlenpath+1);
      pc=pathcopy+pos;
      __PLUMED_WRAPPER_STD memmove(pc, pc+6, __PLUMED_WRAPPER_STD strlen(pc)-5);
      __PLUMED_FPRINTF(stderr,"+++ This error is expected if you are trying to load a kernel <=2.4\n");
      __PLUMED_FPRINTF(stderr,"+++ Trying %s +++\n",pathcopy);
      plumed_dlerror(error_message,sizeof(error_message));
      p=plumed_dlopen(pathcopy,mode);
      if(!p) {
        __PLUMED_FPRINTF(stderr,"+++ An error occurred. Message from dlopen(): %s +++\n",plumed_dlerror(error_message,sizeof(error_message)));
      }
      plumed_free(pathcopy);
    }
  }
  return p;
}
__PLUMED_WRAPPER_INTERNALS_END

/**
  Utility to search for a function.
*/
#ifdef __cplusplus
#define __PLUMED_WRAPPER_SEARCHF_CAST(functype,func,tmpptr) func=reinterpret_cast<functype>(tmpptr)
#else
#define __PLUMED_WRAPPER_SEARCHF_CAST(functype,func,tmpptr) do { \
  assert(sizeof(func)==sizeof(tmpptr)); \
  memcpy(&(func),&(tmpptr),sizeof(func)); \
} while(0)
#endif
#define __PLUMED_SEARCH_FUNCTION(functype,tmpptr,handle,func,name,debug) \
  if(!func) { \
    tmpptr=plumed_dlsym(handle,name); \
    if(tmpptr) { \
      __PLUMED_WRAPPER_SEARCHF_CAST(functype,func,tmpptr); \
      if(debug) __PLUMED_FPRINTF(stderr,"+++ %s found at %p +++\n",name,tmpptr); \
    } else { \
      if(debug) __PLUMED_FPRINTF(stderr,"+++ Function %s not found\n",name); \
    } \
  }

/**
Search symbols in a dlopened library.

This function is declared static (internal linkage) so that it is not visible from outside.
*/
__PLUMED_WRAPPER_INTERNALS_BEGIN
void plumed_search_symbols(void* handle, plumed_plumedmain_function_holder* f,plumed_symbol_table_type** table) {
  plumed_plumedmain_function_holder functions;
  plumed_symbol_table_type* table_ptr;
  void* tmpptr;
  char* debug;
  functions.create=__PLUMED_WRAPPER_CXX_NULLPTR;
  functions.cmd=__PLUMED_WRAPPER_CXX_NULLPTR;
  functions.finalize=__PLUMED_WRAPPER_CXX_NULLPTR;
  table_ptr=__PLUMED_WRAPPER_CXX_NULLPTR;
  tmpptr=__PLUMED_WRAPPER_CXX_NULLPTR;
  /*
    Notice that as of PLUMED 2.5 we ignore self registrations.
    Pointers are searched in the form of a single pointer to a structure, which
    is the standard way in PLUMED 2.5, as well as using alternative names used in
    PLUMED 2.0 to 2.4 (e.g. plumedmain_create) and in some intermediate versions between
    PLUMED 2.4 and 2.5 (e.g. plumed_plumedmain_create). The last chance is probably
    unnecessary and might be removed at some point.
  */
  debug=__PLUMED_GETENV("PLUMED_LOAD_DEBUG");
  table_ptr=__PLUMED_WRAPPER_STATIC_CAST(plumed_symbol_table_type*, plumed_dlsym(handle,"plumed_symbol_table"));
  if(table_ptr) {
    functions=table_ptr->functions;
  }
  if(debug) {
    if(table_ptr) {
      __PLUMED_FPRINTF(stderr,"+++ plumed_symbol_table version %i found at %p +++\n",table_ptr->version,__PLUMED_WRAPPER_STATIC_CAST(void*,table_ptr));
      __PLUMED_FPRINTF(stderr,"+++ plumed_function_pointers found at %p (",__PLUMED_WRAPPER_STATIC_CAST(void*,&table_ptr->functions));
      __PLUMED_CONVERT_FPTR(tmpptr,functions.create);
      __PLUMED_FPRINTF(stderr,"%p,",tmpptr);
      __PLUMED_CONVERT_FPTR(tmpptr,functions.cmd);
      __PLUMED_FPRINTF(stderr,"%p,",tmpptr);
      __PLUMED_CONVERT_FPTR(tmpptr,functions.finalize);
      __PLUMED_FPRINTF(stderr,"%p) +++\n",tmpptr);
    } else {
      __PLUMED_FPRINTF(stderr,"+++ plumed_symbol_table (available in PLUMED>=2.5) not found, perhaps kernel is older +++\n");
    }
  }
  /* only searches if they were not found already */
  __PLUMED_SEARCH_FUNCTION(plumed_create_pointer,tmpptr,handle,functions.create,"plumedmain_create",debug);
  __PLUMED_SEARCH_FUNCTION(plumed_create_pointer,tmpptr,handle,functions.create,"plumed_plumedmain_create",debug);
  __PLUMED_SEARCH_FUNCTION(plumed_cmd_pointer,tmpptr,handle,functions.cmd,"plumedmain_cmd",debug);
  __PLUMED_SEARCH_FUNCTION(plumed_cmd_pointer,tmpptr,handle,functions.cmd,"plumed_plumedmain_cmd",debug);
  __PLUMED_SEARCH_FUNCTION(plumed_finalize_pointer,tmpptr,handle,functions.finalize,"plumedmain_finalize",debug);
  __PLUMED_SEARCH_FUNCTION(plumed_finalize_pointer,tmpptr,handle,functions.finalize,"plumed_plumedmain_finalize",debug);
  if(functions.create && functions.cmd && functions.finalize) {
    if(debug) {
      __PLUMED_FPRINTF(stderr,"+++ PLUMED was loaded correctly +++\n");
    }
    *f=functions;
    if(table) {
      *table=table_ptr;
    }
  } else {
    if(!functions.create) {
      __PLUMED_FPRINTF(stderr,"+++ Pointer to (plumed_)plumedmain_create not found +++\n");
    }
    if(!functions.cmd) {
      __PLUMED_FPRINTF(stderr,"+++ Pointer to (plumed_)plumedmain_cmd not found +++\n");
    }
    if(!functions.finalize) {
      __PLUMED_FPRINTF(stderr,"+++ Pointer to (plumed_)plumedmain_finalize not found +++\n");
    }
    f->create=__PLUMED_WRAPPER_CXX_NULLPTR;
    f->cmd=__PLUMED_WRAPPER_CXX_NULLPTR;
    f->finalize=__PLUMED_WRAPPER_CXX_NULLPTR;
    if(table) {
      *table=__PLUMED_WRAPPER_CXX_NULLPTR;
    }
  }
}
__PLUMED_WRAPPER_INTERNALS_END

#endif /*}*/


#if __PLUMED_WRAPPER_REEXPORT_SYMBOL_TABLE

/*
  Here is the case where plumed_symbol_table is
  visible as extern. We first declare it (together with plumed_symbol_table_init) ...
*/

__PLUMED_WRAPPER_EXTERN_C_BEGIN
extern
plumed_symbol_table_type plumed_symbol_table;
__PLUMED_WRAPPER_EXTERN_C_END
__PLUMED_WRAPPER_EXTERN_C_BEGIN
extern
void plumed_symbol_table_init(void);
__PLUMED_WRAPPER_EXTERN_C_END

/*
  ... and then make available a function that returns the address
  of the symbol table.
*/
__PLUMED_WRAPPER_C_BEGIN
plumed_symbol_table_type* plumed_symbol_table_reexport(void) {
  /* Older kernels may still require an explicit initialization call. */
  plumed_symbol_table_init();
  return &plumed_symbol_table;
}
__PLUMED_WRAPPER_C_END

#else

/*
  Here is the case where plumed_symbol_table is not
  visible as extern. We thus assume that plumed_symbol_table_reexport is
  available.
*/

__PLUMED_WRAPPER_EXTERN_C_BEGIN
extern plumed_symbol_table_type* plumed_symbol_table_reexport(void);
__PLUMED_WRAPPER_EXTERN_C_END
#endif

#ifdef __PLUMED_WRAPPER_SHARED_DLOPEN
static plumed_symbol_table_type* plumed_shared_symbol_table(void** handle);
static const char* plumed_shared_load_error(void);
#endif

/*
  Returns the global pointers, either those available at link time or those
  found in the library loaded at PLUMED_KERNEL env var.
  If plumed_symbol_table_ptr is not NULL, it is used to return a pointer to the symbol table
  (if available).
  Notice that problems can be detected checking if the functions have a NULL ptr.
  On the other hand, the symbol table pointer might be NULL just because the plumed version is <=2.4.
  If handle is not NULL, it is used to return a dlopen handle that could be subsequently dlclosed.
*/
__PLUMED_WRAPPER_INTERNALS_BEGIN
void plumed_retrieve_functions(plumed_plumedmain_function_holder* functions, plumed_symbol_table_type** plumed_symbol_table_ptr,void** handle) {
#if ! __PLUMED_WRAPPER_LINK_RUNTIME
  /*
    The linked interface uses the symbol table supplied by its wrapper,
    independent of the PLUMED_KERNEL environment variable.
  */
#ifdef __PLUMED_WRAPPER_SHARED_DLOPEN
  plumed_symbol_table_type* ptr=plumed_shared_symbol_table(handle);
#else
  plumed_symbol_table_type* ptr=plumed_symbol_table_reexport();
  if(handle) {
    *handle=__PLUMED_WRAPPER_CXX_NULLPTR;
  }
#endif
  if(plumed_symbol_table_ptr) {
    *plumed_symbol_table_ptr=ptr;
  }
  if(functions) {
    plumed_plumedmain_function_holder empty= {__PLUMED_WRAPPER_CXX_NULLPTR,__PLUMED_WRAPPER_CXX_NULLPTR,__PLUMED_WRAPPER_CXX_NULLPTR};
    *functions=ptr ? ptr->functions : empty;
  }
#elif ! defined(__PLUMED_HAS_DLOPEN)
  /*
    When dlopen is not available, we hard code them to NULL
  */
  plumed_plumedmain_function_holder g= {__PLUMED_WRAPPER_CXX_NULLPTR,__PLUMED_WRAPPER_CXX_NULLPTR,__PLUMED_WRAPPER_CXX_NULLPTR};
  __PLUMED_FPRINTF(stderr,"+++ PLUMED has been compiled without dlopen and without a static kernel +++\n");
  if(plumed_symbol_table_ptr) {
    *plumed_symbol_table_ptr=__PLUMED_WRAPPER_CXX_NULLPTR;
  }
  if(handle) {
    *handle=__PLUMED_WRAPPER_CXX_NULLPTR;
  }
  if(functions) {
    *functions=g;
  }
#else
  /*
    On the other hand, for runtime binding, we use dlsym to find the relevant functions.
  */
  plumed_plumedmain_function_holder g;
  /* search is done once and only once */
  const char* path;
  void* p;
  char* debug;
  int dlopenmode;
  g.create=__PLUMED_WRAPPER_CXX_NULLPTR;
  g.cmd=__PLUMED_WRAPPER_CXX_NULLPTR;
  g.finalize=__PLUMED_WRAPPER_CXX_NULLPTR;
  path=__PLUMED_GETENV("PLUMED_KERNEL");
  p=__PLUMED_WRAPPER_CXX_NULLPTR;
  debug=__PLUMED_GETENV("PLUMED_LOAD_DEBUG");
  dlopenmode=0;
  if(plumed_symbol_table_ptr) {
    *plumed_symbol_table_ptr=__PLUMED_WRAPPER_CXX_NULLPTR;
  }
  if(handle) {
    *handle=__PLUMED_WRAPPER_CXX_NULLPTR;
  }
#ifdef __PLUMED_DEFAULT_KERNEL
  /*
    This variable allows a default path for the kernel to be hardcoded.
    Can be useful for hardcoding the predefined plumed location
    still allowing the user to override this choice setting PLUMED_KERNEL.
    The path should be chosen at compile time adding e.g.
    -D__PLUMED_DEFAULT_KERNEL=/opt/local/lib/libplumed.dylib
  */
  /* This is required to add quotes */
#define PLUMED_QUOTE_DIRECT(name) #name
#define PLUMED_QUOTE(macro) PLUMED_QUOTE_DIRECT(macro)
  if(! (path && (*path) )) {
    path=PLUMED_QUOTE(__PLUMED_DEFAULT_KERNEL);
  }
#endif
#if defined(__PLUMED_PROGRAM_NAME) && defined(__PLUMED_SOEXT)
  if(! (path && (*path) )) {
    path="lib" __PLUMED_PROGRAM_NAME "Kernel." __PLUMED_SOEXT;
  }
#endif
  if(path && (*path)) {
    __PLUMED_FPRINTF(stderr,"+++ Loading the PLUMED kernel runtime +++\n");
    __PLUMED_FPRINTF(stderr,"+++ PLUMED_KERNEL=\"%s\" +++\n",path);
    if(debug) {
      __PLUMED_FPRINTF(stderr,"+++ Loading with mode RTLD_NOW");
    }
    dlopenmode=__PLUMED_WRAPPER_RTLD_NOW;
    if(plumed_load_global()) {
      dlopenmode=dlopenmode|__PLUMED_WRAPPER_RTLD_GLOBAL;
      if(debug) {
        __PLUMED_FPRINTF(stderr,"|RTLD_GLOBAL");
      }
    } else {
      dlopenmode=dlopenmode|__PLUMED_WRAPPER_RTLD_LOCAL;
      if(debug) {
        __PLUMED_FPRINTF(stderr,"|RTLD_LOCAL");
      }
    }
#ifdef RTLD_DEEPBIND
#if __PLUMED_WRAPPER_ENABLE_RTLD_DEEPBIND
    if(!__PLUMED_GETENV("PLUMED_LOAD_NODEEPBIND")) {
      dlopenmode=dlopenmode|RTLD_DEEPBIND;
      if(debug) {
        __PLUMED_FPRINTF(stderr,"|RTLD_DEEPBIND");
      }
    }
#endif
#endif
    if(debug) {
      __PLUMED_FPRINTF(stderr," +++\n");
    }
    p=plumed_attempt_dlopen(path,dlopenmode);
    if(p) {
      plumed_search_symbols(p,&g,plumed_symbol_table_ptr);
    }
  }
  if(handle) {
    *handle=p;
  }
  if(functions) {
    *functions=g;
  }
#endif
}
__PLUMED_WRAPPER_INTERNALS_END

/**
  Implementation.
  Small object used to store pointers directly into the plumed object defined in Plumed.h.
  This allows avoiding the extra function call to plumed_retrieve_functions at every cmd,
  at the cost of an extra indirection.
*/
typedef struct {
  /* Debug checks can detect handles from a different private layout. */
  char magic[5];
  unsigned char layout_version;
  /* Local counter: long is required by MSVC interlocked intrinsics and preserves
     the existing layout on supported LP64, LLP64 and ILP32 ABIs. */
  long refcount;
  /* handler to dlopened library. NULL if there was no library opened */
  void* dlhandle;
  /* non zero if, upon destruction, the library should be dlclosed */
  int dlclose;
  /* 1 if path to kernel was taken from PLUMED_KERNEL var, 0 otherwise */
  int used_plumed_kernel;
  /* function pointers */
  plumed_plumedmain_function_holder functions;
  /* pointer to the symbol table. NULL if kernel <=2.4 */
  plumed_symbol_table_type* table;
  /* pointer to plumed object */
  void* p;
  /* stored construction error, immutable after creation */
  plumed_error creation_error;
} plumed_implementation;

#define __PLUMED_WRAPPER_PIMPL_VERSION 2

/* Keep invalid objects safe to copy across threads too. This path is not used
   for successful calls to modern kernels, which own their atomic counter.
   Retain the serial fallback for compilers without atomic intrinsics.
   The __atomic builtins (GCC 4.7, clang) are used rather than the older __sync ones:
   the NVIDIA HPC compilers (nvc, nvc++), which define __GNUC__, compile the __sync
   builtins on a long as calls to __sync_*_8 functions of their own runtime, so that
   the wrapper compiled with nvc cannot be linked by another compiler (e.g. PLUMED
   configured with CC=nvc, which the NVHPC environment modules set, and CXX=g++).
   Keep __sync for GCC versions that predate __atomic. */
#if defined(_MSC_VER)
#include <intrin.h>
#define __PLUMED_WRAPPER_REFCOUNT_INC(p) _InterlockedIncrement(p)
#define __PLUMED_WRAPPER_REFCOUNT_DEC(p) _InterlockedDecrement(p)
#define __PLUMED_WRAPPER_REFCOUNT_LOAD(p) _InterlockedCompareExchange(p,0,0)
#elif defined(__clang__) || (defined(__GNUC__) && (__GNUC__*100+__GNUC_MINOR__>=407))
#define __PLUMED_WRAPPER_REFCOUNT_INC(p) __atomic_add_fetch(p,1,__ATOMIC_SEQ_CST)
#define __PLUMED_WRAPPER_REFCOUNT_DEC(p) __atomic_sub_fetch(p,1,__ATOMIC_SEQ_CST)
#define __PLUMED_WRAPPER_REFCOUNT_LOAD(p) __atomic_load_n(p,__ATOMIC_SEQ_CST)
#elif defined(__GNUC__) && (__GNUC__*100+__GNUC_MINOR__>=401) && !defined(__NVCOMPILER) && !defined(__PGI)
#define __PLUMED_WRAPPER_REFCOUNT_INC(p) __sync_add_and_fetch(p,1)
#define __PLUMED_WRAPPER_REFCOUNT_DEC(p) __sync_sub_and_fetch(p,1)
#define __PLUMED_WRAPPER_REFCOUNT_LOAD(p) __sync_fetch_and_add(p,0)
#else
#define __PLUMED_WRAPPER_REFCOUNT_INC(p) (++*(p))
#define __PLUMED_WRAPPER_REFCOUNT_DEC(p) (--*(p))
#define __PLUMED_WRAPPER_REFCOUNT_LOAD(p) (*(p))
#endif

__PLUMED_WRAPPER_INTERNALS_BEGIN
plumed_implementation* plumed_malloc_pimpl(void) {
  plumed_implementation* pimpl;
  /* allocate space for implementation object. this is free-ed in plumed_finalize(). */
  pimpl=__PLUMED_WRAPPER_STATIC_CAST(plumed_implementation*, plumed_malloc(sizeof(plumed_implementation)));
  if(!pimpl) {
    __PLUMED_FPRINTF(stderr,"+++ Allocation error +++\n");
    __PLUMED_WRAPPER_STD abort();
  }
  /* cppcheck-suppress nullPointerRedundantCheck */
  __PLUMED_WRAPPER_STD memcpy(pimpl->magic,"pLuME",sizeof(pimpl->magic));
  /* cppcheck-suppress nullPointerRedundantCheck */
  pimpl->layout_version=__PLUMED_WRAPPER_PIMPL_VERSION;
  /* cppcheck-suppress nullPointerRedundantCheck */
  pimpl->refcount=1;
#if __PLUMED_WRAPPER_DEBUG_REFCOUNT
  /* cppcheck-suppress nullPointerRedundantCheck */
  __PLUMED_FPRINTF(stderr,"refcount: new at %p\n",__PLUMED_WRAPPER_STATIC_CAST(void*,pimpl));
#endif
  /* cppcheck-suppress nullPointerRedundantCheck */
  pimpl->dlhandle=__PLUMED_WRAPPER_CXX_NULLPTR;
  /* cppcheck-suppress nullPointerRedundantCheck */
  pimpl->dlclose=0;
  /* cppcheck-suppress nullPointerRedundantCheck */
  pimpl->used_plumed_kernel=0;
  /* cppcheck-suppress nullPointerRedundantCheck */
  pimpl->functions.create=__PLUMED_WRAPPER_CXX_NULLPTR;
  /* cppcheck-suppress nullPointerRedundantCheck */
  pimpl->functions.cmd=__PLUMED_WRAPPER_CXX_NULLPTR;
  /* cppcheck-suppress nullPointerRedundantCheck */
  pimpl->functions.finalize=__PLUMED_WRAPPER_CXX_NULLPTR;
  /* cppcheck-suppress nullPointerRedundantCheck */
  pimpl->table=__PLUMED_WRAPPER_CXX_NULLPTR;
  /* cppcheck-suppress nullPointerRedundantCheck */
  pimpl->p=__PLUMED_WRAPPER_CXX_NULLPTR;
  plumed_error_init(&pimpl->creation_error);
  return pimpl;
}
__PLUMED_WRAPPER_INTERNALS_END

__PLUMED_WRAPPER_INTERNALS_BEGIN
void plumed_create_object(plumed_implementation* pimpl) {
  if(pimpl->functions.create) {
    assert(pimpl->functions.cmd);
    assert(pimpl->functions.finalize);
    if(pimpl->table && pimpl->table->version>=5 && pimpl->table->create_nothrow) {
      plumed_nothrow_handler nothrow;
      nothrow.ptr=&pimpl->creation_error;
      nothrow.handler=plumed_error_set;
      pimpl->p=pimpl->table->create_nothrow(nothrow);
    } else {
      pimpl->p=pimpl->functions.create();
    }
  }
}
__PLUMED_WRAPPER_INTERNALS_END

#ifndef NDEBUG

__PLUMED_WRAPPER_INTERNALS_BEGIN
int plumed_check_pimpl(plumed_implementation*pimpl) {
  if(!pimpl) {
    return 0;
  }
  if(__PLUMED_WRAPPER_STD memcmp(pimpl->magic,"pLuME",sizeof(pimpl->magic)) ||
      pimpl->layout_version!=__PLUMED_WRAPPER_PIMPL_VERSION) {
    return 0;
  }
  return 1;
}
__PLUMED_WRAPPER_INTERNALS_END
#endif
#undef __PLUMED_WRAPPER_PIMPL_VERSION

/* C wrappers: */

__PLUMED_WRAPPER_C_BEGIN
plumed plumed_create(void) {
  /* returned object */
  plumed p;
  /* pointer to implementation */
  plumed_implementation* pimpl;
#ifndef __PLUMED_WRAPPER_SHARED_DLOPEN
  /* possible value of PLUMED_LOAD_DLCLOSE environment variable */
  char *load_dlclose;
#endif
  /* allocate space for implementation object. this is free-ed in plumed_finalize(). */
  pimpl=plumed_malloc_pimpl();
  /* store pointers in pimpl */
  plumed_retrieve_functions(&pimpl->functions,&pimpl->table,&pimpl->dlhandle);
#ifdef __PLUMED_WRAPPER_SHARED_DLOPEN
  if(!pimpl->table) {
    plumed_error_set(&pimpl->creation_error,1,plumed_shared_load_error(),__PLUMED_WRAPPER_CXX_NULLPTR);
  }
#endif
#if __PLUMED_WRAPPER_LINK_RUNTIME
  /* note if PLUMED_KERNEL variable was used */
  pimpl->used_plumed_kernel=1;
#endif
  /* note if handle should not be dlclosed */
  pimpl->dlclose=1;
#ifndef __PLUMED_WRAPPER_SHARED_DLOPEN
  load_dlclose = __PLUMED_GETENV("PLUMED_LOAD_DLCLOSE");
  if(load_dlclose && !__PLUMED_WRAPPER_STD strcmp(load_dlclose,"no")) {
    pimpl->dlclose=0;
  }
#endif
  plumed_create_object(pimpl);
  /* store pimpl in returned object */
  p.p=pimpl;
  return p;
}
__PLUMED_WRAPPER_C_END

__PLUMED_WRAPPER_C_BEGIN
plumed plumed_create_dlopen(const char*path) {
  int dlopenmode;
  /* plumed_create_dlopen always uses RTLD_LOCAL and, when possible, RTLD_DEEPBIND to allow multiple versions */
#ifdef __PLUMED_HAS_DLOPEN
  dlopenmode=__PLUMED_WRAPPER_RTLD_NOW|__PLUMED_WRAPPER_RTLD_LOCAL;
#ifdef RTLD_DEEPBIND
#if __PLUMED_WRAPPER_ENABLE_RTLD_DEEPBIND
  if(!__PLUMED_GETENV("PLUMED_LOAD_NODEEPBIND")) {
    dlopenmode=dlopenmode|RTLD_DEEPBIND;
  }
#endif
#endif
#else
  dlopenmode=0;
#endif
  return plumed_create_dlopen2(path,dlopenmode);
}
__PLUMED_WRAPPER_C_END

__PLUMED_WRAPPER_C_BEGIN
plumed plumed_create_dlsym(void* dlhandle) {
  /* returned object */
  plumed p;
  /* pointer to implementation */
  plumed_implementation* pimpl;
  /* allocate space for implementation object. this is free-ed in plumed_finalize(). */
  pimpl=plumed_malloc_pimpl();
#ifdef __PLUMED_HAS_DLOPEN
  pimpl->dlhandle=dlhandle;
  plumed_search_symbols(pimpl->dlhandle,&pimpl->functions,&pimpl->table);
#else
  (void) dlhandle;
#endif
  plumed_create_object(pimpl);
  /* store pimpl in returned object */
  p.p=pimpl;
  return p;
}
__PLUMED_WRAPPER_C_END

__PLUMED_WRAPPER_C_BEGIN
plumed plumed_create_dlopen2(const char*path,int mode) {
#ifdef __PLUMED_HAS_DLOPEN
  /* returned object */
  plumed p;
  /* pointer to implementation */
  plumed_implementation* pimpl;
  char* load_dlclose;
  /* handler */
  void* dlhandle;
  dlhandle=__PLUMED_WRAPPER_CXX_NULLPTR;
  if(path) {
    dlhandle=plumed_attempt_dlopen(path,mode);
  }
  /* a NULL handle implies the file could not be loaded */
  if(dlhandle) {
    p=plumed_create_dlsym(dlhandle);
    /* obtain pimpl */
    pimpl=__PLUMED_WRAPPER_STATIC_CAST(plumed_implementation*, p.p);
    /* make sure the handler is closed when plumed is finalized */
    pimpl->dlclose=1;
    load_dlclose=__PLUMED_GETENV("PLUMED_LOAD_DLCLOSE");
    if(load_dlclose && !__PLUMED_WRAPPER_STD strcmp(load_dlclose,"no")) {
      pimpl->dlclose=0;
    }
    return p;
  }
#else
  (void) path;
  (void) mode;
#endif
  return plumed_create_invalid();
}
__PLUMED_WRAPPER_C_END

__PLUMED_WRAPPER_C_BEGIN
plumed plumed_create_reference(plumed p) {
  plumed_implementation* pimpl;
  /* obtain pimpl */
  pimpl=__PLUMED_WRAPPER_STATIC_CAST(plumed_implementation*, p.p);
  if(!pimpl) {
    return p;
  }
  assert(plumed_check_pimpl(pimpl));
  /* increase reference count */
  /* with PLUMED > 2.8, we can use an internal reference counter which is thread safe */
  if(pimpl->p && pimpl->table && pimpl->table->version>3) {
    pimpl->table->create_reference(pimpl->p);
  } else {
    __PLUMED_WRAPPER_REFCOUNT_INC(&pimpl->refcount);
  }
#if __PLUMED_WRAPPER_DEBUG_REFCOUNT
  __PLUMED_FPRINTF(stderr,"refcount: increase at %p\n",__PLUMED_WRAPPER_STATIC_CAST(void*,pimpl));
#endif
  return p;
}
__PLUMED_WRAPPER_C_END

__PLUMED_WRAPPER_C_BEGIN
plumed plumed_create_reference_v(void*v) {
  return plumed_create_reference(plumed_v2c(v));
}
__PLUMED_WRAPPER_C_END

__PLUMED_WRAPPER_C_BEGIN
plumed plumed_create_reference_f(const char*f) {
  return plumed_create_reference(plumed_f2c(f));
}
__PLUMED_WRAPPER_C_END

__PLUMED_WRAPPER_C_BEGIN
plumed plumed_create_invalid(void) {
  plumed p;
  plumed_implementation* pimpl;
  pimpl=plumed_malloc_pimpl();
  p.p=pimpl;
  return p;
}
__PLUMED_WRAPPER_C_END

__PLUMED_WRAPPER_C_BEGIN
void plumed_cmd(plumed p,const char*key,const void*val) {
  plumed_implementation* pimpl;
  /* obtain pimpl */
  pimpl=__PLUMED_WRAPPER_STATIC_CAST(plumed_implementation*, p.p);
  assert(!pimpl || plumed_check_pimpl(pimpl));
  if(!pimpl || !pimpl->p) {
    __PLUMED_FPRINTF(stderr,"+++ ERROR: You are trying to use an invalid plumed object. +++\n");
    if(pimpl && pimpl->used_plumed_kernel) {
      __PLUMED_FPRINTF(stderr,"+++ Check your PLUMED_KERNEL environment variable. +++\n");
    }
    __PLUMED_WRAPPER_STD abort();
  }
  assert(pimpl->functions.create);
  assert(pimpl->functions.cmd);
  assert(pimpl->functions.finalize);
  /* execute */
  (*(pimpl->functions.cmd))(pimpl->p,key,val);
}
__PLUMED_WRAPPER_C_END

/* Replay the error through the same callback protocol as a kernel exception.
   The callback can take its own copy while the handle retains the original. */
__PLUMED_WRAPPER_INTERNALS_BEGIN
void plumed_forward_error(const plumed_error* error,plumed_nothrow_handler nothrow) {
  while(error && error->code) {
    void* nested=__PLUMED_WRAPPER_CXX_NULLPTR;
    const void* options[]= {
      "c",__PLUMED_WRAPPER_CXX_NULLPTR,
      "C",__PLUMED_WRAPPER_CXX_NULLPTR,
      "p",__PLUMED_WRAPPER_CXX_NULLPTR,
      "q",__PLUMED_WRAPPER_CXX_NULLPTR,
      "n",__PLUMED_WRAPPER_CXX_NULLPTR,
      "k",__PLUMED_WRAPPER_CXX_NULLPTR,
      __PLUMED_WRAPPER_CXX_NULLPTR
    };
    options[1]=&error->error_code;
    options[3]=&error->error_category;
    options[5]=error->path1.ptr ? &error->path1 : __PLUMED_WRAPPER_CXX_NULLPTR;
    options[7]=error->path2.ptr ? &error->path2 : __PLUMED_WRAPPER_CXX_NULLPTR;
    options[9]=error->nested && error->nested->code ? &nested : __PLUMED_WRAPPER_CXX_NULLPTR;
    options[11]=error->missing_key;
    nothrow.handler(nothrow.ptr,error->code,plumed_error_what(*error),options);
    if(!nested) {
      break;
    }
    nothrow.ptr=nested;
    error=error->nested;
  }
}
__PLUMED_WRAPPER_INTERNALS_END

__PLUMED_WRAPPER_INTERNALS_BEGIN
void plumed_report_invalid(const plumed_implementation* pimpl,plumed_nothrow_handler nothrow) {
  if(pimpl && pimpl->creation_error.code) {
    plumed_forward_error(&pimpl->creation_error,nothrow);
  } else if(pimpl && pimpl->used_plumed_kernel) {
    nothrow.handler(nothrow.ptr,1,"You are trying to use plumed, but it is not available.\nCheck your PLUMED_KERNEL environment variable.",__PLUMED_WRAPPER_CXX_NULLPTR);
  } else {
    nothrow.handler(nothrow.ptr,1,"You are trying to use plumed, but it is not available.",__PLUMED_WRAPPER_CXX_NULLPTR);
  }
}
__PLUMED_WRAPPER_INTERNALS_END

__PLUMED_WRAPPER_C_BEGIN
int plumed_check_valid_nothrow(plumed p,plumed_nothrow_handler nothrow) {
  plumed_implementation* pimpl=__PLUMED_WRAPPER_STATIC_CAST(plumed_implementation*, p.p);
  assert(!pimpl || plumed_check_pimpl(pimpl));
  if(pimpl && pimpl->p) {
    return 1;
  }
  if(nothrow.handler) {
    plumed_report_invalid(pimpl,nothrow);
  }
  return 0;
}
__PLUMED_WRAPPER_C_END

__PLUMED_WRAPPER_C_BEGIN
void plumed_cmd_safe_nothrow(plumed p,const char*key,plumed_safeptr safe,plumed_nothrow_handler nothrow) {
  plumed_implementation* pimpl;
  /* This is to allow caller to use a null handler to imply that handling is not done */
  if(!nothrow.handler) {
    plumed_cmd_safe(p,key,safe);
    return;
  }
  /* obtain pimpl */
  pimpl=__PLUMED_WRAPPER_STATIC_CAST(plumed_implementation*, p.p);
  assert(!pimpl || plumed_check_pimpl(pimpl));
  if(!pimpl || !pimpl->p) {
    plumed_report_invalid(pimpl,nothrow);
    return;
  }
  assert(pimpl->functions.create);
  assert(pimpl->functions.cmd);
  assert(pimpl->functions.finalize);
  /* execute */
  if(pimpl->table && pimpl->table->version>2) {
    (*(pimpl->table->cmd_safe_nothrow))(pimpl->p,key,safe,nothrow);
  } else if(pimpl->table && pimpl->table->version>1) {
    (*(pimpl->table->cmd_nothrow))(pimpl->p,key,safe.ptr,nothrow);
  } else {
    (*(pimpl->functions.cmd))(pimpl->p,key,safe.ptr);
  }
}
__PLUMED_WRAPPER_C_END

__PLUMED_WRAPPER_C_BEGIN
void plumed_cmd_nothrow(plumed p,const char*key,const void*val,plumed_nothrow_handler nothrow) {
  plumed_safeptr safe;
  safe.ptr=val;
  safe.flags=0;
  safe.nelem=0;
  safe.shape=__PLUMED_WRAPPER_CXX_NULLPTR;
  safe.opt=__PLUMED_WRAPPER_CXX_NULLPTR;
  plumed_cmd_safe_nothrow(p,key,safe,nothrow);
}
__PLUMED_WRAPPER_C_END

__PLUMED_WRAPPER_C_BEGIN
void plumed_cmd_safe(plumed p,const char*key,plumed_safeptr safe) {
  plumed_implementation* pimpl;
  /* obtain pimpl */
  pimpl=__PLUMED_WRAPPER_STATIC_CAST(plumed_implementation*, p.p);
  assert(!pimpl || plumed_check_pimpl(pimpl));
  if(!pimpl || !pimpl->p) {
    __PLUMED_FPRINTF(stderr,"+++ ERROR: You are trying to use an invalid plumed object. +++\n");
    if(pimpl && pimpl->used_plumed_kernel) {
      __PLUMED_FPRINTF(stderr,"+++ Check your PLUMED_KERNEL environment variable. +++\n");
    }
    __PLUMED_WRAPPER_STD abort();
  }
  assert(pimpl->functions.create);
  assert(pimpl->functions.cmd);
  assert(pimpl->functions.finalize);
  /* execute */
  if(pimpl->table && pimpl->table->version>2) {
    (*(pimpl->table->cmd_safe))(pimpl->p,key,safe);
  } else {
    (*(pimpl->functions.cmd))(pimpl->p,key,safe.ptr);
  }
}
__PLUMED_WRAPPER_C_END


__PLUMED_WRAPPER_C_BEGIN
void plumed_finalize(plumed p) {
  plumed_implementation* pimpl;
  /* obtain pimpl */
  pimpl=__PLUMED_WRAPPER_STATIC_CAST(plumed_implementation*, p.p);
  if(!pimpl) {
    return;
  }
  assert(plumed_check_pimpl(pimpl));
#if __PLUMED_WRAPPER_DEBUG_REFCOUNT
  __PLUMED_FPRINTF(stderr,"refcount: decrease at %p\n",__PLUMED_WRAPPER_STATIC_CAST(void*,pimpl));
#endif
  /* with PLUMED > 2.8, we can use an internal reference counter which is thread safe */
  if(pimpl->p && pimpl->table && pimpl->table->version>3) {
    if(pimpl->table->delete_reference(pimpl->p)>0) {
      return;
    }
  } else {
    if(__PLUMED_WRAPPER_REFCOUNT_DEC(&pimpl->refcount)>0) {
      return;
    }
  }
  /* to allow finalizing an invalid plumed object, we only call
     finalize if the object is valid */
  if(pimpl->p) {
    assert(pimpl->functions.create);
    assert(pimpl->functions.cmd);
    assert(pimpl->functions.finalize);
    /* finalize */
    (*(pimpl->functions.finalize))(pimpl->p);
  }
#ifdef __PLUMED_HAS_DLOPEN
  /* dlclose library */
  if(pimpl->dlhandle && pimpl->dlclose) {
    if(__PLUMED_GETENV("PLUMED_LOAD_DEBUG")) {
      __PLUMED_FPRINTF(stderr,"+++ Unloading library\n");
    }
    plumed_dlclose(pimpl->dlhandle);
  }
#endif
#if __PLUMED_WRAPPER_DEBUG_REFCOUNT
  __PLUMED_FPRINTF(stderr,"refcount: delete at %p\n",__PLUMED_WRAPPER_STATIC_CAST(void*,pimpl));
#endif
  /* free pimpl space */
  plumed_error_finalize(pimpl->creation_error);
  plumed_free(pimpl);
}
__PLUMED_WRAPPER_C_END

__PLUMED_WRAPPER_C_BEGIN
int plumed_valid(plumed p) {
  plumed_implementation* pimpl;
  /* obtain pimpl */
  pimpl=__PLUMED_WRAPPER_STATIC_CAST(plumed_implementation*, p.p);
  assert(!pimpl || plumed_check_pimpl(pimpl));
  if(pimpl && pimpl->p) {
    return 1;
  } else {
    return 0;
  }
}
__PLUMED_WRAPPER_C_END

__PLUMED_WRAPPER_C_BEGIN
int plumed_use_count(plumed p) {
  plumed_implementation* pimpl;
  /* obtain pimpl */
  pimpl=__PLUMED_WRAPPER_STATIC_CAST(plumed_implementation*, p.p);
  if(!pimpl) {
    return 0;
  }
  assert(plumed_check_pimpl(pimpl));
  /* with PLUMED > 2.8, we can use an internal reference counter which is thread safe */
  if(pimpl->p && pimpl->table && pimpl->table->version>3) {
    return pimpl->table->use_count(pimpl->p);
  } else {
    return __PLUMED_WRAPPER_STATIC_CAST(int, __PLUMED_WRAPPER_REFCOUNT_LOAD(&pimpl->refcount));
  }
}
__PLUMED_WRAPPER_C_END

__PLUMED_WRAPPER_C_BEGIN
int plumed_installed(void) {
#ifdef __PLUMED_WRAPPER_SHARED_DLOPEN
  return plumed_shared_symbol_table(__PLUMED_WRAPPER_CXX_NULLPTR)!=__PLUMED_WRAPPER_CXX_NULLPTR;
#else
  plumed_plumedmain_function_holder functions;
  void* handle;
  int result;
  plumed_retrieve_functions(&functions,__PLUMED_WRAPPER_CXX_NULLPTR,&handle);
  result=functions.create && functions.cmd && functions.finalize;
#ifdef __PLUMED_HAS_DLOPEN
  if(handle) {
    const char* load_dlclose=__PLUMED_GETENV("PLUMED_LOAD_DLCLOSE");
    if(!load_dlclose || __PLUMED_WRAPPER_STD strcmp(load_dlclose,"no")) {
      if(__PLUMED_GETENV("PLUMED_LOAD_DEBUG")) {
        __PLUMED_FPRINTF(stderr,"+++ Unloading library\n");
      }
      plumed_dlclose(handle);
    }
  }
#endif
  return result;
#endif
}
__PLUMED_WRAPPER_C_END

__PLUMED_WRAPPER_C_BEGIN
void* plumed_malloc(__PLUMED_WRAPPER_STD size_t size) {
  void* ptr;
  ptr=__PLUMED_WRAPPER_STD malloc(size);
#if __PLUMED_WRAPPER_DEBUG_REFCOUNT
  if(ptr) {
    fprintf(stderr,"plumed_malloc: %p\n",ptr);
  }
#endif
  return ptr;
}
__PLUMED_WRAPPER_C_END

__PLUMED_WRAPPER_C_BEGIN
void plumed_free(void* ptr) {
  __PLUMED_WRAPPER_STD free(ptr);
#if __PLUMED_WRAPPER_DEBUG_REFCOUNT
  fprintf(stderr,"plumed_free: %p\n",ptr);
#endif
}
__PLUMED_WRAPPER_C_END

#if __PLUMED_WRAPPER_GLOBAL /*{*/

__PLUMED_WRAPPER_EXTERN_C_BEGIN

/* we declare a Plumed_g_main object here, in such a way that it is always available */

static plumed plumed_gmain= {__PLUMED_WRAPPER_CXX_NULLPTR};

plumed plumed_global(void) {
  return plumed_gmain;
}

void plumed_gcreate(void) {
  /* should be created once */
  assert(plumed_gmain.p==__PLUMED_WRAPPER_CXX_NULLPTR);
  plumed_gmain=plumed_create();
}

void plumed_gcmd(const char*key,const void*val) {
  plumed_cmd(plumed_gmain,key,val);
}

/* cppcheck-suppress passedByValue */
void plumed_gcmd_safe(const char*key,plumed_safeptr safe) {
  plumed_cmd_safe(plumed_gmain,key,safe);
}

void plumed_gfinalize(void) {
  plumed_finalize(plumed_gmain);
  plumed_gmain.p=__PLUMED_WRAPPER_CXX_NULLPTR;
}

int plumed_ginitialized(void) {
  if(plumed_gmain.p) {
    return 1;
  } else {
    return 0;
  }
}

int plumed_gvalid(void) {
  assert(plumed_gmain.p);
  return plumed_valid(plumed_gmain);
}

__PLUMED_WRAPPER_EXTERN_C_END

#endif /*}*/

__PLUMED_WRAPPER_C_BEGIN
void plumed_c2f(plumed p,char*c) {
  unsigned i;
  unsigned char* cc;
  /*
    Convert the address stored in p.p into a proper FORTRAN string
    made of only ASCII characters. For this to work, the two following
    assertions should be satisfied:
  */
  assert(CHAR_BIT<=12);
  assert(sizeof(p.p)<=16);

  assert(c);
  cc=__PLUMED_WRAPPER_REINTERPRET_CAST(unsigned char*,&p.p);
  for(i=0; i<sizeof(p.p); i++) {
    /*
      characters will range between '0' (ASCII 48) and 'o' (ASCII 111=48+63)
    */
    c[2*i]=cc[i]/64+48;
    c[2*i+1]=cc[i]%64+48;
  }
  for(; i<16; i++) {
    c[2*i]=' ';
    c[2*i+1]=' ';
  }
}
__PLUMED_WRAPPER_C_END

__PLUMED_WRAPPER_C_BEGIN
plumed plumed_f2c(const char*c) {
  plumed p;
  unsigned i;
  unsigned char* cc;

  assert(CHAR_BIT<=12);
  assert(sizeof(p.p)<=16);

  assert(c);

  /*
     needed to avoid cppcheck warning on uninitialized p
  */
  p.p=__PLUMED_WRAPPER_CXX_NULLPTR;
  cc=__PLUMED_WRAPPER_REINTERPRET_CAST(unsigned char*,&p.p);
  for(i=0; i<sizeof(p.p); i++) {
    assert(c[2*i]>=48 && c[2*i]<48+64);
    assert(c[2*i+1]>=48 && c[2*i+1]<48+64);
    /*
      perform the reversed transform
    */
    cc[i]=(c[2*i]-48)*64 + (c[2*i+1]-48);
  }
  for(; i<16; i++) {
    assert(c[2*i]==' ');
    assert(c[2*i+1]==' ');
  }
  return p;
}
__PLUMED_WRAPPER_C_END

__PLUMED_WRAPPER_C_BEGIN
void* plumed_c2v(plumed p) {
  assert(!p.p || plumed_check_pimpl(__PLUMED_WRAPPER_STATIC_CAST(plumed_implementation*,p.p)));
  return p.p;
}
__PLUMED_WRAPPER_C_END

__PLUMED_WRAPPER_C_BEGIN
plumed plumed_v2c(void* v) {
  plumed p;
  assert(!v || plumed_check_pimpl(__PLUMED_WRAPPER_STATIC_CAST(plumed_implementation*,v)));
  p.p=v;
  return p;
}
__PLUMED_WRAPPER_C_END

#if __PLUMED_WRAPPER_FORTRAN /*{*/

/*
  Fortran wrappers
  These are just like the global C wrappers. They are
  just defined here and not declared since they
  should not be used from c/c++ anyway.

  We use a macro that does the following:
  - declare a static function named NAME_static
  - declare a number of functions named NAME_ etc, with all possible
    fortran mangling schemes (zero, one, or two underscores, lower and upper case)
  - define the NAME_static function.

  The static function is used basically as an inline function in a C-compatible manner.
*/

#define __PLUMED_IMPLEMENT_FORTRAN(lower,upper,arg1,arg2) \
  static void lower ## _static arg1; \
  extern void lower      arg1 {lower ## _static arg2;} \
  extern void lower ##_  arg1 {lower ## _static arg2;} \
  extern void lower ##__ arg1 {lower ## _static arg2;} \
  extern void upper      arg1 {lower ## _static arg2;} \
  extern void upper ##_  arg1 {lower ## _static arg2;} \
  extern void upper ##__ arg1 {lower ## _static arg2;} \
  static void lower ## _static arg1

/* FORTRAN wrappers would only make sense as extern "C" */

__PLUMED_WRAPPER_EXTERN_C_BEGIN

__PLUMED_IMPLEMENT_FORTRAN(plumed_f_create,PLUMED_F_CREATE,(char*c),(c)) {
  plumed_c2f(plumed_create(),c);
}

__PLUMED_IMPLEMENT_FORTRAN(plumed_f_create_dlopen,PLUMED_F_CREATE_DLOPEN,(char*path,char*c),(path,c)) {
  plumed_c2f(plumed_create_dlopen(path),c);
}

__PLUMED_IMPLEMENT_FORTRAN(plumed_f_create_reference,PLUMED_F_CREATE_REFERENCE,(char* r,char*c),(r,c)) {
  plumed_c2f(plumed_create_reference_f(r),c);
}

__PLUMED_IMPLEMENT_FORTRAN(plumed_f_create_invalid,PLUMED_F_CREATE_INVALID,(char* c),(c)) {
  plumed_c2f(plumed_create_invalid(),c);
}

__PLUMED_IMPLEMENT_FORTRAN(plumed_f_cmd,PLUMED_F_CMD,(char*c,char*key,void*val),(c,key,val)) {
  plumed_cmd(plumed_f2c(c),key,val);
}

__PLUMED_IMPLEMENT_FORTRAN(plumed_f_finalize,PLUMED_F_FINALIZE,(char*c),(c)) {
  plumed_finalize(plumed_f2c(c));
}

__PLUMED_IMPLEMENT_FORTRAN(plumed_f_installed,PLUMED_F_INSTALLED,(int*i),(i)) {
  assert(i);
  *i=plumed_installed();
}

/* New in PLUMED 2.5 */
__PLUMED_IMPLEMENT_FORTRAN(plumed_f_valid,PLUMED_F_VALID,(char*c,int*i),(c,i)) {
  assert(i);
  *i=plumed_valid(plumed_f2c(c));
}

__PLUMED_IMPLEMENT_FORTRAN(plumed_f_use_count,PLUMED_F_USE_COUNT,(char*c,int*i),(c,i)) {
  assert(i);
  *i=plumed_use_count(plumed_f2c(c));
}

/* New in PLUMED 2.8 */

/* note: flags & (~0x1ffffff) removes bits that are set here (code and size) */

#define __PLUMED_IMPLEMENT_F_SAFEPTR_INNER(name,size,code) \
plumed_safeptr name(void*val,__PLUMED_WRAPPER_STD size_t nelem,__PLUMED_WRAPPER_STD size_t*shape,__PLUMED_WRAPPER_STD size_t flags,void*opt) {\
  plumed_safeptr safe; \
  safe.ptr=val; \
  safe.nelem=nelem; \
  safe.shape=shape; \
  safe.flags= (flags & (~0x1ffffffu)) + 0x10000*code + size; \
  safe.opt=opt; \
  return safe; \
}

#define __PLUMED_IMPLEMENT_F_SAFEPTR(type_,size,code) \
  __PLUMED_IMPLEMENT_F_SAFEPTR_INNER(plumed_f_safeptr_ ## type_,size,code) \
  __PLUMED_IMPLEMENT_F_SAFEPTR_INNER(plumed_f_safeptr_ ## type_ ## _scalar,size,code)

#define __PLUMED_IMPLEMENT_F_SAFEPTR_EMPTY(type_,code) \
        __PLUMED_IMPLEMENT_F_SAFEPTR(type_,0,code)

#define __PLUMED_IMPLEMENT_F_SAFEPTR_SIZED(type,type_,code) \
        __PLUMED_IMPLEMENT_F_SAFEPTR(type_,sizeof(type),code)

__PLUMED_IMPLEMENT_F_SAFEPTR_EMPTY(ptr,0)
__PLUMED_IMPLEMENT_F_SAFEPTR_SIZED(float,float,4)
__PLUMED_IMPLEMENT_F_SAFEPTR_SIZED(double,double,4)
__PLUMED_IMPLEMENT_F_SAFEPTR_SIZED(long double,long_double,4)
__PLUMED_IMPLEMENT_F_SAFEPTR_SIZED(int,int,3)
__PLUMED_IMPLEMENT_F_SAFEPTR_SIZED(short,short,3)
__PLUMED_IMPLEMENT_F_SAFEPTR_SIZED(long,long,3)
__PLUMED_IMPLEMENT_F_SAFEPTR_SIZED(char,char,3)

#if __PLUMED_WRAPPER_GLOBAL /*{*/

__PLUMED_IMPLEMENT_FORTRAN(plumed_f_global,PLUMED_F_GLOBAL,(char*c),(c)) {
  plumed_c2f(plumed_gmain,c);
}

__PLUMED_IMPLEMENT_FORTRAN(plumed_f_ginitialized,PLUMED_F_GINITIALIZED,(int*i),(i)) {
  assert(i);
  *i=plumed_ginitialized();
}

__PLUMED_IMPLEMENT_FORTRAN(plumed_f_gcreate,PLUMED_F_GCREATE,(void),()) {
  plumed_gcreate();
}

__PLUMED_IMPLEMENT_FORTRAN(plumed_f_gcmd,PLUMED_F_GCMD,(char*key,void*val),(key,val)) {
  plumed_gcmd(key,val);
}

__PLUMED_IMPLEMENT_FORTRAN(plumed_f_gfinalize,PLUMED_F_GFINALIZE,(void),()) {
  plumed_gfinalize();
}

/* New in PLUMED 2.5 */
__PLUMED_IMPLEMENT_FORTRAN(plumed_f_gvalid,PLUMED_F_GVALID,(int*i),(i)) {
  assert(i);
  *i=plumed_gvalid();
}

#endif /*}*/

__PLUMED_WRAPPER_EXTERN_C_END

#endif /*}*/

#endif /*}*/

#endif /*}*/

/* END OF DEFINITIONS */

#undef __PLUMED_WRAPPER_REFCOUNT_INC
#undef __PLUMED_WRAPPER_REFCOUNT_DEC
#undef __PLUMED_WRAPPER_REFCOUNT_LOAD

/* MPIW_HOST_ADAPTER_PRELUDE_BEGIN */
#if (__PLUMED_WRAPPER_MPI_PROVIDER_ADAPTER || __PLUMED_WRAPPER_MPI_HOST_ADAPTER) && !defined(PLUMED_MPIW_ADAPTER_PRELUDE_INCLUDED)
#define PLUMED_MPIW_ADAPTER_PRELUDE_INCLUDED 1
#if !defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)
/* A standalone provider uses only the MPI C API, even in C++ mode. */
#if __PLUMED_WRAPPER_MPI_PROVIDER_ADAPTER
#ifndef OMPI_SKIP_MPICXX
#define OMPI_SKIP_MPICXX 1
#endif
#ifndef MPICH_SKIP_MPICXX
#define MPICH_SKIP_MPICXX 1
#endif
#endif
#include <mpi.h>
#endif
#include <limits.h>
#include <stddef.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
// PLUMED_HEADER_ONLY
// PLUMED_C_COMPATIBLE
#ifndef __PLUMED_mpiwrap_provider_abi_h
#define __PLUMED_mpiwrap_provider_abi_h

/* Generated by generate.py from the reviewed provider ABI contract. */
#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
namespace PLMD {
namespace mpiwrap {
#endif

/* Provider library factory used by the environment-selected provider loader. */
#ifndef PLUMED_MPIW_PROVIDER_FACTORY_SYMBOL
#define PLUMED_MPIW_PROVIDER_FACTORY_SYMBOL "plumed_mpiw_provider_factory"
#endif

#define PLUMED_MPIW_PROVIDER_ABI_MAJOR UINT32_C(3)

#define PLUMED_MPIW_METADATA_REQUIRED UINT32_C(1)
#define PLUMED_MPIW_METADATA_MPI_USER_FUNCTION_ABI "callback:MPI_User_function"
#define PLUMED_MPIW_METADATA_MPI_ERRHANDLER_FUNCTION_ABI "callback:MPI_Comm_errhandler_function"
#define PLUMED_MPIW_CALLBACK_ABI_MPI5_C_V1 "mpi5-c-v1"
#define PLUMED_MPIW_CALLBACK_ABI_UNAVAILABLE "unavailable"
#define PLUMED_MPIW_VALUE_UTF8 UINT32_C(5)
#define PLUMED_MPIW_VALUE_ACCESSOR UINT32_C(7)
#define PLUMED_MPIW_VALUE_OPAQUE UINT32_C(8)

/* Function table entries erase the exact per-function transport signature.
   Callers must cast back to that generated signature before invoking it. */
typedef void (*plumed_mpi_generic_pointer)(void);
typedef void (*plumed_mpi_constant_accessor_pointer)(void *output);

typedef struct {
  uint32_t struct_size;      /* fixed entry layout within one ABI major */
  const char *name;          /* NUL-terminated; borrowed until install returns */
  uint32_t signature_id;
  uint32_t signature_version;
  uint32_t argument_count;
  plumed_mpi_generic_pointer function;
} plumed_mpi_function_entry;

typedef struct {
  uint32_t struct_size;      /* fixed entry layout within one ABI major */
  uint32_t value_type;
  uint32_t flags;
  const char *name;          /* NUL-terminated; borrowed until install returns */
  uint64_t value_size;       /* exact payload byte count at value */
  uint64_t native_value_size; /* accessor result width; zero for other values */
  const void *value;         /* payload copied by installer before install returns */
} plumed_mpi_metadata_entry;

typedef struct plumed_mpi_provider {
  uint32_t struct_size;
  uint32_t abi_major;
  uint32_t abi_minor;
  uint32_t ranks_are_threads;
  const char *description;   /* optional, NUL-terminated and borrowed */
  uint32_t native_comm_size;
  uint32_t native_group_size;
  uint32_t native_datatype_size;
  uint32_t native_request_size;
  uint32_t native_op_size;
  uint32_t native_errhandler_size;
  uint32_t native_status_size;
  uint32_t native_status_source_offset;
  uint32_t native_status_tag_offset;
  uint32_t native_status_error_offset;
  uint32_t native_fint_size;
  uint32_t native_fint_signed;
  uint64_t function_count;
  const plumed_mpi_function_entry *functions;
  uint64_t metadata_count;
  const plumed_mpi_metadata_entry *metadata;
} plumed_mpi_provider;

typedef const plumed_mpi_provider *(*plumed_mpi_factory_pointer)(void);

#ifdef __cplusplus
} // namespace mpiwrap
} // namespace PLMD
#endif

#endif
#endif
/* MPIW_HOST_ADAPTER_PRELUDE_END */

/* MPIW_HOST_ADAPTER_IMPLEMENTATION_BEGIN */
#if (__PLUMED_WRAPPER_MPI_PROVIDER_ADAPTER || __PLUMED_WRAPPER_MPI_HOST_ADAPTER) && !defined(PLUMED_MPIW_ADAPTER_IMPLEMENTATION_INCLUDED)
#define PLUMED_MPIW_ADAPTER_IMPLEMENTATION_INCLUDED 1
/* Minimal native-MPI provider adapter. All conversions happen in the kernel. */

#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
/* For standalone host builds without gromacs/version.h, callers may define the verified numeric version explicitly. */
#ifndef __PLUMED_WRAPPER_MPI_GROMACS_VERSION
#ifdef GMX_VERSION
#define __PLUMED_WRAPPER_MPI_GROMACS_VERSION GMX_VERSION
#else
#error "GROMACS tMPI host adapter requires GMX_VERSION or __PLUMED_WRAPPER_MPI_GROMACS_VERSION"
#endif
#endif
#if __PLUMED_WRAPPER_MPI_GROMACS_VERSION < 20260000
#error "GROMACS tMPI host adapter requires GROMACS 2026.0 or newer"
#endif
#endif

#ifdef __cplusplus
namespace PLMD {
namespace mpiwrap {
#if __PLUMED_WRAPPER_CXX_ANONYMOUS_NAMESPACE
namespace {
#endif
extern "C" {
#endif

#define PLUMED_MPIW_JOIN_INNER(a, b) a##b
#define PLUMED_MPIW_JOIN(a, b) PLUMED_MPIW_JOIN_INNER(a, b)
#define PLUMED_MPIW_STATIC_ASSERT(c, m) \
  typedef char PLUMED_MPIW_JOIN(plumed_mpiw_static_assert_, __LINE__)[(c) ? 1 : -1]

#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static void plumed_mpiw_MPI_Initialized(void *argument_0, void *result) {
  int native_result = tMPI_Initialized((int *)argument_0);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif
#else
static void plumed_mpiw_MPI_Initialized(void *argument_0, void *result) {
  int native_result = MPI_Initialized((int *)argument_0);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static void plumed_mpiw_MPI_Comm_dup(void *argument_0, void *argument_1, void *result) {
  tMPI_Comm native_argument_0;
  memcpy(&native_argument_0, argument_0, sizeof(native_argument_0));
  int native_result = tMPI_Comm_dup(native_argument_0, (tMPI_Comm *)argument_1);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif
#else
static void plumed_mpiw_MPI_Comm_dup(void *argument_0, void *argument_1, void *result) {
  MPI_Comm native_argument_0;
  memcpy(&native_argument_0, argument_0, sizeof(native_argument_0));
  int native_result = MPI_Comm_dup(native_argument_0, (MPI_Comm *)argument_1);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static void plumed_mpiw_MPI_Comm_free(void *argument_0, void *result) {
  int native_result = tMPI_Comm_free((tMPI_Comm *)argument_0);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif
#else
static void plumed_mpiw_MPI_Comm_free(void *argument_0, void *result) {
  int native_result = MPI_Comm_free((MPI_Comm *)argument_0);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static void plumed_mpiw_MPI_Comm_rank(void *argument_0, void *argument_1, void *result) {
  tMPI_Comm native_argument_0;
  memcpy(&native_argument_0, argument_0, sizeof(native_argument_0));
  int native_result = tMPI_Comm_rank(native_argument_0, (int *)argument_1);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif
#else
static void plumed_mpiw_MPI_Comm_rank(void *argument_0, void *argument_1, void *result) {
  MPI_Comm native_argument_0;
  memcpy(&native_argument_0, argument_0, sizeof(native_argument_0));
  int native_result = MPI_Comm_rank(native_argument_0, (int *)argument_1);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static void plumed_mpiw_MPI_Comm_size(void *argument_0, void *argument_1, void *result) {
  tMPI_Comm native_argument_0;
  memcpy(&native_argument_0, argument_0, sizeof(native_argument_0));
  int native_result = tMPI_Comm_size(native_argument_0, (int *)argument_1);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif
#else
static void plumed_mpiw_MPI_Comm_size(void *argument_0, void *argument_1, void *result) {
  MPI_Comm native_argument_0;
  memcpy(&native_argument_0, argument_0, sizeof(native_argument_0));
  int native_result = MPI_Comm_size(native_argument_0, (int *)argument_1);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static void plumed_mpiw_MPI_Comm_split(void *argument_0, void *argument_1, void *argument_2, void *argument_3, void *result) {
  tMPI_Comm native_argument_0;
  memcpy(&native_argument_0, argument_0, sizeof(native_argument_0));
  int native_argument_1;
  memcpy(&native_argument_1, argument_1, sizeof(native_argument_1));
  int native_argument_2;
  memcpy(&native_argument_2, argument_2, sizeof(native_argument_2));
  int native_result = tMPI_Comm_split(native_argument_0, native_argument_1, native_argument_2, (tMPI_Comm *)argument_3);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif
#else
static void plumed_mpiw_MPI_Comm_split(void *argument_0, void *argument_1, void *argument_2, void *argument_3, void *result) {
  MPI_Comm native_argument_0;
  memcpy(&native_argument_0, argument_0, sizeof(native_argument_0));
  int native_argument_1;
  memcpy(&native_argument_1, argument_1, sizeof(native_argument_1));
  int native_argument_2;
  memcpy(&native_argument_2, argument_2, sizeof(native_argument_2));
  int native_result = MPI_Comm_split(native_argument_0, native_argument_1, native_argument_2, (MPI_Comm *)argument_3);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static void plumed_mpiw_MPI_Abort(void *argument_0, void *argument_1, void *result) {
  tMPI_Comm native_argument_0;
  memcpy(&native_argument_0, argument_0, sizeof(native_argument_0));
  int native_argument_1;
  memcpy(&native_argument_1, argument_1, sizeof(native_argument_1));
  int native_result = tMPI_Abort(native_argument_0, native_argument_1);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif
#else
static void plumed_mpiw_MPI_Abort(void *argument_0, void *argument_1, void *result) {
  MPI_Comm native_argument_0;
  memcpy(&native_argument_0, argument_0, sizeof(native_argument_0));
  int native_argument_1;
  memcpy(&native_argument_1, argument_1, sizeof(native_argument_1));
  int native_result = MPI_Abort(native_argument_0, native_argument_1);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static void plumed_mpiw_MPI_Bcast(void *argument_0, void *argument_1, void *argument_2, void *argument_3, void *argument_4, void *result) {
  int native_argument_1;
  memcpy(&native_argument_1, argument_1, sizeof(native_argument_1));
  tMPI_Datatype native_argument_2;
  memcpy(&native_argument_2, argument_2, sizeof(native_argument_2));
  int native_argument_3;
  memcpy(&native_argument_3, argument_3, sizeof(native_argument_3));
  tMPI_Comm native_argument_4;
  memcpy(&native_argument_4, argument_4, sizeof(native_argument_4));
  int native_result = tMPI_Bcast((void *)argument_0, native_argument_1, native_argument_2, native_argument_3, native_argument_4);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif
#else
static void plumed_mpiw_MPI_Bcast(void *argument_0, void *argument_1, void *argument_2, void *argument_3, void *argument_4, void *result) {
  int native_argument_1;
  memcpy(&native_argument_1, argument_1, sizeof(native_argument_1));
  MPI_Datatype native_argument_2;
  memcpy(&native_argument_2, argument_2, sizeof(native_argument_2));
  int native_argument_3;
  memcpy(&native_argument_3, argument_3, sizeof(native_argument_3));
  MPI_Comm native_argument_4;
  memcpy(&native_argument_4, argument_4, sizeof(native_argument_4));
  int native_result = MPI_Bcast((void *)argument_0, native_argument_1, native_argument_2, native_argument_3, native_argument_4);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static void plumed_mpiw_MPI_Scatter(void *argument_0, void *argument_1, void *argument_2, void *argument_3, void *argument_4, void *argument_5, void *argument_6, void *argument_7, void *result) {
  int native_argument_1;
  memcpy(&native_argument_1, argument_1, sizeof(native_argument_1));
  tMPI_Datatype native_argument_2;
  memcpy(&native_argument_2, argument_2, sizeof(native_argument_2));
  int native_argument_4;
  memcpy(&native_argument_4, argument_4, sizeof(native_argument_4));
  tMPI_Datatype native_argument_5;
  memcpy(&native_argument_5, argument_5, sizeof(native_argument_5));
  int native_argument_6;
  memcpy(&native_argument_6, argument_6, sizeof(native_argument_6));
  tMPI_Comm native_argument_7;
  memcpy(&native_argument_7, argument_7, sizeof(native_argument_7));
  int native_result = tMPI_Scatter((void *)argument_0, native_argument_1, native_argument_2, (void *)argument_3, native_argument_4, native_argument_5, native_argument_6, native_argument_7);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif
#else
static void plumed_mpiw_MPI_Scatter(void *argument_0, void *argument_1, void *argument_2, void *argument_3, void *argument_4, void *argument_5, void *argument_6, void *argument_7, void *result) {
  int native_argument_1;
  memcpy(&native_argument_1, argument_1, sizeof(native_argument_1));
  MPI_Datatype native_argument_2;
  memcpy(&native_argument_2, argument_2, sizeof(native_argument_2));
  int native_argument_4;
  memcpy(&native_argument_4, argument_4, sizeof(native_argument_4));
  MPI_Datatype native_argument_5;
  memcpy(&native_argument_5, argument_5, sizeof(native_argument_5));
  int native_argument_6;
  memcpy(&native_argument_6, argument_6, sizeof(native_argument_6));
  MPI_Comm native_argument_7;
  memcpy(&native_argument_7, argument_7, sizeof(native_argument_7));
  int native_result = MPI_Scatter((void *)argument_0, native_argument_1, native_argument_2, (void *)argument_3, native_argument_4, native_argument_5, native_argument_6, native_argument_7);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static void plumed_mpiw_MPI_Gather(void *argument_0, void *argument_1, void *argument_2, void *argument_3, void *argument_4, void *argument_5, void *argument_6, void *argument_7, void *result) {
  int native_argument_1;
  memcpy(&native_argument_1, argument_1, sizeof(native_argument_1));
  tMPI_Datatype native_argument_2;
  memcpy(&native_argument_2, argument_2, sizeof(native_argument_2));
  int native_argument_4;
  memcpy(&native_argument_4, argument_4, sizeof(native_argument_4));
  tMPI_Datatype native_argument_5;
  memcpy(&native_argument_5, argument_5, sizeof(native_argument_5));
  int native_argument_6;
  memcpy(&native_argument_6, argument_6, sizeof(native_argument_6));
  tMPI_Comm native_argument_7;
  memcpy(&native_argument_7, argument_7, sizeof(native_argument_7));
  int native_result = tMPI_Gather((void *)argument_0, native_argument_1, native_argument_2, (void *)argument_3, native_argument_4, native_argument_5, native_argument_6, native_argument_7);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif
#else
static void plumed_mpiw_MPI_Gather(void *argument_0, void *argument_1, void *argument_2, void *argument_3, void *argument_4, void *argument_5, void *argument_6, void *argument_7, void *result) {
  int native_argument_1;
  memcpy(&native_argument_1, argument_1, sizeof(native_argument_1));
  MPI_Datatype native_argument_2;
  memcpy(&native_argument_2, argument_2, sizeof(native_argument_2));
  int native_argument_4;
  memcpy(&native_argument_4, argument_4, sizeof(native_argument_4));
  MPI_Datatype native_argument_5;
  memcpy(&native_argument_5, argument_5, sizeof(native_argument_5));
  int native_argument_6;
  memcpy(&native_argument_6, argument_6, sizeof(native_argument_6));
  MPI_Comm native_argument_7;
  memcpy(&native_argument_7, argument_7, sizeof(native_argument_7));
  int native_result = MPI_Gather((void *)argument_0, native_argument_1, native_argument_2, (void *)argument_3, native_argument_4, native_argument_5, native_argument_6, native_argument_7);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static void plumed_mpiw_MPI_Allreduce(void *argument_0, void *argument_1, void *argument_2, void *argument_3, void *argument_4, void *argument_5, void *result) {
  int native_argument_2;
  memcpy(&native_argument_2, argument_2, sizeof(native_argument_2));
  tMPI_Datatype native_argument_3;
  memcpy(&native_argument_3, argument_3, sizeof(native_argument_3));
  tMPI_Op native_argument_4;
  memcpy(&native_argument_4, argument_4, sizeof(native_argument_4));
  tMPI_Comm native_argument_5;
  memcpy(&native_argument_5, argument_5, sizeof(native_argument_5));
  int native_result = tMPI_Allreduce((void *)argument_0, (void *)argument_1, native_argument_2, native_argument_3, native_argument_4, native_argument_5);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif
#else
static void plumed_mpiw_MPI_Allreduce(void *argument_0, void *argument_1, void *argument_2, void *argument_3, void *argument_4, void *argument_5, void *result) {
  int native_argument_2;
  memcpy(&native_argument_2, argument_2, sizeof(native_argument_2));
  MPI_Datatype native_argument_3;
  memcpy(&native_argument_3, argument_3, sizeof(native_argument_3));
  MPI_Op native_argument_4;
  memcpy(&native_argument_4, argument_4, sizeof(native_argument_4));
  MPI_Comm native_argument_5;
  memcpy(&native_argument_5, argument_5, sizeof(native_argument_5));
  int native_result = MPI_Allreduce((void *)argument_0, (void *)argument_1, native_argument_2, native_argument_3, native_argument_4, native_argument_5);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static void plumed_mpiw_MPI_Isend(void *argument_0, void *argument_1, void *argument_2, void *argument_3, void *argument_4, void *argument_5, void *argument_6, void *result) {
  int native_argument_1;
  memcpy(&native_argument_1, argument_1, sizeof(native_argument_1));
  tMPI_Datatype native_argument_2;
  memcpy(&native_argument_2, argument_2, sizeof(native_argument_2));
  int native_argument_3;
  memcpy(&native_argument_3, argument_3, sizeof(native_argument_3));
  int native_argument_4;
  memcpy(&native_argument_4, argument_4, sizeof(native_argument_4));
  tMPI_Comm native_argument_5;
  memcpy(&native_argument_5, argument_5, sizeof(native_argument_5));
  int native_result = tMPI_Isend((void *)argument_0, native_argument_1, native_argument_2, native_argument_3, native_argument_4, native_argument_5, (tMPI_Request *)argument_6);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif
#else
static void plumed_mpiw_MPI_Isend(void *argument_0, void *argument_1, void *argument_2, void *argument_3, void *argument_4, void *argument_5, void *argument_6, void *result) {
  int native_argument_1;
  memcpy(&native_argument_1, argument_1, sizeof(native_argument_1));
  MPI_Datatype native_argument_2;
  memcpy(&native_argument_2, argument_2, sizeof(native_argument_2));
  int native_argument_3;
  memcpy(&native_argument_3, argument_3, sizeof(native_argument_3));
  int native_argument_4;
  memcpy(&native_argument_4, argument_4, sizeof(native_argument_4));
  MPI_Comm native_argument_5;
  memcpy(&native_argument_5, argument_5, sizeof(native_argument_5));
  int native_result = MPI_Isend((void *)argument_0, native_argument_1, native_argument_2, native_argument_3, native_argument_4, native_argument_5, (MPI_Request *)argument_6);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
static void plumed_mpiw_MPI_Wait(void *argument_0, void *argument_1, void *result) {
  int native_result = MPI_Wait((MPI_Request *)argument_0, (MPI_Status *)argument_1);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
static void plumed_mpiw_MPI_Allgather(void *argument_0, void *argument_1, void *argument_2, void *argument_3, void *argument_4, void *argument_5, void *argument_6, void *result) {
  int native_argument_1;
  memcpy(&native_argument_1, argument_1, sizeof(native_argument_1));
  MPI_Datatype native_argument_2;
  memcpy(&native_argument_2, argument_2, sizeof(native_argument_2));
  int native_argument_4;
  memcpy(&native_argument_4, argument_4, sizeof(native_argument_4));
  MPI_Datatype native_argument_5;
  memcpy(&native_argument_5, argument_5, sizeof(native_argument_5));
  MPI_Comm native_argument_6;
  memcpy(&native_argument_6, argument_6, sizeof(native_argument_6));
  int native_result = MPI_Allgather((void *)argument_0, native_argument_1, native_argument_2, (void *)argument_3, native_argument_4, native_argument_5, native_argument_6);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
static void plumed_mpiw_MPI_Allgatherv(void *argument_0, void *argument_1, void *argument_2, void *argument_3, void *argument_4, void *argument_5, void *argument_6, void *argument_7, void *result) {
  int native_argument_1;
  memcpy(&native_argument_1, argument_1, sizeof(native_argument_1));
  MPI_Datatype native_argument_2;
  memcpy(&native_argument_2, argument_2, sizeof(native_argument_2));
  MPI_Datatype native_argument_6;
  memcpy(&native_argument_6, argument_6, sizeof(native_argument_6));
  MPI_Comm native_argument_7;
  memcpy(&native_argument_7, argument_7, sizeof(native_argument_7));
  int native_result = MPI_Allgatherv((void *)argument_0, native_argument_1, native_argument_2, (void *)argument_3, (int *)argument_4, (int *)argument_5, native_argument_6, native_argument_7);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static void plumed_mpiw_MPI_Recv(void *argument_0, void *argument_1, void *argument_2, void *argument_3, void *argument_4, void *argument_5, void *argument_6, void *result) {
  int native_argument_1;
  memcpy(&native_argument_1, argument_1, sizeof(native_argument_1));
  tMPI_Datatype native_argument_2;
  memcpy(&native_argument_2, argument_2, sizeof(native_argument_2));
  int native_argument_3;
  memcpy(&native_argument_3, argument_3, sizeof(native_argument_3));
  int native_argument_4;
  memcpy(&native_argument_4, argument_4, sizeof(native_argument_4));
  tMPI_Comm native_argument_5;
  memcpy(&native_argument_5, argument_5, sizeof(native_argument_5));
  int native_result = tMPI_Recv((void *)argument_0, native_argument_1, native_argument_2, native_argument_3, native_argument_4, native_argument_5, (tMPI_Status *)argument_6);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif
#else
static void plumed_mpiw_MPI_Recv(void *argument_0, void *argument_1, void *argument_2, void *argument_3, void *argument_4, void *argument_5, void *argument_6, void *result) {
  int native_argument_1;
  memcpy(&native_argument_1, argument_1, sizeof(native_argument_1));
  MPI_Datatype native_argument_2;
  memcpy(&native_argument_2, argument_2, sizeof(native_argument_2));
  int native_argument_3;
  memcpy(&native_argument_3, argument_3, sizeof(native_argument_3));
  int native_argument_4;
  memcpy(&native_argument_4, argument_4, sizeof(native_argument_4));
  MPI_Comm native_argument_5;
  memcpy(&native_argument_5, argument_5, sizeof(native_argument_5));
  int native_result = MPI_Recv((void *)argument_0, native_argument_1, native_argument_2, native_argument_3, native_argument_4, native_argument_5, (MPI_Status *)argument_6);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static void plumed_mpiw_MPI_Barrier(void *argument_0, void *result) {
  tMPI_Comm native_argument_0;
  memcpy(&native_argument_0, argument_0, sizeof(native_argument_0));
  int native_result = tMPI_Barrier(native_argument_0);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif
#else
static void plumed_mpiw_MPI_Barrier(void *argument_0, void *result) {
  MPI_Comm native_argument_0;
  memcpy(&native_argument_0, argument_0, sizeof(native_argument_0));
  int native_result = MPI_Barrier(native_argument_0);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static void plumed_mpiw_MPI_Get_count(void *argument_0, void *argument_1, void *argument_2, void *result) {
  tMPI_Datatype native_argument_1;
  memcpy(&native_argument_1, argument_1, sizeof(native_argument_1));
  int native_result = tMPI_Get_count((tMPI_Status *)argument_0, native_argument_1, (int *)argument_2);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif
#else
static void plumed_mpiw_MPI_Get_count(void *argument_0, void *argument_1, void *argument_2, void *result) {
  MPI_Datatype native_argument_1;
  memcpy(&native_argument_1, argument_1, sizeof(native_argument_1));
  int native_result = MPI_Get_count((MPI_Status *)argument_0, native_argument_1, (int *)argument_2);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static void plumed_mpiw_MPI_Sendrecv(void *argument_0, void *argument_1, void *argument_2, void *argument_3, void *argument_4, void *argument_5, void *argument_6, void *argument_7, void *argument_8, void *argument_9, void *argument_10, void *argument_11, void *result) {
  int native_argument_1;
  memcpy(&native_argument_1, argument_1, sizeof(native_argument_1));
  tMPI_Datatype native_argument_2;
  memcpy(&native_argument_2, argument_2, sizeof(native_argument_2));
  int native_argument_3;
  memcpy(&native_argument_3, argument_3, sizeof(native_argument_3));
  int native_argument_4;
  memcpy(&native_argument_4, argument_4, sizeof(native_argument_4));
  int native_argument_6;
  memcpy(&native_argument_6, argument_6, sizeof(native_argument_6));
  tMPI_Datatype native_argument_7;
  memcpy(&native_argument_7, argument_7, sizeof(native_argument_7));
  int native_argument_8;
  memcpy(&native_argument_8, argument_8, sizeof(native_argument_8));
  int native_argument_9;
  memcpy(&native_argument_9, argument_9, sizeof(native_argument_9));
  tMPI_Comm native_argument_10;
  memcpy(&native_argument_10, argument_10, sizeof(native_argument_10));
  int native_result = tMPI_Sendrecv((void *)argument_0, native_argument_1, native_argument_2, native_argument_3, native_argument_4, (void *)argument_5, native_argument_6, native_argument_7, native_argument_8, native_argument_9, native_argument_10, (tMPI_Status *)argument_11);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif
#else
static void plumed_mpiw_MPI_Sendrecv(void *argument_0, void *argument_1, void *argument_2, void *argument_3, void *argument_4, void *argument_5, void *argument_6, void *argument_7, void *argument_8, void *argument_9, void *argument_10, void *argument_11, void *result) {
  int native_argument_1;
  memcpy(&native_argument_1, argument_1, sizeof(native_argument_1));
  MPI_Datatype native_argument_2;
  memcpy(&native_argument_2, argument_2, sizeof(native_argument_2));
  int native_argument_3;
  memcpy(&native_argument_3, argument_3, sizeof(native_argument_3));
  int native_argument_4;
  memcpy(&native_argument_4, argument_4, sizeof(native_argument_4));
  int native_argument_6;
  memcpy(&native_argument_6, argument_6, sizeof(native_argument_6));
  MPI_Datatype native_argument_7;
  memcpy(&native_argument_7, argument_7, sizeof(native_argument_7));
  int native_argument_8;
  memcpy(&native_argument_8, argument_8, sizeof(native_argument_8));
  int native_argument_9;
  memcpy(&native_argument_9, argument_9, sizeof(native_argument_9));
  MPI_Comm native_argument_10;
  memcpy(&native_argument_10, argument_10, sizeof(native_argument_10));
  int native_result = MPI_Sendrecv((void *)argument_0, native_argument_1, native_argument_2, native_argument_3, native_argument_4, (void *)argument_5, native_argument_6, native_argument_7, native_argument_8, native_argument_9, native_argument_10, (MPI_Status *)argument_11);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static void plumed_mpiw_MPI_Error_string(void *argument_0, void *argument_1, void *argument_2, void *result) {
  int native_argument_0;
  memcpy(&native_argument_0, argument_0, sizeof(native_argument_0));
  int native_result = tMPI_Error_string(native_argument_0, (char *)argument_1, (int *)argument_2);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif
#else
static void plumed_mpiw_MPI_Error_string(void *argument_0, void *argument_1, void *argument_2, void *result) {
  int native_argument_0;
  memcpy(&native_argument_0, argument_0, sizeof(native_argument_0));
  int native_result = MPI_Error_string(native_argument_0, (char *)argument_1, (int *)argument_2);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 2) || (MPI_VERSION == 2 && MPI_SUBVERSION >= 0)))
static void plumed_mpiw_MPI_Comm_f2c(void *argument_0, void *result) {
  MPI_Fint native_argument_0;
  memcpy(&native_argument_0, argument_0, sizeof(native_argument_0));
  MPI_Comm native_result = MPI_Comm_f2c(native_argument_0);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static void plumed_mpiw_MPI_Send(void *argument_0, void *argument_1, void *argument_2, void *argument_3, void *argument_4, void *argument_5, void *result) {
  int native_argument_1;
  memcpy(&native_argument_1, argument_1, sizeof(native_argument_1));
  tMPI_Datatype native_argument_2;
  memcpy(&native_argument_2, argument_2, sizeof(native_argument_2));
  int native_argument_3;
  memcpy(&native_argument_3, argument_3, sizeof(native_argument_3));
  int native_argument_4;
  memcpy(&native_argument_4, argument_4, sizeof(native_argument_4));
  tMPI_Comm native_argument_5;
  memcpy(&native_argument_5, argument_5, sizeof(native_argument_5));
  int native_result = tMPI_Send((void *)argument_0, native_argument_1, native_argument_2, native_argument_3, native_argument_4, native_argument_5);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif
#else
static void plumed_mpiw_MPI_Send(void *argument_0, void *argument_1, void *argument_2, void *argument_3, void *argument_4, void *argument_5, void *result) {
  int native_argument_1;
  memcpy(&native_argument_1, argument_1, sizeof(native_argument_1));
  MPI_Datatype native_argument_2;
  memcpy(&native_argument_2, argument_2, sizeof(native_argument_2));
  int native_argument_3;
  memcpy(&native_argument_3, argument_3, sizeof(native_argument_3));
  int native_argument_4;
  memcpy(&native_argument_4, argument_4, sizeof(native_argument_4));
  MPI_Comm native_argument_5;
  memcpy(&native_argument_5, argument_5, sizeof(native_argument_5));
  int native_result = MPI_Send((void *)argument_0, native_argument_1, native_argument_2, native_argument_3, native_argument_4, native_argument_5);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
static void plumed_mpiw_MPI_Bsend(void *argument_0, void *argument_1, void *argument_2, void *argument_3, void *argument_4, void *argument_5, void *result) {
  int native_argument_1;
  memcpy(&native_argument_1, argument_1, sizeof(native_argument_1));
  MPI_Datatype native_argument_2;
  memcpy(&native_argument_2, argument_2, sizeof(native_argument_2));
  int native_argument_3;
  memcpy(&native_argument_3, argument_3, sizeof(native_argument_3));
  int native_argument_4;
  memcpy(&native_argument_4, argument_4, sizeof(native_argument_4));
  MPI_Comm native_argument_5;
  memcpy(&native_argument_5, argument_5, sizeof(native_argument_5));
  int native_result = MPI_Bsend((void *)argument_0, native_argument_1, native_argument_2, native_argument_3, native_argument_4, native_argument_5);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
static void plumed_mpiw_MPI_Ssend(void *argument_0, void *argument_1, void *argument_2, void *argument_3, void *argument_4, void *argument_5, void *result) {
  int native_argument_1;
  memcpy(&native_argument_1, argument_1, sizeof(native_argument_1));
  MPI_Datatype native_argument_2;
  memcpy(&native_argument_2, argument_2, sizeof(native_argument_2));
  int native_argument_3;
  memcpy(&native_argument_3, argument_3, sizeof(native_argument_3));
  int native_argument_4;
  memcpy(&native_argument_4, argument_4, sizeof(native_argument_4));
  MPI_Comm native_argument_5;
  memcpy(&native_argument_5, argument_5, sizeof(native_argument_5));
  int native_result = MPI_Ssend((void *)argument_0, native_argument_1, native_argument_2, native_argument_3, native_argument_4, native_argument_5);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static void plumed_mpiw_MPI_Rsend(void *argument_0, void *argument_1, void *argument_2, void *argument_3, void *argument_4, void *argument_5, void *result) {
  int native_argument_1;
  memcpy(&native_argument_1, argument_1, sizeof(native_argument_1));
  tMPI_Datatype native_argument_2;
  memcpy(&native_argument_2, argument_2, sizeof(native_argument_2));
  int native_argument_3;
  memcpy(&native_argument_3, argument_3, sizeof(native_argument_3));
  int native_argument_4;
  memcpy(&native_argument_4, argument_4, sizeof(native_argument_4));
  tMPI_Comm native_argument_5;
  memcpy(&native_argument_5, argument_5, sizeof(native_argument_5));
  int native_result = tMPI_Send((void *)argument_0, native_argument_1, native_argument_2, native_argument_3, native_argument_4, native_argument_5);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif
#else
static void plumed_mpiw_MPI_Rsend(void *argument_0, void *argument_1, void *argument_2, void *argument_3, void *argument_4, void *argument_5, void *result) {
  int native_argument_1;
  memcpy(&native_argument_1, argument_1, sizeof(native_argument_1));
  MPI_Datatype native_argument_2;
  memcpy(&native_argument_2, argument_2, sizeof(native_argument_2));
  int native_argument_3;
  memcpy(&native_argument_3, argument_3, sizeof(native_argument_3));
  int native_argument_4;
  memcpy(&native_argument_4, argument_4, sizeof(native_argument_4));
  MPI_Comm native_argument_5;
  memcpy(&native_argument_5, argument_5, sizeof(native_argument_5));
  int native_result = MPI_Rsend((void *)argument_0, native_argument_1, native_argument_2, native_argument_3, native_argument_4, native_argument_5);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
static void plumed_mpiw_MPI_Buffer_attach(void *argument_0, void *argument_1, void *result) {
  int native_argument_1;
  memcpy(&native_argument_1, argument_1, sizeof(native_argument_1));
  int native_result = MPI_Buffer_attach((void *)argument_0, native_argument_1);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
static void plumed_mpiw_MPI_Buffer_detach(void *argument_0, void *argument_1, void *result) {
  int native_result = MPI_Buffer_detach((void *)argument_0, (int *)argument_1);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
static void plumed_mpiw_MPI_Ibsend(void *argument_0, void *argument_1, void *argument_2, void *argument_3, void *argument_4, void *argument_5, void *argument_6, void *result) {
  int native_argument_1;
  memcpy(&native_argument_1, argument_1, sizeof(native_argument_1));
  MPI_Datatype native_argument_2;
  memcpy(&native_argument_2, argument_2, sizeof(native_argument_2));
  int native_argument_3;
  memcpy(&native_argument_3, argument_3, sizeof(native_argument_3));
  int native_argument_4;
  memcpy(&native_argument_4, argument_4, sizeof(native_argument_4));
  MPI_Comm native_argument_5;
  memcpy(&native_argument_5, argument_5, sizeof(native_argument_5));
  int native_result = MPI_Ibsend((void *)argument_0, native_argument_1, native_argument_2, native_argument_3, native_argument_4, native_argument_5, (MPI_Request *)argument_6);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
static void plumed_mpiw_MPI_Issend(void *argument_0, void *argument_1, void *argument_2, void *argument_3, void *argument_4, void *argument_5, void *argument_6, void *result) {
  int native_argument_1;
  memcpy(&native_argument_1, argument_1, sizeof(native_argument_1));
  MPI_Datatype native_argument_2;
  memcpy(&native_argument_2, argument_2, sizeof(native_argument_2));
  int native_argument_3;
  memcpy(&native_argument_3, argument_3, sizeof(native_argument_3));
  int native_argument_4;
  memcpy(&native_argument_4, argument_4, sizeof(native_argument_4));
  MPI_Comm native_argument_5;
  memcpy(&native_argument_5, argument_5, sizeof(native_argument_5));
  int native_result = MPI_Issend((void *)argument_0, native_argument_1, native_argument_2, native_argument_3, native_argument_4, native_argument_5, (MPI_Request *)argument_6);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static void plumed_mpiw_MPI_Irsend(void *argument_0, void *argument_1, void *argument_2, void *argument_3, void *argument_4, void *argument_5, void *argument_6, void *result) {
  int native_argument_1;
  memcpy(&native_argument_1, argument_1, sizeof(native_argument_1));
  tMPI_Datatype native_argument_2;
  memcpy(&native_argument_2, argument_2, sizeof(native_argument_2));
  int native_argument_3;
  memcpy(&native_argument_3, argument_3, sizeof(native_argument_3));
  int native_argument_4;
  memcpy(&native_argument_4, argument_4, sizeof(native_argument_4));
  tMPI_Comm native_argument_5;
  memcpy(&native_argument_5, argument_5, sizeof(native_argument_5));
  int native_result = tMPI_Isend((void *)argument_0, native_argument_1, native_argument_2, native_argument_3, native_argument_4, native_argument_5, (tMPI_Request *)argument_6);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif
#else
static void plumed_mpiw_MPI_Irsend(void *argument_0, void *argument_1, void *argument_2, void *argument_3, void *argument_4, void *argument_5, void *argument_6, void *result) {
  int native_argument_1;
  memcpy(&native_argument_1, argument_1, sizeof(native_argument_1));
  MPI_Datatype native_argument_2;
  memcpy(&native_argument_2, argument_2, sizeof(native_argument_2));
  int native_argument_3;
  memcpy(&native_argument_3, argument_3, sizeof(native_argument_3));
  int native_argument_4;
  memcpy(&native_argument_4, argument_4, sizeof(native_argument_4));
  MPI_Comm native_argument_5;
  memcpy(&native_argument_5, argument_5, sizeof(native_argument_5));
  int native_result = MPI_Irsend((void *)argument_0, native_argument_1, native_argument_2, native_argument_3, native_argument_4, native_argument_5, (MPI_Request *)argument_6);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static void plumed_mpiw_MPI_Irecv(void *argument_0, void *argument_1, void *argument_2, void *argument_3, void *argument_4, void *argument_5, void *argument_6, void *result) {
  int native_argument_1;
  memcpy(&native_argument_1, argument_1, sizeof(native_argument_1));
  tMPI_Datatype native_argument_2;
  memcpy(&native_argument_2, argument_2, sizeof(native_argument_2));
  int native_argument_3;
  memcpy(&native_argument_3, argument_3, sizeof(native_argument_3));
  int native_argument_4;
  memcpy(&native_argument_4, argument_4, sizeof(native_argument_4));
  tMPI_Comm native_argument_5;
  memcpy(&native_argument_5, argument_5, sizeof(native_argument_5));
  int native_result = tMPI_Irecv((void *)argument_0, native_argument_1, native_argument_2, native_argument_3, native_argument_4, native_argument_5, (tMPI_Request *)argument_6);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif
#else
static void plumed_mpiw_MPI_Irecv(void *argument_0, void *argument_1, void *argument_2, void *argument_3, void *argument_4, void *argument_5, void *argument_6, void *result) {
  int native_argument_1;
  memcpy(&native_argument_1, argument_1, sizeof(native_argument_1));
  MPI_Datatype native_argument_2;
  memcpy(&native_argument_2, argument_2, sizeof(native_argument_2));
  int native_argument_3;
  memcpy(&native_argument_3, argument_3, sizeof(native_argument_3));
  int native_argument_4;
  memcpy(&native_argument_4, argument_4, sizeof(native_argument_4));
  MPI_Comm native_argument_5;
  memcpy(&native_argument_5, argument_5, sizeof(native_argument_5));
  int native_result = MPI_Irecv((void *)argument_0, native_argument_1, native_argument_2, native_argument_3, native_argument_4, native_argument_5, (MPI_Request *)argument_6);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
static void plumed_mpiw_MPI_Test(void *argument_0, void *argument_1, void *argument_2, void *result) {
  int native_result = MPI_Test((MPI_Request *)argument_0, (int *)argument_1, (MPI_Status *)argument_2);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
static void plumed_mpiw_MPI_Request_free(void *argument_0, void *result) {
  int native_result = MPI_Request_free((MPI_Request *)argument_0);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static void plumed_mpiw_MPI_Waitany(void *argument_0, void *argument_1, void *argument_2, void *argument_3, void *result) {
  int native_argument_0;
  memcpy(&native_argument_0, argument_0, sizeof(native_argument_0));
  int native_result = tMPI_Waitany(native_argument_0, (tMPI_Request *)argument_1, (int *)argument_2, (tMPI_Status *)argument_3);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif
#else
static void plumed_mpiw_MPI_Waitany(void *argument_0, void *argument_1, void *argument_2, void *argument_3, void *result) {
  int native_argument_0;
  memcpy(&native_argument_0, argument_0, sizeof(native_argument_0));
  int native_result = MPI_Waitany(native_argument_0, (MPI_Request *)argument_1, (int *)argument_2, (MPI_Status *)argument_3);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
static void plumed_mpiw_MPI_Testany(void *argument_0, void *argument_1, void *argument_2, void *argument_3, void *argument_4, void *result) {
  int native_argument_0;
  memcpy(&native_argument_0, argument_0, sizeof(native_argument_0));
  int native_result = MPI_Testany(native_argument_0, (MPI_Request *)argument_1, (int *)argument_2, (int *)argument_3, (MPI_Status *)argument_4);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static void plumed_mpiw_MPI_Waitall(void *argument_0, void *argument_1, void *argument_2, void *result) {
  int native_argument_0;
  memcpy(&native_argument_0, argument_0, sizeof(native_argument_0));
  int native_result = tMPI_Waitall(native_argument_0, (tMPI_Request *)argument_1, (tMPI_Status *)argument_2);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif
#else
static void plumed_mpiw_MPI_Waitall(void *argument_0, void *argument_1, void *argument_2, void *result) {
  int native_argument_0;
  memcpy(&native_argument_0, argument_0, sizeof(native_argument_0));
  int native_result = MPI_Waitall(native_argument_0, (MPI_Request *)argument_1, (MPI_Status *)argument_2);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
static void plumed_mpiw_MPI_Testall(void *argument_0, void *argument_1, void *argument_2, void *argument_3, void *result) {
  int native_argument_0;
  memcpy(&native_argument_0, argument_0, sizeof(native_argument_0));
  int native_result = MPI_Testall(native_argument_0, (MPI_Request *)argument_1, (int *)argument_2, (MPI_Status *)argument_3);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
static void plumed_mpiw_MPI_Waitsome(void *argument_0, void *argument_1, void *argument_2, void *argument_3, void *argument_4, void *result) {
  int native_argument_0;
  memcpy(&native_argument_0, argument_0, sizeof(native_argument_0));
  int native_result = MPI_Waitsome(native_argument_0, (MPI_Request *)argument_1, (int *)argument_2, (int *)argument_3, (MPI_Status *)argument_4);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
static void plumed_mpiw_MPI_Testsome(void *argument_0, void *argument_1, void *argument_2, void *argument_3, void *argument_4, void *result) {
  int native_argument_0;
  memcpy(&native_argument_0, argument_0, sizeof(native_argument_0));
  int native_result = MPI_Testsome(native_argument_0, (MPI_Request *)argument_1, (int *)argument_2, (int *)argument_3, (MPI_Status *)argument_4);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
static void plumed_mpiw_MPI_Iprobe(void *argument_0, void *argument_1, void *argument_2, void *argument_3, void *argument_4, void *result) {
  int native_argument_0;
  memcpy(&native_argument_0, argument_0, sizeof(native_argument_0));
  int native_argument_1;
  memcpy(&native_argument_1, argument_1, sizeof(native_argument_1));
  MPI_Comm native_argument_2;
  memcpy(&native_argument_2, argument_2, sizeof(native_argument_2));
  int native_result = MPI_Iprobe(native_argument_0, native_argument_1, native_argument_2, (int *)argument_3, (MPI_Status *)argument_4);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
static void plumed_mpiw_MPI_Probe(void *argument_0, void *argument_1, void *argument_2, void *argument_3, void *result) {
  int native_argument_0;
  memcpy(&native_argument_0, argument_0, sizeof(native_argument_0));
  int native_argument_1;
  memcpy(&native_argument_1, argument_1, sizeof(native_argument_1));
  MPI_Comm native_argument_2;
  memcpy(&native_argument_2, argument_2, sizeof(native_argument_2));
  int native_result = MPI_Probe(native_argument_0, native_argument_1, native_argument_2, (MPI_Status *)argument_3);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
static void plumed_mpiw_MPI_Cancel(void *argument_0, void *result) {
  int native_result = MPI_Cancel((MPI_Request *)argument_0);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
static void plumed_mpiw_MPI_Test_cancelled(void *argument_0, void *argument_1, void *result) {
  int native_result = MPI_Test_cancelled((MPI_Status *)argument_0, (int *)argument_1);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
static void plumed_mpiw_MPI_Send_init(void *argument_0, void *argument_1, void *argument_2, void *argument_3, void *argument_4, void *argument_5, void *argument_6, void *result) {
  int native_argument_1;
  memcpy(&native_argument_1, argument_1, sizeof(native_argument_1));
  MPI_Datatype native_argument_2;
  memcpy(&native_argument_2, argument_2, sizeof(native_argument_2));
  int native_argument_3;
  memcpy(&native_argument_3, argument_3, sizeof(native_argument_3));
  int native_argument_4;
  memcpy(&native_argument_4, argument_4, sizeof(native_argument_4));
  MPI_Comm native_argument_5;
  memcpy(&native_argument_5, argument_5, sizeof(native_argument_5));
  int native_result = MPI_Send_init((void *)argument_0, native_argument_1, native_argument_2, native_argument_3, native_argument_4, native_argument_5, (MPI_Request *)argument_6);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
static void plumed_mpiw_MPI_Bsend_init(void *argument_0, void *argument_1, void *argument_2, void *argument_3, void *argument_4, void *argument_5, void *argument_6, void *result) {
  int native_argument_1;
  memcpy(&native_argument_1, argument_1, sizeof(native_argument_1));
  MPI_Datatype native_argument_2;
  memcpy(&native_argument_2, argument_2, sizeof(native_argument_2));
  int native_argument_3;
  memcpy(&native_argument_3, argument_3, sizeof(native_argument_3));
  int native_argument_4;
  memcpy(&native_argument_4, argument_4, sizeof(native_argument_4));
  MPI_Comm native_argument_5;
  memcpy(&native_argument_5, argument_5, sizeof(native_argument_5));
  int native_result = MPI_Bsend_init((void *)argument_0, native_argument_1, native_argument_2, native_argument_3, native_argument_4, native_argument_5, (MPI_Request *)argument_6);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
static void plumed_mpiw_MPI_Ssend_init(void *argument_0, void *argument_1, void *argument_2, void *argument_3, void *argument_4, void *argument_5, void *argument_6, void *result) {
  int native_argument_1;
  memcpy(&native_argument_1, argument_1, sizeof(native_argument_1));
  MPI_Datatype native_argument_2;
  memcpy(&native_argument_2, argument_2, sizeof(native_argument_2));
  int native_argument_3;
  memcpy(&native_argument_3, argument_3, sizeof(native_argument_3));
  int native_argument_4;
  memcpy(&native_argument_4, argument_4, sizeof(native_argument_4));
  MPI_Comm native_argument_5;
  memcpy(&native_argument_5, argument_5, sizeof(native_argument_5));
  int native_result = MPI_Ssend_init((void *)argument_0, native_argument_1, native_argument_2, native_argument_3, native_argument_4, native_argument_5, (MPI_Request *)argument_6);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
static void plumed_mpiw_MPI_Rsend_init(void *argument_0, void *argument_1, void *argument_2, void *argument_3, void *argument_4, void *argument_5, void *argument_6, void *result) {
  int native_argument_1;
  memcpy(&native_argument_1, argument_1, sizeof(native_argument_1));
  MPI_Datatype native_argument_2;
  memcpy(&native_argument_2, argument_2, sizeof(native_argument_2));
  int native_argument_3;
  memcpy(&native_argument_3, argument_3, sizeof(native_argument_3));
  int native_argument_4;
  memcpy(&native_argument_4, argument_4, sizeof(native_argument_4));
  MPI_Comm native_argument_5;
  memcpy(&native_argument_5, argument_5, sizeof(native_argument_5));
  int native_result = MPI_Rsend_init((void *)argument_0, native_argument_1, native_argument_2, native_argument_3, native_argument_4, native_argument_5, (MPI_Request *)argument_6);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
static void plumed_mpiw_MPI_Recv_init(void *argument_0, void *argument_1, void *argument_2, void *argument_3, void *argument_4, void *argument_5, void *argument_6, void *result) {
  int native_argument_1;
  memcpy(&native_argument_1, argument_1, sizeof(native_argument_1));
  MPI_Datatype native_argument_2;
  memcpy(&native_argument_2, argument_2, sizeof(native_argument_2));
  int native_argument_3;
  memcpy(&native_argument_3, argument_3, sizeof(native_argument_3));
  int native_argument_4;
  memcpy(&native_argument_4, argument_4, sizeof(native_argument_4));
  MPI_Comm native_argument_5;
  memcpy(&native_argument_5, argument_5, sizeof(native_argument_5));
  int native_result = MPI_Recv_init((void *)argument_0, native_argument_1, native_argument_2, native_argument_3, native_argument_4, native_argument_5, (MPI_Request *)argument_6);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
static void plumed_mpiw_MPI_Start(void *argument_0, void *result) {
  int native_result = MPI_Start((MPI_Request *)argument_0);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
static void plumed_mpiw_MPI_Startall(void *argument_0, void *argument_1, void *result) {
  int native_argument_0;
  memcpy(&native_argument_0, argument_0, sizeof(native_argument_0));
  int native_result = MPI_Startall(native_argument_0, (MPI_Request *)argument_1);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
static void plumed_mpiw_MPI_Sendrecv_replace(void *argument_0, void *argument_1, void *argument_2, void *argument_3, void *argument_4, void *argument_5, void *argument_6, void *argument_7, void *argument_8, void *result) {
  int native_argument_1;
  memcpy(&native_argument_1, argument_1, sizeof(native_argument_1));
  MPI_Datatype native_argument_2;
  memcpy(&native_argument_2, argument_2, sizeof(native_argument_2));
  int native_argument_3;
  memcpy(&native_argument_3, argument_3, sizeof(native_argument_3));
  int native_argument_4;
  memcpy(&native_argument_4, argument_4, sizeof(native_argument_4));
  int native_argument_5;
  memcpy(&native_argument_5, argument_5, sizeof(native_argument_5));
  int native_argument_6;
  memcpy(&native_argument_6, argument_6, sizeof(native_argument_6));
  MPI_Comm native_argument_7;
  memcpy(&native_argument_7, argument_7, sizeof(native_argument_7));
  int native_result = MPI_Sendrecv_replace((void *)argument_0, native_argument_1, native_argument_2, native_argument_3, native_argument_4, native_argument_5, native_argument_6, native_argument_7, (MPI_Status *)argument_8);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static void plumed_mpiw_MPI_Type_contiguous(void *argument_0, void *argument_1, void *argument_2, void *result) {
  int native_argument_0;
  memcpy(&native_argument_0, argument_0, sizeof(native_argument_0));
  tMPI_Datatype native_argument_1;
  memcpy(&native_argument_1, argument_1, sizeof(native_argument_1));
  int native_result = tMPI_Type_contiguous(native_argument_0, native_argument_1, (tMPI_Datatype *)argument_2);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif
#else
static void plumed_mpiw_MPI_Type_contiguous(void *argument_0, void *argument_1, void *argument_2, void *result) {
  int native_argument_0;
  memcpy(&native_argument_0, argument_0, sizeof(native_argument_0));
  MPI_Datatype native_argument_1;
  memcpy(&native_argument_1, argument_1, sizeof(native_argument_1));
  int native_result = MPI_Type_contiguous(native_argument_0, native_argument_1, (MPI_Datatype *)argument_2);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
static void plumed_mpiw_MPI_Type_vector(void *argument_0, void *argument_1, void *argument_2, void *argument_3, void *argument_4, void *result) {
  int native_argument_0;
  memcpy(&native_argument_0, argument_0, sizeof(native_argument_0));
  int native_argument_1;
  memcpy(&native_argument_1, argument_1, sizeof(native_argument_1));
  int native_argument_2;
  memcpy(&native_argument_2, argument_2, sizeof(native_argument_2));
  MPI_Datatype native_argument_3;
  memcpy(&native_argument_3, argument_3, sizeof(native_argument_3));
  int native_result = MPI_Type_vector(native_argument_0, native_argument_1, native_argument_2, native_argument_3, (MPI_Datatype *)argument_4);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
static void plumed_mpiw_MPI_Type_indexed(void *argument_0, void *argument_1, void *argument_2, void *argument_3, void *argument_4, void *result) {
  int native_argument_0;
  memcpy(&native_argument_0, argument_0, sizeof(native_argument_0));
  MPI_Datatype native_argument_3;
  memcpy(&native_argument_3, argument_3, sizeof(native_argument_3));
  int native_result = MPI_Type_indexed(native_argument_0, (int *)argument_1, (int *)argument_2, native_argument_3, (MPI_Datatype *)argument_4);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static void plumed_mpiw_MPI_Type_commit(void *argument_0, void *result) {
  int native_result = tMPI_Type_commit((tMPI_Datatype *)argument_0);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif
#else
static void plumed_mpiw_MPI_Type_commit(void *argument_0, void *result) {
  int native_result = MPI_Type_commit((MPI_Datatype *)argument_0);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static void plumed_mpiw_MPI_Type_free(void *argument_0, void *result) {
  int native_result = tMPI_Type_free((tMPI_Datatype *)argument_0);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif
#else
static void plumed_mpiw_MPI_Type_free(void *argument_0, void *result) {
  int native_result = MPI_Type_free((MPI_Datatype *)argument_0);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
static void plumed_mpiw_MPI_Type_size(void *argument_0, void *argument_1, void *result) {
  MPI_Datatype native_argument_0;
  memcpy(&native_argument_0, argument_0, sizeof(native_argument_0));
  int native_result = MPI_Type_size(native_argument_0, (int *)argument_1);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
static void plumed_mpiw_MPI_Get_elements(void *argument_0, void *argument_1, void *argument_2, void *result) {
  MPI_Datatype native_argument_1;
  memcpy(&native_argument_1, argument_1, sizeof(native_argument_1));
  int native_result = MPI_Get_elements((MPI_Status *)argument_0, native_argument_1, (int *)argument_2);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
static void plumed_mpiw_MPI_Pack(void *argument_0, void *argument_1, void *argument_2, void *argument_3, void *argument_4, void *argument_5, void *argument_6, void *result) {
  int native_argument_1;
  memcpy(&native_argument_1, argument_1, sizeof(native_argument_1));
  MPI_Datatype native_argument_2;
  memcpy(&native_argument_2, argument_2, sizeof(native_argument_2));
  int native_argument_4;
  memcpy(&native_argument_4, argument_4, sizeof(native_argument_4));
  MPI_Comm native_argument_6;
  memcpy(&native_argument_6, argument_6, sizeof(native_argument_6));
  int native_result = MPI_Pack((void *)argument_0, native_argument_1, native_argument_2, (void *)argument_3, native_argument_4, (int *)argument_5, native_argument_6);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
static void plumed_mpiw_MPI_Unpack(void *argument_0, void *argument_1, void *argument_2, void *argument_3, void *argument_4, void *argument_5, void *argument_6, void *result) {
  int native_argument_1;
  memcpy(&native_argument_1, argument_1, sizeof(native_argument_1));
  int native_argument_4;
  memcpy(&native_argument_4, argument_4, sizeof(native_argument_4));
  MPI_Datatype native_argument_5;
  memcpy(&native_argument_5, argument_5, sizeof(native_argument_5));
  MPI_Comm native_argument_6;
  memcpy(&native_argument_6, argument_6, sizeof(native_argument_6));
  int native_result = MPI_Unpack((void *)argument_0, native_argument_1, (int *)argument_2, (void *)argument_3, native_argument_4, native_argument_5, native_argument_6);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
static void plumed_mpiw_MPI_Pack_size(void *argument_0, void *argument_1, void *argument_2, void *argument_3, void *result) {
  int native_argument_0;
  memcpy(&native_argument_0, argument_0, sizeof(native_argument_0));
  MPI_Datatype native_argument_1;
  memcpy(&native_argument_1, argument_1, sizeof(native_argument_1));
  MPI_Comm native_argument_2;
  memcpy(&native_argument_2, argument_2, sizeof(native_argument_2));
  int native_result = MPI_Pack_size(native_argument_0, native_argument_1, native_argument_2, (int *)argument_3);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static void plumed_mpiw_MPI_Gatherv(void *argument_0, void *argument_1, void *argument_2, void *argument_3, void *argument_4, void *argument_5, void *argument_6, void *argument_7, void *argument_8, void *result) {
  int native_argument_1;
  memcpy(&native_argument_1, argument_1, sizeof(native_argument_1));
  tMPI_Datatype native_argument_2;
  memcpy(&native_argument_2, argument_2, sizeof(native_argument_2));
  tMPI_Datatype native_argument_6;
  memcpy(&native_argument_6, argument_6, sizeof(native_argument_6));
  int native_argument_7;
  memcpy(&native_argument_7, argument_7, sizeof(native_argument_7));
  tMPI_Comm native_argument_8;
  memcpy(&native_argument_8, argument_8, sizeof(native_argument_8));
  int native_result = tMPI_Gatherv((void *)argument_0, native_argument_1, native_argument_2, (void *)argument_3, (int *)argument_4, (int *)argument_5, native_argument_6, native_argument_7, native_argument_8);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif
#else
static void plumed_mpiw_MPI_Gatherv(void *argument_0, void *argument_1, void *argument_2, void *argument_3, void *argument_4, void *argument_5, void *argument_6, void *argument_7, void *argument_8, void *result) {
  int native_argument_1;
  memcpy(&native_argument_1, argument_1, sizeof(native_argument_1));
  MPI_Datatype native_argument_2;
  memcpy(&native_argument_2, argument_2, sizeof(native_argument_2));
  MPI_Datatype native_argument_6;
  memcpy(&native_argument_6, argument_6, sizeof(native_argument_6));
  int native_argument_7;
  memcpy(&native_argument_7, argument_7, sizeof(native_argument_7));
  MPI_Comm native_argument_8;
  memcpy(&native_argument_8, argument_8, sizeof(native_argument_8));
  int native_result = MPI_Gatherv((void *)argument_0, native_argument_1, native_argument_2, (void *)argument_3, (int *)argument_4, (int *)argument_5, native_argument_6, native_argument_7, native_argument_8);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static void plumed_mpiw_MPI_Scatterv(void *argument_0, void *argument_1, void *argument_2, void *argument_3, void *argument_4, void *argument_5, void *argument_6, void *argument_7, void *argument_8, void *result) {
  tMPI_Datatype native_argument_3;
  memcpy(&native_argument_3, argument_3, sizeof(native_argument_3));
  int native_argument_5;
  memcpy(&native_argument_5, argument_5, sizeof(native_argument_5));
  tMPI_Datatype native_argument_6;
  memcpy(&native_argument_6, argument_6, sizeof(native_argument_6));
  int native_argument_7;
  memcpy(&native_argument_7, argument_7, sizeof(native_argument_7));
  tMPI_Comm native_argument_8;
  memcpy(&native_argument_8, argument_8, sizeof(native_argument_8));
  int native_result = tMPI_Scatterv((void *)argument_0, (int *)argument_1, (int *)argument_2, native_argument_3, (void *)argument_4, native_argument_5, native_argument_6, native_argument_7, native_argument_8);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif
#else
static void plumed_mpiw_MPI_Scatterv(void *argument_0, void *argument_1, void *argument_2, void *argument_3, void *argument_4, void *argument_5, void *argument_6, void *argument_7, void *argument_8, void *result) {
  MPI_Datatype native_argument_3;
  memcpy(&native_argument_3, argument_3, sizeof(native_argument_3));
  int native_argument_5;
  memcpy(&native_argument_5, argument_5, sizeof(native_argument_5));
  MPI_Datatype native_argument_6;
  memcpy(&native_argument_6, argument_6, sizeof(native_argument_6));
  int native_argument_7;
  memcpy(&native_argument_7, argument_7, sizeof(native_argument_7));
  MPI_Comm native_argument_8;
  memcpy(&native_argument_8, argument_8, sizeof(native_argument_8));
  int native_result = MPI_Scatterv((void *)argument_0, (int *)argument_1, (int *)argument_2, native_argument_3, (void *)argument_4, native_argument_5, native_argument_6, native_argument_7, native_argument_8);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static void plumed_mpiw_MPI_Alltoall(void *argument_0, void *argument_1, void *argument_2, void *argument_3, void *argument_4, void *argument_5, void *argument_6, void *result) {
  int native_argument_1;
  memcpy(&native_argument_1, argument_1, sizeof(native_argument_1));
  tMPI_Datatype native_argument_2;
  memcpy(&native_argument_2, argument_2, sizeof(native_argument_2));
  int native_argument_4;
  memcpy(&native_argument_4, argument_4, sizeof(native_argument_4));
  tMPI_Datatype native_argument_5;
  memcpy(&native_argument_5, argument_5, sizeof(native_argument_5));
  tMPI_Comm native_argument_6;
  memcpy(&native_argument_6, argument_6, sizeof(native_argument_6));
  int native_result = tMPI_Alltoall((void *)argument_0, native_argument_1, native_argument_2, (void *)argument_3, native_argument_4, native_argument_5, native_argument_6);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif
#else
static void plumed_mpiw_MPI_Alltoall(void *argument_0, void *argument_1, void *argument_2, void *argument_3, void *argument_4, void *argument_5, void *argument_6, void *result) {
  int native_argument_1;
  memcpy(&native_argument_1, argument_1, sizeof(native_argument_1));
  MPI_Datatype native_argument_2;
  memcpy(&native_argument_2, argument_2, sizeof(native_argument_2));
  int native_argument_4;
  memcpy(&native_argument_4, argument_4, sizeof(native_argument_4));
  MPI_Datatype native_argument_5;
  memcpy(&native_argument_5, argument_5, sizeof(native_argument_5));
  MPI_Comm native_argument_6;
  memcpy(&native_argument_6, argument_6, sizeof(native_argument_6));
  int native_result = MPI_Alltoall((void *)argument_0, native_argument_1, native_argument_2, (void *)argument_3, native_argument_4, native_argument_5, native_argument_6);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static void plumed_mpiw_MPI_Alltoallv(void *argument_0, void *argument_1, void *argument_2, void *argument_3, void *argument_4, void *argument_5, void *argument_6, void *argument_7, void *argument_8, void *result) {
  tMPI_Datatype native_argument_3;
  memcpy(&native_argument_3, argument_3, sizeof(native_argument_3));
  tMPI_Datatype native_argument_7;
  memcpy(&native_argument_7, argument_7, sizeof(native_argument_7));
  tMPI_Comm native_argument_8;
  memcpy(&native_argument_8, argument_8, sizeof(native_argument_8));
  int native_result = tMPI_Alltoallv((void *)argument_0, (int *)argument_1, (int *)argument_2, native_argument_3, (void *)argument_4, (int *)argument_5, (int *)argument_6, native_argument_7, native_argument_8);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif
#else
static void plumed_mpiw_MPI_Alltoallv(void *argument_0, void *argument_1, void *argument_2, void *argument_3, void *argument_4, void *argument_5, void *argument_6, void *argument_7, void *argument_8, void *result) {
  MPI_Datatype native_argument_3;
  memcpy(&native_argument_3, argument_3, sizeof(native_argument_3));
  MPI_Datatype native_argument_7;
  memcpy(&native_argument_7, argument_7, sizeof(native_argument_7));
  MPI_Comm native_argument_8;
  memcpy(&native_argument_8, argument_8, sizeof(native_argument_8));
  int native_result = MPI_Alltoallv((void *)argument_0, (int *)argument_1, (int *)argument_2, native_argument_3, (void *)argument_4, (int *)argument_5, (int *)argument_6, native_argument_7, native_argument_8);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static void plumed_mpiw_MPI_Reduce(void *argument_0, void *argument_1, void *argument_2, void *argument_3, void *argument_4, void *argument_5, void *argument_6, void *result) {
  int native_argument_2;
  memcpy(&native_argument_2, argument_2, sizeof(native_argument_2));
  tMPI_Datatype native_argument_3;
  memcpy(&native_argument_3, argument_3, sizeof(native_argument_3));
  tMPI_Op native_argument_4;
  memcpy(&native_argument_4, argument_4, sizeof(native_argument_4));
  int native_argument_5;
  memcpy(&native_argument_5, argument_5, sizeof(native_argument_5));
  tMPI_Comm native_argument_6;
  memcpy(&native_argument_6, argument_6, sizeof(native_argument_6));
  int native_result = tMPI_Reduce((void *)argument_0, (void *)argument_1, native_argument_2, native_argument_3, native_argument_4, native_argument_5, native_argument_6);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif
#else
static void plumed_mpiw_MPI_Reduce(void *argument_0, void *argument_1, void *argument_2, void *argument_3, void *argument_4, void *argument_5, void *argument_6, void *result) {
  int native_argument_2;
  memcpy(&native_argument_2, argument_2, sizeof(native_argument_2));
  MPI_Datatype native_argument_3;
  memcpy(&native_argument_3, argument_3, sizeof(native_argument_3));
  MPI_Op native_argument_4;
  memcpy(&native_argument_4, argument_4, sizeof(native_argument_4));
  int native_argument_5;
  memcpy(&native_argument_5, argument_5, sizeof(native_argument_5));
  MPI_Comm native_argument_6;
  memcpy(&native_argument_6, argument_6, sizeof(native_argument_6));
  int native_result = MPI_Reduce((void *)argument_0, (void *)argument_1, native_argument_2, native_argument_3, native_argument_4, native_argument_5, native_argument_6);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
static void plumed_mpiw_MPI_Op_free(void *argument_0, void *result) {
  int native_result = MPI_Op_free((MPI_Op *)argument_0);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
static void plumed_mpiw_MPI_Reduce_scatter(void *argument_0, void *argument_1, void *argument_2, void *argument_3, void *argument_4, void *argument_5, void *result) {
  MPI_Datatype native_argument_3;
  memcpy(&native_argument_3, argument_3, sizeof(native_argument_3));
  MPI_Op native_argument_4;
  memcpy(&native_argument_4, argument_4, sizeof(native_argument_4));
  MPI_Comm native_argument_5;
  memcpy(&native_argument_5, argument_5, sizeof(native_argument_5));
  int native_result = MPI_Reduce_scatter((void *)argument_0, (void *)argument_1, (int *)argument_2, native_argument_3, native_argument_4, native_argument_5);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static void plumed_mpiw_MPI_Scan(void *argument_0, void *argument_1, void *argument_2, void *argument_3, void *argument_4, void *argument_5, void *result) {
  int native_argument_2;
  memcpy(&native_argument_2, argument_2, sizeof(native_argument_2));
  tMPI_Datatype native_argument_3;
  memcpy(&native_argument_3, argument_3, sizeof(native_argument_3));
  tMPI_Op native_argument_4;
  memcpy(&native_argument_4, argument_4, sizeof(native_argument_4));
  tMPI_Comm native_argument_5;
  memcpy(&native_argument_5, argument_5, sizeof(native_argument_5));
  int native_result = tMPI_Scan((void *)argument_0, (void *)argument_1, native_argument_2, native_argument_3, native_argument_4, native_argument_5);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif
#else
static void plumed_mpiw_MPI_Scan(void *argument_0, void *argument_1, void *argument_2, void *argument_3, void *argument_4, void *argument_5, void *result) {
  int native_argument_2;
  memcpy(&native_argument_2, argument_2, sizeof(native_argument_2));
  MPI_Datatype native_argument_3;
  memcpy(&native_argument_3, argument_3, sizeof(native_argument_3));
  MPI_Op native_argument_4;
  memcpy(&native_argument_4, argument_4, sizeof(native_argument_4));
  MPI_Comm native_argument_5;
  memcpy(&native_argument_5, argument_5, sizeof(native_argument_5));
  int native_result = MPI_Scan((void *)argument_0, (void *)argument_1, native_argument_2, native_argument_3, native_argument_4, native_argument_5);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static void plumed_mpiw_MPI_Group_size(void *argument_0, void *argument_1, void *result) {
  tMPI_Group native_argument_0;
  memcpy(&native_argument_0, argument_0, sizeof(native_argument_0));
  int native_result = tMPI_Group_size(native_argument_0, (int *)argument_1);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif
#else
static void plumed_mpiw_MPI_Group_size(void *argument_0, void *argument_1, void *result) {
  MPI_Group native_argument_0;
  memcpy(&native_argument_0, argument_0, sizeof(native_argument_0));
  int native_result = MPI_Group_size(native_argument_0, (int *)argument_1);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static void plumed_mpiw_MPI_Group_rank(void *argument_0, void *argument_1, void *result) {
  tMPI_Group native_argument_0;
  memcpy(&native_argument_0, argument_0, sizeof(native_argument_0));
  int native_result = tMPI_Group_rank(native_argument_0, (int *)argument_1);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif
#else
static void plumed_mpiw_MPI_Group_rank(void *argument_0, void *argument_1, void *result) {
  MPI_Group native_argument_0;
  memcpy(&native_argument_0, argument_0, sizeof(native_argument_0));
  int native_result = MPI_Group_rank(native_argument_0, (int *)argument_1);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
static void plumed_mpiw_MPI_Group_translate_ranks(void *argument_0, void *argument_1, void *argument_2, void *argument_3, void *argument_4, void *result) {
  MPI_Group native_argument_0;
  memcpy(&native_argument_0, argument_0, sizeof(native_argument_0));
  int native_argument_1;
  memcpy(&native_argument_1, argument_1, sizeof(native_argument_1));
  MPI_Group native_argument_3;
  memcpy(&native_argument_3, argument_3, sizeof(native_argument_3));
  int native_result = MPI_Group_translate_ranks(native_argument_0, native_argument_1, (int *)argument_2, native_argument_3, (int *)argument_4);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
static void plumed_mpiw_MPI_Group_compare(void *argument_0, void *argument_1, void *argument_2, void *result) {
  MPI_Group native_argument_0;
  memcpy(&native_argument_0, argument_0, sizeof(native_argument_0));
  MPI_Group native_argument_1;
  memcpy(&native_argument_1, argument_1, sizeof(native_argument_1));
  int native_result = MPI_Group_compare(native_argument_0, native_argument_1, (int *)argument_2);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static void plumed_mpiw_MPI_Comm_group(void *argument_0, void *argument_1, void *result) {
  tMPI_Comm native_argument_0;
  memcpy(&native_argument_0, argument_0, sizeof(native_argument_0));
  int native_result = tMPI_Comm_group(native_argument_0, (tMPI_Group *)argument_1);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif
#else
static void plumed_mpiw_MPI_Comm_group(void *argument_0, void *argument_1, void *result) {
  MPI_Comm native_argument_0;
  memcpy(&native_argument_0, argument_0, sizeof(native_argument_0));
  int native_result = MPI_Comm_group(native_argument_0, (MPI_Group *)argument_1);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
static void plumed_mpiw_MPI_Group_union(void *argument_0, void *argument_1, void *argument_2, void *result) {
  MPI_Group native_argument_0;
  memcpy(&native_argument_0, argument_0, sizeof(native_argument_0));
  MPI_Group native_argument_1;
  memcpy(&native_argument_1, argument_1, sizeof(native_argument_1));
  int native_result = MPI_Group_union(native_argument_0, native_argument_1, (MPI_Group *)argument_2);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
static void plumed_mpiw_MPI_Group_intersection(void *argument_0, void *argument_1, void *argument_2, void *result) {
  MPI_Group native_argument_0;
  memcpy(&native_argument_0, argument_0, sizeof(native_argument_0));
  MPI_Group native_argument_1;
  memcpy(&native_argument_1, argument_1, sizeof(native_argument_1));
  int native_result = MPI_Group_intersection(native_argument_0, native_argument_1, (MPI_Group *)argument_2);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
static void plumed_mpiw_MPI_Group_difference(void *argument_0, void *argument_1, void *argument_2, void *result) {
  MPI_Group native_argument_0;
  memcpy(&native_argument_0, argument_0, sizeof(native_argument_0));
  MPI_Group native_argument_1;
  memcpy(&native_argument_1, argument_1, sizeof(native_argument_1));
  int native_result = MPI_Group_difference(native_argument_0, native_argument_1, (MPI_Group *)argument_2);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static void plumed_mpiw_MPI_Group_incl(void *argument_0, void *argument_1, void *argument_2, void *argument_3, void *result) {
  tMPI_Group native_argument_0;
  memcpy(&native_argument_0, argument_0, sizeof(native_argument_0));
  int native_argument_1;
  memcpy(&native_argument_1, argument_1, sizeof(native_argument_1));
  int native_result = tMPI_Group_incl(native_argument_0, native_argument_1, (int *)argument_2, (tMPI_Group *)argument_3);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif
#else
static void plumed_mpiw_MPI_Group_incl(void *argument_0, void *argument_1, void *argument_2, void *argument_3, void *result) {
  MPI_Group native_argument_0;
  memcpy(&native_argument_0, argument_0, sizeof(native_argument_0));
  int native_argument_1;
  memcpy(&native_argument_1, argument_1, sizeof(native_argument_1));
  int native_result = MPI_Group_incl(native_argument_0, native_argument_1, (int *)argument_2, (MPI_Group *)argument_3);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
static void plumed_mpiw_MPI_Group_excl(void *argument_0, void *argument_1, void *argument_2, void *argument_3, void *result) {
  MPI_Group native_argument_0;
  memcpy(&native_argument_0, argument_0, sizeof(native_argument_0));
  int native_argument_1;
  memcpy(&native_argument_1, argument_1, sizeof(native_argument_1));
  int native_result = MPI_Group_excl(native_argument_0, native_argument_1, (int *)argument_2, (MPI_Group *)argument_3);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
static void plumed_mpiw_MPI_Group_range_incl(void *argument_0, void *argument_1, void *argument_2, void *argument_3, void *result) {
  MPI_Group native_argument_0;
  memcpy(&native_argument_0, argument_0, sizeof(native_argument_0));
  int native_argument_1;
  memcpy(&native_argument_1, argument_1, sizeof(native_argument_1));
  int native_result = MPI_Group_range_incl(native_argument_0, native_argument_1, (int (*)[3])argument_2, (MPI_Group *)argument_3);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
static void plumed_mpiw_MPI_Group_range_excl(void *argument_0, void *argument_1, void *argument_2, void *argument_3, void *result) {
  MPI_Group native_argument_0;
  memcpy(&native_argument_0, argument_0, sizeof(native_argument_0));
  int native_argument_1;
  memcpy(&native_argument_1, argument_1, sizeof(native_argument_1));
  int native_result = MPI_Group_range_excl(native_argument_0, native_argument_1, (int (*)[3])argument_2, (MPI_Group *)argument_3);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static void plumed_mpiw_MPI_Group_free(void *argument_0, void *result) {
  int native_result = tMPI_Group_free((tMPI_Group *)argument_0);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif
#else
static void plumed_mpiw_MPI_Group_free(void *argument_0, void *result) {
  int native_result = MPI_Group_free((MPI_Group *)argument_0);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static void plumed_mpiw_MPI_Comm_compare(void *argument_0, void *argument_1, void *argument_2, void *result) {
  tMPI_Comm native_argument_0;
  memcpy(&native_argument_0, argument_0, sizeof(native_argument_0));
  tMPI_Comm native_argument_1;
  memcpy(&native_argument_1, argument_1, sizeof(native_argument_1));
  int native_result = tMPI_Comm_compare(native_argument_0, native_argument_1, (int *)argument_2);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif
#else
static void plumed_mpiw_MPI_Comm_compare(void *argument_0, void *argument_1, void *argument_2, void *result) {
  MPI_Comm native_argument_0;
  memcpy(&native_argument_0, argument_0, sizeof(native_argument_0));
  MPI_Comm native_argument_1;
  memcpy(&native_argument_1, argument_1, sizeof(native_argument_1));
  int native_result = MPI_Comm_compare(native_argument_0, native_argument_1, (int *)argument_2);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static void plumed_mpiw_MPI_Comm_create(void *argument_0, void *argument_1, void *argument_2, void *result) {
  tMPI_Comm native_argument_0;
  memcpy(&native_argument_0, argument_0, sizeof(native_argument_0));
  tMPI_Group native_argument_1;
  memcpy(&native_argument_1, argument_1, sizeof(native_argument_1));
  int native_result = tMPI_Comm_create(native_argument_0, native_argument_1, (tMPI_Comm *)argument_2);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif
#else
static void plumed_mpiw_MPI_Comm_create(void *argument_0, void *argument_1, void *argument_2, void *result) {
  MPI_Comm native_argument_0;
  memcpy(&native_argument_0, argument_0, sizeof(native_argument_0));
  MPI_Group native_argument_1;
  memcpy(&native_argument_1, argument_1, sizeof(native_argument_1));
  int native_result = MPI_Comm_create(native_argument_0, native_argument_1, (MPI_Comm *)argument_2);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
static void plumed_mpiw_MPI_Comm_test_inter(void *argument_0, void *argument_1, void *result) {
  MPI_Comm native_argument_0;
  memcpy(&native_argument_0, argument_0, sizeof(native_argument_0));
  int native_result = MPI_Comm_test_inter(native_argument_0, (int *)argument_1);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
static void plumed_mpiw_MPI_Comm_remote_size(void *argument_0, void *argument_1, void *result) {
  MPI_Comm native_argument_0;
  memcpy(&native_argument_0, argument_0, sizeof(native_argument_0));
  int native_result = MPI_Comm_remote_size(native_argument_0, (int *)argument_1);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
static void plumed_mpiw_MPI_Comm_remote_group(void *argument_0, void *argument_1, void *result) {
  MPI_Comm native_argument_0;
  memcpy(&native_argument_0, argument_0, sizeof(native_argument_0));
  int native_result = MPI_Comm_remote_group(native_argument_0, (MPI_Group *)argument_1);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
static void plumed_mpiw_MPI_Intercomm_create(void *argument_0, void *argument_1, void *argument_2, void *argument_3, void *argument_4, void *argument_5, void *result) {
  MPI_Comm native_argument_0;
  memcpy(&native_argument_0, argument_0, sizeof(native_argument_0));
  int native_argument_1;
  memcpy(&native_argument_1, argument_1, sizeof(native_argument_1));
  MPI_Comm native_argument_2;
  memcpy(&native_argument_2, argument_2, sizeof(native_argument_2));
  int native_argument_3;
  memcpy(&native_argument_3, argument_3, sizeof(native_argument_3));
  int native_argument_4;
  memcpy(&native_argument_4, argument_4, sizeof(native_argument_4));
  int native_result = MPI_Intercomm_create(native_argument_0, native_argument_1, native_argument_2, native_argument_3, native_argument_4, (MPI_Comm *)argument_5);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
static void plumed_mpiw_MPI_Intercomm_merge(void *argument_0, void *argument_1, void *argument_2, void *result) {
  MPI_Comm native_argument_0;
  memcpy(&native_argument_0, argument_0, sizeof(native_argument_0));
  int native_argument_1;
  memcpy(&native_argument_1, argument_1, sizeof(native_argument_1));
  int native_result = MPI_Intercomm_merge(native_argument_0, native_argument_1, (MPI_Comm *)argument_2);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static void plumed_mpiw_MPI_Cart_create(void *argument_0, void *argument_1, void *argument_2, void *argument_3, void *argument_4, void *argument_5, void *result) {
  tMPI_Comm native_argument_0;
  memcpy(&native_argument_0, argument_0, sizeof(native_argument_0));
  int native_argument_1;
  memcpy(&native_argument_1, argument_1, sizeof(native_argument_1));
  int native_argument_4;
  memcpy(&native_argument_4, argument_4, sizeof(native_argument_4));
  int native_result = tMPI_Cart_create(native_argument_0, native_argument_1, (int *)argument_2, (int *)argument_3, native_argument_4, (tMPI_Comm *)argument_5);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif
#else
static void plumed_mpiw_MPI_Cart_create(void *argument_0, void *argument_1, void *argument_2, void *argument_3, void *argument_4, void *argument_5, void *result) {
  MPI_Comm native_argument_0;
  memcpy(&native_argument_0, argument_0, sizeof(native_argument_0));
  int native_argument_1;
  memcpy(&native_argument_1, argument_1, sizeof(native_argument_1));
  int native_argument_4;
  memcpy(&native_argument_4, argument_4, sizeof(native_argument_4));
  int native_result = MPI_Cart_create(native_argument_0, native_argument_1, (int *)argument_2, (int *)argument_3, native_argument_4, (MPI_Comm *)argument_5);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
static void plumed_mpiw_MPI_Dims_create(void *argument_0, void *argument_1, void *argument_2, void *result) {
  int native_argument_0;
  memcpy(&native_argument_0, argument_0, sizeof(native_argument_0));
  int native_argument_1;
  memcpy(&native_argument_1, argument_1, sizeof(native_argument_1));
  int native_result = MPI_Dims_create(native_argument_0, native_argument_1, (int *)argument_2);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
static void plumed_mpiw_MPI_Graph_create(void *argument_0, void *argument_1, void *argument_2, void *argument_3, void *argument_4, void *argument_5, void *result) {
  MPI_Comm native_argument_0;
  memcpy(&native_argument_0, argument_0, sizeof(native_argument_0));
  int native_argument_1;
  memcpy(&native_argument_1, argument_1, sizeof(native_argument_1));
  int native_argument_4;
  memcpy(&native_argument_4, argument_4, sizeof(native_argument_4));
  int native_result = MPI_Graph_create(native_argument_0, native_argument_1, (int *)argument_2, (int *)argument_3, native_argument_4, (MPI_Comm *)argument_5);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static void plumed_mpiw_MPI_Topo_test(void *argument_0, void *argument_1, void *result) {
  tMPI_Comm native_argument_0;
  memcpy(&native_argument_0, argument_0, sizeof(native_argument_0));
  int native_result = tMPI_Topo_test(native_argument_0, (int *)argument_1);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif
#else
static void plumed_mpiw_MPI_Topo_test(void *argument_0, void *argument_1, void *result) {
  MPI_Comm native_argument_0;
  memcpy(&native_argument_0, argument_0, sizeof(native_argument_0));
  int native_result = MPI_Topo_test(native_argument_0, (int *)argument_1);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
static void plumed_mpiw_MPI_Graphdims_get(void *argument_0, void *argument_1, void *argument_2, void *result) {
  MPI_Comm native_argument_0;
  memcpy(&native_argument_0, argument_0, sizeof(native_argument_0));
  int native_result = MPI_Graphdims_get(native_argument_0, (int *)argument_1, (int *)argument_2);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
static void plumed_mpiw_MPI_Graph_get(void *argument_0, void *argument_1, void *argument_2, void *argument_3, void *argument_4, void *result) {
  MPI_Comm native_argument_0;
  memcpy(&native_argument_0, argument_0, sizeof(native_argument_0));
  int native_argument_1;
  memcpy(&native_argument_1, argument_1, sizeof(native_argument_1));
  int native_argument_2;
  memcpy(&native_argument_2, argument_2, sizeof(native_argument_2));
  int native_result = MPI_Graph_get(native_argument_0, native_argument_1, native_argument_2, (int *)argument_3, (int *)argument_4);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static void plumed_mpiw_MPI_Cartdim_get(void *argument_0, void *argument_1, void *result) {
  tMPI_Comm native_argument_0;
  memcpy(&native_argument_0, argument_0, sizeof(native_argument_0));
  int native_result = tMPI_Cartdim_get(native_argument_0, (int *)argument_1);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif
#else
static void plumed_mpiw_MPI_Cartdim_get(void *argument_0, void *argument_1, void *result) {
  MPI_Comm native_argument_0;
  memcpy(&native_argument_0, argument_0, sizeof(native_argument_0));
  int native_result = MPI_Cartdim_get(native_argument_0, (int *)argument_1);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static void plumed_mpiw_MPI_Cart_get(void *argument_0, void *argument_1, void *argument_2, void *argument_3, void *argument_4, void *result) {
  tMPI_Comm native_argument_0;
  memcpy(&native_argument_0, argument_0, sizeof(native_argument_0));
  int native_argument_1;
  memcpy(&native_argument_1, argument_1, sizeof(native_argument_1));
  int native_result = tMPI_Cart_get(native_argument_0, native_argument_1, (int *)argument_2, (int *)argument_3, (int *)argument_4);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif
#else
static void plumed_mpiw_MPI_Cart_get(void *argument_0, void *argument_1, void *argument_2, void *argument_3, void *argument_4, void *result) {
  MPI_Comm native_argument_0;
  memcpy(&native_argument_0, argument_0, sizeof(native_argument_0));
  int native_argument_1;
  memcpy(&native_argument_1, argument_1, sizeof(native_argument_1));
  int native_result = MPI_Cart_get(native_argument_0, native_argument_1, (int *)argument_2, (int *)argument_3, (int *)argument_4);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static void plumed_mpiw_MPI_Cart_rank(void *argument_0, void *argument_1, void *argument_2, void *result) {
  tMPI_Comm native_argument_0;
  memcpy(&native_argument_0, argument_0, sizeof(native_argument_0));
  int native_result = tMPI_Cart_rank(native_argument_0, (int *)argument_1, (int *)argument_2);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif
#else
static void plumed_mpiw_MPI_Cart_rank(void *argument_0, void *argument_1, void *argument_2, void *result) {
  MPI_Comm native_argument_0;
  memcpy(&native_argument_0, argument_0, sizeof(native_argument_0));
  int native_result = MPI_Cart_rank(native_argument_0, (int *)argument_1, (int *)argument_2);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static void plumed_mpiw_MPI_Cart_coords(void *argument_0, void *argument_1, void *argument_2, void *argument_3, void *result) {
  tMPI_Comm native_argument_0;
  memcpy(&native_argument_0, argument_0, sizeof(native_argument_0));
  int native_argument_1;
  memcpy(&native_argument_1, argument_1, sizeof(native_argument_1));
  int native_argument_2;
  memcpy(&native_argument_2, argument_2, sizeof(native_argument_2));
  int native_result = tMPI_Cart_coords(native_argument_0, native_argument_1, native_argument_2, (int *)argument_3);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif
#else
static void plumed_mpiw_MPI_Cart_coords(void *argument_0, void *argument_1, void *argument_2, void *argument_3, void *result) {
  MPI_Comm native_argument_0;
  memcpy(&native_argument_0, argument_0, sizeof(native_argument_0));
  int native_argument_1;
  memcpy(&native_argument_1, argument_1, sizeof(native_argument_1));
  int native_argument_2;
  memcpy(&native_argument_2, argument_2, sizeof(native_argument_2));
  int native_result = MPI_Cart_coords(native_argument_0, native_argument_1, native_argument_2, (int *)argument_3);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
static void plumed_mpiw_MPI_Graph_neighbors_count(void *argument_0, void *argument_1, void *argument_2, void *result) {
  MPI_Comm native_argument_0;
  memcpy(&native_argument_0, argument_0, sizeof(native_argument_0));
  int native_argument_1;
  memcpy(&native_argument_1, argument_1, sizeof(native_argument_1));
  int native_result = MPI_Graph_neighbors_count(native_argument_0, native_argument_1, (int *)argument_2);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
static void plumed_mpiw_MPI_Graph_neighbors(void *argument_0, void *argument_1, void *argument_2, void *argument_3, void *result) {
  MPI_Comm native_argument_0;
  memcpy(&native_argument_0, argument_0, sizeof(native_argument_0));
  int native_argument_1;
  memcpy(&native_argument_1, argument_1, sizeof(native_argument_1));
  int native_argument_2;
  memcpy(&native_argument_2, argument_2, sizeof(native_argument_2));
  int native_result = MPI_Graph_neighbors(native_argument_0, native_argument_1, native_argument_2, (int *)argument_3);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
static void plumed_mpiw_MPI_Cart_shift(void *argument_0, void *argument_1, void *argument_2, void *argument_3, void *argument_4, void *result) {
  MPI_Comm native_argument_0;
  memcpy(&native_argument_0, argument_0, sizeof(native_argument_0));
  int native_argument_1;
  memcpy(&native_argument_1, argument_1, sizeof(native_argument_1));
  int native_argument_2;
  memcpy(&native_argument_2, argument_2, sizeof(native_argument_2));
  int native_result = MPI_Cart_shift(native_argument_0, native_argument_1, native_argument_2, (int *)argument_3, (int *)argument_4);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static void plumed_mpiw_MPI_Cart_sub(void *argument_0, void *argument_1, void *argument_2, void *result) {
  tMPI_Comm native_argument_0;
  memcpy(&native_argument_0, argument_0, sizeof(native_argument_0));
  int native_result = tMPI_Cart_sub(native_argument_0, (int *)argument_1, (tMPI_Comm *)argument_2);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif
#else
static void plumed_mpiw_MPI_Cart_sub(void *argument_0, void *argument_1, void *argument_2, void *result) {
  MPI_Comm native_argument_0;
  memcpy(&native_argument_0, argument_0, sizeof(native_argument_0));
  int native_result = MPI_Cart_sub(native_argument_0, (int *)argument_1, (MPI_Comm *)argument_2);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static void plumed_mpiw_MPI_Cart_map(void *argument_0, void *argument_1, void *argument_2, void *argument_3, void *argument_4, void *result) {
  tMPI_Comm native_argument_0;
  memcpy(&native_argument_0, argument_0, sizeof(native_argument_0));
  int native_argument_1;
  memcpy(&native_argument_1, argument_1, sizeof(native_argument_1));
  int native_result = tMPI_Cart_map(native_argument_0, native_argument_1, (int *)argument_2, (int *)argument_3, (int *)argument_4);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif
#else
static void plumed_mpiw_MPI_Cart_map(void *argument_0, void *argument_1, void *argument_2, void *argument_3, void *argument_4, void *result) {
  MPI_Comm native_argument_0;
  memcpy(&native_argument_0, argument_0, sizeof(native_argument_0));
  int native_argument_1;
  memcpy(&native_argument_1, argument_1, sizeof(native_argument_1));
  int native_result = MPI_Cart_map(native_argument_0, native_argument_1, (int *)argument_2, (int *)argument_3, (int *)argument_4);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
static void plumed_mpiw_MPI_Graph_map(void *argument_0, void *argument_1, void *argument_2, void *argument_3, void *argument_4, void *result) {
  MPI_Comm native_argument_0;
  memcpy(&native_argument_0, argument_0, sizeof(native_argument_0));
  int native_argument_1;
  memcpy(&native_argument_1, argument_1, sizeof(native_argument_1));
  int native_result = MPI_Graph_map(native_argument_0, native_argument_1, (int *)argument_2, (int *)argument_3, (int *)argument_4);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static void plumed_mpiw_MPI_Get_processor_name(void *argument_0, void *argument_1, void *result) {
  int native_result = tMPI_Get_processor_name((char *)argument_0, (int *)argument_1);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif
#else
static void plumed_mpiw_MPI_Get_processor_name(void *argument_0, void *argument_1, void *result) {
  int native_result = MPI_Get_processor_name((char *)argument_0, (int *)argument_1);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
static void plumed_mpiw_MPI_Errhandler_free(void *argument_0, void *result) {
  int native_result = MPI_Errhandler_free((MPI_Errhandler *)argument_0);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
static void plumed_mpiw_MPI_Error_class(void *argument_0, void *argument_1, void *result) {
  int native_argument_0;
  memcpy(&native_argument_0, argument_0, sizeof(native_argument_0));
  int native_result = MPI_Error_class(native_argument_0, (int *)argument_1);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static void plumed_mpiw_MPI_Wtime(void *result) {
  double native_result = tMPI_Wtime();
  memcpy(result, &native_result, sizeof(native_result));
}
#endif
#else
static void plumed_mpiw_MPI_Wtime(void *result) {
  double native_result = MPI_Wtime();
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static void plumed_mpiw_MPI_Wtick(void *result) {
  double native_result = tMPI_Wtick();
  memcpy(result, &native_result, sizeof(native_result));
}
#endif
#else
static void plumed_mpiw_MPI_Wtick(void *result) {
  double native_result = MPI_Wtick();
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 2) || (MPI_VERSION == 2 && MPI_SUBVERSION >= 0)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static void plumed_mpiw_MPI_Finalized(void *argument_0, void *result) {
  int native_result = tMPI_Finalized((int *)argument_0);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif
#else
static void plumed_mpiw_MPI_Finalized(void *argument_0, void *result) {
  int native_result = MPI_Finalized((int *)argument_0);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 2) || (MPI_VERSION == 2 && MPI_SUBVERSION >= 0)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static void plumed_mpiw_MPI_Comm_get_errhandler(void *argument_0, void *argument_1, void *result) {
  tMPI_Comm native_argument_0;
  memcpy(&native_argument_0, argument_0, sizeof(native_argument_0));
  int native_result = tMPI_Comm_get_errhandler(native_argument_0, (tMPI_Errhandler *)argument_1);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif
#else
static void plumed_mpiw_MPI_Comm_get_errhandler(void *argument_0, void *argument_1, void *result) {
  MPI_Comm native_argument_0;
  memcpy(&native_argument_0, argument_0, sizeof(native_argument_0));
  int native_result = MPI_Comm_get_errhandler(native_argument_0, (MPI_Errhandler *)argument_1);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif

#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 2) || (MPI_VERSION == 2 && MPI_SUBVERSION >= 0)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static void plumed_mpiw_MPI_Comm_set_errhandler(void *argument_0, void *argument_1, void *result) {
  tMPI_Comm native_argument_0;
  memcpy(&native_argument_0, argument_0, sizeof(native_argument_0));
  tMPI_Errhandler native_argument_1;
  memcpy(&native_argument_1, argument_1, sizeof(native_argument_1));
  int native_result = tMPI_Comm_set_errhandler(native_argument_0, native_argument_1);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif
#else
static void plumed_mpiw_MPI_Comm_set_errhandler(void *argument_0, void *argument_1, void *result) {
  MPI_Comm native_argument_0;
  memcpy(&native_argument_0, argument_0, sizeof(native_argument_0));
  MPI_Errhandler native_argument_1;
  memcpy(&native_argument_1, argument_1, sizeof(native_argument_1));
  int native_result = MPI_Comm_set_errhandler(native_argument_0, native_argument_1);
  memcpy(result, &native_result, sizeof(native_result));
}
#endif
#define PLUMED_MPIW_ENTRY(name, id, version, argc, fn) { (uint32_t)sizeof(plumed_mpi_function_entry), #name, id, version, argc, (plumed_mpi_generic_pointer)(fn) }
/* Rows append contiguously in declaration order, including conditional rows. The identifier is metadata only; it is never an array index or byte offset. */
static const plumed_mpi_function_entry plumed_mpiw_functions[] = {
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
  PLUMED_MPIW_ENTRY(MPI_Initialized, 0xd4498369u, 1u, 1u, plumed_mpiw_MPI_Initialized),
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
  PLUMED_MPIW_ENTRY(MPI_Comm_dup, 0xf0dc6608u, 1u, 2u, plumed_mpiw_MPI_Comm_dup),
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
  PLUMED_MPIW_ENTRY(MPI_Comm_free, 0x4da4e1b2u, 1u, 1u, plumed_mpiw_MPI_Comm_free),
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
  PLUMED_MPIW_ENTRY(MPI_Comm_rank, 0x4e7672aau, 1u, 2u, plumed_mpiw_MPI_Comm_rank),
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
  PLUMED_MPIW_ENTRY(MPI_Comm_size, 0xda2369ecu, 1u, 2u, plumed_mpiw_MPI_Comm_size),
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
  PLUMED_MPIW_ENTRY(MPI_Comm_split, 0x97f1adf0u, 1u, 4u, plumed_mpiw_MPI_Comm_split),
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
  PLUMED_MPIW_ENTRY(MPI_Abort, 0x84f458d6u, 1u, 2u, plumed_mpiw_MPI_Abort),
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
  PLUMED_MPIW_ENTRY(MPI_Bcast, 0xe809e1cau, 1u, 5u, plumed_mpiw_MPI_Bcast),
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
  PLUMED_MPIW_ENTRY(MPI_Scatter, 0xb2fa0f58u, 1u, 8u, plumed_mpiw_MPI_Scatter),
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
  PLUMED_MPIW_ENTRY(MPI_Gather, 0xb1f903d9u, 1u, 8u, plumed_mpiw_MPI_Gather),
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
  PLUMED_MPIW_ENTRY(MPI_Allreduce, 0x788900dbu, 1u, 6u, plumed_mpiw_MPI_Allreduce),
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
  PLUMED_MPIW_ENTRY(MPI_Isend, 0xf5e9d915u, 1u, 7u, plumed_mpiw_MPI_Isend),
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
  PLUMED_MPIW_ENTRY(MPI_Wait, 0x4b15813du, 1u, 2u, plumed_mpiw_MPI_Wait),
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
  PLUMED_MPIW_ENTRY(MPI_Allgather, 0xab8b26c9u, 1u, 7u, plumed_mpiw_MPI_Allgather),
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
  PLUMED_MPIW_ENTRY(MPI_Allgatherv, 0x0f1b22f3u, 1u, 8u, plumed_mpiw_MPI_Allgatherv),
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
  PLUMED_MPIW_ENTRY(MPI_Recv, 0xdd56a4bcu, 1u, 7u, plumed_mpiw_MPI_Recv),
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
  PLUMED_MPIW_ENTRY(MPI_Barrier, 0xe7a052f4u, 1u, 1u, plumed_mpiw_MPI_Barrier),
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
  PLUMED_MPIW_ENTRY(MPI_Get_count, 0x71967a66u, 1u, 3u, plumed_mpiw_MPI_Get_count),
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
  PLUMED_MPIW_ENTRY(MPI_Sendrecv, 0xb09a6fc1u, 1u, 12u, plumed_mpiw_MPI_Sendrecv),
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
  PLUMED_MPIW_ENTRY(MPI_Error_string, 0xd272abecu, 1u, 3u, plumed_mpiw_MPI_Error_string),
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 2) || (MPI_VERSION == 2 && MPI_SUBVERSION >= 0)))
  PLUMED_MPIW_ENTRY(MPI_Comm_f2c, 0x9a9e7fcdu, 1u, 1u, plumed_mpiw_MPI_Comm_f2c),
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
  PLUMED_MPIW_ENTRY(MPI_Send, 0xbd2b6912u, 1u, 6u, plumed_mpiw_MPI_Send),
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
  PLUMED_MPIW_ENTRY(MPI_Bsend, 0xa9dbf685u, 1u, 6u, plumed_mpiw_MPI_Bsend),
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
  PLUMED_MPIW_ENTRY(MPI_Ssend, 0x5edcf0deu, 1u, 6u, plumed_mpiw_MPI_Ssend),
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
  PLUMED_MPIW_ENTRY(MPI_Rsend, 0xbfa09b06u, 1u, 6u, plumed_mpiw_MPI_Rsend),
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
  PLUMED_MPIW_ENTRY(MPI_Buffer_attach, 0xe00bd480u, 1u, 2u, plumed_mpiw_MPI_Buffer_attach),
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
  PLUMED_MPIW_ENTRY(MPI_Buffer_detach, 0x74dec40fu, 1u, 2u, plumed_mpiw_MPI_Buffer_detach),
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
  PLUMED_MPIW_ENTRY(MPI_Ibsend, 0xa4d683afu, 1u, 7u, plumed_mpiw_MPI_Ibsend),
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
  PLUMED_MPIW_ENTRY(MPI_Issend, 0x8275e866u, 1u, 7u, plumed_mpiw_MPI_Issend),
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
  PLUMED_MPIW_ENTRY(MPI_Irsend, 0xb13d1d70u, 1u, 7u, plumed_mpiw_MPI_Irsend),
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
  PLUMED_MPIW_ENTRY(MPI_Irecv, 0xb69a0083u, 1u, 7u, plumed_mpiw_MPI_Irecv),
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
  PLUMED_MPIW_ENTRY(MPI_Test, 0x1d207e4cu, 1u, 3u, plumed_mpiw_MPI_Test),
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
  PLUMED_MPIW_ENTRY(MPI_Request_free, 0x475f38a1u, 1u, 1u, plumed_mpiw_MPI_Request_free),
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
  PLUMED_MPIW_ENTRY(MPI_Waitany, 0x5acd4436u, 1u, 4u, plumed_mpiw_MPI_Waitany),
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
  PLUMED_MPIW_ENTRY(MPI_Testany, 0xf329c686u, 1u, 5u, plumed_mpiw_MPI_Testany),
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
  PLUMED_MPIW_ENTRY(MPI_Waitall, 0x7a57ae23u, 1u, 3u, plumed_mpiw_MPI_Waitall),
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
  PLUMED_MPIW_ENTRY(MPI_Testall, 0x593a1626u, 1u, 4u, plumed_mpiw_MPI_Testall),
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
  PLUMED_MPIW_ENTRY(MPI_Waitsome, 0xb6562e1au, 1u, 5u, plumed_mpiw_MPI_Waitsome),
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
  PLUMED_MPIW_ENTRY(MPI_Testsome, 0x5a87d17bu, 1u, 5u, plumed_mpiw_MPI_Testsome),
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
  PLUMED_MPIW_ENTRY(MPI_Iprobe, 0xd1ba8db8u, 1u, 5u, plumed_mpiw_MPI_Iprobe),
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
  PLUMED_MPIW_ENTRY(MPI_Probe, 0xfed81500u, 1u, 4u, plumed_mpiw_MPI_Probe),
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
  PLUMED_MPIW_ENTRY(MPI_Cancel, 0xed47f9abu, 1u, 1u, plumed_mpiw_MPI_Cancel),
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
  PLUMED_MPIW_ENTRY(MPI_Test_cancelled, 0xec5e3092u, 1u, 2u, plumed_mpiw_MPI_Test_cancelled),
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
  PLUMED_MPIW_ENTRY(MPI_Send_init, 0xd381e137u, 1u, 7u, plumed_mpiw_MPI_Send_init),
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
  PLUMED_MPIW_ENTRY(MPI_Bsend_init, 0x16ede22eu, 1u, 7u, plumed_mpiw_MPI_Bsend_init),
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
  PLUMED_MPIW_ENTRY(MPI_Ssend_init, 0xeea1c733u, 1u, 7u, plumed_mpiw_MPI_Ssend_init),
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
  PLUMED_MPIW_ENTRY(MPI_Rsend_init, 0x018fab06u, 1u, 7u, plumed_mpiw_MPI_Rsend_init),
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
  PLUMED_MPIW_ENTRY(MPI_Recv_init, 0x9cbb4e8au, 1u, 7u, plumed_mpiw_MPI_Recv_init),
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
  PLUMED_MPIW_ENTRY(MPI_Start, 0xfb62fbe3u, 1u, 1u, plumed_mpiw_MPI_Start),
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
  PLUMED_MPIW_ENTRY(MPI_Startall, 0xc3d7cddfu, 1u, 2u, plumed_mpiw_MPI_Startall),
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
  PLUMED_MPIW_ENTRY(MPI_Sendrecv_replace, 0x7c6ffc57u, 1u, 9u, plumed_mpiw_MPI_Sendrecv_replace),
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
  PLUMED_MPIW_ENTRY(MPI_Type_contiguous, 0xe41681d2u, 1u, 3u, plumed_mpiw_MPI_Type_contiguous),
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
  PLUMED_MPIW_ENTRY(MPI_Type_vector, 0xc7b9dbb0u, 1u, 5u, plumed_mpiw_MPI_Type_vector),
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
  PLUMED_MPIW_ENTRY(MPI_Type_indexed, 0xeb606d34u, 1u, 5u, plumed_mpiw_MPI_Type_indexed),
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
  PLUMED_MPIW_ENTRY(MPI_Type_commit, 0xf848da1fu, 1u, 1u, plumed_mpiw_MPI_Type_commit),
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
  PLUMED_MPIW_ENTRY(MPI_Type_free, 0xdacde819u, 1u, 1u, plumed_mpiw_MPI_Type_free),
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
  PLUMED_MPIW_ENTRY(MPI_Type_size, 0x95660c77u, 1u, 2u, plumed_mpiw_MPI_Type_size),
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
  PLUMED_MPIW_ENTRY(MPI_Get_elements, 0xf71eaa9au, 1u, 3u, plumed_mpiw_MPI_Get_elements),
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
  PLUMED_MPIW_ENTRY(MPI_Pack, 0x5649ba7au, 1u, 7u, plumed_mpiw_MPI_Pack),
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
  PLUMED_MPIW_ENTRY(MPI_Unpack, 0x49901f8bu, 1u, 7u, plumed_mpiw_MPI_Unpack),
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
  PLUMED_MPIW_ENTRY(MPI_Pack_size, 0x24de0131u, 1u, 4u, plumed_mpiw_MPI_Pack_size),
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
  PLUMED_MPIW_ENTRY(MPI_Gatherv, 0xc90455c9u, 1u, 9u, plumed_mpiw_MPI_Gatherv),
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
  PLUMED_MPIW_ENTRY(MPI_Scatterv, 0x765eb673u, 1u, 9u, plumed_mpiw_MPI_Scatterv),
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
  PLUMED_MPIW_ENTRY(MPI_Alltoall, 0xcfe270aeu, 1u, 7u, plumed_mpiw_MPI_Alltoall),
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
  PLUMED_MPIW_ENTRY(MPI_Alltoallv, 0xa4d99ed0u, 1u, 9u, plumed_mpiw_MPI_Alltoallv),
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
  PLUMED_MPIW_ENTRY(MPI_Reduce, 0x3a815604u, 1u, 7u, plumed_mpiw_MPI_Reduce),
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
  PLUMED_MPIW_ENTRY(MPI_Op_free, 0x94fea4e6u, 1u, 1u, plumed_mpiw_MPI_Op_free),
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
  PLUMED_MPIW_ENTRY(MPI_Reduce_scatter, 0x2f70a384u, 1u, 6u, plumed_mpiw_MPI_Reduce_scatter),
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
  PLUMED_MPIW_ENTRY(MPI_Scan, 0x64e2ee54u, 1u, 6u, plumed_mpiw_MPI_Scan),
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
  PLUMED_MPIW_ENTRY(MPI_Group_size, 0x7de536d5u, 1u, 2u, plumed_mpiw_MPI_Group_size),
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
  PLUMED_MPIW_ENTRY(MPI_Group_rank, 0x668fab96u, 1u, 2u, plumed_mpiw_MPI_Group_rank),
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
  PLUMED_MPIW_ENTRY(MPI_Group_translate_ranks, 0x2ac4d2c6u, 1u, 5u, plumed_mpiw_MPI_Group_translate_ranks),
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
  PLUMED_MPIW_ENTRY(MPI_Group_compare, 0xb0d34b44u, 1u, 3u, plumed_mpiw_MPI_Group_compare),
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
  PLUMED_MPIW_ENTRY(MPI_Comm_group, 0xd11f4483u, 1u, 2u, plumed_mpiw_MPI_Comm_group),
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
  PLUMED_MPIW_ENTRY(MPI_Group_union, 0xc288bd65u, 1u, 3u, plumed_mpiw_MPI_Group_union),
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
  PLUMED_MPIW_ENTRY(MPI_Group_intersection, 0xddf0ecb4u, 1u, 3u, plumed_mpiw_MPI_Group_intersection),
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
  PLUMED_MPIW_ENTRY(MPI_Group_difference, 0x37101ec1u, 1u, 3u, plumed_mpiw_MPI_Group_difference),
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
  PLUMED_MPIW_ENTRY(MPI_Group_incl, 0xbe8bfe71u, 1u, 4u, plumed_mpiw_MPI_Group_incl),
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
  PLUMED_MPIW_ENTRY(MPI_Group_excl, 0x45fa0902u, 1u, 4u, plumed_mpiw_MPI_Group_excl),
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
  PLUMED_MPIW_ENTRY(MPI_Group_range_incl, 0x801adc54u, 1u, 4u, plumed_mpiw_MPI_Group_range_incl),
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
  PLUMED_MPIW_ENTRY(MPI_Group_range_excl, 0xc416deb6u, 1u, 4u, plumed_mpiw_MPI_Group_range_excl),
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
  PLUMED_MPIW_ENTRY(MPI_Group_free, 0xfd1c62d1u, 1u, 1u, plumed_mpiw_MPI_Group_free),
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
  PLUMED_MPIW_ENTRY(MPI_Comm_compare, 0xdacd79cdu, 1u, 3u, plumed_mpiw_MPI_Comm_compare),
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
  PLUMED_MPIW_ENTRY(MPI_Comm_create, 0x1de85fa0u, 1u, 3u, plumed_mpiw_MPI_Comm_create),
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
  PLUMED_MPIW_ENTRY(MPI_Comm_test_inter, 0x29431089u, 1u, 2u, plumed_mpiw_MPI_Comm_test_inter),
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
  PLUMED_MPIW_ENTRY(MPI_Comm_remote_size, 0xaa0c6ac3u, 1u, 2u, plumed_mpiw_MPI_Comm_remote_size),
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
  PLUMED_MPIW_ENTRY(MPI_Comm_remote_group, 0x49ee9d8fu, 1u, 2u, plumed_mpiw_MPI_Comm_remote_group),
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
  PLUMED_MPIW_ENTRY(MPI_Intercomm_create, 0x320542c0u, 1u, 6u, plumed_mpiw_MPI_Intercomm_create),
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
  PLUMED_MPIW_ENTRY(MPI_Intercomm_merge, 0x1f6a920au, 1u, 3u, plumed_mpiw_MPI_Intercomm_merge),
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
  PLUMED_MPIW_ENTRY(MPI_Cart_create, 0xfd363844u, 1u, 6u, plumed_mpiw_MPI_Cart_create),
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
  PLUMED_MPIW_ENTRY(MPI_Dims_create, 0xfb2dd1cdu, 1u, 3u, plumed_mpiw_MPI_Dims_create),
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
  PLUMED_MPIW_ENTRY(MPI_Graph_create, 0x00eb0f02u, 1u, 6u, plumed_mpiw_MPI_Graph_create),
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
  PLUMED_MPIW_ENTRY(MPI_Topo_test, 0x09cbe810u, 1u, 2u, plumed_mpiw_MPI_Topo_test),
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
  PLUMED_MPIW_ENTRY(MPI_Graphdims_get, 0xc56e163bu, 1u, 3u, plumed_mpiw_MPI_Graphdims_get),
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
  PLUMED_MPIW_ENTRY(MPI_Graph_get, 0x12829ea5u, 1u, 5u, plumed_mpiw_MPI_Graph_get),
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
  PLUMED_MPIW_ENTRY(MPI_Cartdim_get, 0xa979e88cu, 1u, 2u, plumed_mpiw_MPI_Cartdim_get),
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
  PLUMED_MPIW_ENTRY(MPI_Cart_get, 0x0a3d9750u, 1u, 5u, plumed_mpiw_MPI_Cart_get),
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
  PLUMED_MPIW_ENTRY(MPI_Cart_rank, 0xf899fe26u, 1u, 3u, plumed_mpiw_MPI_Cart_rank),
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
  PLUMED_MPIW_ENTRY(MPI_Cart_coords, 0xf0bdc30cu, 1u, 4u, plumed_mpiw_MPI_Cart_coords),
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
  PLUMED_MPIW_ENTRY(MPI_Graph_neighbors_count, 0x5a79d6b6u, 1u, 3u, plumed_mpiw_MPI_Graph_neighbors_count),
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
  PLUMED_MPIW_ENTRY(MPI_Graph_neighbors, 0x567d4ff6u, 1u, 4u, plumed_mpiw_MPI_Graph_neighbors),
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
  PLUMED_MPIW_ENTRY(MPI_Cart_shift, 0x4d227e7cu, 1u, 5u, plumed_mpiw_MPI_Cart_shift),
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
  PLUMED_MPIW_ENTRY(MPI_Cart_sub, 0x1e9d3861u, 1u, 3u, plumed_mpiw_MPI_Cart_sub),
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
  PLUMED_MPIW_ENTRY(MPI_Cart_map, 0xba5a7b4cu, 1u, 5u, plumed_mpiw_MPI_Cart_map),
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
  PLUMED_MPIW_ENTRY(MPI_Graph_map, 0xefd795ebu, 1u, 5u, plumed_mpiw_MPI_Graph_map),
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
  PLUMED_MPIW_ENTRY(MPI_Get_processor_name, 0xf8e4ccc3u, 1u, 2u, plumed_mpiw_MPI_Get_processor_name),
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
  PLUMED_MPIW_ENTRY(MPI_Errhandler_free, 0xf03f8309u, 1u, 1u, plumed_mpiw_MPI_Errhandler_free),
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
  PLUMED_MPIW_ENTRY(MPI_Error_class, 0x3b9188a6u, 1u, 2u, plumed_mpiw_MPI_Error_class),
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
  PLUMED_MPIW_ENTRY(MPI_Wtime, 0x75704e2eu, 1u, 0u, plumed_mpiw_MPI_Wtime),
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
  PLUMED_MPIW_ENTRY(MPI_Wtick, 0x84f54b80u, 1u, 0u, plumed_mpiw_MPI_Wtick),
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 2) || (MPI_VERSION == 2 && MPI_SUBVERSION >= 0)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
  PLUMED_MPIW_ENTRY(MPI_Finalized, 0x105b65c7u, 1u, 1u, plumed_mpiw_MPI_Finalized),
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 2) || (MPI_VERSION == 2 && MPI_SUBVERSION >= 0)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
  PLUMED_MPIW_ENTRY(MPI_Comm_get_errhandler, 0x74d05159u, 1u, 2u, plumed_mpiw_MPI_Comm_get_errhandler),
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 2) || (MPI_VERSION == 2 && MPI_SUBVERSION >= 0)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
  PLUMED_MPIW_ENTRY(MPI_Comm_set_errhandler, 0xe6af3a8fu, 1u, 2u, plumed_mpiw_MPI_Comm_set_errhandler),
#endif
};
#undef PLUMED_MPIW_ENTRY

#define PLUMED_MPIW_HANDLE_CONSTANT(name, type) \
  static void plumed_mpiw_value_##name(void *out) { \
    type value = name; \
    memcpy(out, &value, sizeof(value)); \
  }
#define PLUMED_MPIW_INTEGER_CONSTANT(name) \
  static void plumed_mpiw_value_##name(void *out) { \
    int value = (int)(name); \
    memcpy(out, &value, sizeof(value)); \
  }
#define PLUMED_MPIW_POINTER_CONSTANT(name) \
  static void plumed_mpiw_value_##name(void *out) { \
    void *value = (void *)(name); \
    memcpy(out, &value, sizeof(value)); \
  }
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static void plumed_mpiw_value_MPI_FLOAT(void *out) {
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  const tMPI_Datatype value = TMPI_FLOAT;
#else
  const MPI_Datatype value = MPI_FLOAT;
#endif
  memcpy(out, &value, sizeof(value));
}
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static void plumed_mpiw_value_MPI_DOUBLE(void *out) {
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  const tMPI_Datatype value = TMPI_DOUBLE;
#else
  const MPI_Datatype value = MPI_DOUBLE;
#endif
  memcpy(out, &value, sizeof(value));
}
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static void plumed_mpiw_value_MPI_INT(void *out) {
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  const tMPI_Datatype value = TMPI_INT;
#else
  const MPI_Datatype value = MPI_INT;
#endif
  memcpy(out, &value, sizeof(value));
}
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static void plumed_mpiw_value_MPI_CHAR(void *out) {
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  const tMPI_Datatype value = TMPI_CHAR;
#else
  const MPI_Datatype value = MPI_CHAR;
#endif
  memcpy(out, &value, sizeof(value));
}
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static void plumed_mpiw_value_MPI_UNSIGNED(void *out) {
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  const tMPI_Datatype value = TMPI_UNSIGNED;
#else
  const MPI_Datatype value = MPI_UNSIGNED;
#endif
  memcpy(out, &value, sizeof(value));
}
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static void plumed_mpiw_value_MPI_UNSIGNED_LONG(void *out) {
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  const tMPI_Datatype value = TMPI_UNSIGNED_LONG;
#else
  const MPI_Datatype value = MPI_UNSIGNED_LONG;
#endif
  memcpy(out, &value, sizeof(value));
}
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 2) || (MPI_VERSION == 2 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000 && defined(SIZEOF_LONG_LONG_INT))
static void plumed_mpiw_value_MPI_UNSIGNED_LONG_LONG(void *out) {
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  const tMPI_Datatype value = TMPI_UNSIGNED_LONG_LONG;
#else
  const MPI_Datatype value = MPI_UNSIGNED_LONG_LONG;
#endif
  memcpy(out, &value, sizeof(value));
}
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static void plumed_mpiw_value_MPI_LONG_DOUBLE(void *out) {
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  const tMPI_Datatype value = TMPI_LONG_DOUBLE;
#else
  const MPI_Datatype value = MPI_LONG_DOUBLE;
#endif
  memcpy(out, &value, sizeof(value));
}
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static void plumed_mpiw_value_MPI_COMM_WORLD(void *out) {
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  const tMPI_Comm value = TMPI_COMM_WORLD;
#else
  const MPI_Comm value = MPI_COMM_WORLD;
#endif
  memcpy(out, &value, sizeof(value));
}
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static void plumed_mpiw_value_MPI_COMM_SELF(void *out) {
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  const tMPI_Comm value = tMPI_Get_comm_self();
#else
  const MPI_Comm value = MPI_COMM_SELF;
#endif
  memcpy(out, &value, sizeof(value));
}
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static void plumed_mpiw_value_MPI_COMM_NULL(void *out) {
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  const tMPI_Comm value = (tMPI_Comm)0;
#else
  const MPI_Comm value = MPI_COMM_NULL;
#endif
  memcpy(out, &value, sizeof(value));
}
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 2) || (MPI_VERSION == 2 && MPI_SUBVERSION >= 0)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static void plumed_mpiw_value_MPI_IN_PLACE(void *out) {
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  const void * value = TMPI_IN_PLACE;
#else
  const void * value = MPI_IN_PLACE;
#endif
  memcpy(out, &value, sizeof(value));
}
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static void plumed_mpiw_value_MPI_SUM(void *out) {
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  const tMPI_Op value = TMPI_SUM;
#else
  const MPI_Op value = MPI_SUM;
#endif
  memcpy(out, &value, sizeof(value));
}
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static void plumed_mpiw_value_MPI_PROD(void *out) {
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  const tMPI_Op value = TMPI_PROD;
#else
  const MPI_Op value = MPI_PROD;
#endif
  memcpy(out, &value, sizeof(value));
}
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static void plumed_mpiw_value_MPI_MAX(void *out) {
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  const tMPI_Op value = TMPI_MAX;
#else
  const MPI_Op value = MPI_MAX;
#endif
  memcpy(out, &value, sizeof(value));
}
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static void plumed_mpiw_value_MPI_MIN(void *out) {
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  const tMPI_Op value = TMPI_MIN;
#else
  const MPI_Op value = MPI_MIN;
#endif
  memcpy(out, &value, sizeof(value));
}
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static void plumed_mpiw_value_MPI_STATUS_IGNORE(void *out) {
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  const tMPI_Status * value = TMPI_STATUS_IGNORE;
#else
  const MPI_Status * value = MPI_STATUS_IGNORE;
#endif
  memcpy(out, &value, sizeof(value));
}
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static void plumed_mpiw_value_MPI_STATUSES_IGNORE(void *out) {
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  const tMPI_Status * value = TMPI_STATUSES_IGNORE;
#else
  const MPI_Status * value = MPI_STATUSES_IGNORE;
#endif
  memcpy(out, &value, sizeof(value));
}
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static void plumed_mpiw_value_MPI_GROUP_NULL(void *out) {
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  const tMPI_Group value = (tMPI_Group)0;
#else
  const MPI_Group value = MPI_GROUP_NULL;
#endif
  memcpy(out, &value, sizeof(value));
}
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static void plumed_mpiw_value_MPI_GROUP_EMPTY(void *out) {
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  const tMPI_Group value = TMPI_GROUP_EMPTY;
#else
  const MPI_Group value = MPI_GROUP_EMPTY;
#endif
  memcpy(out, &value, sizeof(value));
}
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static void plumed_mpiw_value_MPI_REQUEST_NULL(void *out) {
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  const tMPI_Request value = TMPI_REQUEST_NULL;
#else
  const MPI_Request value = MPI_REQUEST_NULL;
#endif
  memcpy(out, &value, sizeof(value));
}
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
PLUMED_MPIW_HANDLE_CONSTANT(MPI_DATATYPE_NULL, MPI_Datatype)
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
PLUMED_MPIW_HANDLE_CONSTANT(MPI_OP_NULL, MPI_Op)
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
PLUMED_MPIW_HANDLE_CONSTANT(MPI_ERRHANDLER_NULL, MPI_Errhandler)
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static void plumed_mpiw_value_MPI_ERRORS_ARE_FATAL(void *out) {
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  const tMPI_Errhandler value = TMPI_ERRORS_ARE_FATAL;
#else
  const MPI_Errhandler value = MPI_ERRORS_ARE_FATAL;
#endif
  memcpy(out, &value, sizeof(value));
}
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static void plumed_mpiw_value_MPI_ERRORS_RETURN(void *out) {
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  const tMPI_Errhandler value = TMPI_ERRORS_RETURN;
#else
  const MPI_Errhandler value = MPI_ERRORS_RETURN;
#endif
  memcpy(out, &value, sizeof(value));
}
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static void plumed_mpiw_value_MPI_BYTE(void *out) {
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  const tMPI_Datatype value = TMPI_BYTE;
#else
  const MPI_Datatype value = MPI_BYTE;
#endif
  memcpy(out, &value, sizeof(value));
}
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
PLUMED_MPIW_HANDLE_CONSTANT(MPI_PACKED, MPI_Datatype)
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static void plumed_mpiw_value_MPI_SHORT(void *out) {
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  const tMPI_Datatype value = TMPI_SHORT;
#else
  const MPI_Datatype value = MPI_SHORT;
#endif
  memcpy(out, &value, sizeof(value));
}
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static void plumed_mpiw_value_MPI_LONG(void *out) {
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  const tMPI_Datatype value = TMPI_LONG;
#else
  const MPI_Datatype value = MPI_LONG;
#endif
  memcpy(out, &value, sizeof(value));
}
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static void plumed_mpiw_value_MPI_UNSIGNED_CHAR(void *out) {
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  const tMPI_Datatype value = TMPI_UNSIGNED_CHAR;
#else
  const MPI_Datatype value = MPI_UNSIGNED_CHAR;
#endif
  memcpy(out, &value, sizeof(value));
}
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static void plumed_mpiw_value_MPI_UNSIGNED_SHORT(void *out) {
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  const tMPI_Datatype value = TMPI_UNSIGNED_SHORT;
#else
  const MPI_Datatype value = MPI_UNSIGNED_SHORT;
#endif
  memcpy(out, &value, sizeof(value));
}
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 2) || (MPI_VERSION == 2 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000 && defined(SIZEOF_LONG_LONG_INT))
static void plumed_mpiw_value_MPI_LONG_LONG_INT(void *out) {
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  const tMPI_Datatype value = TMPI_LONG_LONG_INT;
#else
  const MPI_Datatype value = MPI_LONG_LONG_INT;
#endif
  memcpy(out, &value, sizeof(value));
}
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 2) || (MPI_VERSION == 2 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000 && defined(SIZEOF_LONG_LONG_INT))
static void plumed_mpiw_value_MPI_LONG_LONG(void *out) {
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  const tMPI_Datatype value = TMPI_LONG_LONG;
#else
  const MPI_Datatype value = MPI_LONG_LONG;
#endif
  memcpy(out, &value, sizeof(value));
}
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
PLUMED_MPIW_HANDLE_CONSTANT(MPI_FLOAT_INT, MPI_Datatype)
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
PLUMED_MPIW_HANDLE_CONSTANT(MPI_DOUBLE_INT, MPI_Datatype)
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
PLUMED_MPIW_HANDLE_CONSTANT(MPI_LONG_INT, MPI_Datatype)
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
PLUMED_MPIW_HANDLE_CONSTANT(MPI_2INT, MPI_Datatype)
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
PLUMED_MPIW_HANDLE_CONSTANT(MPI_SHORT_INT, MPI_Datatype)
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
PLUMED_MPIW_HANDLE_CONSTANT(MPI_LONG_DOUBLE_INT, MPI_Datatype)
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
PLUMED_MPIW_HANDLE_CONSTANT(MPI_MAXLOC, MPI_Op)
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
PLUMED_MPIW_HANDLE_CONSTANT(MPI_MINLOC, MPI_Op)
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static void plumed_mpiw_value_MPI_LAND(void *out) {
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  const tMPI_Op value = TMPI_LAND;
#else
  const MPI_Op value = MPI_LAND;
#endif
  memcpy(out, &value, sizeof(value));
}
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static void plumed_mpiw_value_MPI_BAND(void *out) {
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  const tMPI_Op value = TMPI_BAND;
#else
  const MPI_Op value = MPI_BAND;
#endif
  memcpy(out, &value, sizeof(value));
}
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static void plumed_mpiw_value_MPI_LOR(void *out) {
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  const tMPI_Op value = TMPI_LOR;
#else
  const MPI_Op value = MPI_LOR;
#endif
  memcpy(out, &value, sizeof(value));
}
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static void plumed_mpiw_value_MPI_BOR(void *out) {
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  const tMPI_Op value = TMPI_BOR;
#else
  const MPI_Op value = MPI_BOR;
#endif
  memcpy(out, &value, sizeof(value));
}
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static void plumed_mpiw_value_MPI_LXOR(void *out) {
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  const tMPI_Op value = TMPI_LXOR;
#else
  const MPI_Op value = MPI_LXOR;
#endif
  memcpy(out, &value, sizeof(value));
}
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static void plumed_mpiw_value_MPI_BXOR(void *out) {
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  const tMPI_Op value = TMPI_BXOR;
#else
  const MPI_Op value = MPI_BXOR;
#endif
  memcpy(out, &value, sizeof(value));
}
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static void plumed_mpiw_value_MPI_UNDEFINED(void *out) {
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  const int value = TMPI_UNDEFINED;
#else
  const int32_t value = MPI_UNDEFINED;
#endif
  memcpy(out, &value, sizeof(value));
}
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static void plumed_mpiw_value_MPI_ANY_SOURCE(void *out) {
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  const int value = TMPI_ANY_SOURCE;
#else
  const int32_t value = MPI_ANY_SOURCE;
#endif
  memcpy(out, &value, sizeof(value));
}
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static void plumed_mpiw_value_MPI_ANY_TAG(void *out) {
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  const int value = TMPI_ANY_TAG;
#else
  const int32_t value = MPI_ANY_TAG;
#endif
  memcpy(out, &value, sizeof(value));
}
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
PLUMED_MPIW_INTEGER_CONSTANT(MPI_PROC_NULL)
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static void plumed_mpiw_value_MPI_IDENT(void *out) {
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  const int value = TMPI_IDENT;
#else
  const int32_t value = MPI_IDENT;
#endif
  memcpy(out, &value, sizeof(value));
}
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static void plumed_mpiw_value_MPI_CONGRUENT(void *out) {
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  const int value = TMPI_CONGRUENT;
#else
  const int32_t value = MPI_CONGRUENT;
#endif
  memcpy(out, &value, sizeof(value));
}
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static void plumed_mpiw_value_MPI_SIMILAR(void *out) {
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  const int value = TMPI_SIMILAR;
#else
  const int32_t value = MPI_SIMILAR;
#endif
  memcpy(out, &value, sizeof(value));
}
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static void plumed_mpiw_value_MPI_UNEQUAL(void *out) {
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  const int value = TMPI_UNEQUAL;
#else
  const int32_t value = MPI_UNEQUAL;
#endif
  memcpy(out, &value, sizeof(value));
}
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static void plumed_mpiw_value_MPI_CART(void *out) {
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  const int value = TMPI_CART;
#else
  const int32_t value = MPI_CART;
#endif
  memcpy(out, &value, sizeof(value));
}
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static void plumed_mpiw_value_MPI_GRAPH(void *out) {
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  const int value = TMPI_GRAPH;
#else
  const int32_t value = MPI_GRAPH;
#endif
  memcpy(out, &value, sizeof(value));
}
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static void plumed_mpiw_value_MPI_MAX_PROCESSOR_NAME(void *out) {
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  const int value = TMPI_MAX_PROCESSOR_NAME;
#else
  const int32_t value = MPI_MAX_PROCESSOR_NAME;
#endif
  memcpy(out, &value, sizeof(value));
}
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static void plumed_mpiw_value_MPI_MAX_ERROR_STRING(void *out) {
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  const int value = TMPI_MAX_ERROR_STRING;
#else
  const int32_t value = MPI_MAX_ERROR_STRING;
#endif
  memcpy(out, &value, sizeof(value));
}
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
PLUMED_MPIW_INTEGER_CONSTANT(MPI_BSEND_OVERHEAD)
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static void plumed_mpiw_value_MPI_SUCCESS(void *out) {
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  const int value = TMPI_SUCCESS;
#else
  const int32_t value = MPI_SUCCESS;
#endif
  memcpy(out, &value, sizeof(value));
}
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
PLUMED_MPIW_INTEGER_CONSTANT(MPI_ERR_BUFFER)
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
PLUMED_MPIW_INTEGER_CONSTANT(MPI_ERR_COUNT)
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static void plumed_mpiw_value_MPI_ERR_TYPE(void *out) {
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  const int value = TMPI_ERR_TYPE;
#else
  const int32_t value = MPI_ERR_TYPE;
#endif
  memcpy(out, &value, sizeof(value));
}
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
PLUMED_MPIW_INTEGER_CONSTANT(MPI_ERR_TAG)
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static void plumed_mpiw_value_MPI_ERR_COMM(void *out) {
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  const int value = TMPI_ERR_COMM;
#else
  const int32_t value = MPI_ERR_COMM;
#endif
  memcpy(out, &value, sizeof(value));
}
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
PLUMED_MPIW_INTEGER_CONSTANT(MPI_ERR_RANK)
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
PLUMED_MPIW_INTEGER_CONSTANT(MPI_ERR_REQUEST)
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
PLUMED_MPIW_INTEGER_CONSTANT(MPI_ERR_ROOT)
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static void plumed_mpiw_value_MPI_ERR_GROUP(void *out) {
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  const int value = TMPI_ERR_GROUP;
#else
  const int32_t value = MPI_ERR_GROUP;
#endif
  memcpy(out, &value, sizeof(value));
}
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
PLUMED_MPIW_INTEGER_CONSTANT(MPI_ERR_OP)
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
PLUMED_MPIW_INTEGER_CONSTANT(MPI_ERR_TOPOLOGY)
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static void plumed_mpiw_value_MPI_ERR_DIMS(void *out) {
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  const int value = TMPI_ERR_DIMS;
#else
  const int32_t value = MPI_ERR_DIMS;
#endif
  memcpy(out, &value, sizeof(value));
}
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
PLUMED_MPIW_INTEGER_CONSTANT(MPI_ERR_ARG)
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static void plumed_mpiw_value_MPI_ERR_UNKNOWN(void *out) {
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  const int value = TMPI_ERR_UNKNOWN;
#else
  const int32_t value = MPI_ERR_UNKNOWN;
#endif
  memcpy(out, &value, sizeof(value));
}
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
PLUMED_MPIW_INTEGER_CONSTANT(MPI_ERR_TRUNCATE)
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
PLUMED_MPIW_INTEGER_CONSTANT(MPI_ERR_OTHER)
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
PLUMED_MPIW_INTEGER_CONSTANT(MPI_ERR_INTERN)
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
PLUMED_MPIW_INTEGER_CONSTANT(MPI_ERR_PENDING)
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
PLUMED_MPIW_POINTER_CONSTANT(MPI_BOTTOM)
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static void plumed_mpiw_value_MPI_ERR_IN_STATUS(void *out) {
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  const int value = TMPI_ERR_IN_STATUS;
#else
  const int32_t value = MPI_ERR_IN_STATUS;
#endif
  memcpy(out, &value, sizeof(value));
}
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 2) || (MPI_VERSION == 2 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static void plumed_mpiw_value_MPI_SIGNED_CHAR(void *out) {
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  const tMPI_Datatype value = TMPI_SIGNED_CHAR;
#else
  const MPI_Datatype value = MPI_SIGNED_CHAR;
#endif
  memcpy(out, &value, sizeof(value));
}
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 2) || (MPI_VERSION == 2 && MPI_SUBVERSION >= 2)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static void plumed_mpiw_value_MPI_C_BOOL(void *out) {
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  const tMPI_Datatype value = TMPI_C_BOOL;
#else
  const MPI_Datatype value = MPI_C_BOOL;
#endif
  memcpy(out, &value, sizeof(value));
}
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 2) || (MPI_VERSION == 2 && MPI_SUBVERSION >= 2)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static void plumed_mpiw_value_MPI_INT64_T(void *out) {
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  const tMPI_Datatype value = TMPI_INT64_T;
#else
  const MPI_Datatype value = MPI_INT64_T;
#endif
  memcpy(out, &value, sizeof(value));
}
#endif
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
static plumed_mpi_generic_pointer plumed_mpiw_native_runtime_identity = (plumed_mpi_generic_pointer)&tMPI_Initialized;
#else
static plumed_mpi_generic_pointer plumed_mpiw_native_runtime_identity = (plumed_mpi_generic_pointer)&MPI_Initialized;
#endif
#undef PLUMED_MPIW_HANDLE_CONSTANT
#undef PLUMED_MPIW_INTEGER_CONSTANT
#undef PLUMED_MPIW_POINTER_CONSTANT

#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static const plumed_mpi_constant_accessor_pointer plumed_mpiw_accessor_MPI_FLOAT = &plumed_mpiw_value_MPI_FLOAT;
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static const plumed_mpi_constant_accessor_pointer plumed_mpiw_accessor_MPI_DOUBLE = &plumed_mpiw_value_MPI_DOUBLE;
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static const plumed_mpi_constant_accessor_pointer plumed_mpiw_accessor_MPI_INT = &plumed_mpiw_value_MPI_INT;
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static const plumed_mpi_constant_accessor_pointer plumed_mpiw_accessor_MPI_CHAR = &plumed_mpiw_value_MPI_CHAR;
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static const plumed_mpi_constant_accessor_pointer plumed_mpiw_accessor_MPI_UNSIGNED = &plumed_mpiw_value_MPI_UNSIGNED;
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static const plumed_mpi_constant_accessor_pointer plumed_mpiw_accessor_MPI_UNSIGNED_LONG = &plumed_mpiw_value_MPI_UNSIGNED_LONG;
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 2) || (MPI_VERSION == 2 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000 && defined(SIZEOF_LONG_LONG_INT))
static const plumed_mpi_constant_accessor_pointer plumed_mpiw_accessor_MPI_UNSIGNED_LONG_LONG = &plumed_mpiw_value_MPI_UNSIGNED_LONG_LONG;
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static const plumed_mpi_constant_accessor_pointer plumed_mpiw_accessor_MPI_LONG_DOUBLE = &plumed_mpiw_value_MPI_LONG_DOUBLE;
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static const plumed_mpi_constant_accessor_pointer plumed_mpiw_accessor_MPI_COMM_WORLD = &plumed_mpiw_value_MPI_COMM_WORLD;
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static const plumed_mpi_constant_accessor_pointer plumed_mpiw_accessor_MPI_COMM_SELF = &plumed_mpiw_value_MPI_COMM_SELF;
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static const plumed_mpi_constant_accessor_pointer plumed_mpiw_accessor_MPI_COMM_NULL = &plumed_mpiw_value_MPI_COMM_NULL;
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 2) || (MPI_VERSION == 2 && MPI_SUBVERSION >= 0)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static const plumed_mpi_constant_accessor_pointer plumed_mpiw_accessor_MPI_IN_PLACE = &plumed_mpiw_value_MPI_IN_PLACE;
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static const plumed_mpi_constant_accessor_pointer plumed_mpiw_accessor_MPI_SUM = &plumed_mpiw_value_MPI_SUM;
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static const plumed_mpi_constant_accessor_pointer plumed_mpiw_accessor_MPI_PROD = &plumed_mpiw_value_MPI_PROD;
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static const plumed_mpi_constant_accessor_pointer plumed_mpiw_accessor_MPI_MAX = &plumed_mpiw_value_MPI_MAX;
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static const plumed_mpi_constant_accessor_pointer plumed_mpiw_accessor_MPI_MIN = &plumed_mpiw_value_MPI_MIN;
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static const plumed_mpi_constant_accessor_pointer plumed_mpiw_accessor_MPI_STATUS_IGNORE = &plumed_mpiw_value_MPI_STATUS_IGNORE;
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static const plumed_mpi_constant_accessor_pointer plumed_mpiw_accessor_MPI_STATUSES_IGNORE = &plumed_mpiw_value_MPI_STATUSES_IGNORE;
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static const plumed_mpi_constant_accessor_pointer plumed_mpiw_accessor_MPI_GROUP_NULL = &plumed_mpiw_value_MPI_GROUP_NULL;
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static const plumed_mpi_constant_accessor_pointer plumed_mpiw_accessor_MPI_GROUP_EMPTY = &plumed_mpiw_value_MPI_GROUP_EMPTY;
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static const plumed_mpi_constant_accessor_pointer plumed_mpiw_accessor_MPI_REQUEST_NULL = &plumed_mpiw_value_MPI_REQUEST_NULL;
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
static const plumed_mpi_constant_accessor_pointer plumed_mpiw_accessor_MPI_DATATYPE_NULL = &plumed_mpiw_value_MPI_DATATYPE_NULL;
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
static const plumed_mpi_constant_accessor_pointer plumed_mpiw_accessor_MPI_OP_NULL = &plumed_mpiw_value_MPI_OP_NULL;
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
static const plumed_mpi_constant_accessor_pointer plumed_mpiw_accessor_MPI_ERRHANDLER_NULL = &plumed_mpiw_value_MPI_ERRHANDLER_NULL;
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static const plumed_mpi_constant_accessor_pointer plumed_mpiw_accessor_MPI_ERRORS_ARE_FATAL = &plumed_mpiw_value_MPI_ERRORS_ARE_FATAL;
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static const plumed_mpi_constant_accessor_pointer plumed_mpiw_accessor_MPI_ERRORS_RETURN = &plumed_mpiw_value_MPI_ERRORS_RETURN;
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static const plumed_mpi_constant_accessor_pointer plumed_mpiw_accessor_MPI_BYTE = &plumed_mpiw_value_MPI_BYTE;
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
static const plumed_mpi_constant_accessor_pointer plumed_mpiw_accessor_MPI_PACKED = &plumed_mpiw_value_MPI_PACKED;
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static const plumed_mpi_constant_accessor_pointer plumed_mpiw_accessor_MPI_SHORT = &plumed_mpiw_value_MPI_SHORT;
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static const plumed_mpi_constant_accessor_pointer plumed_mpiw_accessor_MPI_LONG = &plumed_mpiw_value_MPI_LONG;
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static const plumed_mpi_constant_accessor_pointer plumed_mpiw_accessor_MPI_UNSIGNED_CHAR = &plumed_mpiw_value_MPI_UNSIGNED_CHAR;
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static const plumed_mpi_constant_accessor_pointer plumed_mpiw_accessor_MPI_UNSIGNED_SHORT = &plumed_mpiw_value_MPI_UNSIGNED_SHORT;
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 2) || (MPI_VERSION == 2 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000 && defined(SIZEOF_LONG_LONG_INT))
static const plumed_mpi_constant_accessor_pointer plumed_mpiw_accessor_MPI_LONG_LONG_INT = &plumed_mpiw_value_MPI_LONG_LONG_INT;
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 2) || (MPI_VERSION == 2 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000 && defined(SIZEOF_LONG_LONG_INT))
static const plumed_mpi_constant_accessor_pointer plumed_mpiw_accessor_MPI_LONG_LONG = &plumed_mpiw_value_MPI_LONG_LONG;
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
static const plumed_mpi_constant_accessor_pointer plumed_mpiw_accessor_MPI_FLOAT_INT = &plumed_mpiw_value_MPI_FLOAT_INT;
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
static const plumed_mpi_constant_accessor_pointer plumed_mpiw_accessor_MPI_DOUBLE_INT = &plumed_mpiw_value_MPI_DOUBLE_INT;
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
static const plumed_mpi_constant_accessor_pointer plumed_mpiw_accessor_MPI_LONG_INT = &plumed_mpiw_value_MPI_LONG_INT;
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
static const plumed_mpi_constant_accessor_pointer plumed_mpiw_accessor_MPI_2INT = &plumed_mpiw_value_MPI_2INT;
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
static const plumed_mpi_constant_accessor_pointer plumed_mpiw_accessor_MPI_SHORT_INT = &plumed_mpiw_value_MPI_SHORT_INT;
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
static const plumed_mpi_constant_accessor_pointer plumed_mpiw_accessor_MPI_LONG_DOUBLE_INT = &plumed_mpiw_value_MPI_LONG_DOUBLE_INT;
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
static const plumed_mpi_constant_accessor_pointer plumed_mpiw_accessor_MPI_MAXLOC = &plumed_mpiw_value_MPI_MAXLOC;
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
static const plumed_mpi_constant_accessor_pointer plumed_mpiw_accessor_MPI_MINLOC = &plumed_mpiw_value_MPI_MINLOC;
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static const plumed_mpi_constant_accessor_pointer plumed_mpiw_accessor_MPI_LAND = &plumed_mpiw_value_MPI_LAND;
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static const plumed_mpi_constant_accessor_pointer plumed_mpiw_accessor_MPI_BAND = &plumed_mpiw_value_MPI_BAND;
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static const plumed_mpi_constant_accessor_pointer plumed_mpiw_accessor_MPI_LOR = &plumed_mpiw_value_MPI_LOR;
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static const plumed_mpi_constant_accessor_pointer plumed_mpiw_accessor_MPI_BOR = &plumed_mpiw_value_MPI_BOR;
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static const plumed_mpi_constant_accessor_pointer plumed_mpiw_accessor_MPI_LXOR = &plumed_mpiw_value_MPI_LXOR;
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static const plumed_mpi_constant_accessor_pointer plumed_mpiw_accessor_MPI_BXOR = &plumed_mpiw_value_MPI_BXOR;
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static const plumed_mpi_constant_accessor_pointer plumed_mpiw_accessor_MPI_UNDEFINED = &plumed_mpiw_value_MPI_UNDEFINED;
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static const plumed_mpi_constant_accessor_pointer plumed_mpiw_accessor_MPI_ANY_SOURCE = &plumed_mpiw_value_MPI_ANY_SOURCE;
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static const plumed_mpi_constant_accessor_pointer plumed_mpiw_accessor_MPI_ANY_TAG = &plumed_mpiw_value_MPI_ANY_TAG;
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
static const plumed_mpi_constant_accessor_pointer plumed_mpiw_accessor_MPI_PROC_NULL = &plumed_mpiw_value_MPI_PROC_NULL;
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static const plumed_mpi_constant_accessor_pointer plumed_mpiw_accessor_MPI_IDENT = &plumed_mpiw_value_MPI_IDENT;
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static const plumed_mpi_constant_accessor_pointer plumed_mpiw_accessor_MPI_CONGRUENT = &plumed_mpiw_value_MPI_CONGRUENT;
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static const plumed_mpi_constant_accessor_pointer plumed_mpiw_accessor_MPI_SIMILAR = &plumed_mpiw_value_MPI_SIMILAR;
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static const plumed_mpi_constant_accessor_pointer plumed_mpiw_accessor_MPI_UNEQUAL = &plumed_mpiw_value_MPI_UNEQUAL;
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static const plumed_mpi_constant_accessor_pointer plumed_mpiw_accessor_MPI_CART = &plumed_mpiw_value_MPI_CART;
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static const plumed_mpi_constant_accessor_pointer plumed_mpiw_accessor_MPI_GRAPH = &plumed_mpiw_value_MPI_GRAPH;
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static const plumed_mpi_constant_accessor_pointer plumed_mpiw_accessor_MPI_MAX_PROCESSOR_NAME = &plumed_mpiw_value_MPI_MAX_PROCESSOR_NAME;
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static const plumed_mpi_constant_accessor_pointer plumed_mpiw_accessor_MPI_MAX_ERROR_STRING = &plumed_mpiw_value_MPI_MAX_ERROR_STRING;
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
static const plumed_mpi_constant_accessor_pointer plumed_mpiw_accessor_MPI_BSEND_OVERHEAD = &plumed_mpiw_value_MPI_BSEND_OVERHEAD;
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static const plumed_mpi_constant_accessor_pointer plumed_mpiw_accessor_MPI_SUCCESS = &plumed_mpiw_value_MPI_SUCCESS;
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
static const plumed_mpi_constant_accessor_pointer plumed_mpiw_accessor_MPI_ERR_BUFFER = &plumed_mpiw_value_MPI_ERR_BUFFER;
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
static const plumed_mpi_constant_accessor_pointer plumed_mpiw_accessor_MPI_ERR_COUNT = &plumed_mpiw_value_MPI_ERR_COUNT;
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static const plumed_mpi_constant_accessor_pointer plumed_mpiw_accessor_MPI_ERR_TYPE = &plumed_mpiw_value_MPI_ERR_TYPE;
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
static const plumed_mpi_constant_accessor_pointer plumed_mpiw_accessor_MPI_ERR_TAG = &plumed_mpiw_value_MPI_ERR_TAG;
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static const plumed_mpi_constant_accessor_pointer plumed_mpiw_accessor_MPI_ERR_COMM = &plumed_mpiw_value_MPI_ERR_COMM;
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
static const plumed_mpi_constant_accessor_pointer plumed_mpiw_accessor_MPI_ERR_RANK = &plumed_mpiw_value_MPI_ERR_RANK;
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
static const plumed_mpi_constant_accessor_pointer plumed_mpiw_accessor_MPI_ERR_REQUEST = &plumed_mpiw_value_MPI_ERR_REQUEST;
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
static const plumed_mpi_constant_accessor_pointer plumed_mpiw_accessor_MPI_ERR_ROOT = &plumed_mpiw_value_MPI_ERR_ROOT;
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static const plumed_mpi_constant_accessor_pointer plumed_mpiw_accessor_MPI_ERR_GROUP = &plumed_mpiw_value_MPI_ERR_GROUP;
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
static const plumed_mpi_constant_accessor_pointer plumed_mpiw_accessor_MPI_ERR_OP = &plumed_mpiw_value_MPI_ERR_OP;
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
static const plumed_mpi_constant_accessor_pointer plumed_mpiw_accessor_MPI_ERR_TOPOLOGY = &plumed_mpiw_value_MPI_ERR_TOPOLOGY;
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static const plumed_mpi_constant_accessor_pointer plumed_mpiw_accessor_MPI_ERR_DIMS = &plumed_mpiw_value_MPI_ERR_DIMS;
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
static const plumed_mpi_constant_accessor_pointer plumed_mpiw_accessor_MPI_ERR_ARG = &plumed_mpiw_value_MPI_ERR_ARG;
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static const plumed_mpi_constant_accessor_pointer plumed_mpiw_accessor_MPI_ERR_UNKNOWN = &plumed_mpiw_value_MPI_ERR_UNKNOWN;
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
static const plumed_mpi_constant_accessor_pointer plumed_mpiw_accessor_MPI_ERR_TRUNCATE = &plumed_mpiw_value_MPI_ERR_TRUNCATE;
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
static const plumed_mpi_constant_accessor_pointer plumed_mpiw_accessor_MPI_ERR_OTHER = &plumed_mpiw_value_MPI_ERR_OTHER;
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
static const plumed_mpi_constant_accessor_pointer plumed_mpiw_accessor_MPI_ERR_INTERN = &plumed_mpiw_value_MPI_ERR_INTERN;
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
static const plumed_mpi_constant_accessor_pointer plumed_mpiw_accessor_MPI_ERR_PENDING = &plumed_mpiw_value_MPI_ERR_PENDING;
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
static const plumed_mpi_constant_accessor_pointer plumed_mpiw_accessor_MPI_BOTTOM = &plumed_mpiw_value_MPI_BOTTOM;
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static const plumed_mpi_constant_accessor_pointer plumed_mpiw_accessor_MPI_ERR_IN_STATUS = &plumed_mpiw_value_MPI_ERR_IN_STATUS;
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 2) || (MPI_VERSION == 2 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static const plumed_mpi_constant_accessor_pointer plumed_mpiw_accessor_MPI_SIGNED_CHAR = &plumed_mpiw_value_MPI_SIGNED_CHAR;
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 2) || (MPI_VERSION == 2 && MPI_SUBVERSION >= 2)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static const plumed_mpi_constant_accessor_pointer plumed_mpiw_accessor_MPI_C_BOOL = &plumed_mpiw_value_MPI_C_BOOL;
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 2) || (MPI_VERSION == 2 && MPI_SUBVERSION >= 2)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
static const plumed_mpi_constant_accessor_pointer plumed_mpiw_accessor_MPI_INT64_T = &plumed_mpiw_value_MPI_INT64_T;
#endif
#define PLUMED_MPIW_VALUE(name, type) \
  { (uint32_t)sizeof(plumed_mpi_metadata_entry), PLUMED_MPIW_VALUE_ACCESSOR, \
    0u, "value:" #name, sizeof(plumed_mpi_constant_accessor_pointer), sizeof(type), \
    (const void *)&plumed_mpiw_accessor_##name }
static const plumed_mpi_metadata_entry plumed_mpiw_metadata[] = {
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  PLUMED_MPIW_VALUE(MPI_FLOAT, tMPI_Datatype),
#else
  PLUMED_MPIW_VALUE(MPI_FLOAT, MPI_Datatype),
#endif
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  PLUMED_MPIW_VALUE(MPI_DOUBLE, tMPI_Datatype),
#else
  PLUMED_MPIW_VALUE(MPI_DOUBLE, MPI_Datatype),
#endif
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  PLUMED_MPIW_VALUE(MPI_INT, tMPI_Datatype),
#else
  PLUMED_MPIW_VALUE(MPI_INT, MPI_Datatype),
#endif
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  PLUMED_MPIW_VALUE(MPI_CHAR, tMPI_Datatype),
#else
  PLUMED_MPIW_VALUE(MPI_CHAR, MPI_Datatype),
#endif
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  PLUMED_MPIW_VALUE(MPI_UNSIGNED, tMPI_Datatype),
#else
  PLUMED_MPIW_VALUE(MPI_UNSIGNED, MPI_Datatype),
#endif
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  PLUMED_MPIW_VALUE(MPI_UNSIGNED_LONG, tMPI_Datatype),
#else
  PLUMED_MPIW_VALUE(MPI_UNSIGNED_LONG, MPI_Datatype),
#endif
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 2) || (MPI_VERSION == 2 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000 && defined(SIZEOF_LONG_LONG_INT))
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  PLUMED_MPIW_VALUE(MPI_UNSIGNED_LONG_LONG, tMPI_Datatype),
#else
  PLUMED_MPIW_VALUE(MPI_UNSIGNED_LONG_LONG, MPI_Datatype),
#endif
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  PLUMED_MPIW_VALUE(MPI_LONG_DOUBLE, tMPI_Datatype),
#else
  PLUMED_MPIW_VALUE(MPI_LONG_DOUBLE, MPI_Datatype),
#endif
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  PLUMED_MPIW_VALUE(MPI_COMM_WORLD, tMPI_Comm),
#else
  PLUMED_MPIW_VALUE(MPI_COMM_WORLD, MPI_Comm),
#endif
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  PLUMED_MPIW_VALUE(MPI_COMM_SELF, tMPI_Comm),
#else
  PLUMED_MPIW_VALUE(MPI_COMM_SELF, MPI_Comm),
#endif
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  PLUMED_MPIW_VALUE(MPI_COMM_NULL, tMPI_Comm),
#else
  PLUMED_MPIW_VALUE(MPI_COMM_NULL, MPI_Comm),
#endif
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 2) || (MPI_VERSION == 2 && MPI_SUBVERSION >= 0)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  PLUMED_MPIW_VALUE(MPI_IN_PLACE, void *),
#else
  PLUMED_MPIW_VALUE(MPI_IN_PLACE, void *),
#endif
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  PLUMED_MPIW_VALUE(MPI_SUM, tMPI_Op),
#else
  PLUMED_MPIW_VALUE(MPI_SUM, MPI_Op),
#endif
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  PLUMED_MPIW_VALUE(MPI_PROD, tMPI_Op),
#else
  PLUMED_MPIW_VALUE(MPI_PROD, MPI_Op),
#endif
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  PLUMED_MPIW_VALUE(MPI_MAX, tMPI_Op),
#else
  PLUMED_MPIW_VALUE(MPI_MAX, MPI_Op),
#endif
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  PLUMED_MPIW_VALUE(MPI_MIN, tMPI_Op),
#else
  PLUMED_MPIW_VALUE(MPI_MIN, MPI_Op),
#endif
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  PLUMED_MPIW_VALUE(MPI_STATUS_IGNORE, tMPI_Status *),
#else
  PLUMED_MPIW_VALUE(MPI_STATUS_IGNORE, MPI_Status *),
#endif
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  PLUMED_MPIW_VALUE(MPI_STATUSES_IGNORE, tMPI_Status *),
#else
  PLUMED_MPIW_VALUE(MPI_STATUSES_IGNORE, MPI_Status *),
#endif
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  PLUMED_MPIW_VALUE(MPI_GROUP_NULL, tMPI_Group),
#else
  PLUMED_MPIW_VALUE(MPI_GROUP_NULL, MPI_Group),
#endif
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  PLUMED_MPIW_VALUE(MPI_GROUP_EMPTY, tMPI_Group),
#else
  PLUMED_MPIW_VALUE(MPI_GROUP_EMPTY, MPI_Group),
#endif
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  PLUMED_MPIW_VALUE(MPI_REQUEST_NULL, tMPI_Request),
#else
  PLUMED_MPIW_VALUE(MPI_REQUEST_NULL, MPI_Request),
#endif
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
  PLUMED_MPIW_VALUE(MPI_DATATYPE_NULL, MPI_Datatype),
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
  PLUMED_MPIW_VALUE(MPI_OP_NULL, MPI_Op),
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
  PLUMED_MPIW_VALUE(MPI_ERRHANDLER_NULL, MPI_Errhandler),
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  PLUMED_MPIW_VALUE(MPI_ERRORS_ARE_FATAL, tMPI_Errhandler),
#else
  PLUMED_MPIW_VALUE(MPI_ERRORS_ARE_FATAL, MPI_Errhandler),
#endif
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  PLUMED_MPIW_VALUE(MPI_ERRORS_RETURN, tMPI_Errhandler),
#else
  PLUMED_MPIW_VALUE(MPI_ERRORS_RETURN, MPI_Errhandler),
#endif
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  PLUMED_MPIW_VALUE(MPI_BYTE, tMPI_Datatype),
#else
  PLUMED_MPIW_VALUE(MPI_BYTE, MPI_Datatype),
#endif
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
  PLUMED_MPIW_VALUE(MPI_PACKED, MPI_Datatype),
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  PLUMED_MPIW_VALUE(MPI_SHORT, tMPI_Datatype),
#else
  PLUMED_MPIW_VALUE(MPI_SHORT, MPI_Datatype),
#endif
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  PLUMED_MPIW_VALUE(MPI_LONG, tMPI_Datatype),
#else
  PLUMED_MPIW_VALUE(MPI_LONG, MPI_Datatype),
#endif
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  PLUMED_MPIW_VALUE(MPI_UNSIGNED_CHAR, tMPI_Datatype),
#else
  PLUMED_MPIW_VALUE(MPI_UNSIGNED_CHAR, MPI_Datatype),
#endif
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  PLUMED_MPIW_VALUE(MPI_UNSIGNED_SHORT, tMPI_Datatype),
#else
  PLUMED_MPIW_VALUE(MPI_UNSIGNED_SHORT, MPI_Datatype),
#endif
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 2) || (MPI_VERSION == 2 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000 && defined(SIZEOF_LONG_LONG_INT))
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  PLUMED_MPIW_VALUE(MPI_LONG_LONG_INT, tMPI_Datatype),
#else
  PLUMED_MPIW_VALUE(MPI_LONG_LONG_INT, MPI_Datatype),
#endif
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 2) || (MPI_VERSION == 2 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000 && defined(SIZEOF_LONG_LONG_INT))
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  PLUMED_MPIW_VALUE(MPI_LONG_LONG, tMPI_Datatype),
#else
  PLUMED_MPIW_VALUE(MPI_LONG_LONG, MPI_Datatype),
#endif
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
  PLUMED_MPIW_VALUE(MPI_FLOAT_INT, MPI_Datatype),
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
  PLUMED_MPIW_VALUE(MPI_DOUBLE_INT, MPI_Datatype),
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
  PLUMED_MPIW_VALUE(MPI_LONG_INT, MPI_Datatype),
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
  PLUMED_MPIW_VALUE(MPI_2INT, MPI_Datatype),
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
  PLUMED_MPIW_VALUE(MPI_SHORT_INT, MPI_Datatype),
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
  PLUMED_MPIW_VALUE(MPI_LONG_DOUBLE_INT, MPI_Datatype),
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
  PLUMED_MPIW_VALUE(MPI_MAXLOC, MPI_Op),
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
  PLUMED_MPIW_VALUE(MPI_MINLOC, MPI_Op),
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  PLUMED_MPIW_VALUE(MPI_LAND, tMPI_Op),
#else
  PLUMED_MPIW_VALUE(MPI_LAND, MPI_Op),
#endif
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  PLUMED_MPIW_VALUE(MPI_BAND, tMPI_Op),
#else
  PLUMED_MPIW_VALUE(MPI_BAND, MPI_Op),
#endif
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  PLUMED_MPIW_VALUE(MPI_LOR, tMPI_Op),
#else
  PLUMED_MPIW_VALUE(MPI_LOR, MPI_Op),
#endif
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  PLUMED_MPIW_VALUE(MPI_BOR, tMPI_Op),
#else
  PLUMED_MPIW_VALUE(MPI_BOR, MPI_Op),
#endif
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  PLUMED_MPIW_VALUE(MPI_LXOR, tMPI_Op),
#else
  PLUMED_MPIW_VALUE(MPI_LXOR, MPI_Op),
#endif
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  PLUMED_MPIW_VALUE(MPI_BXOR, tMPI_Op),
#else
  PLUMED_MPIW_VALUE(MPI_BXOR, MPI_Op),
#endif
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  PLUMED_MPIW_VALUE(MPI_UNDEFINED, int32_t),
#else
  PLUMED_MPIW_VALUE(MPI_UNDEFINED, int32_t),
#endif
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  PLUMED_MPIW_VALUE(MPI_ANY_SOURCE, int32_t),
#else
  PLUMED_MPIW_VALUE(MPI_ANY_SOURCE, int32_t),
#endif
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  PLUMED_MPIW_VALUE(MPI_ANY_TAG, int32_t),
#else
  PLUMED_MPIW_VALUE(MPI_ANY_TAG, int32_t),
#endif
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
  PLUMED_MPIW_VALUE(MPI_PROC_NULL, int32_t),
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  PLUMED_MPIW_VALUE(MPI_IDENT, int32_t),
#else
  PLUMED_MPIW_VALUE(MPI_IDENT, int32_t),
#endif
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  PLUMED_MPIW_VALUE(MPI_CONGRUENT, int32_t),
#else
  PLUMED_MPIW_VALUE(MPI_CONGRUENT, int32_t),
#endif
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  PLUMED_MPIW_VALUE(MPI_SIMILAR, int32_t),
#else
  PLUMED_MPIW_VALUE(MPI_SIMILAR, int32_t),
#endif
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  PLUMED_MPIW_VALUE(MPI_UNEQUAL, int32_t),
#else
  PLUMED_MPIW_VALUE(MPI_UNEQUAL, int32_t),
#endif
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  PLUMED_MPIW_VALUE(MPI_CART, int32_t),
#else
  PLUMED_MPIW_VALUE(MPI_CART, int32_t),
#endif
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  PLUMED_MPIW_VALUE(MPI_GRAPH, int32_t),
#else
  PLUMED_MPIW_VALUE(MPI_GRAPH, int32_t),
#endif
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  PLUMED_MPIW_VALUE(MPI_MAX_PROCESSOR_NAME, int32_t),
#else
  PLUMED_MPIW_VALUE(MPI_MAX_PROCESSOR_NAME, int32_t),
#endif
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  PLUMED_MPIW_VALUE(MPI_MAX_ERROR_STRING, int32_t),
#else
  PLUMED_MPIW_VALUE(MPI_MAX_ERROR_STRING, int32_t),
#endif
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
  PLUMED_MPIW_VALUE(MPI_BSEND_OVERHEAD, int32_t),
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  PLUMED_MPIW_VALUE(MPI_SUCCESS, int32_t),
#else
  PLUMED_MPIW_VALUE(MPI_SUCCESS, int32_t),
#endif
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
  PLUMED_MPIW_VALUE(MPI_ERR_BUFFER, int32_t),
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
  PLUMED_MPIW_VALUE(MPI_ERR_COUNT, int32_t),
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  PLUMED_MPIW_VALUE(MPI_ERR_TYPE, int32_t),
#else
  PLUMED_MPIW_VALUE(MPI_ERR_TYPE, int32_t),
#endif
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
  PLUMED_MPIW_VALUE(MPI_ERR_TAG, int32_t),
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  PLUMED_MPIW_VALUE(MPI_ERR_COMM, int32_t),
#else
  PLUMED_MPIW_VALUE(MPI_ERR_COMM, int32_t),
#endif
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
  PLUMED_MPIW_VALUE(MPI_ERR_RANK, int32_t),
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
  PLUMED_MPIW_VALUE(MPI_ERR_REQUEST, int32_t),
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
  PLUMED_MPIW_VALUE(MPI_ERR_ROOT, int32_t),
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  PLUMED_MPIW_VALUE(MPI_ERR_GROUP, int32_t),
#else
  PLUMED_MPIW_VALUE(MPI_ERR_GROUP, int32_t),
#endif
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
  PLUMED_MPIW_VALUE(MPI_ERR_OP, int32_t),
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
  PLUMED_MPIW_VALUE(MPI_ERR_TOPOLOGY, int32_t),
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  PLUMED_MPIW_VALUE(MPI_ERR_DIMS, int32_t),
#else
  PLUMED_MPIW_VALUE(MPI_ERR_DIMS, int32_t),
#endif
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
  PLUMED_MPIW_VALUE(MPI_ERR_ARG, int32_t),
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  PLUMED_MPIW_VALUE(MPI_ERR_UNKNOWN, int32_t),
#else
  PLUMED_MPIW_VALUE(MPI_ERR_UNKNOWN, int32_t),
#endif
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
  PLUMED_MPIW_VALUE(MPI_ERR_TRUNCATE, int32_t),
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
  PLUMED_MPIW_VALUE(MPI_ERR_OTHER, int32_t),
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
  PLUMED_MPIW_VALUE(MPI_ERR_INTERN, int32_t),
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
  PLUMED_MPIW_VALUE(MPI_ERR_PENDING, int32_t),
#endif
#if (!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))
  PLUMED_MPIW_VALUE(MPI_BOTTOM, void *),
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 1) || (MPI_VERSION == 1 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  PLUMED_MPIW_VALUE(MPI_ERR_IN_STATUS, int32_t),
#else
  PLUMED_MPIW_VALUE(MPI_ERR_IN_STATUS, int32_t),
#endif
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 2) || (MPI_VERSION == 2 && MPI_SUBVERSION >= 1)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  PLUMED_MPIW_VALUE(MPI_SIGNED_CHAR, tMPI_Datatype),
#else
  PLUMED_MPIW_VALUE(MPI_SIGNED_CHAR, MPI_Datatype),
#endif
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 2) || (MPI_VERSION == 2 && MPI_SUBVERSION >= 2)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  PLUMED_MPIW_VALUE(MPI_C_BOOL, tMPI_Datatype),
#else
  PLUMED_MPIW_VALUE(MPI_C_BOOL, MPI_Datatype),
#endif
#endif
#if ((!defined(GMX_THREAD_MPI) || !(GMX_THREAD_MPI)) && (defined(MPI_VERSION) && defined(MPI_SUBVERSION) && ((MPI_VERSION > 2) || (MPI_VERSION == 2 && MPI_SUBVERSION >= 2)))) || (defined(GMX_THREAD_MPI) && (GMX_THREAD_MPI) && __PLUMED_WRAPPER_MPI_GROMACS_VERSION >= 20260000)
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  PLUMED_MPIW_VALUE(MPI_INT64_T, tMPI_Datatype),
#else
  PLUMED_MPIW_VALUE(MPI_INT64_T, MPI_Datatype),
#endif
#endif
  { (uint32_t)sizeof(plumed_mpi_metadata_entry), PLUMED_MPIW_VALUE_OPAQUE, 0u, "identity:runtime", sizeof(plumed_mpi_generic_pointer), 0u, &plumed_mpiw_native_runtime_identity },
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  { (uint32_t)sizeof(plumed_mpi_metadata_entry), PLUMED_MPIW_VALUE_UTF8, 0u, "capability:intracommunicators-only", sizeof("true"), 0u, "true" },
#endif
};

typedef union {
  long double long_double_value;
  long long long_long_value;
  void *pointer_value;
} plumed_mpiw_scratch_alignment;
typedef struct {
  char c;
  plumed_mpiw_scratch_alignment value;
} plumed_mpiw_scratch_alignment_offset;
#define PLUMED_MPIW_CHECK_NATIVE_ALIGNMENT(name, type) \
  typedef struct { char c; type value; } \
  PLUMED_MPIW_JOIN(plumed_mpiw_native_align_, name); \
  PLUMED_MPIW_STATIC_ASSERT(offsetof(PLUMED_MPIW_JOIN(plumed_mpiw_native_align_, name), value) <= \
                            offsetof(plumed_mpiw_scratch_alignment_offset, value), \
                            "native MPI type over-aligns provider scratch")
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
PLUMED_MPIW_CHECK_NATIVE_ALIGNMENT(comm, tMPI_Comm);
PLUMED_MPIW_CHECK_NATIVE_ALIGNMENT(group, tMPI_Group);
PLUMED_MPIW_CHECK_NATIVE_ALIGNMENT(datatype, tMPI_Datatype);
PLUMED_MPIW_CHECK_NATIVE_ALIGNMENT(request, tMPI_Request);
PLUMED_MPIW_CHECK_NATIVE_ALIGNMENT(op, tMPI_Op);
PLUMED_MPIW_CHECK_NATIVE_ALIGNMENT(errhandler, tMPI_Errhandler);
PLUMED_MPIW_CHECK_NATIVE_ALIGNMENT(status, tMPI_Status);
#else
PLUMED_MPIW_CHECK_NATIVE_ALIGNMENT(comm, MPI_Comm);
PLUMED_MPIW_CHECK_NATIVE_ALIGNMENT(group, MPI_Group);
PLUMED_MPIW_CHECK_NATIVE_ALIGNMENT(datatype, MPI_Datatype);
PLUMED_MPIW_CHECK_NATIVE_ALIGNMENT(request, MPI_Request);
PLUMED_MPIW_CHECK_NATIVE_ALIGNMENT(op, MPI_Op);
PLUMED_MPIW_CHECK_NATIVE_ALIGNMENT(errhandler, MPI_Errhandler);
PLUMED_MPIW_CHECK_NATIVE_ALIGNMENT(status, MPI_Status);
#endif
PLUMED_MPIW_STATIC_ASSERT(sizeof(int) == sizeof(int32_t) && (int)-1 < 0,
                          "native MPI int must be signed 32-bit");
static const plumed_mpi_provider plumed_mpiw_descriptor = {
  (uint32_t)sizeof(plumed_mpi_provider),
  PLUMED_MPIW_PROVIDER_ABI_MAJOR, 0u,
  (uint32_t)(
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
    1u
#else
    0u
#endif
  ),
  "PLUMED native MPI adapter",
#if defined(GMX_THREAD_MPI) && GMX_THREAD_MPI
  (uint32_t)sizeof(tMPI_Comm), (uint32_t)sizeof(tMPI_Group),
  (uint32_t)sizeof(tMPI_Datatype), (uint32_t)sizeof(tMPI_Request),
  (uint32_t)sizeof(tMPI_Op), (uint32_t)sizeof(tMPI_Errhandler),
  (uint32_t)sizeof(tMPI_Status),
  (uint32_t)offsetof(tMPI_Status, TMPI_SOURCE),
  (uint32_t)offsetof(tMPI_Status, TMPI_TAG),
  (uint32_t)offsetof(tMPI_Status, TMPI_ERROR),
  0u, 0u,
#else
  (uint32_t)sizeof(MPI_Comm), (uint32_t)sizeof(MPI_Group),
  (uint32_t)sizeof(MPI_Datatype), (uint32_t)sizeof(MPI_Request),
  (uint32_t)sizeof(MPI_Op), (uint32_t)sizeof(MPI_Errhandler),
  (uint32_t)sizeof(MPI_Status),
  (uint32_t)offsetof(MPI_Status, MPI_SOURCE),
  (uint32_t)offsetof(MPI_Status, MPI_TAG),
  (uint32_t)offsetof(MPI_Status, MPI_ERROR),
  (uint32_t)sizeof(MPI_Fint), 1u,
#endif
  (uint64_t)(sizeof(plumed_mpiw_functions) / sizeof(plumed_mpiw_functions[0])),
  plumed_mpiw_functions,
  (uint64_t)(sizeof(plumed_mpiw_metadata) / sizeof(plumed_mpiw_metadata[0])),
  plumed_mpiw_metadata
};
#undef PLUMED_MPIW_CHECK_NATIVE_ALIGNMENT
#undef PLUMED_MPIW_VALUE
#undef PLUMED_MPIW_STATIC_ASSERT
#undef PLUMED_MPIW_JOIN
#undef PLUMED_MPIW_JOIN_INNER

static const plumed_mpi_provider *plumed_mpiw_get_descriptor(void) {
  return &plumed_mpiw_descriptor;
}

#ifdef __cplusplus
}
#if __PLUMED_WRAPPER_CXX_ANONYMOUS_NAMESPACE
} // anonymous namespace
#endif
} // namespace mpiwrap
} // namespace PLMD
#endif
#ifdef __cplusplus
namespace PLMD {
namespace mpiwrap {
extern "C" {
#if __PLUMED_WRAPPER_MPI_HOST_ADAPTER
__PLUMED_WRAPPER_ANONYMOUS_BEGIN
__PLUMED_WRAPPER_STATIC_INLINE const plumed_mpi_provider *plumed_mpi_implementation(void) {
  return plumed_mpiw_get_descriptor();
}
__PLUMED_WRAPPER_ANONYMOUS_END
#endif
#if __PLUMED_WRAPPER_MPI_PROVIDER_ADAPTER
const plumed_mpi_provider *plumed_mpiw_provider_factory(void) {
  return plumed_mpiw_get_descriptor();
}
#endif
}
}
}
#if __PLUMED_WRAPPER_MPI_HOST_ADAPTER
using PLMD::mpiwrap::plumed_mpi_implementation;
#endif
#else
#if __PLUMED_WRAPPER_MPI_HOST_ADAPTER
__PLUMED_WRAPPER_STATIC_INLINE const plumed_mpi_provider *plumed_mpi_implementation(void) {
return plumed_mpiw_get_descriptor();
}
#endif
#if __PLUMED_WRAPPER_MPI_PROVIDER_ADAPTER
const plumed_mpi_provider *plumed_mpiw_provider_factory(void) {
  return plumed_mpiw_get_descriptor();
}
#endif
#endif
#endif
/* MPIW_HOST_ADAPTER_IMPLEMENTATION_END */

/* reset variable to allow it to be redefined upon re-inclusion */

#undef __PLUMED_WRAPPER_IMPLEMENTATION_

/* this macro is set in declarations */
#ifdef __PLUMED_WRAPPER_REDEFINE_CMD
#if defined(plumed_cmd)
#undef plumed_cmd
#endif
#define plumed_cmd __PLUMED_WRAPPER_REDEFINE_CMD
#endif

/* this macro is set in declarations */
#ifdef __PLUMED_WRAPPER_REDEFINE_GCMD
#if defined(plumed_gcmd)
#undef plumed_gcmd
#endif
#define plumed_gcmd __PLUMED_WRAPPER_REDEFINE_GCMD
#endif

/* this macro is set in declarations */
#ifdef __PLUMED_WRAPPER_REDEFINE_ERROR_RETHROW
#if defined(plumed_error_rethrow)
#undef plumed_error_rethrow
#endif
#define plumed_error_rethrow __PLUMED_WRAPPER_REDEFINE_ERROR_RETHROW
#endif
