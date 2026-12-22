\page InstallationLayout Installation Layout

I write here some notes related to how plumed is installed.

As a first notice, plumed package is mostly designed to make these tools available:
- a `plumed` executable, that can be used to launch command line tools.
- a `libplumed.so` library, that can be linked to an externally supplied MD code.

These are the main entry points to plumed, but they require several other resources to be
properly located so as to work. Moreover, plumed is designed to be usable both
when "just compiled" (so as to allow for fast development) and when properly installed.
This results in the non trivial problem of knowing where the required resources are located.

Additionally, we provide shell-only alternatives to command line tools. E.g.,
to use `plumed patch` in a cross compiled environment, one can call `plumed-patch` which
does the same but bypass the `plumed` executable and directly executes as a bash script.

As a result, plumed routines and scripts can be entered in three ways:
- calling `plumed` from the command line.
- calling `plumed-patch` from the command line.
- entering the shared library from another code (typically an MD code).

This is achieved in the following way:
- The `plumed-*` scripts set environment variables for their resource paths.
- The kernel uses the `config` namespace to locate resources for both the
  `plumed` executable and callers of the shared wrapper.

\warning
Relocating the wrapper and its sibling kernel preserves kernel lookup in the
default layout described below. An entire relocated installation can also
need resource path overrides, since its compiled defaults refer to the
original locations.

As an example, the `PLUMED_ROOT` variable is defined to tell to the plumed scripts where to find
most of the plumed-related files. Similarly, from C++ you can use \ref config::getPlumedRoot() to retrieve
the same path.

When a plumed command line tool implemented as script is invoked by the plumed executable,
thus transferring the control from C++ to
an external script, the environment should be consistently set. This is done in method \ref config::getEnvCommand()
which builds a string in the form `env PLUMED_ROOT=/path env PLUMED_INCLUDEDIR=/path ` etc.
In this ways, the scripts are run in an environment with the correct settings.

The following paths need to be set for plumed to work properly. Here they are listed
together with the name of the corresponding environment variables (that can be used in plumed
scripts) and the method that can be used to retrieve them from C++ code.
- Root of plumed: `$PLUMED_ROOT` \ref config::getPlumedRoot()
- Path to include files: `$PLUMED_INCLUDEDIR` \ref config::getPlumedIncludedir()
- Path to html files: `$PLUMED_HTMLDIR` \ref config::getPlumedHtmldir()
- Name of plumed program: `$PLUMED_PROGRAM_NAME` \ref config::getPlumedProgramName()

When using plumed from its build directory (without installing it) these paths will be set to the
value reported below:
- `PLUMED_ROOT=/build/directory`
- `PLUMED_INCLUDEDIR=$PLUMED_ROOT/src/include` (this works thanks to a symlink of `/build/directory/src` to `/build/directory/src/include/plumed`)
- `PLUMED_HTMLDIR=$PLUMED_ROOT`
- `PLUMED_PROGRAM_NAME=plumed`

These paths are hardcoded in `plumed` executable and in `plumed-*` scripts when they are compiled.
Notice that it is possible to set the `PLUMED_ROOT` variable before calling plumed overriding the hard code values.
E.g., you can compile plumed in directory `/build/directory1`, move it to `/build/directory2`, and launch it
with `PLUMED_ROOT=/build/directory2 /build/directory2/src/lib/plumed`. Notice however that although plumed will find all the
required resources in this way, it might not be possible to perform some task such as patching MD code. Also notice that
since the structure of the build directory is fixed the `PLUMED_ROOT` variable is sufficient to reconstruct the other paths.

When using plumed after it has been installed, these paths will be set to the value reported below:
- `PLUMED_ROOT=/usr/local/lib/plumed`
- `PLUMED_INCLUDEDIR=/usr/local/include`
- `PLUMED_HTMLDIR=/usr/local/share/doc/plumed`
- `PLUMED_PROGRAM_NAME=plumed`

These paths are hardcoded in `plumed` executable and in `plumed-*` scripts when they are installed.
Notice that these value can be customized at configure step using standard arguments to ./configure.
When using an installed copy of plumed one can override the hard code values by setting the variables
`PLUMED_ROOT`, `PLUMED_INCLUDEDIR` ,`PLUMED_HTMLDIR`, and `PLUMED_PROGRAM_NAME` before launching plumed.

Notice that to enforce a consistent behavior of scripts and plumed executable the same logic needed to
be implemented twice. One implementation is found in the `src/config/Config.inc.in` file, another implementation
is prependend to the installed scripts by the `src/lib/Makefile`.

Also consider that environment is inherited by subprocesses. That means that if you want to
launch another plumed version from a plumed script (crazy idea, perhaps nobody will ever do it)
you should unexport the relevant environment variables so that the second plumed executable
will find its paths correctly.

\section InstallationLayout-files Installed files

I here describe what's the content of the most important files installed by plumed.

On a native Linux build with shared libraries enabled, the installed executable
`/usr/local/bin/plumed` links the main program and the static wrapper object
directly to `libplumedKernel.so`. Commands implemented as Bash scripts, such as
`plumed patch`, run the corresponding script under `$PLUMED_ROOT/scripts/`.

- `libplumedKernel.so` contains the kernel and the configured modules placed in it.
- `libplumed.so` supplies the general wrapper ABI for applications including
  MD codes. With `dlopen` enabled, it opens its configured kernel when the
  wrapper loads and releases its reference when the wrapper unloads. Each
  client holds a kernel reference until it is finalized. Hosts that open
  `libplumed` with `dlopen` must finalize their clients before closing the
  wrapper handle. A failed kernel load produces an invalid client. Use
  `plumed_check_valid_nothrow()` to retrieve the load error.
  On Linux with `dladdr` enabled, the wrapper resolves the sibling kernel by
  its concrete filename so that two installations can load their own kernels.
  Plugins and extensions that link to the kernel by SONAME still use the
  loader's dependency search.
  With `--disable-rpath`, the loader can search for the kernel by name if the
  sibling is absent. Otherwise keep the wrapper and kernel together when
  relocating them. The Linux wrapper's runpath starts with `$ORIGIN` and
  retains the configured paths for its own dependencies.
  The kernel defaults to local visibility. Setting `PLUMED_LOAD_NAMESPACE=GLOBAL` before the
  wrapper loads makes the kernel symbols globally visible. When configured
  with `--disable-dlopen`, the wrapper links the kernel directly. Applications
  that use PLUMED internals link to `libplumedKernel.so` explicitly.
- `libplumedWrapper.a` contains the standalone C wrapper from `Plumed.c`, which
  loads a selected kernel when a client is created. This is the basis of runtime
  patching. The kernel defaults to local visibility, as with `libplumed.so`.
  Set `PLUMED_LOAD_NAMESPACE=GLOBAL` before creating a runtime wrapper client
  to make the kernel symbols globally visible.
- When static archive support is enabled, `libplumed.a` contains the combined
  kernel object and its wrapper. Installed static link files reference this
  archive. Calling a wrapper function pulls in the kernel and its registration
  objects. Individual kernel objects stay in the build tree. Configure with
  `--disable-static-archive` to omit the archive.

This layout describes the native `configure`/Make build. The current CMake
build uses the direct-link wrapper in its kernel target. The separate shared
wrapper can be added when porting this installation layout to CMake.

The installed and build-tree kernels use different configuration objects.
The installed kernel links `ConfigInstall.o` for the configured installation
paths. The build-tree kernel links `Config.o` for the source tree paths.

\section InstallationLayout-installation Installation procedure

When `make` is invoked, several things are performed. First, all the source files are compiled.
The `plumed` executable and the library files are put in `buildroot/src/lib`.
Then, the "to be installed" versions
of the executable and library files are produced and located in `buildroot/src/lib/install`. These are different from
those located in `buildroot/src/lib` in that they include the `buildroot/src/config/ConfigInstall.o` object so as
to hardcode the proper paths.

The top-level `make` also prepares a complete installation under
`buildroot/_extensions/install-stage/root`. This includes the installed variants
of native extensions, generated metadata, and the optional Python wrapper.
After a successful build, `make install` publishes that tree and restores
previous files if publication fails. This step uses Bash and system file
utilities. If the stage is missing or its configure settings differ,
`make install` prepares it first and needs the build tools.

For a system-wide installation, build as the normal user before running
`sudo make install`. Rerun `make` after changing sources, compiler options,
or the installation configuration. Run `make doc` before `make install` to include generated documentation.
The installer copies the current documentation output and preserves the
installed manuals when there is no local output. Use `make install-html` to
build and install just the documentation.

Choose the final paths at configure time with `--prefix` and, if needed,
directory options such as `--libdir`. Run `make clean` and reconfigure to change
the prefix. To stage a package, run `make install DESTDIR=/path/to/staging`.
The installed binaries and metadata still use the configured paths.

Selected modules that use extension placement are compiled separately and
installed alongside the kernel. An installed shared kernel can also serve
as the base for a separate extension installation. See the
[extension build guide](https://github.com/plumed/plumed2/blob/master/extensions/README.md)
for the build commands and runtime discovery rules.


