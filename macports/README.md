# MacPorts recipes for PLUMED

Run `make macports` from a committed checkout to generate a local ports tree
under `macports/ports`. Use `macports/generate-portfile.sh --output DIRECTORY`
to generate a fresh tree elsewhere. The generator records the full Git SHA,
archives the tracked source and emits checksums for both PLUMED recipes. Keep
the `files` directories with the generated Portfiles.

For a release, run the generator from the corresponding source revision with
`--release PATH/TO/plumed-src-X.Y.Z.tgz`. Use the source archive published with
the release. Release mode emits download and checksum metadata for that archive.
Use `--revision N` for coordinated MacPorts rebuilds within a release. The
standalone Chemfiles recipe must be available in the ports tree used with the
release recipes.

| Port | Contents |
| --- | --- |
| `plumed` | CLI, core modules, and one kernel with OpenMP and thread-MPI |
| `plumed-mpi` | Native MPI provider and launcher, with mutually exclusive `+openmpi` and `+mpich` variants |
| `plumed-ext-drr`, `plumed-ext-fourier`, `plumed-ext-hdf5`, `plumed-ext-pycv` | Separately built modules |
| `py-plumed` | Python 3.11–3.14 binding subports using the installed kernel by default |

MacPorts uses shared OpenBLAS, zlib, Chemfiles and libomp in the base kernel.
Install `plumed-ext-hdf5` for HDF5 table I/O. It links MacPorts' serial HDF5
and loads on first HDF5 use with default autoload.
Both use the same PLUMED module declarations for kernel placement. The
generated Portfile shows the reason for each excluded extension.

`plumed-ext-pycv` offers `+python311`, `+python312`, `+python313` and
`+python314` (the default). It embeds one interpreter per installation.
Its variant is independent of the Python binding subports. For example,
install `plumed-ext-pycv +python313` to embed Python 3.13.

Use the same extension loading conventions as other PLUMED installations.
Once a module is installed, an input can request `LOAD MODULE=fourier`. The
default automatic loading behavior follows PLUMED's action map.
`PLUMED_MODULE_PATH` adds registration directories. Set `PLUMED_KERNEL` to
choose a different compatible kernel in Python or a runtime-patched MD engine.

Install the kernel and its C++ extensions together on release upgrades.
Registering an extension compiled against a different kernel build produces
a loader error with both build identities. Rebuild installed extensions if
the kernel has been rebuilt with a different compiler or configuration.
MacPorts library-path checks complement the kernel's build-identity check.

The GitHub macOS workflow exercises the generated source recipes on
disposable runners. It runs the native package-manager stages, kernel and
binding checks, and broader MPI and extension tests in the full matrix.
