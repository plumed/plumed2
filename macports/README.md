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
| `plumed-ext-drr`, `plumed-ext-fourier`, `plumed-ext-pycv` | Separately built modules |
| `plumed-libtorch` | Shared selection of a MacPorts PyTorch package for the two C++ extensions |
| `plumed-ext-pytorch`, `plumed-ext-isdb-pytorch` | Separate extensions built against the selected LibTorch |
| `py-plumed` | Python 3.11–3.14 binding subports using the installed kernel by default |

MacPorts uses shared OpenBLAS, zlib, serial HDF5, Chemfiles and libomp. The
Conda and pip builds can link or bundle some of these libraries privately.
Both use the same PLUMED module declarations for kernel placement. The
generated Portfile shows the reason for each excluded extension.

`plumed-ext-pycv` and `plumed-libtorch` offer `+python311`, `+python312`,
`+python313` and `+python314`. Both default to Python 3.14. PyCV embeds one
selected interpreter per installation; its variant is independent of the
Python binding subports. The two LibTorch extensions use the same
`plumed-libtorch` selection, which can differ from PyCV's interpreter.

```sh
sudo port install plumed-ext-pycv +python313
sudo port install plumed-libtorch +python313
sudo port install plumed-ext-pytorch plumed-ext-isdb-pytorch
```

The selected `pyXY-pytorch` package must use MacPorts' shared `libomp`. If
its Portfile still bundles a second copy, apply the shared-libomp correction
to that Portfile and rebuild it first. To change the LibTorch Python variant,
uninstall the two LibTorch extensions, switch `plumed-libtorch` to the desired
variant, then reinstall the extensions against that selection.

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
