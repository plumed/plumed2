The KENREF module implements *kinetic ensemble refinement*: it biases an ensemble of replicas so that
NMR observables computed **across** the ensemble reproduce experimental values. It provides a single
action, [KENREF](KENREF.md), which is a `Bias` and an `ActionAtomistic` at the same time — it acts on
atomic coordinates directly and takes no `ARG`.

The numerics live in an external library, **KEnRef** (<https://github.com/Smith-Group/KEnRef>), which
this module links against. Three energy models are available and are selected by name with the `MODEL`
keyword:

| `MODEL`    | restrains                                                        |
|:-----------|:-----------------------------------------------------------------|
| `SIGMA`    | cross-relaxation rates (interproton NOE build-up)                 |
| `PLATEAUS` | NOE plateau values                                                |
| `RELAX`    | longitudinal/transverse relaxation over the ensemble              |

Because the observables are ensemble averages, `RELAX` requires at least two replicas; run PLUMED with
`--multi` in the usual way. `SIGMA` and `PLATEAUS` also work with a single replica.

KENREF makes the atoms it reads whole at every step, using the reference structure, which must therefore
be whole (see [KENREF](KENREF.md)). Builds of the `master` branch made before this was added (October
2026) do not do it, and stop with an error when a molecule is split across the box. With those, make the
molecule whole before `KENREF`, using a whole reference:

```plumed
#SETTINGS MOLFILE=regtest/kenref/rt-kenref-sigma/gb3_frag.pdb
MOLINFO STRUCTURE=regtest/kenref/rt-kenref-sigma/gb3_frag.pdb WHOLE
WHOLEMOLECULES ENTITY0=1-98
```

## Installation

With the default `--enable-kenref=auto`, configure builds the selected module as a separate library when it finds a usable KEnRef core library
and its exported PLUMED interface via `PKG_CONFIG_PATH`. The library supplies the energy models
and the source for this action's constructor. In the default autoload mode,
`KENREF` loads the installed extension. Use `LOAD MODULE=kenref` for explicit loading.
Use `--disable-kenref` to skip the module, or use the following command to require it and allow fetching a missing library:

```bash
./configure --enable-kenref
```

`--enable-modules=+kenref` requires a usable local installation. The KEnRef install ships an
`env.sh` that adds its pkg-config directory to `PKG_CONFIG_PATH`. With `--enable-kenref`, configure
can clone a missing KEnRef core and delegate its build to KEnRef's CMake, into `kenref-deps/`
inside the PLUMED build tree. Point it at a local
checkout instead with `--with-kenref-src=DIR`, or override the clone with `KENREF_GIT_URL` /
`KENREF_GIT_TAG`. The clone follows KEnRef's `stable` branch, its latest verified release;
`KENREF_GIT_TAG=master` builds its development trunk instead.

KEnRef stores Eigen objects inside its own containers, so **the module must be compiled with the same
Eigen alignment as `libkenref_core`** — that is, the same `-march`/SIMD width. A mismatch is caught at
compile time by a `static_assert` in KEnRef's headers rather than corrupting memory at run time. The
`.pc` files KEnRef installs carry the right `-march`, so this is handled for you; you only need to think
about it if you assemble the flags by hand.

`src/kenref/install.md` documents the build in more detail, and `src/kenref/build-only.sh` automates it.

## Where the source lives

This module is deliberately split. `KEnRefBias.cpp` here holds the **stable** parts of the action —
keyword registration, the PLUMED↔Eigen glue, `calculate()`, and the action registration — and is
maintained in PLUMED. The **one-time constructor**, which changes whenever KEnRef gains an energy model
or alters its parameter schema, is hosted in the KEnRef repository and compiled in through the
forwarding translation unit `KEnRefBias_setup.cpp`.

The point of the split is that adding a model to KEnRef, or changing its input format, does not require
a change to PLUMED. KEnRef remains the source of truth for that half; please do not "inline" the
forwarder.

For the same reason, the regression tests here are deliberately thin: they check that the action parses,
registers, runs and produces its declared components. The numerical correctness of each energy model is
validated in KEnRef's own test suite against reference values from the original R implementation, which
is where new models should be tested.

## Example

An ensemble refinement of GB3 against cross-relaxation rates. `EXP_DATA_FOLDER` holds the experimental
data and the atom-pair definitions; `REF` is the reference structure used for the Kabsch fit.

```plumed
#SETTINGS MOLFILE=regtest/kenref/rt-kenref-sigma/gb3_frag.pdb
kenref: KENREF ...
  MODEL=SIGMA
  K=1.0
  N=0.25
  PROTON_MHZ=700.0
  EXP_DATA_FOLDER=regtest/kenref/rt-kenref-sigma/
  REF=regtest/kenref/rt-kenref-sigma/gb3_frag.pdb
  ATOMNAME_MAPPING=regtest/kenref/rt-kenref-sigma/gb3_frag.pdb
  GUIDE_ATOMS=1,5,18,20,22,35,37,39,56,58,60,78,80,82,97
  MAX_FORCE=999
  FIT_TO_REFERENCE
  SATURATE_FORCES
...

PRINT ARG=kenref.bias,kenref.energy,kenref.rmsd FILE=kenref.out STRIDE=1
```

Note that there is no `ARG` keyword: KENREF biases coordinates, not collective variables.

## Citing KEnRef

The method this module applies, and the KEnRef implementation it calls into, are described in:

- A. Alhossary and C. A. Smith, *Restraining Interproton Angular and Distance Dynamics with KEnRef*,
  J. Phys. Chem. B **130**, 3076-3087 (2026), [doi:10.1021/acs.jpcb.5c08554](https://doi.org/10.1021/acs.jpcb.5c08554).
  This paper introduces KEnRef and corresponds to its version 1.0.0.
- C. A. Smith, A. Mazur, A. K. Rout, S. Becker, D. Lee, B. L. de Groot,
  *Enhancing NMR derived ensembles with kinetics on multiple timescales*,
  J. Biomol. NMR **74**, 27-43 (2019), [doi:10.1007/s10858-019-00288-8](https://doi.org/10.1007/s10858-019-00288-8).
  This is the kinetic ensemble refinement method that KEnRef implements.
