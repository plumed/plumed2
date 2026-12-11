\page Migration211 Running inputs written for PLUMED 2.10 with PLUMED 2.11

Most inputs written for PLUMED 2.10 run with PLUMED 2.11 without changes. This page lists the cases in which an input
stops with an error, or runs but gives different results, and what to write instead.
The changes to the C++ interface used by the code compiled with LOAD are listed on the manual page of LOAD.

\section Migration211Renamed Keywords that were renamed

These keywords are still read, as the keyword that replaces them, with a warning in the log. Use the new name in new inputs.

| Action | Old keyword | New keyword |
|---|---|---|
| DUMPGRID, CONVERT_TO_FES | `GRID` | `ARG` |
| DFSCLUSTERING and the other actions that take a matrix | `MATRIX` | `ARG` |
| HISTOGRAM | `DATA` | `ARG` |
| RDF, CONTACT_MATRIX and the other adjacency matrices | `ATOMS` | `GROUP` |
| PAIRENTROPY | `SIGMA` | `BANDWIDTH` |
| DISTANCE_MATRIX | `CUTOFF` | `LINKCELL_CUTOFF` |
| TORSION | `VECTOR1`, `VECTOR2` | `VECTORA`, `VECTORB` |
| INSPHERE | `ATOM` | `CENTER` |
| AROUND | `ATOM` | `ORIGIN` |

\section Migration211Removed Keywords that were removed

- `CUTOFF` of RDF and PAIRENTROPY: the kernels are now truncated with the `D_MAX` of `KERNEL`, in units of `BANDWIDTH`.
  `CUTOFF=x` becomes `KERNEL={GAUSSIAN D_MAX=y}` with y=sqrt(2x); the error message gives the number.
- `TEMPLATE` of SAXS and SANS (with `ONEBEAD`) and of CS2BACKBONE: the structure is taken from MOLINFO. `TEMPLATE=file.pdb` becomes
  a `MOLINFO STRUCTURE=file.pdb` placed before the action (`MOLINFO STRUCTURE=DATADIR/file.pdb` for CS2BACKBONE). If a MOLINFO with the
  same names is already there, just remove `TEMPLATE`: the structure can contain more atoms than those in `ATOMS`.
- `NLIST_PACE_RESET` of OPES_METAD and OPES_METAD_EXPLORE has no effect: the neighbor list is now exact and on by default,
  and with WALKERS_MPI it is reset after each deposition.

\section Migration211Results Inputs that give different results

- The default kernel of KDE, HISTOGRAM, RDF and PAIRENTROPY is now a Gaussian that is stretched and scaled to go to zero at
  its cutoff, as in METAD and sum_hills. The kernel can be set with the switching function syntax, e.g. `KERNEL={GAUSSIAN D_MAX=3}`.
- The kernels of OPES_METAD and OPES_METAD_EXPLORE are force-shifted at `KERNEL_CUTOFF` (their derivative also goes to zero there).
- UPPER_WALLS and LOWER_WALLS acting on a periodic argument do not apply the periodic boundary conditions to the difference
  between the argument and `AT` any more.
- `ARG=*` leaves out the values that the action cannot use (e.g. in PRINT).
- ANTIBETARMSD and PARABETARMSD use `STRANDS_CUTOFF=1` (nm) by default: the segments whose strands are further apart do not
  contribute to the number of segments. Write `STRANDS_CUTOFF=0` to use all the pairs of strands as before.
- ALPHARMSD, ANTIBETARMSD and PARABETARMSD: with R_0, NN, MM and D_0 (and not LESS_THAN) the switching function is stretched to be
  zero where it is 1e-5 (its D_MAX), as in the other actions that take these keywords; `LESS_THAN={RATIONAL R_0=0.08 NN=8 MM=12}`
  gives the function of v2.10.
- METATOMIC loads TorchScript models with the plugin of `metatomic-torch`: add `PLUGIN_LIBRARY` with the path given by
  `python -c "import metatomic_torch; print(metatomic_torch.utils.legacy_plugin_path)"`. A bias acting on a METATOMIC model stops with an error
  if the model does not compute the gradients of its `feature` output with respect to `positions` and `strain`: export the model
  again with `explicit_gradients=["positions", "strain"]` in its capabilities, and return these gradients from the model.
- A function of a sparse matrix that is not zero for zero arguments (e.g. CUSTOM with `FUNC=1-x` on a CONTACT_MATRIX
  with `D_MAX`) stops with an error: the elements that the matrix does not store were silently taken as zero.
  Give the function a `MASK` (e.g. the matrix itself) to compute it only on the stored elements, or remove `D_MAX`.
- JCOUPLING with `TYPE=CUSTOM` needs `A`, `B` and `C`, and `SHIFT` is zero by default.
- CS2BACKBONE stops with an error when `ATOMS` and the `TEMPLATE` do not contain the same atoms: v2.10 then took the atoms of the template
  by their position in `ATOMS`, i.e. it used the wrong atoms. Write a template with only the atoms in `ATOMS`.
- A negative number where a positive integer is expected (e.g. `STRIDE=-1`) is an error; it was read as a very large number.
- Many inputs that crashed or gave `nan` now stop with an error that names the keyword to change: see the file CHANGES/v2.11.md.

\section Migration211Plugins Plugins that are now modules

- CUDACOORDINATION and CUDACOORDINATIONFLOAT (the cudaCoord plugin) are in the module gpu_cuda_hip. A source build
  selects it when the toolchain is available, and Conda provides plumed-ext-gpu-cuda-hip. Replace
  `LOAD FILE=CudaCoordination.so` with `LOAD MODULE=gpu_cuda_hip`. See the page of the module gpu_cuda_hip.
- pycv (PYCVINTERFACE and PYFUNCTION) is the module pycv, built as an extension for one Python version (or installed with
  the Conda package plumed-ext-pycv). Replace `LOAD FILE=...` (the path formerly given by `python -m pycv`)
  with `LOAD MODULE=pycv`. See the page of the module pycv.

\section Migration211Older Inputs written for PLUMED 2.9 or older

These inputs stop with an error since PLUMED 2.10:

- HISTOGRAM with `LOGWEIGHTS` and without `NORMALIZATION`: set `NORMALIZATION=true` or `NORMALIZATION=false`
  (otherwise the weights were ignored), or use KDE and ACCUMULATE.
- The keywords of the old multicolvar syntax on actions that do not compute many values (e.g. `SUM` on HBOND_MATRIX):
  use the actions that compute the function of a vector or of a matrix (e.g. SUM, or MATRIX_VECTOR_PRODUCT for the rows of a matrix).
