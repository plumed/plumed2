simplemd with `epsilon 0` and the Lennard-Jones interactions computed by PLUMED with LENNARD_JONES and BIASVALUE,
with a neighbor list updated when an atom moves by more than half the skin (no NL_STRIDE), as in simplemd.
The reference files are those written by simplemd with the same input, but with `epsilon 1` (the default) and no PLUMED forces:
the two runs give the same trajectory and the same energies.
