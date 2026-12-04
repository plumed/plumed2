An adjacency matrix is an $N \times N$ matrix in which the $i$th, $j$th element tells you whether or not the $i$th
and $j$th atoms/molecules from a set of $N$ atoms/molecules are adjacent or not.  There are various ways of defining
whether a pair of atoms/molecules are adjacent or not.  For example we can say two atoms are adjacent if the distance between
them is less than some cutoff.  Alternatively, if we have a have a pair of molecules, we might state they are adjacent if their
centers of mass are within a certain cutoff and if the two molecules have the same orientation.  Two electronegative atoms
might be said to be adjacent if there is a hydrogen bond between them.  For these reasons then PLUMED contains all the
multiple methods for calculating adjacency matrices.

Once you have calculated an adjacency matrix you can use it to calculate symmetry functions by exploting functionalility in the 
[symfunc](module_symfunc.md) module.  Alternatively, you can find the connected components in the graph representation of the matrix
by using the functionality in the [clusters](module_clusters.md) module.  You can even work with the properties of this graph representation 
of the matrix directly by exploiting the methods described in the [sprint](module_sprint.md) module.

__You will get a colossal speedup by specifying the D_MAX keyword in all switching functions that act on distances.
D_MAX tells PLUMED that the switching function is strictly zero if the distance is greater than this value.  As a result
PLUMED knows that it does not need to calculate these zero terms in what are essentially sums with a very large number of terms.
In fact when D_MAX is set PLUMED uses linked lists when calculating these coordination numbers, which is what
gives you such a dramatic increase in performance.__

The lists of the atoms within D_MAX are built again at every step. With the `NL_SKIN` keyword of the matrices whose elements are
exactly zero beyond D_MAX ([CONTACT_MATRIX](CONTACT_MATRIX.md) with D_MAX and [HBOND_MATRIX](HBOND_MATRIX.md))
the lists are built with the cutoffs plus this skin and kept for the following steps, until an atom could have come within a cutoff:
until twice the largest displacement of an atom since the lists were built, plus the change of the box vectors, exceeds the skin.
The results are the same as without `NL_SKIN`; the lists are also built again when the rows of the matrix change (`MASK`).
A larger skin means fewer builds but longer lists (more elements and, on the GPU, more memory for the derivatives). The number of
builds is printed in the log at the end of the run, e.g.:

```plumed
c1: CONTACT_MATRIX GROUP=1-100 SWITCH={RATIONAL R_0=0.3 D_MAX=0.5} NL_SKIN=0.05
```
