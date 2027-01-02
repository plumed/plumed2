# OPES input domains

Exercise both OPES variants with zero/negative deposition strides, zero/negative kernel
widths, and zero/negative minimum widths. These inputs must report an input
error before reaching a modulo by zero or an invalid kernel calculation.

A restart of `OPES_EXPANDED` from a DELTAFS file in which different states have the same
name must also stop with an error, instead of reading wrong values.

A restart from a STATE file without values, e.g. because the run was stopped while writing it, must stop with
an error, and not with a segmentation fault.
