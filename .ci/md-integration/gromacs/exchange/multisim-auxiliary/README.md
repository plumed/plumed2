# Multi-simulation auxiliary evaluation controls

The MCMC input is a two-atom four-state expanded ensemble. With replica states
[0,1], PLUMED ENSEMBLE of the lambda indices and a restraint of strength2 give
local bias0.25. On the unguarded host, replica0's state1 candidate is evaluated
simultaneously with replica1's state2 candidate, giving mean1.5 and bias2.25.
The conditional configuration [1,1] instead gives mean1 and bias1.0. Independent
per-replica acceptance cannot use that simultaneous-candidate value.

The shell control reuses the common polarization fixture. A tiny initial shell
separation converges after the first force call, while the other simulation
needs more. ENSEMBLE remains active even with a zero-strength restraint, so an
extra force call makes a collective that the converged simulation will not make.
The aligned-iteration control completes on the old host; unequal counts hang.

The validator checks that the PLUMED kernel rejects ENSEMBLE when it attempts
replica communication during the local MCMC and shell evaluations, and that
ordinary replica-coupled MD completes. Single-simulation MCMC and shell support,
including multiple ranks and nested forces, have separate controls.
