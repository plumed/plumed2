This host links only the runtime wrapper. On macOS it strictly requires kernel
unmapping after baseline creation, SIMPLE RMSD and SIMPLE/OPTIMAL secondary
structure calculations, overlapping clients, surviving host workers, and (when
built) 1/2/4-rank internal thread-MPI commands. Workers exit after unmapping.
Other platforms still exercise all lifetimes, but respect an independently
retained baseline (GPU NODELETE or compiler/runtime policy).

Autoload and AsmJit are disabled to isolate the base-kernel lifetime. Optional
runtime/extension retention is covered separately; this test does not establish
that GPU/Python-containing configurations can unload after using those runtimes.
