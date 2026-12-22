# Lepton differential tests

Run the deterministic CI cases from a configured and built PLUMED checkout.
The second target needs a build with AsmJit.

```sh
source ./sourceme.sh
make -C regtest/basic/rt-make-lepton-differential
make -C regtest/basic/rt-make-lepton-differential-jit
```

Run an extended test using the retained executable. Set `PLUMED_USE_ASMJIT`
to `yes` or `no` for each process. The test verifies the active backend. An x86 build with AsmJit runs the
interpreter checks when the host CPU or OS cannot provide AVX.

```sh
cd regtest/basic/rt-make-lepton-differential/tmp
PLUMED_USE_ASMJIT=yes ./exe --seed 7809847782465536322 --count 192 \
  --depth 4 --threads 6 --repeats 24
```

On Windows, build the equivalent executable with
`cmake --build build --target lepton-differential` and run
`build/lepton-differential.exe` with the same options.

`--count` sets the number of generated expressions in addition to the fixed
cases. `--depth` sets the maximum generator recursion depth. `--threads`
and `--repeats` control concurrent evaluation. Pass the reported `--case`
along with its seed, count, and depth to replay an expression, and set
`LEPTON_DIFFERENTIAL_TRACE=1` to print each expression before execution.

The reference is the optimized `ParsedExpression` tree. Lepton applies
optimization before it compiles any of the evaluation APIs. The test
compares signed zeros and the classes of non-finite results explicitly. It
counts the established architecture-specific JIT differences for `min`
and `max` on NaN and signed zero. On x86-64 the JIT also negates by
subtracting from positive zero. When zero signs differ, the test checks
whether that substitution explains the difference. It checks the new
entry points against the resulting signed reference in each case.

To compare a pre-change Lepton build, compile this test source with
`-DLEPTON_DIFFERENTIAL_LEGACY` and link to that build. This mode exercises
the parsed tree and the bound-variable API with the same inputs.
