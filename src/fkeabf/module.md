The FK-eABF module contains [FKERNELABF](FKERNELABF.md), the force-kernel extended adaptive biasing force method.
It is maintained by Christopher Kang.

FK-eABF is extended-system ABF, as in [DRR](DRR.md), with Gaussian kernels in place of a grid. Each collective
variable $z$ is coupled by a spring to a fictitious coordinate $\lambda$: kernels of the spring forces centered on
$\lambda$ give the biasing force, and kernels centered on $z$ give the free-energy gradient through the corrected
z-averaged restraint (CZAR) estimator. The memory and cost grow with the sampled region rather than with the volume
of the domain, so the method can be used with more collective variables than grid-based ABF. An optional exploration
force, from the density of the $\lambda$ kernels, speeds up the first crossing of barriers without biasing the CZAR
estimate.

## Installation

This module is compiled by default. It can be disabled with `--enable-modules=-fkeabf` in the `./configure` command
used to build PLUMED.

## Usage

[FKERNELABF](FKERNELABF.md) writes the CZAR kernels to files during and at the end of the run. The free energy is
computed from them by `czar_integrate`, a separate program distributed with the FK-eABF source at
<https://github.com/chrisalkang/fk-eabf>: a running sum in one dimension, Poisson integration in two and three, and
above three a neural-network fit whose Boltzmann-averaged profiles are reported.
