# Spectra

Run from the PadeTaylor checkout. The library uses the local copies of
PadeTaylor and Painleve. Julia 1.11 or later resolves the relative sources.

```sh
scripts/cap julia --project=lib/Spectra -e 'using Pkg; Pkg.instantiate()'
scripts/cap julia --project=lib/Spectra examples/airy_levels.jl
scripts/cap julia --project=lib/Spectra -e 'using Pkg; Pkg.test()'
```

## Airy spectral thresholds

`airy_crossing(E, seed)` uses only the Airy kernel. It solves the finite
Nyström problem by the matrix determinant lemma and the rank-one derivative
of the translated kernel. `airy_determinant` also accepts complex cuts. A
finite matrix ball by itself omits integration error.

`enclose_crossing(E, x)` independently checks the index on **both** sides
of the proposed zero. It bounds the error in the positive Gram operator
in trace norm, including the omitted infinite tail. The bound follows
from the Airy contour and Chebyshev approximation of its analytic rank-one
integrand. The source derives the estimates. The occupation threshold is
widened by this error before computing the inertia with Arb arithmetic.
The double-precision eigenvectors only propose a change of basis.
Unresolved comparisons throw. Increase the number of nodes or the endpoint
(and the number of nodes with it) if needed.

A nonzero change of one counts a unique crossing by monotonicity and
analyticity. The correspondence to the real poles of Painlevé II uses
the [Tracy–Widom identity](https://arxiv.org/abs/hep-th/9211141) and the
[programme's counting argument](https://github.com/tobiasosborne/spectral-universality/blob/d02e177c9b3ad344f1787388a6b45b3b173af044/research/proofs/airy.md).
