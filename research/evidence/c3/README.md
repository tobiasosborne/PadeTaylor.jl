# Kernel experiments

The estimator of the missing terms, its read domains and the flags of poles are studied in `tails`.
The folders `validation`, `review` and `recheck` record earlier versions of them.

Run at repository root on the pinned Julia release. Each study uses a fresh
process and explicit numerical inputs. The text files beside the scripts
are complete stdout from these commands.

```sh
scripts/cap julia --project=. research/evidence/c3/acceptance.jl
scripts/cap julia --project=. research/evidence/c3/honesty.jl
scripts/cap julia --project=. research/evidence/c3/performance.jl
scripts/cap julia --project=. research/evidence/c3/fields.jl
python3 research/evidence/c3/tails/mutate.py
scripts/gate fast
scripts/gate full
```

## What counts as an error

The unit of length for each chart is its own R. The local parameter is
`t=(z-c)/R`. The acceptance study uses the prototype's mixed error
`|w-y|/max(1,min(|w|,|y|))` against the exact-function reference y. Pole
errors are absolute distances. Points are at angles `(2j+1)π/12`, for
`0≤j<12`. This avoids evaluating at the pole itself, where there is no
finite value. Use the actual rounded z as the high-precision argument.

For ℘ take the pole at zero. Integrating `u″=6u²` gives `u′²=4u³-g₃`.
Fix `g₃=2`. Substituting `u=z⁻²+a z⁴+…` gives `-16a=12a-2`, so `a=1/14`.
The quadratic equation determines the remaining Laurent coefficients at
exponents `6k-2`. The reference evaluates that series at `z/8`, then doubles
three times using the tangent addition formula

    u(2x) = -2u(x) + (u″(x)/(2u′(x)))² = (u⁴ + 4u)/(4u³ - 2).

It differentiates this rational identity to obtain the initial slope.
The jet is built separately by the regular-point quadratic recurrence,
then rounded once to the working field. This isolates kernels from jet
generation error. The oracle uses 40 nonleading Laurent coefficients and
384-bit inputs for the circular and honesty studies. These are numerical
comparisons without interval validation.

## Tau growth and conditioning

For `M(r)≤A exp(B r²)`, Cauchy's bound `M(r) r⁻ᵏ` is minimised at
`r²=k/(2B)`. Thus `|τₖ|≤A(2eB/k)^(k/2)`. In the double density the leading
omitted term has scale `k(k-1)|τₖ| ρ^(k-2)/R²` before division by τ.
The script fits B from orders 18 through 24 with A set to one. This is a
growth prediction for the order-two model, with the first omitted term
k=33. A small denominator and the other terms of the differentiated
quotient modify this scale. At machine precision, rounding in the
convolution can exceed a true coefficient. A terminal run below one eps
times the absolute convolution is discarded, with the retained degree
printed. Interior zeros are retained.

For Padé, the pivot ratio compares the largest and smallest nonzero pivot
after binary balancing. It measures the spread of pivots. A condition
number for a point evaluation would also have to account for the numerator
and denominator moving together. Linearising the quotient gives
`δs=(δp-sδq)/q`. Observe the actual cancellation by comparing the binary64
and 256-bit results on the same twelve points, independently of truncation.
The small singular values of a convolution block for a meromorphic germ
reflect the geometric decay of contributions from successively more distant
poles. Once these contributions are at the backward-error threshold,
increasing order can reduce the effective denominator degree.

For a double root, `q(r+h)≈q″(r)h²/2` gives a separation on the scale
`sqrt(2|δq|/|q″|)`. Polishing the centre against q′ instead gives the
first-order error `|δq′/q″|`, assuming an isolated pair and nonzero curvature.
Cluster spread squared divided by root modulus estimates the remaining
second-order shift in local units. A cluster is a hypothesis, and close
distinct roots can mimic one.

## Profiles

For each problem the honesty script uses 30 positive depths up to 1.5 and
24 equally spaced directions, with a half-grid angular offset. X denotes
the absolute discrepancy from a 384-bit function value and E the radial
estimate. Report both the ratio of medians and the median of ratios. The
tests for acceptance are `X≤10E` at 99% or more of points and
`median(E)≤100 median(X)`. A median averages the middle two observations.
A rejected density is scored on the entire grid by explicitly bypassing
the read guard only for this study.

For pointwise error and first exits see the
[read-domain decision](../../../docs/adr/kernel-read-domains.md).
The circular grid is development data. The separate
[validation log](validation/README.md) records random grid results,
historical versions, held-out rows and failure analysis. A rejection
is never counted as a pass.

The column `requiredMedianRatio` gives a necessary lower bound applicable
to **any** monotone radial estimator on this grid. At most seven of 720
points may violate `X≤10E`. Even spending all seven misses at depths through
0.75, the eighth largest X there forces E at 0.75 to be at least X/10.
Monotonicity transfers this bound to the median. Dividing by the median
actual error gives the printed lower bound. If it exceeds 100 the two
requirements are incompatible for this approximant on this sample.

## Costs

Run `scripts/gate benchmarks` or `scripts/gate full`. Only the benchmark
registry measures primitive times. The three
[kernel cases](../../../benchmarks/cases/approximants/) measure a serial
read, a complete build and a bare pivoted linear solve including the
numerator. The read uses two independent degree-15 Horner chains followed
by one division. Feedback is the previous value divided by eight.
The build cases use the same evolving family of jets at c=1 and share
a single [derivation](../../../benchmarks/kernel_inputs.jl). For a stable
pivoted normal solve, the 14 diagonal updates, last pivot division and
14 dependent back substitutions followed by a numerator update take 29
fused operations and 29 divisions on the critical path. Total work is
1,345 fused operations and 120 divisions. Counting no loads, branches,
rank checks or profile work makes this optimistic. Use the ratio to the
arithmetic floor and the separate ratio of elapsed times to distinguish
arithmetic headroom from overhead relative to an attainable solve.

The executable [comparison](performance.jl) contrasts errors with unpivoted
extended Euclid on the same inputs and measures allocations. The exact
enumeration is now `scripts/cap julia --project=. research/evidence/c3/exhaustive.jl`.
The fast suite retains representatives of each degeneracy, the full
small table for several non-normal jets and independent gcd checks.
[Mutation results](mutations.txt) come from `research/evidence/c3/mutate.sh`.
A run succeeds only if each mutation trips an assertion in the named test.
The harness modifies private copies of the Julia sources.

## Interpretation

The original five real centres are a regression slice. For the random
period cell, the exact geometry law and proposed sample quantiles see
[the proposed Padé decision](../../../docs/adr/pade-period-cell.md).
No uniform circle or pole-location threshold is established for Padé.
The [field checks](fields.jl) exercise changes of units by 1/16 and 16
and a third logarithmic derivative with a polynomial entire part.
Only construction and rational evaluation have an exact-arithmetic
contract. Root diagnostics convert rational data to floating point.
Lean proves the algebraic identities and limiting tests. No theorem
certifies the numerical rank choice, the finite-jet tail forecasts or
their use as error enclosures.
