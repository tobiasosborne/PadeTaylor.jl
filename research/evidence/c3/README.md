# Kernel experiments

Run at repository root on the pinned Julia release. Each study uses a fresh
process and explicit numerical inputs. The text files beside the scripts
are complete stdout from these commands.

```sh
scripts/cap julia --project=. research/evidence/c3/acceptance.jl
scripts/cap julia --project=. research/evidence/c3/honesty.jl
scripts/cap julia --project=. research/evidence/c3/performance.jl
scripts/cap julia --project=. research/evidence/c3/fields.jl
research/evidence/c3/mutate.sh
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

Taylor extends the last occupied coefficient ratio on its observed lattice
of powers. Tau applies the same extrapolation to τ, including the derivative
weights and a factor of two for additional tail terms. For Padé, compare
`[m/n]` with `[m±1/n∓1]`. In the first omitted coefficient the common unknown
jet coefficient cancels. Sum the magnitudes of the differences. With unknown
phases the rms gain of a simple geometric denominator is approximately
`1/√(1-x²)`, for x the relative depth. Use two such gains for the difference
of two fractions and clip their product at N+1, the variance of N+1
unit-magnitude terms with uncorrelated phases. These estimates are empirical.
The same grid was used in developing the model.

For an inferred cut at unit depth, set `w=(1-√(1-x))/(1+√(1-x))`. For
`s=√(1-x)` the expression `s(1+w^(2m+1))/(1-w^(2m+1))` is rational of
type [m/m] by separating the even and odd powers in `(1±s)^(2m+1)`.
It agrees with s through degree 2m. This motivates the extra `|w|^(N+1)`
term scaled by the problem amplitude divided by `√(N+1)`. It estimates the
effect of a narrow angular region near a cut. It is not a uniform bound.

The column `requiredMedianRatio` gives a necessary lower bound applicable
to **any** monotone radial estimator on this grid. At most seven of 720
points may violate `X≤10E`. Even spending all seven misses at depths through
0.75, the eighth largest X there forces E at 0.75 to be at least X/10.
Monotonicity transfers this bound to the median. Dividing by the median
actual error gives the printed lower bound. If it exceeds 100 the two
requirements are incompatible for this approximant on this sample.

## Costs

The full gate benchmarks a serial Padé read and checks its ratio to the
arithmetic floor. A dependent chain keeps calls from overlapping. The local
argument for each call is the previous value divided by eight. Measure
dependent multiply-add and division in long chains. The two Horner chains
of length 15 can overlap. Use the larger of 15 multiply-add latencies and
30 throughput costs, then add one division latency. Normalisation, checks,
loads and the feedback operation are charged only to the measured read.

For build, column j (one based) eliminates pivots `l=1,…,j-1`. Each step
updates n convolution rows and l witness coefficients with multiply-subtracts,
using one division. Include both neighbours and the triangular numerator
convolution. Multiply the counts by primitive streaming costs. This optimistic
arithmetic floor omits row selection, balancing, rank tests, normalisation
overhead, data movement and non-arithmetic profile work. The research-only
quadratic Euclidean comparator times just its two polynomial outputs.
The [review](review/) directory holds the reviewer's studies on inputs that
were not used to develop the kernels. Their output is beside each script, and
it contradicts several conclusions below. Read both.

Mutations use private source copies and fail-fast runs of the corresponding
test files. Only an assertion failure counts as a kill.

## Observations

The command for each table is printed at the top of this file. The circular
study in [acceptance.txt](acceptance.txt) uses centres 0.6 through 1.0 at
spacing 0.1. Maxima across the 60 points at each depth and the five poles
are as follows.

| Field | Padé R | Tau R | Tau 1.25R | Padé location | Tau location |
|---|---:|---:|---:|---:|---:|
| Float64 | 3.238e-12 | 4.505e-14 | 5.580e-12 | 3.133e-12 | 1.436e-17 |
| 256 bits | 3.245e-12 | 3.152e-20 | 2.946e-17 | 3.139e-12 | 1.430e-23 |

At c=1 the fitted B is 0.2675. The high-precision tau errors are comparable
to the leading-term prediction. Roundoff and earlier truncation dominate the
binary64 values.

| Depth | Order-two prediction | 256-bit tau | Float64 tau |
|---|---:|---:|---:|
| 0.5 | 2.092e-29 | 1.685e-29 | 3.175e-16 |
| 1 | 4.492e-20 | 3.152e-20 | 1.262e-14 |
| 1.25 | 4.536e-17 | 2.946e-17 | 2.464e-12 |
| 1.5 | 1.292e-14 | 7.390e-15 | 2.087e-10 |
| 2 | 9.647e-11 | 3.735e-11 | 1.777e-7 |

The Padé order sweep in the same file isolates truncation at order 30.
The discrepancy between precisions is 9.444e-15 against 3.245e-12
high-precision error. At 32 and 34 these are comparable. At 36 the
precision discrepancy is 5.341e-14 against 4.296e-16 truncation.
The crossover is specific to the scale, centre, directions and rank policy.

[performance.txt](performance.txt) reports the comparison. The unpivoted
Euclidean solve is cheaper (435.9 ns against 7284 ns including the profile)
and more accurate at 0.6 and 0.7. At 0.9 it misses the target with 1.172e-10
against 2.039e-13 for elimination. Use the elimination algorithm. The
additional valley control c=1.3 gives 2.887e-9 for both methods. Neither
method meets the same circular target there. The resolved split at c=1
is 9.123e-7 across the pair, with a polished centre error of 3.133e-12.
The build cost was 6.079× the streaming floor and serial evaluation
1.257× the latency floor in this run. The streaming floor depends on the
measured primitive throughput, and runs have given build ratios from 3.7 to 6.5.

[honesty.txt](honesty.txt) contains all 36 rows, including rejected reads.
The five cases ℘, valley, tangent, reciprocal gamma product and rational
pass for all three kernels and both fields. The square-root tau density
is rejected at both precisions. The 256-bit Padé estimate on the square
root covers all points and exceeds the median cap. The necessary lower
bound on the ratio is 7836, compared with the permitted 100. The observed
ratio of 9.425e8 leaves room for substantial improvement even relative to
that impossibility bound. A future acceptance rule for cuts could use
angular profiles or explicitly compare the scalar profile against radial
quantiles. No threshold has been changed here.

[fields.txt](fields.txt) records binary changes of units of 1/16 and 16
for each kernel on six fields, with signed-zero-sensitive comparisons,
and a separate third-log-derivative example with a polynomial entire part.
Root diagnostics convert rational data to floating point. The exactness
contract covers construction and rational evaluation. The Lean results
concern exact algebra, pivot certificates and infinite-series limits.
They do not verify floating-point rounding, the Julia compiler or the
empirical radius, root and error estimators.

For branch cuts the proposed alternative is to keep the 99% coverage
test and compare a radial estimate's median to 100 times the median
across depths of the angular 99th-percentile true error. This is a
proposal for separate calibration. The printed results use the original
two thresholds.
