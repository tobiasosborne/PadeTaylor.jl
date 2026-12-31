# Second review of C3

This refers to commit 47dbb42. The estimator, the read domain and the flags have been replaced since. See `../tails`.
`mutate.py` here and `../mutate.sh` alter code which no longer exists. `../tails/mutate.py` supersedes them.

Evidence of the reviewer, on the rework `37ea169` plus the fixes of the commit that adds this file.
None of these functions or seeds occurs elsewhere in the repository.

| File | Command | Content |
|---|---|---|
| `honesty.txt` | `scripts/cap julia --project=. research/evidence/c3/recheck/honesty.jl Float64 clean 1 3`, and so on over both fields, both modes and all shares (3 for Float64, 5 for BigFloat) | DESIGN §3 at 1,000 points per row, then the true error at 2,000 points inside `read_domain` at two tolerances |
| `law.txt` | `scripts/cap julia --project=. research/evidence/c3/recheck/law.jl`, then with `BigFloat` | The lattice-remainder law at the 60 centres of the ADR, and the teeth of the floors |
| `mutations.txt` | `python3 research/evidence/c3/recheck/mutate.py` | 22 mutations against the whole of `test/approximants` |
| `envelope.patch` | `git apply` on `37ea169` | An experiment, not a proposal to merge. See below |

The 256-bit rows were computed before the last two changes to the balancing of `_spread_noise` and
the bordered solve, which alter no value inside the exponent range. The 256-bit Padé row of
`essential` is missing: `radius_at(e, tol, dir)` along a cut costs seconds per ray there.

## What fails

`painleve1_u0=…` is the solution of u″ = 6u² + z with u(0) = 1e-3, 1e-6 or 1e-9 and u′(0) = 0. The
coefficients split into five lanes modulo 5, of sizes 1, ε, ε², … The last few coefficients lie in
weak lanes. `_next` takes the slope of the tail from them and understates it by up to 1/ε. The lattice
detector does not act, because the lanes exceed its threshold √eps. At u(0) = 1e-9 in Float64 it does
act, sets u(0) to zero, and the read domain at 1e-10 is empty.

`two_cuts` is √(1−z) + ∛(1+iz/1.1). The 256-bit Padé estimate covers 49 % of the points.

## The experiment

The patch forecasts the Taylor and tau tail from the largest entry of each of the last two quarters
of the coefficients, with no lattice, gap or two-mode detector. On 280 Taylor and tau rows (these
functions and those of the author's development set) it passed 264, against 261 before. All 19
failures before were `painleve1` rows. The 16 after are mostly estimates that are too large, and two
rounded rows cover 93.5 % and 88.2 %. The base term near the centre is the unsolved part.

## Two surviving mutations

Number 21 is equivalent: the exact numerator of the stripped entry already has the lower degree, and
the trailing zeros are trimmed. Number 16 removes the rounding of the Padé denominator. No input was
found on which the estimate then becomes too small. It makes the estimate near a weak pole larger,
for example 5·10⁴ times for exp(t) + 1e-6/(1−2t) at t = 0.49999.
