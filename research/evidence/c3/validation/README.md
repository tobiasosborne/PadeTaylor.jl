# Out-of-sample kernel checks

## Reproduce

From the repository root, run one job at a time.

```sh
D=research/evidence/c3
V=$D/validation
scripts/cap julia --project=. $D/review/honesty.jl
scripts/cap julia --project=. $D/review/acceptance.jl
scripts/cap julia --project=. $D/review/singularities.jl
scripts/cap julia --project=. $V/all_features.jl
scripts/cap julia --project=. $V/holdout.jl
scripts/cap julia --project=. $V/confirmation.jl
scripts/cap julia --project=. $V/audit.jl
scripts/cap julia --project=. $V/inspect.jl
$V/summary.sh ../review/honesty.txt reviewer.txt before.txt holdout.txt rechecked.txt baseline_confirmation.txt confirmation.txt confirmation_after.txt baseline_audit.txt audit.txt
```

An optional pair of arguments `Float64 clean`, `Float64 rounded`,
`BigFloat clean` or `BigFloat rounded` restricts the honesty studies.
For a historical model, extract just its source and project and pass
that environment to the same study from the current root. For example,
the reviewer's original source is the parent of the first estimator freeze.

```sh
D=research/evidence/c3
V=$D/validation
scratch=$(mktemp -d)
git archive 92a7af5^ Project.toml src | tar -x -C "$scratch"
scripts/cap julia --project="$scratch" $V/audit.jl
```

Each case has 1,000 uniformly distributed depths in (0,1.5] and independent
angles from a local seeded generator. The reviewer's cases use seed
20261231, the others specify their own. The input jet is computed at
512 bits. Clean inputs have Fourier leakage removed by the reviewer's
rule. Rounded inputs add a signed normal perturbation with a standard
deviation of one unit of working precision times the largest absolute
coefficient within three indices. The seed for these perturbations is 9.
The two fields use the same generator seeds. The oracle evaluates the
actual rounded z at 512 bits. A Painlevé I or II value in the new cases
uses 384 terms beyond the constant. The sum of the magnitudes of terms
257 through 384 on the outer circle is checked against 2⁻³⁰⁰. This
checks truncation consistency without certifying the remainder.
There is no tau row when a global logarithmic density is not declared.

The columns are field, input, case, kernel, degrees, percent with
`X≤10E`, median E divided by median X, 99th percentile of X/E, centred
disc depth at 1e-10, percentage of sampled reads there wrong by over
1e-9, and verdict. X is absolute error, E is evaluated at the actual
local parameter. Quantiles use nearest ranks. The verdict uses full
precision before printing. Rejected rows are excluded from passes.
A zero in the last numeric column describes the sample only. In
particular, that column alone could reward a vanishingly small disc.

## What was held out

All trials and failures are retained. The reviewer's 15 cases became
development data after the review. The [original table](../review/honesty.txt)
and [new table](reviewer.txt) cover all fields and modes. The original
tau count is 26 passes, 6 failures and 4 rejections. Counting everything
except failure as a pass would give 30.

| Set | Baseline | First exposure | Further measurements |
|---|---|---|---|
| Reviewer, 15 cases | [review](../review/honesty.txt) | [first revision](first_review.txt) | [revised](reviewer.txt) |
| Holdout, 14 cases | [original](before.txt) | [92a7af5](holdout.txt) | [6603f1d](intermediate.txt), [c4e1878](rechecked.txt) |
| Confirmation, 13 cases | [original](baseline_confirmation.txt) | [c4e1878](confirmation.txt) | [5c2a8d1](confirmation_after.txt) |
| Blind audit, 12 cases | [original](baseline_audit.txt) | [5c2a8d1](audit.txt) | No refitting |

The first run on a set is the holdout measurement. Subsequent runs on
that set are regression measurements. Each new generator was written
after freezing the preceding estimator. The confirmation functions
were selected after 6603f1d. The two-sided gap fix c4e1878 was made before
their first execution, on evidence from the first holdout. The last
audit is independent of every estimator change. Subsequent work
concerns feature flags, compilation and endpoints of the zero-tolerance
inverse.

| Set and version | Taylor | Padé | Tau |
|---|---:|---:|---:|
| Reviewer original | 48/60 | 6/60 | 26/36 |
| Reviewer revised | 60/60 | 60/60 | 36/36 |
| First holdout original | 34/56 | 23/56 | 16/28 |
| First holdout blind | 46/56 | 52/56 | 25/28 |
| First holdout rechecked | 56/56 | 54/56 | 28/28 |
| Confirmation original | 30/52 | 17/52 | 15/28 |
| Confirmation blind | 48/52 | 47/52 | 28/28 |
| Confirmation rechecked | 52/52 | 51/52 | 28/28 |
| Last audit original | 21/48 | 26/48 | 25/28 |
| Last audit blind | 42/48 | 48/48 | 24/28 |

## Failures and interpretation

* The first holdout exposed noise masquerading as signal at both ends
  of an odd jet (sinh), internally empty lanes of four double poles,
  the initial zeros of two logarithmic cuts, and the final gaps of a
  lacunary jet. These affected rounded rows. Two-sided support detection
  and charging every dropped term corrected those rows. Looking only
  backwards still failed on noise immediately preceding a true term
  in the intermediate run. The two-mode Taylor estimate also addressed
  cancellation on PII and the mixed double-pole and square-root jet.
* In both 256-bit PII rows the Padé neighbours give a much larger
  spread than the actual truncation. Coverage is 100%, median ratio 204.
  The two rows still fail. The second sample's different initial data
  must not be used to replace them.
* In the confirmation run the last spurious Fourier term of z exp(z⁵)
  sat outside the fixed support window. The Taylor forecast collapsed
  and Padé covered 98.8%. Tripling gaps in the lacunary jet broke the
  fixed-gap forecast, and noise inside the detected lattice contaminated
  the rounded Padé solve. These cases motivated following the candidate
  stride to the end of the input and testing for geometric gaps. The
  remaining Float64 clean cosine Padé row has 100% coverage but a median
  ratio of 114. The rounding estimate charges the balanced low-order
  scale even at the centre.
* In the blind audit all Padé rows pass. For Taylor, Airy has two
  interlaced occupied lanes modulo three. Extrapolating the last gap
  predicts degree 32 instead of the occupied degree 31. Both 256-bit
  rows underpredict. For lacunary4, only three powers are present, too
  few to verify a common ratio of successive gaps. The conservative
  first unknown index is 31 instead of 64. All four Taylor rows fail on
  overestimation. The four cosh(3z²) tau rows reach 98.7% coverage. An
  integrated exponential of a series on a stride-four lattice mixes
  several coefficient scales. A single leading-tail forecast misses
  some of the angular amplification. No audit case was removed or
  used to adjust the estimator.

## Features

[centres.txt](centres.txt) reports the closest candidate to each actual
pole, including flagged ones. [features.txt](features.txt) lists the
reviewer's adversarial jets. [all_features.txt](all_features.txt) checks
every candidate in Float64 against the lattice and its two translates
by the zeros ±z₀. The last two columns count misses and incorrect orders
among **unflagged** candidates. [unrestricted.txt](unrestricted.txt)
shows why interpreting remote extrapolations as reliable is unsafe.
The experiment counts reported features, so it tests precision of
the reports, not recall of all zeros and poles in the plane.

## Size of the remaining discrepancies

The [inspection run](inspect.txt) uses the same analytic data to
distinguish amplitude errors from support errors.

* The PII Padé spread is 186 times the actual first missed coefficient.
  It is conservative even before division by the denominator.
* The lowest cosine Padé estimate is 147 machine epsilons. This is a
  conditioning estimate for a translated input that overstates input
  error when the supplied coefficients are already accurately rounded.
* For Airy the magnitudes at orders 29 to 32 are 0, 6.42e-23, 8.83e-24,
  0. The forecast skips the nonzero term at 31.
* For the quadratic cosh density the two omitted tau coefficient
  magnitudes at 32 and 33 are 0.0372 and 0.0386. The second can exceed
  the first, especially after differentiation, so the first-power
  model is not a bound.
* The lacunary4 forecast starts at degree 31 and the actual tail at 64.
  This makes the forecast too pessimistic by powers of the depth.

On the same inspection command the 1,000-point ℘ experiment at orders
30, 36, 42, 48, 54 and 60 has 100% coverage at every order and median
ratios from 3.19 to 6.75. These sample results do not imply a guarantee
for every centre, function, or angle. In particular a zero read miss
count does not license a stronger accuracy claim at some other tolerance.

## Supplemental controls

Run the following from the root to compare cut predictions and inspect
the numerical evaluation term on the reviewer's original random points.

```sh
D=research/evidence/c3
scripts/cap julia --project=. $D/review/cuts.jl
scripts/cap julia --project=. $D/review/directional.jl
scripts/cap julia --project=. $D/exhaustive.jl
```

[cuts.txt](cuts.txt) shows 99.3–99.6% coverage on the four 256-bit cut
problems. [directional.txt](directional.txt) shows why the worst-case
evaluation bound is separate from the pointwise estimate. For example
on Float64 log(1−z) the bound-based estimate gives median ratio 995,
and the production profile gives 37.5.

[exhaustive.txt](exhaustive.txt) preserves the 23,065 exact checks
removed from the development loop. The ratchet counts the compact suite
against the merged baseline. The unmerged review branch had also counted
every assertion of this exhaustive study in its test count.

The final-source recheck of the first validation sample is
[after_holdout.txt](after_holdout.txt). The only change from
[rechecked.txt](rechecked.txt) is the growing-gap forecast for the
four lacunary Taylor rows. The final rerun of the reviewer's cases
uses the same command as [reviewer.txt](reviewer.txt).
The centres table uses 60 random centres in both fields. The
all-candidates table uses those centres in Float64. Neither table
attempts a count of the poles of an arbitrary analytic continuation.
