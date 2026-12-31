# Proposed C3 floors over a full period cell

Pending orchestrator approval. The existing five-centre regression remains.
The evidence below rules out extending its Padé limits to arbitrary
centres and directions. Even the regular centre c=1 gives 4.88e-11 at
48 directions. The circle itself contains a pole, so a finite error
requirement there needs a specified sampling or exclusion convention.

## Geometry law

Use the equianharmonic lattice Λ with g₃=2, R the nearest distance and
a=(λ−c)/R for λ in Λ. Write f(t)=℘(c+Rt), Q=q² and L=31. For a normal
[15/15] entry, Qf−pq vanishes to order L and deg(pq)≤30. Hence its
entire Taylor tail is the tail of Qf. The defining lattice sum for ℘
has principal parts `R⁻²/(t-a)²` plus constant subtractions. Multiplying
each principal part by Q leaves a polynomial of degree ≤28, plus
`Q(a)/(t-a)² + Q′(a)/(t-a)`. The constant subtractions disappear in
the tail. Summing the two geometric tails gives the exact identity

    f(t) − p(t)/q(t) = t^L / (R² q(t)²) · Σ_a [
       Q(a) ((L+1)−L t/a) / (a^(L+2) (1−t/a)²)
       − Q′(a) / (a^(L+1) (1−t/a)) ].

Each summand is O(|a|⁻³) at infinity, so this identity extends off the
Taylor disc by continuation, away from the poles and denominator zeros.
It describes exact arithmetic at one order. Its use as a geometric
convergence estimate requires control of the q factors as order changes.

A captured double pole annihilates both terms. An imperfect pair leaves
terms proportional to q(a)² and 2q(a)q′(a). Each remaining pole contributes
the geometric factor `(|t|R/Rᵢ)^L` with Rᵢ=|λᵢ−c|, multiplied by the
displayed angular and denominator factors. Fifteen denominator degrees
can cancel at most seven distinct double poles completely. R₈ therefore
matters along with R₂. Neither ratio alone specifies a uniform error.
Near a double root the perturbation gives two simple roots separated on
the square-root scale. The centre solves q′=0 and its first-order shift
is −δq′/q″. This explains why location and circle error need distinct tests.

## Reproduction and proposal

Run `scripts/cap julia --project=. research/evidence/c3/review/acceptance.jl`.
See [centres.txt](../../research/evidence/c3/validation/centres.txt).
Seed 77 gives 60 centres uniform in the period parallelogram. For each,
take the maximum mixed error over the 12 angles (2j+1)π/12, and the
absolute error of the reported location nearest the true nearest pole.
Include flagged candidates in the distance statistic. Use nearest-rank
quantiles across centres. These are sample regression floors only.

| R/R₂ quartile | Float64 median error at R | Median location error |
|---|---:|---:|
| 0.0246–0.377 | 5.28e-14 | 8.87e-16 |
| 0.390–0.644 | 1.30e-11 | 1.67e-12 |
| 0.652–0.775 | 2.60e-9 | 2.89e-10 |
| 0.778–0.985 | 9.90e-8 | 3.06e-8 |

| Metric | Float64 median / p90 / max | 256-bit median / p90 / max | Proposed limits for both |
|---|---|---|---|
| Padé at R | 2.85e-10 / 1.90e-7 / 5.06e-6 | 2.69e-10 / 1.90e-7 / 5.06e-6 | 4e-10 / 3e-7 / 6e-6 |
| Padé location | 3.55e-11 / 5.23e-8 / 1.77e-5 | 3.98e-11 / 6.35e-8 / 1.77e-5 | 5e-11 / 8e-8 / 2e-5 |

Also require ≥55 of 60 unflagged double poles in each field and zero
unflagged location errors above the estimate. The two measured counts
are 56 and 55, with zero such misses. The high-precision worst circle
error reproduces the binary64 value to the reported digits. Increasing
precision does not restore the old generalisation.

Retain the tau maxima 1e-13 at R, 1e-11 at 1.25R and 1e-14 on location.
The measured Float64 maxima are 9.50e-14, 3.13e-12 and 1.42e-15,
respectively. The location median is 1.10e-16. At 256 bits the maxima
are 6.31e-17, 4.60e-14 and 1.13e-19. On this sample all tau location
estimates covered the errors, with three warnings at 256 bits.
