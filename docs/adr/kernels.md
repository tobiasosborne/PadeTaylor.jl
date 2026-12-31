# Padé table and tau densities

The jet vector is in ascending powers of `t=(z-c)/R`. The callable model takes
physical arguments. Its derivative tuple contains physical derivatives. Chart
code can therefore use it directly as germ data. `radius_at` returns depth,
`radius` returns a distance. Building in place borrows storage until reuse.

## Exact Padé

Form the rectangular convolution block `A[i,j]=f[m+i-j]` for `1≤i≤n`,
`0≤j≤n`, with negative subscripts zero. Eliminate columns in increasing
degree with row pivoting, carrying each column's polynomial witness through
the same operations. A nonzero pivot eliminates that row forever. Each new
column retains leading coefficient one. Hence distinct pivot columns are
independent, the first zero column is the minimal-degree relation, and one
must occur by column n. Take the low m+1 coefficients of qf as p.
If `d=ord₀(q)` then `X^d` divides p as well. After stripping it, any common
nonconstant factor would have invertible constant term and its cancellation
would preserve contact of the original pair, contradicting minimality.
Normalise the remaining denominator at zero. In a defective entry one can
lose d orders. For instance `f=t` at [0/1] gives (0,t) and reduces to (0,1).
A Laurent germ is outside the interface.

## Oracle choices

* Exhaustive small rational input pairs and convolution back-substitution,
  with independent polynomial gcd and degree checks in each tested block.
* Independent Laurent expansion and duplication for Weierstrass values,
  against jets from the quadratic ODE. Differentiate rational examples by
  hand. Test scales, types, allocations, entire and lacunary controls.
* Report absolute errors by direction in the profile study. Compare against
  a higher precision reference at the actual floating argument. Report the
  prototype metric separately for acceptance.
* A finite jet cannot distinguish f from `f+A t^(N+1)/(1-t/s)` for arbitrary
  A and nonzero s. This rules out universal certification of radius,
  entireness, density or a sharp error budget from that jet alone. Diagnostics
  are empirical. The profile test is a sample criterion.

## Floating arithmetic and diagnostics

Balance the columns by a binary change of variable estimated from the first
and last occupied powers. For a pivot candidate v test each remaining row
against the corresponding entry of `|A| |v|`. A deficient column stops the
search for a denominator. The pivot spread is an indicator of conditioning.
A pole's warning flags distinguish a small Laurent coefficient and a nearby
numerator zero. The location uncertainty estimates numerical root error and
cluster spread. It cannot certify distance to a singularity of the germ.

For `u = κ D_z^J log τ + E(t)`, specify E as a polynomial in the local
coordinate. Integrate `R^J (u-E)/κ` J−1 times with zero constants to obtain
`w = D_t log τ`. Starting at τ₀ = 1, convolve w with τ and divide coefficient
k by k+1. Retain the polynomial through N+J, trimming only an unresolved
terminal run in floating point. A nearly stationary ratio of non-negligible
tail terms triggers a density warning. The default read throws at or beyond
the inferred obstruction. Finite-order entire functions, sparse jets and
slowly varying ratios can defeat this diagnostic.

Use the [directional profile](kernel-read-domains.md) and compensated
Horner when the radius analysis indicates a cut. Repeated roots are
polished against the derivative of order one less than the multiplicity.
For a putative k-fold root the proposal radius is proportional to
`(k! |δq| / |q⁽ᵏ⁾|)^(1/k)`. This comes from balancing the constant
perturbation against the first surviving Taylor term. Test the lower
derivatives at the proposed centre. For a rational model a difference
`c t^L/q²` corresponds to a denominator perturbation `c t^L/p` by
linearising in q. For tau invert the derivative weights of the predicted
tail and compare against an order-two envelope over the last window.
These estimates include root-finder roundoff. Weak residue and close
zero flags remain visible even if a separate coefficient fit supports
a genuine weak pole. Alternating chains of at least three pole-zero
pairs are represented by a cut. Any of these finite-data classifications
may be inconclusive.
