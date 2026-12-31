# Read the local error in the direction of the query

A kernel supplies one error estimate E(t) in the local parameter. The read
and germination domains use different sublevels of this same function.
A connected read along a ray stops at its first exit. Thus the domain
contains t precisely when E(st) ≤ tol for every real s in [0,1]. It can
exclude an isolated pocket of apparent accuracy behind a pole. Supply a
direction to `radius_at` for that first exit. Without a direction the
answer is a centred disc on which a bound of the estimate stays below tol.

## One rule for the missing terms

Every kernel reads its jet in order, and order k brings one innovation v_k,
the part of the coefficient that the lower orders did not predict:

| Kernel | v_k |
|---|---|
| Taylor | the coefficient u_k |
| tau | the coefficient τ_k |
| Padé | d/‖q‖² of the entry below [m/n] on the staircase [j+o/j], [j+o+1/j], o = m−n, with contact through order k−1. Here d is the first coefficient of qf−p that does not vanish, at order k, and q(0) = 1 |

The Padé entry is chosen because its error starts with d tᵏ/q². Lean
`PadeTaylor.Approximants.Pade.adjacent` proves the cleared identity for two entries.

**Assumption.** |v_k| has a log-concave envelope, and in every five consecutive
orders at least one innovation touches it.

**Rule.** Take the least line above log|v_k| at the centre of the last ten orders. Its
value at the first missing order is the forecast A and its slope the rate ρ of the
rest, so the tail is at most A r^(N+1)/(1−ρr). Lean
`PadeTaylor.Approximants.Tail.tail_le` proves this from the assumption: one contact in the
right half of the window suffices, and the line need not know which it is.

The rule has no threshold, so a lane of size ε between large terms never looks like the end
of the series. This was the defect of the former set of detectors (occupied lattice,
two-mode fit, geometric gaps): near a centre of symmetry they took ε, ε², … for the decay.
Logarithms split off the integer exponent, so a binary change of scale changes no comparison.

**When the assumption fails.**

* Nothing on the left of the centre of the whole record: the forecast is `Inf`, and `radius_at`
  and `read_domain` throw `UnboundedTail`.
* A window with an empty side doubles. If nothing is left of the whole right half, the
  series counts as ended. Zeros are then the only evidence, and a series with growing gaps
  such as Σ z^(4^k) gets no tail. **No finite jet can tell it from a polynomial.** This is the
  one silent case.
* Innovations that fluctuate by more than the envelope allows, such as those of exp(sin 2z)
  in the Padé table, give an estimate too small by up to the fluctuation, there a factor 20.
* Innovations that fall in steps give one that is too large, by up to a step. Entries of functions with fast
  convergence come in pairs or triples of equal size. This is where the factor 100 of `DESIGN.md`
  §3 bites: 2¹⁴ per pair for exp(1/(1.2−z)) at 256 bits.

The large coefficients of Painlevé I near a centre with u = u′ = 0 are five orders apart, which
sets the constant. Of the 860 rows of the study 61 fail with 4, 38 with 5 and 44 with 6. Longer
periods, such as those of a function of z⁶, leave one half of a window empty and double it.

## What enters the record

*Tau.* A coefficient below the rounding error of its own convolution sum carries no
information and enters as zero. Otherwise the line continues the noise, whose radius
is that of the nearest pole, and the kernel cannot read beyond it.

*Padé.* Berlekamp and Massey's recurrence visits the staircase in O(N²). A
denominator more than ten times larger than the last sound one has a spurious
pole next to a zero, which numerator and denominator share. The residual of the last sound
denominator at the current order is recorded instead. A size that lasts five orders is
accepted. If the entry [m/n] itself is unsound, its tail is at least the largest
residual of the last sound one so far, by the triangle inequality.
Three halves of the forecast allow for the second missing term.

*Rounding.* Perturbing the contact equation gives `q δp − p δq = trunc_N(q² δf)`. Consequently the
first discarded coefficient has a roundoff scale from the convolution of q² with the envelope of
the jet. The recurrence and the pivoted solve give the same entry in exact arithmetic. The
first term of their difference measures what rounding does to it. If this exceeds both the
forecast and ten times the noise, a weak pivot has spoilt one of them: solve every entry of the
record afresh, and measure the entry's sensitivity by a solve with every coefficient moved by one
unit in the last place of the envelope.

*The centre.* A value computed along with its derivatives inherits their rounding. The same
line, taken over the first ten orders and continued to order zero, gives its size.

All pointwise estimates have the form `A(r)+B(r)/|q(t)|+C(r)/|q(t)|²`
with nonnegative nondecreasing weights and r=|t|. These are estimates.
`evaluation_error` separately bounds the forward rounding
at a fixed point with the stored coefficients held exact.

## The disc

Let G be the Taylor polynomial of 1/q of degree K. Then qG = 1 − t^(K+1)s with a polynomial s of
degree below n. Where |t^(K+1)s| < 1, q has no zero and 1/|q| ≤ |G|/(1−|t^(K+1)s|). Sums of the
moduli of the coefficients turn this into one increasing function of the depth, exact for a
single pole. One root search on it gives the disc. K grows with log‖q‖.

## The ray

March outward in cells. On a cell expand q to eight terms about the middle, and bound the rest by the
moduli of the coefficients. Two tests clear a cell. Either the least |q| on the cell with the
weights of its far end keeps E below tol. Or bound the logarithmic derivative of |q| along the ray by
L ≥ 0 from above. The tail grows at least at the relative rate g = (N+1)/r − 2L. The numerators of the
rounding terms F are products of majorants B with positive coefficients, for which rB′/B never
decreases. With κ its value at any earlier depth, F falls at most at the rate h = 2L − κ/r. If
h ≤ 0 ≤ g then E increases. Otherwise it increases wherever the tail exceeds h/g
of F, and elsewhere it is at most A + (1+h/g)F. If this is below tol, the value at the far end
decides, and no subdivision towards the edge is needed.

One expansion costs about two reads. A ray needs a new one for each pole it passes at a
distance below its own depth, since the expansion about one point does not converge past
it. Hence no bound of ten reads holds uniformly: `in` costs at most ten on rays that
pass one or two poles, and up to about thirty past four of them or along a complex cut. Inside the disc it is one comparison.

These extrema are subject to floating-point rounding. This is not interval
arithmetic or a certificate for the underlying function.

## Features

A pole or zero carries two flags. It is *extrapolated* if the estimate one resolution
length ρ = r/(N+1) before it, times the factor ten allowed for reads, exceeds the size of the
feature there: |lead|/ρˡ for a pole of order l, |c|ρᵏ for a zero of order k with leading
coefficient c. It lies beyond what the model can read, and its location is a hint. It is *uncertain* if its error estimate
does not bound its location: the estimate exceeds ρ, another root is within four times the
estimate, two Padé poles lie within 2ρ and may stand for one double pole, the order is
unresolved, or the density is suspect. A double pole that the table cannot resolve can also appear
as one simple pole nearby. The linear bound knows nothing of the other order, but it is then a notable
part of ρ, so a simple Padé pole is uncertain from ρ/10 on. Without either flag the error is meant to
contain the true location (99.6 % of 1,009 double poles, all of 1,532 simple ones, and all of 3,486 zeros of τ on
random functions, `research/evidence/c3/tails/features.txt`).

For tau the error includes the rounding of the jet. A relative error of the coefficients u_j multiplies
τ by exp(∬δu/w), and beyond the nearest pole this moves zeros of τ far more than the rounding
of the evaluation does.

The poles standing for a cut move with the order, so a pole without flags is never part of a
cut. The rows of poles of tan z and other periodic functions were reported as cuts before.
A cut whose distance the jet does not show, and before which the estimate exceeds the value, is extrapolated.

Growth may place a chart by poles without flags, may use extrapolated ones to choose a
direction, and must not use uncertain ones.
