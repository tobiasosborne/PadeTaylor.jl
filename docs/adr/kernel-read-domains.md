# Read the local error in the direction of the query

A kernel supplies one error estimate E(t) in the local parameter. The read
and germination domains use different sublevels of this same function.
A connected read along a ray stops at its first exit. Thus the domain
contains t precisely when E(st) ≤ tol for every real s in [0,1]. It can
exclude an isolated pocket of apparent accuracy behind a pole. Supply a
direction to `radius_at` for that first exit. Without a direction the
answer is the largest centred disc in the sublevel set.

For neighbours [m/n] and [m+1/n−1] the contact equations kill every term
of the cross difference through N=m+n. The product degrees are at most
N+1. Therefore the difference is `c t^(N+1)/(q q̃)` wherever defined.
Lean `PadeTaylor.Approximants.Pade.adjacent` proves the cleared identity.
For the normalised equations Aq=−f, adjusting the coefficient vector by
a multiple of A⁻¹e₁ zeros its last component. The missing equation becomes
the new numerator's leading coefficient. The product gives one cross
coefficient, of magnitude `|qₙ|²/|(A⁻¹)ₙ₁|`. On the other side the new
last denominator coefficient comes from bordering A with the preceding
row and next column. The magnitude is `|pₘ|²/|Schur pivot|`. A single
row-pivoted solve with an extra row and two right hand sides supplies
both. Singular pivots return to the homogeneous column algorithm.

The profile uses `|q(t)|²` for the denominator product, an approximation
that preserves the directional amplification. Perturbing the contact
equation gives `q δp − p δq = trunc_N(q² δf)`. Consequently the first
discarded coefficient also has a roundoff scale from the convolution of
q² with the absolute input errors. The model uses a termwise majorant
plus a data term and conditioning of the two polynomial evaluations.
These are estimates. `evaluation_error` separately estimates a forward
rounding bound at a fixed point with the stored coefficients held exact.

Before taking ratios, detect an occupied lattice via the gcd of differences
of significant indices. Significance is relative to nearby terms after
binary equilibration. Only confirmed symmetry gaps are projected to zero,
and exact fields retain every coefficient. Use the first unobserved
occupied power, comparing wider table neighbours when the adjacent ones
coincide. A defective entry instead exposes the first missed term in the
given jet. Taylor and tau use recent and longer secants. For tau the
derivative weights and division by τ enter separately.

All pointwise estimates have the form `A(r)+B(r)/|q(t)|+C(r)/|q(t)|²`
with nonnegative nondecreasing weights and r=|t|. Before the first zero,
the maximum modulus principle applied to 1/q places the maximum over
the disc on its boundary. Schur reduction detects an enclosed zero.
On an angular interval the error of linear interpolation of q is bounded
by the squared interval length times `Σ k² |qₖ| rᵏ / 8`. Subdivide arcs
whose chord bound cannot exclude a smaller modulus. On a segment use the
analogous bound with k(k−1) and test the left half first. These numerical
extrema are subject to floating-point rounding. This is not interval
arithmetic or an analytic certificate for the underlying function.

## Forecast uncertainty

The support test uses a relative square-root precision threshold.
It can remove genuine small components, so the profile charges the
absolute sum of the removed terms evaluated at the query depth. An
observed arithmetic progression of occupied indices predicts the next
occupied power. If three successive gaps are exactly geometric, continue
their ratio. Otherwise, when the last gap has already failed to repeat,
start at the first unknown index. No such forecast determines the future
of a lacunary jet. For dense Taylor tails also estimate the next term
by fitting two exponential modes to four samples. Combine that prediction
in quadrature with the slope prediction. The independent audit includes
cases where this still fails.

A small residual alone locates a root of a polynomial. For a zero of the
model of multiplicity k, divide the factor-ten uncertainty of the value
by the modulus of the local kth divided derivative and take the kth root.
For poles use the reciprocal perturbation described in the companion
kernel decision. Restrict confident interpretation to the first observed
obstruction. Further zeros and poles remain visible as unresolved
extrapolations, except for an exact rational with degree slack. Store raw
residue and proximity warnings even when a consistent coefficient fit
supports a genuine small pole.
