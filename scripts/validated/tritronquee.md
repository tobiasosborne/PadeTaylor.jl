# From the asymptotic condition to the first real pole and pole-free sector of PI

Run `scripts/validated/prove-tritronquee` from the checkout. Julia writes a
Lean file of integers and proofs into a temporary directory. To retain it,
run `scripts/cap julia scripts/validated/tritronquee.jl > /tmp/CheckedTail.lean`
and check with `../scripts/cap lake env lean /tmp/CheckedTail.lean` inside
`lean/` after building the target in the script.

The statement [TritronqueeDigits](../../lean/PadeTaylor/Validated/Tritronquee.lean)
quantifies over real meromorphic solutions of u″ = 6u² − z. At z = 6r² as
r → +∞ the hypotheses are eventual regularity, u+r = O(r⁻⁴), and
12r u′+1 = O(r⁻⁵). No threshold, constants, pole locations or finite
data are given. Existence of such a solution is a separate problem.
The certificate proves

* regularity on the entire nonnegative real ray, the values and derivatives
  in PLAN V4 to absolute error 10⁻⁵⁰ at zero, and regularity on the full
  closed disc of radius 1/4 (stronger than the half-disc in the statement),
* a real pole within 10⁻³⁰ of −2.384168769568816639299145852449
  and analyticity at every real point to its right,
* regularity on the entire open sector |arg z| < 4π/5, including zero.
  The [compact certificate](tritronquee_sector.md#closing-the-compact-part-with-integers)
  starts at the same origin enclosure. The [exterior proof](tritronquee_transport.md)
  starts separately from the ray hypothesis. The final theorem is
  `PadeTaylor.Validated.Tritronquee.sector`.

## Energy enclosures

Compare u and v=u′ with m and w=m′. Where m is negative use
E=(v−w)²−12m(u−m)². With residual d=w′−6m²+z one has

    E′ = −12w(u−m)² + 2(v−w)(6(u−m)²−d).

This avoids exponential amplification from the large linear coefficient.
At the boundary E=R² it suffices to prove (E−R²)′>0 for propagation to
the left. The continuation argument includes regularity in the invariant.
The bound on u excludes a pole at any closed endpoint by meromorphicity.

For the tail use a polynomial in S=(5/(2r))⁵ times −r. The polynomial
residual has an exact factor S⁴¹. The radius includes an arbitrarily
small positive multiple of 1/r to start the inequality at an unknown
point far enough out. Propagate first, then remove that multiple. The
result at 75/2 starts fifty real polynomial arcs of length 3/4. The
radius allowance at each join covers the rounding of both polynomials.
At zero a separate radial argument bounds |u| and |u′| simultaneously.
From zero to −3/2 use (v−w)²+(u−m)² and a growing radius, since m now
crosses zero. The same packed-integer polynomial check as in the
[PI box](painleve_box.md) controls every residual.

## Bracketing the first pole

Take two trial positions −3/2−r differing by 2·10⁻³⁰, set s=z+3/2+r
and t=s/r. Use Y=1/s²+s² A(t) for 0<t≤1. Its residual simplifies to

    Y″−6Y²+z = t² A″ + 4t A′ − 10A − 6r⁴t⁴ A² + rt − (3/2+r),

with the derivatives of A taken in t. An approximate Laurent series
with a fitted free coefficient supplies two trial polynomials of degree
200. No convergence or pole assumption is needed for these trials.
Replace 3/2+r in the last term by a common rational with 50 decimal
places. The kernel checks that each resulting polynomial is uniformly
bounded by 10⁻⁴⁰. Restoring the two constants gives opposite strict
residual signs. It also checks the endpoint inequalities against the
arc at −3/2 by clearing denominators.

While regular on the negative interval the solution is positive by
convexity and the endpoint slope. For the nearer pole let g=Y−u, for
the farther g=u−Y. Both have g>0 and g′<0 at the right endpoint and
g″≥0 while g≥0. Backward comparison therefore preserves the inequalities.
Regularity through the farther point L would imply
1≤(z−L)²(u+1/2) down to L by the lower barrier, impossible at L.
Take the rightmost singularity in the compact interval. Were it to the
right of the nearer point, the upper barrier would keep u bounded as
it approached, again impossible. This proves both the enclosure and
the order of encounter on the real axis.

The final theorem uses only Lean's kernel reductions on the supplied data
and the library axioms listed by `#print axioms digits`. Julia, the
high-precision pole estimate and the coefficient fitting do not enter
the trusted computation.
