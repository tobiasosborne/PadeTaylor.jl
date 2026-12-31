# ADR · Exact signs: a filter, then algebraic numbers

Accepted 2026-12-31.

Every predicate is the sign of an expression in the data. Floating-point data are
read as the binary fractions they are. Each predicate is written once, over a ring
with a sign, and evaluated in stages:

1. `Approx`: Float64 with a running error bound (derived in `numbers.jl`, tested against exact
   evaluation, not proved in Lean). If the sign is certain, done.
2. Exact numbers. Crossings of circles and lines have coordinates in a quadratic
   extension of the rationals. `Surd` keeps `a + b√d` and finds its sign from
   signs in the ring below (`surd_neg_iff`, `surd_pos_iff`); surds nest. No root
   is computed. Crossings with a Bernstein ellipse are real roots of a rational
   quartic: `AtRoot` isolates the root by a Sturm sequence and decides zero with a
   gcd.

`Root(q)` lets a radius be `√q` with `q` rational, as for critical lattices.
Coordinates cannot be irrational. The equilateral lattice itself is therefore
not an input; lattices within any distance of it are.

**Consequence.** No answer depends on a tolerance, and there is no length in the code.
The cost of exactness is paid in degenerate cases only.

**The order of points on a circle**, needed to list exposed arcs, is found from rational
enclosures of growing precision. That ends, because equal points are first merged
exactly. `BigFloat` is not used for it: before Julia 1.11 its precision belongs to the process,
so another thread could change it half way.

**Rejected.** Interval arithmetic with growing precision for the signs: it does not end on
a true tangency. General algebraic numbers from a library: a dependency, for degrees
that never exceed four here.
