# ADR 0003 · Problems sit between series and jets

Accepted 2026-12-31.

A jet is computed from an equation, so `src/problems/` (what an equation is, how
its right-hand side becomes a tape) comes before `src/jets/` (how a tape or an
opaque function becomes coefficients). The order of the layers is
`series → problems → jets → approximants → …`. The Lean modules follow the
concepts and not this order: the tape is in `PadeTaylor.Jets.Tape`, because the
theorem that matters about it is that it has one formal solution.

The jets layer takes a centre, a state and a scale, and returns `Series`. It
knows no germ and no chart. A `Germ` will supply the first two and a `Chart`
the third, and keep the result.
