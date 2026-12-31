# Capabilities

What the package is meant to do, and what is on `main`.

| | Capability | What it is | State |
|---|---|---|---|
| C1 | Series | Truncated power series arithmetic and coefficient recurrences | merged |
| C2 | Jets | Taylor coefficients of a solution, from a problem and a germ | merged |
| C3 | Kernels | Taylor, Padé and tau approximants built from a jet | merged |
| C4 | Geometry | Domains, depth, a spatial index, an exact test that discs cover a target | merged |
| C5 | Charts and atlas | Charts, the atlas and the calculus of charts | Lean merged; Julia not started |
| C6 | Growth | `cover!`: growing an atlas over a target | not started |
| C7 | Error budgets | Inherited error along lineages; verification of an atlas | not started |
| C8 | Spines | Boundary-value charts between two germs | not started |
| C9 | Asymptotic charts | Charts from expansions at infinity | not started |
| C10 | Dispatch | Choosing a chart maker for each region | not started |
| C11 | Sheets and monodromy | Multivalued solutions | not started |
| C12 | Algebraic curves | Atlases of algebraic functions | not started |
| C13 | Validated charts | Error bounds that are theorems | not started |
| C14 | Performance | Threaded growth, fast reads | not started |
| C15 | Painlevé library | The six equations and their named solutions | not started |

## Defects reported on what is merged

Found by reviewers before the merges. None has been checked on `main` by
running it.

- Jets: integer weights overflow before entering the number field
  (`u⁽²¹⁾ = 1` over `Rational{BigInt}` is wrong at degree 21).
- Jets: `u^64 * v^63` at state `(2.0, 0.5)` throws a false overflow, and a unit
  clamp returns 1.0 instead of 2.0 at exponent 2^41.
- Jets: a right-hand side with a `Float64` specialisation gives a wrong
  coefficient, and a reused workspace gave a wrong jet.
- Kernels: the Taylor and tau error profiles gave false reads on nearly
  symmetric jets. `research/evidence/c3/tails/README.md` reports none after the
  fix that was merged.
- Geometry: review found four ways to get a false "covered".
  `research/evidence/c4/README.md` describes them as fixed before the merge.
