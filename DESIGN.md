# Design

> A solution is an **atlas of charts**. A chart is one local approximant that
> owns its centre, scale, trust radius, error estimate and sheet label, and
> can be evaluated at any `z`.

Everything in this package follows from that sentence.

| Question | Answer in this design |
|---|---|
| What is solving? | Growing an atlas until it covers what was asked, to tolerance. |
| What is evaluating? | Reading the chart the point sits deepest inside. |
| Where are the singularities? | Where the owning chart says they are. |
| Why trust it? | Charts agree where they overlap, within their stated errors. |
| What is a method? | A way of making a chart. The atlas does not care which. |

The package is a general engine for analytic objects that are only known
locally: solutions of ODEs in the complex plane (including through and around
their poles), multivalued solutions and their Riemann surfaces, algebraic
functions, and whatever else can be presented as local approximants that agree
on overlaps. Padé approximation of a Taylor jet is the first chart maker, and
the reason for the package name. It is not the only one.

This document fixes the concepts and the invariants. Names of functions may
change through an ADR in `docs/adr/`. The concepts may not change without the
owner's agreement.

## 1. Vocabulary

**Base.** The space where points live. In the first release the base is the
complex plane. Later it is a punctured plane (fixed singularities removed), or
the `x`-sphere of an algebraic curve minus its branch points.

**Problem.** What makes a function a solution: an ODE `u⁽ᵈ⁾ = f(z, u, …)`, a
system, an algebraic relation `P(x, y) = 0`. Mathematically a problem defines a
sheaf `𝒮` on the base: `𝒮(U)` is the set of *meromorphic* solutions on the open
set `U`. Meromorphic, because a Padé or tau chart contains poles, and no
holomorphic solution exists on a disc that contains one.

**Germ.** A point, a state, an error estimate for the state, and a sheet. The
state is whatever the problem needs to pin the solution down near the point:
`(u, u′, …, u⁽ᵈ⁻¹⁾)` for an ODE of order `d`, a root `y₀` for an algebraic curve.

**Jet.** The Taylor coefficients of the solution at a germ, in the scaled local
parameter `t = (z − c)/R`. The problem turns a germ into a jet.

**Approximant.** A function of the local parameter built from data: polynomial,
rational (Padé), quotient of an entire `τ` series, Chebyshev interpolant,
truncated asymptotic series, or a closed form.

**Chart.** Coordinate (the local parameter) + approximant + error profile +
the germ it was built from + provenance (who made it, from what) + sheet.

**Maker.** A procedure that produces a chart.

- *Continuation*: germ → jet → kernel (Padé, tau, Taylor). Needs one germ.
- *Spine*: a boundary-value solve along a segment between two germs.
  Its error does not pass through a single initial state, so it works where
  continuation is ill-conditioned.
- *Asymptotic*: an expansion at infinity valid in a sector. Needs no germ.
- *Oracle*: a closed form, or an external solver, wrapped as a chart.

**Atlas.** A set of charts for one problem, with a spatial index and a glue
graph. Its invariant is that the charts **match**: they agree on overlaps.

**Cover.** The union of the read domains of the charts at the atlas tolerance.

**Owner.** The owner of `z` is the chart in which `z` has the least depth
(`depth = 0` at the centre, `1` at the edge of the chart's natural disc).

## 2. The calculus of charts

The structure is the standard one for sheaves. It is stated here because the
code implements it operation for operation and the Lean development proves it.

**The category of charts.** Objects are pairs `(U, s)` with `U` a connected open
set of the base and `s ∈ 𝒮(U)`. There is a morphism `(V, t) → (U, s)` when
`V ⊆ U` and `s|V = t`. This is the category of elements of `𝒮`.

**Rigidity.** If `U ∩ V` is connected and `s`, `t` agree near one point of it,
they agree on all of it (identity theorem). Discs have convex, hence connected,
intersections. So a chart is determined by any one of its germs, and a chart
made by continuation from a germ of its parent matches the parent automatically.
In general, check one germ in each connected component of the overlap.

**Gluing.** A matching family `{(Uᵢ, sᵢ)}` glues to exactly one section on
`⋃ Uᵢ`. So an atlas is *one chart, presented by pieces too big to hold in one
approximant*. Reading by ownership evaluates the glued section. For a matching
family the choice of piece does not matter.

**Defect.** `δᵢⱼ = sᵢ − sⱼ` on `Uᵢ ∩ Uⱼ` is the Čech coboundary of the family.
The atlas invariant is `δ = 0`. Numerically each chart carries an error profile
`eᵢ(z)`, and the invariant becomes the falsifiable inequality

    |sᵢ(z) − sⱼ(z)| ≤ eᵢ(z) + eⱼ(z)      on every overlap.

A violation means one of two things: an error estimate is dishonest, or the two
charts are on different sheets.

**Sheets and monodromy.** When continuation around a loop does not return the
germ it started from, two charts can have overlapping discs and different
values. They are different objects over the same region of the base. The glue
graph has an edge only between charts that overlap *and* match. That graph (the
nerve of the atlas) is a combinatorial model of the Riemann surface of the
solution. A connected glue graph gives one section on the base only if no two
of its charts disagree over a common point. Monodromy appears when a loop in
the base lifts to a path in the graph whose end charts lie over the same region
and disagree. A chart's sheet label is the homotopy class of its lineage in the
punctured base.

**Functoriality.** Three kinds of map act on charts, chart by chart, and
commute with restriction and gluing, so they act on atlases.

| Operation | Meaning | Examples |
|---|---|---|
| `restrict(chart, V)` | the morphism `(V, s|V) → (U, s)` | shrinking to a tighter tolerance |
| `pullback(φ, chart)` | `(φ⁻¹U, s ∘ φ)` for a holomorphic `φ` | rescaling `z ↦ λz` (scale covariance), `z = exp(ζ)` to open a logarithmic branch point, a local uniformiser at an algebraic branch point |
| `map(Φ, chart)` | `(U, Φ(s))` for a morphism of sheaves `Φ` | differentiation, `u = −(log τ)″`, Bäcklund and Miura transformations |
| `glue!(atlas, chart)` | add an object, checking it matches | every maker's output goes through this |
| `merge(A, B)` | glue two atlases that match on their common support | joining independently grown regions |
| `compare(A, B)` | the defect between two atlases | verification by building twice |
| `nerve(atlas)` | the glue graph | sheets, monodromy, lineage |

**Laws**, each a Lean theorem in exact arithmetic and a property test with
tolerances in Julia: `restrict ∘ restrict = restrict`; `pullback(φ ∘ ψ) =
pullback(ψ) ∘ pullback(φ)`; `pullback` and `map` commute with `restrict`;
gluing a matching family and restricting returns the pieces; ownership is well
defined on a matching family. Two atlases *agree* when their defect vanishes on
the common support. This is an equivalence relation on atlases with the same
cover. Agreement on common support alone is not transitive.

**Numerical semantics.** A numerical chart is an exact chart thickened by its
error profile. `restrict` never increases the error. `pullback` transports the
profile. `map(Φ)` multiplies it by a local Lipschitz bound of `Φ`.

## 3. The error model

A chart made by continuation is wrong at a read point `z` for three reasons.

1. **Inherited.** Its germ is off by `δ`, so it approximates a neighbouring
   solution. The effect at `z` is `‖Φ(z ← c)‖ δ`, with `Φ` the variational flow.
2. **Truncation.** The approximant differs from the solution through its germ
   by a profile `e(ρ)` that grows with depth `ρ`.
3. **Rounding.** Conditioning of the kernel and of the evaluation.

There is **one error profile and two tolerances**. The *read* tolerance is what
the user asked for. The *germ* tolerance is much tighter, because a germ's error
is inherited by every descendant. A chart's read domain and its germination
domain are the sublevel sets of the same profile at the two tolerances. A
child's inherited error is `‖Φ‖ δ + e(ρ(w))`.

Tolerances are relative to a problem scale for `u`, taken from the seed chart
unless given. There are no absolute constants anywhere in the core.

When the best available germ for a region has predicted inherited error above
the budget, continuation is the wrong maker there. The atlas dispatches to a
maker whose error does not pass through a germ (spine, asymptotic chart). This
replaces any heuristic detection of "smooth regions".

**Honesty is measured.** On problems with exact solutions the estimate must
bound the true error within a factor of 10 at 99 % of sample points and must not
exceed 100 times the median true error. Building an atlas twice in different
ways and comparing is the reference a-posteriori estimator.

## 4. Growth

`cover!(atlas, target)` extends the atlas until the target (a point, a path, a
region, a set of points) is covered. It keeps a priority queue of proposals: a
place, a maker, the source chart or charts, the predicted inherited error and
the predicted gain in cover.

- **G1. No chart without gain.** A chart is added only if it extends the cover
  of the target.
- **G2. Germs only where the source is at germ tolerance.**
- **G3. No step size.** A chart's scale is read from its own jet. All geometry
  is in units of that scale.
- **G4. Stay clear of what the source already sees.** Placement prefers
  clearance from the singularities reported by the source chart.
- **G5. Least inherited error.** Among admissible sources choose the one
  predicting the smallest inherited error (a shortest-path tree; greedy
  settlement needs a cost that is isotone and never decreases along an edge).
- **G6. The read domain comes from the error profile**, never from a fixed
  multiple of the scale, and a child placed on the germination boundary must be
  able to extend it.
- **G7. Deterministic.** No random numbers. Bit-identical results for any thread
  count.
- **G8. Honest termination.** The result says what is covered (by an exact
  geometric test, not by probing) and why each uncovered part is uncovered.

The random path network of Fornberg and Weideman is kept only as a baseline
strategy for comparison.

## 5. Architecture

Layers, lowest first. A layer never imports a higher one.

| Layer | Contents | Knows nothing about |
|---|---|---|
| `series` | truncated power series arithmetic and coefficient recurrences | ODEs, charts |
| `problems` | ODE of order `d`, first-order systems, their tapes; later algebraic curves | germs, charts |
| `jets` | problem + germ → jet, in `O(n²)` | approximants, atlases |
| `approximants` | polynomial, rational, tau quotient, Chebyshev: evaluate, differentiate, locate singularities, estimate radius and error | ODEs, atlases |
| `geometry` | domains, depth, coordinates, spatial index, exact cover test | everything above |
| `charts` | `Germ`, `Chart`, error profiles, the makers | atlases |
| `atlas` | `Atlas`, ownership, reading, the calculus of section 2 | growth strategies |
| `growth` | proposals, frontier, strategies, targets, coverage report | specific equations |

Equation-specific knowledge (Painlevé equations, their `τ` densities, named
solutions, Bäcklund transformations) lives outside the core, in `lib/`.

Intended shape of use:

```julia
using PadeTaylor

eq   = ODE((z, u, du) -> 6u^2 + z; order = 2)    # u″ = 6u² + z
seed = Germ(0.0im, (0.0, 1.8518))
A    = Atlas(eq, seed; tol = 1e-10)               # an atlas with one chart
cover!(A, Box(-10 - 10im, 10 + 10im))             # grow it
A(2 + 3im)                                         # read it
poles(A); defects(A); compare(A, B)
```

### Engineering rules of the core

- **Scale covariance.** Solving a rescaled problem gives the rescaled answer to
  rounding. This is the naturality of `pullback` along `z ↦ λz` and is tested as
  such.
- **Generic arithmetic.** Every layer works over `Float64`, `BigFloat` and,
  where it makes sense, `Rational{BigInt}`. Exact rational arithmetic is the
  first test oracle.
- **Type-stable, allocation-free hot paths.** Making a jet, building an
  approximant and reading a point allocate nothing after warm-up.
- **Fail loud.** Typed exceptions with a suggestion. No `NaN`, zero or `nothing`
  as a failure signal. Reading outside the cover throws; a `try` form returns
  `nothing` for callers who ask.
- **No hidden state.** No globals, no random numbers without an explicit `rng`.
- **Few dependencies.** Standard libraries and `StaticArrays`. Each further
  dependency needs an ADR.
- **Policies are types, not keyword soup.** A maker, a kernel, a strategy and a
  tolerance are small immutable structs. Dispatch does the rest.

## 6. Evidence so far

A Python prototype (`research/prototype/`, float64, order-30 jets) tested the
central claims before any Julia was written. Details and reproduction commands
are in `research/prototype/RESULTS.md`. The prototype is evidence, not code to
port.

- **One step, Weierstrass ℘.** At a step equal to the distance to the nearest
  pole: Padé(15,15) error about `1e-12`, tau quotient about `1e-14`. Pole
  location from the same jet: Padé `5e-7` (a split root pair), tau `3e-16`.
- **Cover-driven front, ℘ on a 60 × 60 box (about 560 poles).** Deterministic,
  99.9 % or more covered, 5 to 9 charts per pole, median error `3e-14` and
  maximum `1e-11` with the tau kernel and germs taken within 0.6 radii.
- **G1 is necessary.** Without it the front cascaded toward poles (5,737 charts
  for 140 poles) and overflowed.
- **Chart scale adapts without a parameter.** On a Painlevé I solution the
  median chart radius fell from 0.93 near the origin to 0.59 at `|z| > 40`.
- **G6 is necessary.** With a read domain of 1.15 chart radii, none of 4,600
  points read within half a radius of their chart centre disagreed with the
  reference by more than `1e-6`, while 8 to 23 % of points read beyond 0.8 radii
  did. The same generous read domain made the front stall with a third of the
  box uncovered when germs were restricted to 0.4 radii.
- **Building twice is an honest estimator.** The disagreement between two
  differently built atlases reproduced the true error distribution on ℘ and on
  Painlevé I, quantile for quantile.
- **Not yet shown.** That the front beats a fine-stepped random path network in
  accuracy per chart on Painlevé I. With the prototype's crude radii it did not.

## 7. Deferred, with the seam that keeps them possible

| Deferred | Seam already in the design |
|---|---|
| Multivalued solutions, monodromy | sheet label on germ and chart; glue graph |
| Algebraic curves, Puiseux charts | chart coordinate is a type parameter; problems own `germ → jet` |
| Charts at infinity | coordinate `t = 1/z`; asymptotic maker |
| Validated enclosures | error profile is an interface; ball arithmetic is a number type |
| Equation libraries | `lib/`, depending on the core only through public API |

Not goals: solving from monodromy data, connection formulae, and competing with
Riemann–Hilbert methods for uniform accuracy at very large `|z|`. Those methods
are welcome as oracle charts.
