# Capability plan

The unit of work is a **capability**: something the package can do that it
could not do before, with measured evidence. A capability ships as Julia code,
the Lean statements and proofs of the mathematics it relies on, and numbers
that anyone can reproduce with one command. Nothing smaller is a task.

Status values: `open`, `in progress`, `review`, `done`. The orchestrator keeps
this file current. Evidence for a `done` capability is quoted in its row of
the results table at the end, with the command that reproduces it.

Acceptance numbers are floors. A worker who can show a floor is wrong (too lax
or impossible) says so with a derivation, and the floor changes by ADR. Nobody
relaxes a floor to pass.

## Layer 0 — the floor

### F0. Gate, ratchet and Lean project — `done`

The machinery that keeps quality from sliding, so that later work can move fast.

- `scripts/cap`: runs any command pinned to half the machine's cores.
- `scripts/gate fast|full`: Julia tests on the current release, package hygiene
  (Aqua), formatter check, `lake build`, `sorry` and `axiom` count, ratchet
  check. `full` adds the oldest supported Julia and the benchmarks.
- `quality/ratchet.toml`: every tracked metric with its direction. The gate
  fails on a regression. Tightening the file is how the floor rises.
- `lean/`: a Lake project with Mathlib pinned by revision, prebuilt cache
  fetched, one module per Julia layer, building clean.
- `.github/workflows/ci.yml`: the same gate, for when the owner pushes.

Acceptance: `gate fast` warm in under 90 s; each check demonstrated to fail on a
deliberately broken commit and the demonstration recorded in the journal; the
oldest Julia in `[compat]` is really run by `gate full`.

## Layer 1 — local analysis

### C1. Series — `review` (rejected once; fixes in progress)

Truncated power series over any field-like number type, with every operation
available both as a whole-series operation and as a coefficient recurrence
(produce coefficient `k` from lower ones), in place, without allocation.
Operations: `+ − × ÷`, integer and real powers, `exp`, `log`, `sqrt`, `sin`,
`cos`, derivative, integral, affine reparametrisation.

- Lean: each recurrence proved correct against `PowerSeries` in Mathlib
  (product, quotient, `exp`, `log`, power by the J.C.P. Miller recurrence,
  `sqrt`).
- Acceptance: exact agreement in `Rational{BigInt}` with closed-form
  coefficients (Bernoulli, binomial, Catalan); `Float64` and 256-bit `BigFloat`
  agreement to rounding; zero allocations; operation counts match the stated
  `O(n²)` formulae exactly.

### C2. Jets — `review` (rejected once; fixes in progress)

A problem and a germ give the Taylor coefficients of the solution, to any
order, in the scaled local parameter. Scalar ODEs of any order and first-order
systems. The right-hand side is an ordinary Julia function. It is traced once
into a tape of elementary operations, and coefficients are produced order by
order in `O(n²)` total. Opaque right-hand sides fall back to a doubling
iteration on whole series.

- Lean: the recurrence produces the unique formal power series solution;
  scale covariance of the jet.
- Acceptance: `u′ = 1 + u²` reproduces the tangent numbers exactly in
  `Rational{BigInt}`; `u″ = 6u²` matches the Weierstrass ℘ Taylor coefficients
  at five centres to 50 ulp; Airy against `SpecialFunctions`; tape and fallback
  agree to rounding on Painlevé I to VI; no overflow at order 60 for scales
  from `1e-150` to `1e150`; an order-30 Painlevé I jet in `Float64` allocates
  nothing and runs within 3× of a derived operation-count floor.

### C3. Kernels — `review`

Approximants built from one jet: Taylor polynomial, Padé `[m/n]`, and the tau
quotient for problems that declare a tau density. Each evaluates the function
and its derivatives, reports the singularities it sees with multiplicity,
estimates the radius of convergence and the type of the nearest singularity,
and provides the error profile of DESIGN §3.

- Lean: the Padé linear system implies the defining order condition; uniqueness
  of the reduced form; the tau identity `u τ² = τ′² − τ τ″` for `u = −(log τ)″`
  and its analogues for the other densities.
- Acceptance, on ℘ with a pole at distance `R`, order 30: at `|z − c| = R`,
  Padé within `1e-11` and tau within `1e-13`; at `1.25 R`, tau within `1e-11`;
  pole located to `1e-14` (tau) and to `1e-10` after polishing (Padé); a
  rational function of lower degree is reproduced exactly, with rank deficiency
  handled and not thrown; an entire function reports no singularity inside its
  read domain; the error profile passes the honesty test of DESIGN §3 on four
  closed-form problems.

### C4. Geometry — `review`

Domains (disc, box, sector, neighbourhood of a segment or polyline, Bernstein
ellipse), the depth function, coordinates (affine now, the interface for
others), a dynamic spatial index with expected `O(1)` point location, and an
**exact** test of whether a union of discs covers a target.

- Lean: the boundary-arc criterion (a connected target met by at least one disc
  is covered when every boundary arc of every disc inside the target lies in
  another disc); ownership is well defined and piecewise constant.
- Acceptance: the exact cover test agrees with dense sampling on `10⁴` random
  configurations including near-tangent ones, with every disagreement explained
  by a stated tolerance band; point location within 3× of a derived floor;
  insertion and query interleaved without rebuilds.

## Layer 2 — the atlas

### C5. Charts, atlas and the calculus — `in progress` (Lean side `done`; Julia side `open`)

The types of DESIGN §1 and every operation and law of DESIGN §2.

- Lean: the category of charts of a sheaf of analytic solutions; rigidity;
  gluing; ownership well defined on a matching family; the functor laws;
  equivalence of atlases.
- Acceptance: each law is a property test on closed-form charts; `glue!`
  rejects a non-matching chart with a typed error naming the defect; reading a
  point is type-stable and allocation-free; `10⁶` reads within 3× of a derived
  floor; `merge` of two atlases grown from different seeds of the same solution
  equals one atlas within the defects.

### C6. Growth — `open`

`cover!` with the deterministic front of DESIGN §4, for point, path, region and
point-set targets, with an honest coverage report. The Fornberg–Weideman random
path network as a baseline strategy in the same framework.

- Lean: termination, and coverage of a compact target under a lower bound on
  chart scale; optimality of the least-inherited-error tree for a cost that is
  isotone and never decreases along an edge.
- Acceptance: ℘ on a 60 × 60 box at tolerance `1e-10`: certified cover, every
  read within tolerance of the closed form, at most 8 charts per pole;
  Painlevé I near-tronquée (`u(0) = 0`, `u′(0) = 1.8518`) on an 80 × 80 box:
  two differently configured atlases agree to `1e-8` at 99.9 % of grid points
  and both agree with a 60-digit reference on a sample; bit-identical output
  for 1, 4 and 16 threads; a table against the baseline at equal chart count,
  reported whichever way it falls.

### C7. Error budgets and verification — `open`

Variational sensitivities from the same jet machinery, inherited-error
accounting along lineages, the `verify` report (defects, residuals, comparison
of two builds), and the calibration study that makes the error profile honest.

- Lean: the lineage error bound from the one-step bound.
- Acceptance: the honesty test on ℘ and on Painlevé I against a 60-digit
  reference over whole regions, not only single charts.

## Layer 3 — other makers

### C8. Spines — `open`

Boundary-value charts: Chebyshev collocation with Newton iteration along a
segment or polyline between two germs, adaptive in degree, with a Bernstein
ellipse as read domain. The atlas uses a spine where continuation exceeds its
error budget.

- Acceptance: the Painlevé I tritronquée and the Painlevé II Hastings–McLeod
  solution to `1e-12` against independent references, including off the real
  axis; a region that continuation alone gets wrong by more than `1e-6` is
  brought within tolerance by dispatch, with no user hint.

### C9. Asymptotic charts — `open`

Formal expansions at infinity derived from the equation, truncated optimally,
with the smallest term as error profile and a sector as read domain. They seed
tronquée solutions without initial data.

### C10. Dispatch — `open`

The planner: several makers with applicability and predicted error and cost,
chosen per proposal. This is the capability that makes "methods are ways of
making a chart" true in code.

## Layer 4 — beyond single-valued

### C11. Sheets and monodromy — `open`

Punctured bases, homotopy labels, the same-sheet relation, monodromy from
loops in the base lifted to paths in the glue graph (a closed walk in the graph
returns to the same germ, so it carries none). Oracles: hypergeometric
monodromy matrices,
the branching of Painlevé III, V and VI solutions.

### C12. Algebraic curves — `open`

Atlases of algebraic functions: Taylor and Puiseux charts, monodromy group,
genus, periods of differentials. Oracles: elliptic periods by the
arithmetic–geometric mean, known monodromy groups.

### C13. Validated charts — `open`

Ball arithmetic and majorant bounds, so that an error profile is a theorem.

### C14. Performance campaign — `open`

Threaded growth that stays deterministic, vectorised reads, and every hot path
reported as a ratio to a derived floor.

### C15. Painlevé library — `open`

`lib/Painleve`: the six equations, their tau densities, named solutions as
seeds, Bäcklund transformations as maps of atlases.

## Order

F0 first, alone or beside C1+C2. Then C1+C2 (one worker), C4 (one worker) and
the Lean side of C5 (one prover) in parallel. Then C3 and C5. Then C6 and C7.
Layers 3 and 4 follow in any order the evidence suggests. C1 and C2 may be
given to one worker as a single task. No capability is split further.

## Results

| Capability | Evidence | Reproduce |
|---|---|---|
| F0 | `gate fast` warm 36.5 s with 665 Lean declarations (limit 90 s); `gate full` 67.7 s, running Julia 1.13.3 and 1.10.0, tests with forced and default bounds checks, every Lean declaration replayed through the kernel, and the benchmark table (`horner30` 0.985× of its derived floor, `shifted_dot1024` 2.78×); 42 of 42 deliberately broken commits fail their check; a fresh worktree builds the Lean project with 0 Mathlib modules compiled. Reviewed twice by Opus: 12 and then 5 holes found and closed, among them benchmark floors that a case could fake. GitHub Actions never run. | `scripts/gate fast`, `scripts/gate full`, `scripts/gate selftest` |
| C5, Lean side | 665 declarations under `lean/PadeTaylor/{Charts,Atlas}/` audited and replayed through the kernel, 0 `sorry`, 0 non-standard axioms: the solution sheaf (holomorphic and meromorphic) as a Mathlib sheaf, the category of charts, rigidity for ODEs of any order, gluing, ownership, the restrict, pullback and map functors with scale covariance, defect, thickened charts and the lineage bound, nerve, continuation, monodromy of the logarithm. Reviewed by Opus: 36 mutations, all red. | `scripts/gate full` |
