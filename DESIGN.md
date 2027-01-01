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

## 1. Vocabulary

**Base.** The space where points live. In the first release the base is the
complex plane. Later it is a punctured plane (fixed singularities removed), or
the `x`-sphere of an algebraic curve minus its branch points.

**Problem.** What makes a function a solution: an ODE `u⁽ᵈ⁾ = f(z, u, …)`, a
system, an algebraic relation `P(x, y) = 0`. Mathematically a problem defines a
sheaf `𝒮` on the base: `𝒮(U)` is the set of *meromorphic* solutions on the open
set `U`. Meromorphic, because a Padé or tau chart contains poles, and no
holomorphic solution exists on a disc that contains one.
For a regular system with a holomorphic right hand side bounded by `M` on
a product of balls of radii `r` and `5b`, `Painleve.exists_holomorphic_ivp`
constructs a solution throughout the first ball when `M r ≤ b`. It stays
within `M |z − c|` of the initial state.

**Germ.** A point, a state, an error estimate for the state, and a sheet. The
state is whatever the problem needs to pin the solution down near the point:
`(u, u′, …, u⁽ᵈ⁻¹⁾)` for an ODE of order `d`, a root `y₀` for an algebraic curve.

**Jet.** The Taylor coefficients of the solution at a germ, in the scaled local
parameter `t = (z − c)/R`. The problem turns a germ into a jet.

**Approximant.** A function built from data: polynomial, rational (Padé),
quotient of an entire `τ` series, Chebyshev interpolant, truncated asymptotic
series, or a closed form. It carries its centre and scale and is evaluated at a
point `z`.

**Chart.** Coordinate (the local parameter) + approximant + error profile +
the germ it was built from + provenance (who made it, from what) + sheet.

A chart is a regular object in suitable coordinates. It contains a singularity
of the solution exactly when coordinates that are known exactly make the
solution regular there. There are three places to put them.

- *The target.* A meromorphic solution is a holomorphic map to the Riemann
  sphere. A Padé pair is that map in homogeneous coordinates, `z ↦ [P : Q]`,
  and a pole is the regular point `Q = 0`. A tau quotient is the same with `τ`
  entire. The only singular points of the representation are common zeros of
  `P` and `Q`, the spurious poles.
- *The source.* At an algebraic branch point the coordinate is a uniformiser,
  `z − b = tᵏ`, and the chart is centred on the branch point.
- *An explicit factor.* At a regular singular point with known exponents the
  chart holds the regular coefficients of `(z − b)^ρ logᵏ(z − b)`. Over the
  base its domain is a punctured disc with sheets.

An essential singularity, a natural boundary or a movable logarithmic branch
point admits no such coordinates. It bounds a chart's domain, is recorded as a
feature, and is approached in sectors.

**Maker.** A procedure that produces a chart.

- *Interpolation from data*. A finite Taylor record can determine a chart
  without an ODE. This is a constraint on the germ at the observation point.
  Distinct analytic continuations can match all the observations. A fitted
  chart can be read but has no germination domain. Additional hypotheses,
  such as positivity for a moment sequence, can give separate certificates.
- *Continuation*: germ → jet → kernel (Padé, tau, Taylor). Needs one germ.
- *Spine*: a boundary-value solve along a segment between two germs.
  Its error does not pass through a single initial state, so it works where
  continuation is ill-conditioned.
- *Asymptotic*: an expansion at infinity valid in a sector. Needs no germ. The equation and the leading term
  `c z^α` determine the series. They determine the solution where its neighbours oscillate along the ray.
- *Oracle*: a closed form, or an external solver, wrapped as a chart.

**Atlas.** A set of charts for one problem, with a spatial index and a glue
graph. Its invariant is that the charts **match**: they agree on overlaps.

**Cover.** The union of the read domains of the charts at the atlas tolerance.
The `geometry` layer's `Cover` type is the test behind it: a set of discs and a
target region, with the answer to whether the discs cover the target.

**Owner.** The owner of `z` is the chart in which `z` has the least depth
(`depth = 0` at the centre, `1` at the edge of the chart's natural disc).

## 2. The calculus of charts

The structure is the standard one for sheaves. It is stated here because the
code is to implement it operation for operation and the Lean development proves
it.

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

The distance is that of the value space (§3): absolute for a holomorphic
problem, chordal for a meromorphic one, so the inequality is a test through
poles too.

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

**Laws**, each a Lean theorem in exact arithmetic and, in Julia, to be a property
test with tolerances: `restrict ∘ restrict = restrict`; `pullback(φ ∘ ψ) =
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

**What the profile measures.** Errors are bounded on the regular data of a
chart: the coefficients of a polynomial, the cross-multiplied residual
`Q u − P` of a Padé pair, `τ` itself for a tau quotient. Every read is derived
from that bound, point by point. For a meromorphic problem the profile is the
chordal distance on the Riemann sphere at the problem scale `s`,

    e(z) ≥ |u − û| / (s √(1 + |u/s|²) √(1 + |û/s|²)).

Tolerances and estimates carry the unit of `u`, that is `s` times this distance, so a
holomorphic problem is the case `s = ∞`. It is the absolute error where `|u| ≲ s`. It stays small
through a pole, of the order of the error in the pole's position, because the
exact solution is uniformly continuous in this metric and in no affine one.
For a holomorphic problem the profile is the absolute error. The absolute and
relative errors of a read and the error of a pole's position are separate
read-outs of the same data. The absolute error is large near a pole: a
tolerance on it holds only outside a small disc about each pole, which the
chart can report (`pole_radius`). At the rim of a read disc the absolute error is up to
`tol · (1 + |u/s|²)`.

**How the parts are estimated.** For a pair the wedge `P Q* − P* Q` is polynomial data, and all
three parts are read from it.

- *Truncation.* The jet is taken eight orders beyond `m + n`, and the omitted terms are measured from
  those. Extrapolating the last orders of the pair understated them by up to 10. What they give is the
  majorant of a geometric tail, and where truncation is the larger part it is sharp: true over stated was the
  same at every depth, and reached 0.99 on the tritronquée in 256 bits. In Float64 the allowance for
  rounding had hidden that. So it is counted twice (`TRUNCATION`), for 1 % of the radius. In 256 bits true over
  stated is now at most 0.49 on the tritronquée and 0.27 on ℘.
- *Inherited.* A germ carries a factor of a covariance, whose columns are independent errors of the
  state. Each column is sent through the pair by a difference of jets, and the columns
  add in the mean square. Norm bounds `‖Φ‖ δ` multiply along a lineage and grew
  exponentially even where the solution is stable.
- *Rounding.* Coefficients add in the mean square, with eight units for the last steps of Horner's
  rule. The largest seen in 256,000 reads was 6.6.

A Float64 chart computes its jet and its pair in `Twofold` (32 digits), is read as that pair rounded to
Float64, and passes on 32-digit germs. So nothing but the germ tolerance limits what a lineage
accumulates. With Float64 germs the noise of a jet beyond the nearest pole is multiplied by
`(r/ρ)^(m+n)`.

**Certified continuation.** In the Painlevé library `CertifiedContinuation`
carries balls for both entries of a germ through `cover!`. On a disc
it substitutes an ordinary polynomial jet into the equation, clears
the denominators and bounds the polynomial defect. A Lipschitz bound
in a tube gives a Gronwall enclosure from the entire incoming error
and the integrated defect. Near a pole it works in a regular reciprocal
or inverse square root coordinate. A derivative test and a contraction
disc prove the pole count and the positional bound. Consecutive pole
charts can pass on the two regular coordinates directly. A reciprocal
chart bounds both its homogeneous read and the rounding of its scalar
reciprocal in the chordal metric. The resulting
bound holds along the whole lineage, conditional on the seed enclosure
and its sheet. This can require extra precision on long lineages.
[The proof](lib/Painleve/src/connection/certified.md) explains the
distinction between the enclosure and the covariance estimate above.
`certified_discrepancy` compares a scalar read or a pole position with
its enclosure and returns an interval for the ratio to the reported error.

There is **one error profile and two tolerances**. The *read* tolerance is what
the user asked for. The *germ* tolerance is much tighter, because a germ's error
is inherited by every descendant. A chart's read domain is the sublevel set of
the profile at the read tolerance. It is the chart's natural disc and contains
the poles the chart resolves; cover and ownership use it. The germination
domain is where the terms that the chart itself omits from the *state* `(u, u′, …)` meet the germ
tolerance in absolute terms. The error it inherited is not counted, since a smaller step does not reduce
it, and rounding is allowed up to a twentieth of the read tolerance. A germ needs a finite state, so this domain stays clear of poles, and
growth takes its germs at regular points. Both are parts of a
disc about the centre. A pole may lie on the segment from the centre to a germ, since the pair is
regular there. A child's inherited error is
`Φ δ + e(ρ(w))`.

The germ tolerance has to allow for what follows it. Neighbours of the rational solutions of
P III leave them like `exp(10 |Δζ|)`, so omitted terms of `1e-16` spend a read tolerance of
`1e-13` within a few charts. `1e-24` covers the boxes with about as many charts, as the
germ discs of a [22/22] pair shrink only by `(1e-8)^(1/45) = 0.66`. `1e-23` with [20/20] was at the edge: it
stalled when the estimate of what is omitted was doubled.

Germ tolerances are absolute, so they have to follow the size of the solution. At the first germ of
`q ~ k Ai(x)` in the tail, at `x = 20`, `q` is `1e-27`, and a tolerance of `1e-45` would leave 18 digits. So the way from
there to where `q` has its natural size is an atlas of its own, with a germ tolerance relative to the first `q` and
more bits. The same holds where a solution passes close to an unstable one: for `k² = 1 + e^E` with `E` very
negative, `q` follows Hastings–McLeod until its first pole and loses a factor `e^|E|`, which the first atlas has
to have in hand. With that, `E = -100` is as accurate as `E = 1`.

A problem may supply phase-space coordinates that are regular at a pole. For
the Painlevé equations these are Okamoto's; `u = 1/q²` in Lean's
`Validated/PoleCoord` is the case of a double pole. A germ may then be taken at
the pole itself.

Tolerances are relative to a problem scale for `u`, taken from the seed chart
unless given.

For a certified read in a regular disc, Lean's
`Approximants.Bounds.taylor_of_deriv` uses a circle bound on derivative `d`
and `N ≥ d` retained coefficients. At distance `r < R` its bound is
`M r^d (N-d)! / N! × (r/R)^(N-d) / (1-r/R)`.
`taylor_inexact` adds the propagated coefficient errors and `pade_inexact`
adds the evaluated rational residual. `quotient` allows uncertainty in both
parts and requires the denominator error to be strictly below the computed
denominator magnitude. The fitted tail alone supplies no such certificate.

When the best available germ for a region has predicted inherited error above
the budget, continuation is the wrong maker there. The atlas dispatches to a
maker whose error does not pass through a germ (spine, asymptotic chart). This
replaces any heuristic detection of "smooth regions".

**The series at infinity.** Neighbours of a solution `u ~ c z^α` leave it like `exp(±it)`, with
`t = C z^β` from the equation linearised at the leading term. The sum is cut at its least term. Its error is
stated as twice Olver's factor `√(πp/2)` times the first omitted term `|a|/|t|^p`, where `|Im t|` replaces `|t|`
beyond the Stokes lines `|arg t| = π/2`. On the tritronquée of P I the true error was up to 0.46 of that. So the
region where the series meets a tolerance has the form `|Im t| > r` there, with `r = log(1/tol)` and
a little more. It leaves out a strip about each ray `arg t = ±π`, which for a large disc is
narrow: a disc must be kept off these rays, and not only be tested at points of its rim.

**Conditions that a family shares.** Where neighbours differ by a real exponential along the ray, as about Hastings–McLeod
on both sides, the condition holds for a family of solutions. Its series is good for `|arg t| < π/2`, with the error
`a exp(-Re t) / √|t′|` of the member added to what is omitted; `a` is a bound given by the caller. So it gives charts out to infinity and no
germ. For Hastings–McLeod the germ comes from a boundary value problem between the two conditions. One germ, at the
origin, serves the whole plane: from it every lineage runs outwards, and errors grow once, as `exp(|t|)`, until a series takes
over or the pole field begins, where they stop to grow. With germs all along the real line, lineages left a sector and
came back, and a box of half width 40 was out of reach. From the one at the origin, 80 takes 83,578 charts
with an inherited error of `8e-15`.

**One member of a family.** A tronquée has a power of `z` at infinity along a ray and one exponential beyond it, and the power alone does not fix its
amplitude. The reference is the mean of the two tritronquées that the next rays on either side single out, since there
neighbours oscillate. Both are brought to the ray at a distance where `exp(-t₀)` is below the tolerance, a multiple of the decaying solution of the
linearised equation is added, and the sum goes in to the origin. Errors grow by `exp(t₀)` twice, so this takes three times the
digits. All of it follows from the equation, the power and the ray (`tronquee` in `lib/Painleve`).

**Solutions known otherwise.** A rational or classical solution can be evaluated anywhere from its closed form, but its neighbours
leave it by up to nine orders within one chart, so no single germ covers a large box. `Known` is a maker that takes germs from the
closed form. In a `Dispatch`, growth continues as long as the errors of germs are small and takes a fresh germ where
they are used up. `pii_rational(20)` on 40 × 40 takes 3408 charts, six of them fresh, and every read is within its stated error of the
exact solution. The rounding of such a germ has to be stated as its error. Declared as zero, it
gave reads of the Okamoto solution for `n = 8` that were 1400 times worse than stated.

**Curves of poles.** The poles `x_j(E)` of a family of solutions are analytic in the parameter `E` as long as the
solution exists, since the zeros of `τ` are simple and never meet. So a pole curve is a chart in `E`: a Chebyshev
interpolant through the poles of one atlas per node, with the error of its tail, which is singular only where the family is
(`1 + e^E = 1` or `0` for the Airy edge). Its read domain is an ellipse, so it can be read at complex `E`. The atlases are
independent. In BigFloat they should run in processes: 32 threads spent half of their time on each other's garbage.

**Where two makers meet.** Continuation from a germ of error `ε` near the origin is good to `tol` up to `|Im t| = log(tol/ε)`.
The series is good from `log(1/tol)` on. They overlap if `ε < tol²`, up to a constant. With 32-digit
germs `ε` is about `1e-28`, so `tol = 1e-13` is near the limit in Float64. The way of the lineage counts:
one that leaves the ray where both exponentials oscillate and comes back lets each of them grow once. An excursion
to `|Im t| = 9` cost a factor of 1000. So the first lineage follows the ray to the origin.

## 4. Growth

`cover!(atlas, target)` extends the atlas until the target (a point, a path, a region, a set of points)
is covered. The exact cover drives it: it names the points of the target that are still exposed on
the circle of each disc.

- **Where.** The next point lies on the chart with the least inherited error, as in Dijkstra's
  algorithm. So a region is entered along the lineage in which neighbouring solutions diverge least, and
  an unstable sector comes last. Breadth first, the rational solutions of P II and P III ended
  in thousands of charts of radius 0.001.
- **From which germ.** The nearest one that is clear of the poles, and of the zeros of what the
  equation divides by: `u` in `u″ = u′²/u + …` is regular at its zeros, but a jet from a germ close to
  one cancels. Clearance is measured by the largest disc nearby. Measured by the parent, a small
  chart next to a zero admits a smaller one still closer. Germs within 0.85 radii of the
  exposed point are tried first and the clearer ones farther off after them, since a chart is about as
  large as its neighbours and a far one does not reach the point. On a sheet of P VI, where poles and zeros of
  the divisors are dense, that left 22 charts built and not used, instead of 1214. On the real axis
  the order is by clearance alone: there the next germ may have to lie beyond a pole.
- **Small charts wait.** Where the last orders of a jet hold only rounding, its Padé approximant can have a spurious pole close to the germ.
  Then the chart, or only its germ disc, is far smaller than its neighbours, and growth from it creeps on in ever
  smaller steps until the inherited errors are used up. So a chart that covers the point but is 2.5 times smaller
  than its neighbours is taken only if no other germ nearby and no lower degree does better. Without this rule the Airy edge in
  Float64 stalled at about one energy in 50, which one depending on every other choice. With it none of 97 does.
  The first chart of an atlas is chosen in the same way.
- **With which degree.** The full one, and lower ones where that does not cover the point. Next to a
  single pole the last orders of a jet hold only rounding: 0.45 from a pole of P VI, [12/12] has
  radius 1.3 and [20/20] has 0.38.
- **With which maker.** The series, wherever it meets the tolerance with a little to spare, and not only
  where continuation is refused: its error passes through no germ and its discs are as large as the sector
  allows. The tritronquée on 200 × 200 has 112 charts from the series and 45,777 by continuation.
  Discs from the series shrink to nothing at the edge of their region, so there continuation comes first.
- **What enters.** A chart that covers the point, or else the one that comes closest to it and extends the
  cover. A chart whose inherited error takes a quarter of the read tolerance does not enter: there another
  maker is needed (§3).
- **On many cores.** Growth goes in rounds. A round takes up to 1024 exposed points in the order above, more
  than 1.5 radii apart and with inherited errors within a factor 10 of the least. Their charts are built
  at the same time against the atlas as it was, and enter one after the other in that order. A chart whose
  point an earlier chart of the round has covered is dropped. The limit of a round is an argument of
  `cover!`, and the number of threads is not used, so the atlas is the same on one core and on 32. The
  charts built and not used were 0.5 % on ℘ over 60 × 60 and 1.4 % over 100,000 poles. The factor
  10 matters: without it the rational solutions of P IV stalled, since a round then crosses the
  sectors that Dijkstra's order leaves to the end. It also limits the use of the cores: in 256 bits the
  inherited errors span 36 decades and most rounds hold a few points.
- **Along the real axis.** A real germ with a target on the real axis grows in real arithmetic, about three times
  cheaper than complex, and its poles come out real. There is no way around a pole then, so a germ has to lie
  between two poles and its disc has to reach past the next one. That needs degree and digits: [48/48] with 320 bits passes a
  thousand poles of P II with 1.7 charts for each, and 32 digits do not pass the second. In Float64 the
  same growth goes through the complex plane.
- **How accurate the germs.** A lineage adds up their errors, and neighbouring solutions diverge. Germs carry twice the digits of Float64, so by
  default their tolerance is `1e-10` of that for reads, with a kernel whose degree keeps the discs large: `[18/18]` at
  `tol = 1e-10`. With a factor `1e-3`, P I on ±10 used up its accuracy after 600 charts; now ±50 takes 47,500 charts and 6.5 s.
- **When a point is blocked.** It is tried again after other charts have entered. If all germs near it have used up the read tolerance, more
  of them cannot help: only a series is still tried, and growth ends with the reason `:exhausted`. If a round adds nothing, more
  germs and closer ones are tried, before growth reports that it has stalled.

### Surfaces over fixed singularities

P III, P V and P VI have fixed singularities, and their solutions live on the universal cover of the
plane without them. There they are meromorphic, so the atlas needs no new kind of chart, only the right coordinate.

- **P III and P V: `ζ = log z`.** The cover is the ζ-plane, a turn about 0 is `ζ + 2πi`, and a box
  of height `8π` is four turns. Poles get denser like `|z|²`; the charts follow by themselves.
- **P VI: `z = λ(τ)`.** The upper half-plane is the cover of the sphere without 0, 1 and ∞ (`Modular()`).
  A turn about 0 is `τ + 2`, one about 1 is `τ/(1 - 2τ)`, and the equation in `τ` is invariant under both.
- **Driven equations.** The coefficients of P VI in `τ` are modular forms. They solve an ODE of their own (Halphen's), so a jet
  gets them from it at the cost of three more components. `Driven(f, g, drive, N)` starts them
  afresh from `drive(τ)` at every germ, so they inherit no error.
- **Every sheet lies over the same ground.** Charts deep in the half-plane would be tiny and their centres would lose
  digits. Because of the invariance each sheet of `pvi_surface` is an atlas over the same fundamental
  domain `|Re τ| ≤ 1`, `|τ ± 1/2| ≥ 1/2`, and differs only in its germ. The sheets form a tree, indexed by
  reduced words in the two loops. A germ enters a sheet from the one before by the deck transformation, its derivative and its
  error multiplied by `dτ′/dτ`. Sheets of one depth grow at the same time.
- **The cusps are cut off** at height 2, where `|z|`, `|z - 1|` or `1/|z|` is about 0.03. Towards a cusp
  poles accumulate without end and `z` runs through all magnitudes. Every box of ground beyond the cut is
  paid for: with a few left in, one sheet needed over 1,500 charts and stalled, and without them 500. Close to a fixed
  singularity the critical expansions of §8 take over.
- **Joining the ends.** `connect_surface` reads the powers from the enclosed spectral data. In P VI the
  character first moves by the word of the sheet, with separate markings above and below the cuts at infinity.
  An atlas of the ratio to the leading power in log time bridges each inner series to its sheet. Physical
  values, germs and chordal errors use the same local changes of variable. `seams` checks the switch circles
  (`examples/connection_surface.jl`, the bounds in `lib/Painleve/src/connection/bridge.md`).
- **Germs reach less far than reads.** A sheet can cover its edge for reads while no germ disc meets the edge.
  Then the next sheet starts from a germ deeper in the old one, and growth connects it.
- **Finitely many branches close the surface.** An algebraic solution comes back after finitely many turns. `pvi_branches` compares the value and
  the derivative of each new germ with the sheets it has, and takes the one that agrees instead of growing another. What
  comes out is two permutations of the branches, and with them the cycles and the genus. Nothing about the solution but its germ goes in.
- **The list of algebraic solutions is arithmetic in a group.** A triple that generates a finite group is a monodromy representation, and the turns
  move it through a finite orbit. `pvi_finite` enumerates these orbits. `pvi_algebraic` starts at a tiny distance from 0 or 1, where
  Jimbo's expansion needs few orders, and comes back in `τ`, where that distance is a few units.
- **The rounding of τ is part of a read.** `S(z)` rounds `τ(z)` to the numbers of the atlas. With poles close by that moves the value by more than
  all other errors, so the stated error includes it.
- **Seams.** `seams(S)` reads both sheets along every common side. Rounding the turned point moves the argument, and the
  error it states includes that.

### τ functions

`tau(A)` integrates Okamoto's Hamiltonian along the solution in an atlas `A`, `(log τ)′ = H`, and is an atlas again: one chart for every disc of `A`.

- **A chart of τ.** `τ(z) = exp(c + g(s)) Σ cₖ sᵏ` with `s = (z - z₀)/r`. `τ` is entire (for P III, V and VI, in the coordinate that opens the fixed singularities), so the power series
  has no pole to avoid, and a zero of `τ`, where `u` has a pole, is a zero of a polynomial. The constant `c` is a logarithm in twice the working precision: `|τ|` runs from `e^-769` to `e^158` over the tritronquée of P I
  on 24 × 24, and two charts are compared through the difference of their logarithms. Among poles `g` is quadratic. Far from them it is long and the sum is a product over the few zeros about.
- **How it is built.** The density is sampled on a circle in the wide pair of the chart, without its poles, whose residues are 1. Fourier coefficients give the regular part, one integration gives `log τ`, and the coefficients of
  negative powers measure the noise. A pair's own error is as analytic as the solution, so no coefficient shows it: the pair's stated error at the edge is carried through the derivative of the density.
- **Where τ vanishes.** At the poles of `u` with residue of one sign for P II and P IV, at all for P I, at zeros of `u` for P III, at `u = 1` for P V and at `u = z` for P VI.
- **Constants.** They are joined from chart to chart, always onwards from the chart whose constant is known best. On P VI they are carried over the sides of the sheets, and a turn multiplies `τ` by a constant.
- `hamiltonian(T)` is `(log τ)′` as a pair of entire functions, read on the sphere. `tracy_widom(β)` is the same construction on the solution of Hastings and McLeod for
  complex arguments; on the real line its values come from a table, next section.

### A transcendent as a function

`hastings_mcleod()(-3.2)` is a `Transcendent`. It is an atlas, built when a complex argument asks for it, and a table for the real line.

- **Pieces.** The table cuts the line into intervals. On each `u = N(s) / (x - p)^m`, one polynomial over the power of its nearest pole `p`, or `m = 0`. It is fitted to states that the charts give in twice
  the working precision, and carries the error of the value and of the slope at distance `ρ` from the pole. `x - p` is formed with the pole in two parts, so a value next to a pole keeps its digits; so near
  that `x` cannot be told from `p`, it is infinite. A read finds its piece through a grid of equal bins and takes about 10 ns, a quarter of `besselj(0, x)`.
- **Tails.** Beyond the pieces stands the law at that end: a power series in `1/x`, the series of `Ai`, or the waves of a solution that oscillates, whose amplitude and phase are fitted far out. The table grows by
  itself up to where a law takes over. If there is none, as in a pole field that goes on for ever, a read far out is an `OutOfReach`, which says so.
- **Stored.** Tables and first charts are kept on disk. The key holds the code of both packages, the version of Julia, and every parameter with its type. Those of the solutions without parameters are in the package image.
- **Out to infinity.** `cover!(A, Outwards(r, α, β))` covers a sector from `r` outwards: the series at infinity hold all but a bounded part, and growth does the rest. A direction with poles all the way is refused by name.

### Bäcklund transformations

`map(Φ, A)` is not the composition of a read with `Φ`. `Φ` is birational in the state `(u, u′)`, and its denominators vanish at points where `u` is regular and `Φ(u)` has a pole: a value there is 0/0 and the
composition is no chart. So only states go through `Φ`, in the wide arithmetic of the germs, with their errors times its derivative, and each becomes a Padé chart of the new equation.

- The state is taken near the centre of a chart of `A`, clear of the poles of `u` and of what the new equation divides by. So the errors are one step from those of `A`, and none goes from chart to chart.
- The discs of the result are not those of `A`: the holes lie at the new poles. The exact cover test finds them, and each is closed by another state of `A` next to it. At the rim, where `A` has values but no germs, the result grows on by itself.
- Series charts out to infinity are composed point by point. They have no poles before or after.
- On P VI every sheet is transformed by itself, since `Φ` is rational in `z` and single-valued. So the sheets, and the turns between them, stay what they were.

## 5. Architecture

Layers, lowest first. All are built. `charts`, `atlas` and `growth` date from
2026-12-31 and are the thinnest. Padé charts contain poles (§3); tau quotients still
carry the absolute profile and stop short of them, and `tau(A)` (§4) gives `τ` itself. Above the table sit `makers` (spines, the Borel plane), `surfaces`
(lifting, monodromy), `curves` (implicit jets, Puiseux places, theta) and
`validated` (balls, enclosures).

| Layer | Contents | Knows nothing about |
|---|---|---|
| `series` | truncated power series arithmetic and coefficient recurrences | ODEs, charts |
| `problems` | ODE of order `d`, first-order systems, finite Taylor data; later algebraic curves | jets, charts |
| `jets` | problem + germ → jet, in `O(n²)` | approximants, atlases |
| `approximants` | polynomial, rational, tau quotient, later Chebyshev: evaluate, differentiate, locate singularities, estimate radius and error | ODEs, atlases |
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
poles(A); defects(A)

B = Atlas(eq, seed; tol = 1e-12)                   # a second, tighter build
cover!(B, Box(-10 - 10im, 10 + 10im))
compare(A, B)                                      # the defect between the two
```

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
- **A chart has to extend the cover.** When charts that added no cover were
  allowed, the front cascaded toward poles (5,737 charts
  for 140 poles) and overflowed.
- **Chart scale adapts without a parameter.** On a Painlevé I solution the
  median chart radius fell from 0.93 near the origin to 0.59 at `|z| > 40`.
- **A fixed read radius is too generous.** With a read domain of 1.15 chart radii, none of 4,600
  points read within half a radius of their chart centre disagreed with the
  reference by more than `1e-6`, while 8 to 12 % of points read between 0.8 and
  1.0 radii did. The same generous read domain made the front stall with a third of the
  box uncovered when germs were restricted to 0.4 radii.
- **Building twice is an honest estimator.** The disagreement between two
  differently built atlases reproduced the true error distribution on ℘ and on
  Painlevé I, quantile for quantile.
- **Not yet shown.** That the front beats a fine-stepped random path network in
  accuracy per chart on Painlevé I. With the prototype's crude radii it did not.

## 7. Deferred, with the seam that keeps them possible

| Deferred | Seam already in the design |
|---|---|
| Multivalued solutions of other equations, monodromy | sheet label on germ and chart; glue graph |
| Algebraic curves, Puiseux charts | chart coordinate is a type parameter; problems own `germ → jet` |
| Validated enclosures | error profile is an interface; ball arithmetic is a number type |
| Equation libraries | `lib/`, depending on the core only through public API |

## 8. Connection maps

A germ determines a second atlas, in the spectral variable of its linear
system. A sector at an irregular singularity supplies one column, the one
that decays there. Two adjacent columns supply a basis. Transport **inward**
and compare bases at an ordinary point. The entries of those changes of
basis are the Stokes data. This needs no overlap between inward and
outward approximations at the tolerance of §3. The exterior chart has
an integrated residual bound, derived in
[the spectral chart notes](lib/Painleve/src/connection/bounds.md).

Use `monodromy_data(e,z,(q,v))` in the direct coordinate. For P I and
P II the result is the tuple of shears in cyclic order. P III to P VI
retain the marked frames or character needed by the inverse. The map
also accepts a germ and carries its uncertainty into the spectral solve.

**From full data to a germ.** `inverse_monodromy(e,z,data)` has one
initialization for each kind of linear system. P I and P II use a
two-wave solution continued from a distant point. P III, P V and
P VI start with convergent critical powers. P IV uses a
[Fourier solve on a spectral circle](lib/Painleve/src/connection/circle.md).
Each route ends with a local inclusion test for two selected spectral
coordinates. Its proof is independent of the accuracy of the initial
guess. The test can fail at a singular projection or outside the range
of the initializing chart. One can also choose two coordinates and
give an approximate germ explicitly. The certificate concerns the
local inverse of those coordinates. At a reducible or resonant
character additional data may be necessary to select a solution.

**At infinity.** On five rays for [P I](lib/Painleve/src/connection/pi_waves.md)
and three for [P II](lib/Painleve/src/connection/waves.md), two adjacent
shears determine two independent complex Fourier coefficients by
matching at one spectral saddle. A logarithmically curved contour
controls both waves in the Volterra proof. The same test applies off
the ray when the weighted harmonics are small enough. There is also
[a regular reciprocal chart](lib/Painleve/src/connection/pole_ray.md)
through the real poles of P II(0). For [P IV](lib/Painleve/src/connection/piv_waves.md)
a polynomial pair gives the two waves around −2z/3. In each case a
[local inverse in the wave amplitudes](lib/Painleve/src/connection/wave_read.md)
is available at a distant germ. The fast path used by `Transcendent`
sets `ESTIMATED` locally. Its last-row estimate and numerical Newton
iteration do not give the Volterra and inverse inclusion guarantees.

**Elliptic interiors.** For generic data in the open sectors of
[P I](lib/Painleve/src/connection/boutroux.md),
[P II](lib/Painleve/src/connection/pii_elliptic.md),
[P IV](lib/Painleve/src/connection/piv_elliptic.md) and
[complete P III and P V](lib/Painleve/src/connection/legendre.md)
the actions determine the modulus. The two spectral constants mark
a point of the period lattice and the regular part of the first
energy correction there. For P III and P V the
[section calculation](lib/Painleve/src/connection/legendre_matching.md)
identifies both by solving the linear problem at a special value of
the dependent variable. The time of crossing is an unknown.
The finite-distance bound uses a bounded primitive of the phase
equation and a first-exit test, separately from the identification at
infinity. Its domain excludes small discs about specified poles and
turning points. A failed bound or degenerate spectral coordinate
requires another chart.

**At a finite cusp.** `monodromy_chart(e,data)` computes the two
critical powers by [matching at zero](lib/Painleve/src/connection/matching.md)
for P III and P V and by the Jimbo formula for P VI. The
[solution series and its tail](lib/Painleve/src/connection/critical.md)
are independent of the [conformal block sums](lib/Painleve/src/connection/blocks.md)
for τ. The overlap with an existing atlas is constructed as in §4.
The finite continuation estimates used on this overlap retain the
status described in §3.

**A complete ray.** For P III and P V `connection_ray(e,data)`
takes the spectral marking through the zero chart and an ordinary
log atlas to a distant regular germ. The local inversion at that
germ selects the [P III](lib/Painleve/src/connection/piii_waves.md)
or [P V](lib/Painleve/src/connection/pv_waves.md) oscillator.
The finite charts handle intervening poles and the asymptotic
charts cover unbounded distances where their majorant tests pass.
The construction and the error inherited by the outer amplitudes
are described in [the ray notes](lib/Painleve/src/connection/ray.md).
