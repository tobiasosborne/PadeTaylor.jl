# Evidence for C1 (series) and C2 (jets)

Everything the acceptance floors ask for by way of accuracy, exactness and
operation counts is asserted by the test suite. These scripts produce the
numbers that are not assertions. Run them from the root of the repository.

| Question | Command |
|---|---|
| Does the suite notice a broken implementation? | `scripts/cap python3 -I research/evidence/c1c2/mutations.py ENV` with a Julia environment that develops this package and has `Test`, `SpecialFunctions`, `StaticArrays` |
| Where the time of a jet goes | `scripts/cap julia --project=. research/evidence/c1c2/floors.jl` |
| The recurrence without control flow | `scripts/cap julia --project=. research/evidence/c1c2/straight_line.jl` |
| Zero allocation and equal bits for every equation of the suite | `scripts/cap julia --project=. research/evidence/c1c2/compiled.jl` |
| Accuracy of the shift `t ↦ αt + β` | `scripts/cap julia --project=. research/evidence/c1c2/affine.jl` |
| Allocations in `BigFloat` | `scripts/cap julia --project=. research/evidence/c1c2/bigfloat.jl` |

## Mutations

The author's 26 faults come first, and the reviewer's 44 are in the second table.
The control without a fault passes. The first failing test is listed; only the
files expected to notice were run.

| Fault | Caught by |
|---|---|
| product drops a_k b_0 | series/exact.jl, “Closed forms” |
| square forgets the middle term | series/exact.jl, “Closed forms” |
| chain rule divides by k + 1 | series/exact.jl, “Closed forms” |
| Miller weight off by one | series/exact.jl, “Closed forms” |
| 16-term block reads one entry twice | series/numeric.jl, “Rounding errors in Float64” |
| machine square rounds in Float32 | series/numeric.jl, “Rounding errors in Float64” |
| one superfluous addition | series/interface.jl, “order 3” |
| rescaling loses an exponent | series/numeric.jl, “Rounding errors in Float64” |
| reversion with the wrong power | series/exact.jl, “Closed forms” |
| integration constant of the jet off by one | jets/exact.jl, “Closed-form solutions” |
| units change after the last sweep | jets/failures.jl, “Range and arguments” |
| unit of a chain factor ignored | jets/covariance.jl, “Scale covariance: all functions” |
| trace is not compared at the germ | jets/failures.jl, “Right-hand sides that are not functions” |
| trace is not repeated | jets/failures.jl, “Right-hand sides that are not functions” |
| swallowed failure is lost | jets/failures.jl, “Untraceable right-hand sides” |
| cancelling subexpressions merged | jets/exact.jl, “Closed-form solutions” |
| Newton's solution is not checked | jets/failures.jl, “Right-hand sides that are not functions” |
| tie between branches decided silently | jets/failures.jl, “Branches at a germ” |
| fixed and movable singularities confused | jets/failures.jl, “Singular germs” |
| cost formula off by one | jets/workspace.jl, “Operation counts: Painlevé III” |
| boxed value in the hot loop | jets/workspace.jl, “No allocation: Painlevé I” |
| unit of a square not doubled | jets/covariance.jl, exception while computing the jets |
| logarithm of the unit forgotten | jets/numeric.jl, “Logarithm of a value out of range: Float64” |
| size and order of the equation confused in the walk | jets/exact.jl, “Linear systems” |
| compiled code differs from the walk by one bit | jets/workspace.jl, “Walked and compiled jets are identical: Painlevé I” |
| Newton's Jacobian cut at order 3 | jets/solutions.jl, exception: Newton does not converge |

Two faults of a first list survived and changed the list. Dropping the highest
order of Newton's Jacobian changes nothing, as it multiplies corrections that
are zero. Forgetting the unit in the logarithm of a value below the range of
`Float64` was a hole in the suite, closed by the test named above.

Faults added in review, all caught by the suite as it is now. Seven survived the
suite as it was: the theta weight at order 30, the shift by one, powers that
differ in the exponent, the sum of an irrational and another constant, the odd
unit of a square root, the result when its unit is out of range, and the
reciprocal of a complex constant.

| Fault | Caught by |
|---|---|
| sqrt: middle term only for k%4==0 | series/exact.jl, “Closed forms” |
| sqrt: factor 2 at k=1 | series/exact.jl, “Closed forms” |
| divcoeff: drops highest term k>=20 | series/exact.jl, “Closed forms” |
| invcoeff: b0=1 assumed | series/exact.jl, “Defining equations on a generic series” |
| log: divisor 1 assumed | series/interface.jl, “order 1” |
| Miller: a0 = 1 assumed | series/exact.jl, “Defining equations on a generic series” |
| theta weight wrong at order 30 | series/exact.jl, “Defining equations on a generic series” |
| sqr k=2 middle term | series/exact.jl, “Closed forms” |
| var: R sign lost | jets/covariance.jl, “Exact covariance: Painlevé I” |
| var: R^2 on z | jets/solutions.jl, “The equation holds: Painlevé I” |
| gain: R^1 for order d >= 3 | jets/exact.jl, “Closed-form solutions” |
| gain exponent d-1 for d>=3 | jets/exact.jl, exception while computing the jets |
| derivative weight: R power | jets/exact.jl, “Closed-form solutions” |
| system outputs swapped | jets/exact.jl, “Linear systems” |
| sums that differ in a constant merged | jets/exact.jl, “Nodes that differ only in a constant” |
| powers that differ in the exponent merged | jets/exact.jl, “Nodes that differ only in a constant” |
| quotient confused with its inverse | jets/exact.jl, exception while computing the jets |
| pi and e merged | jets/numeric.jl, “Irrational constants at 256 bits” |
| fold: constant+0 loses | jets/numeric.jl, “Irrational constants at 256 bits” |
| Newton: last partial step one short | jets/failures.jl, “Branches at a germ” |
| Newton: last step overruns by one | jets/failures.jl, “Branches at a germ” |
| stale weights: Lin constant kept | jets/exact.jl, exception while computing the jets |
| stale units: first_units keeps max | jets/numeric.jl, “Logarithm of a value out of range: Float64” |
| shift by one skips the scaling | series/exact.jl, “Reparametrisation, composition, reversion” |
| rescale zero: constant term lost | series/exact.jl, “Reparametrisation, composition, reversion” |
| rescale zero: tail kept | series/exact.jl, “Reparametrisation, composition, reversion” |
| affine loops to n-2 | series/exact.jl, “Reparametrisation, composition, reversion” |
| cos chain sign | jets/numeric.jl, “Functions defined by others: sec” |
| tanh partner sign | jets/numeric.jl, “Functions defined by others: coth” |
| pow exponent rounded to Float32 | jets/exact.jl, “Nodes that differ only in a constant” |
| sqrt odd unit weight | jets/numeric.jl, “Square roots of both parities: 1.25” |
| integ weight unit | jets/numeric.jl, “Logarithm of a value out of range: Float64” |
| rising: Newton factorial | jets/exact.jl, “Closed-form solutions” |
| result: subnormal branch | jets/failures.jl, “Range and arguments” |
| asin: sign of the root on the cut | jets/numeric.jl, “Inverse sine on its branch cuts: 2.0 + 0.0im” |
| asin in Newton: sign of the root on the cut | jets/numeric.jl, “Inverse sine on its branch cuts: 2.0 + 0.0im” |
| units may be off by an eighth of the range | jets/numeric.jl, “A small value and a large slope” |
| trace compared at the germ only | jets/failures.jl, “Right-hand sides that are not functions” |
| opaque function not compared with numbers | jets/failures.jl, “Right-hand sides that are not functions” |
| Newton loses the sign of zero | jets/numeric.jl, “Inverse sine on its branch cuts: 2.0 - 0.0im” |
| acos with the wrong constant | jets/numeric.jl, “Functions defined by others: acos” |
| reciprocal of complex constant | jets/exact.jl, “Complex constants” |
| integer power: odd factor | jets/exact.jl, exception while computing the jets |
| reversion constant | series/interface.jl, “order 2” |

## Time of the order-30 jet of Painlevé I

The floor and the ratio that count are in the gate (`scripts/gate benchmarks`,
case `painleve1_jet30`): 7.3, 7.8, 8.0 and 8.8× of a floor of 29 to 30 ns in four
runs, on a machine shared with other jobs. `PLAN.md` asks for 3×, so that floor
is **not met**. ADR 0007 has the derivation.

`floors.jl` printed, on a Zen 2 core with a load average of 28 on 32 cores:

| | ns |
|---|---:|
| jet, `Float64` | 205 |
| · reading the germ | 12 |
| · choosing the units | 28 |
| · recurrence | 137 |
| · result and its check | 16 |
| critical path of the operations as implemented | 66 |
| loads of the square, two per cycle | 52 |
| jet, `ComplexF64` | 448 |

`straight_line.jl` printed, at a load average of 13, 54 and 56 ns for the same
recurrence written out for order 30, against 127 and 128 ns for `run!`. The
recurrence loses its time to control flow, not to its dependency chain.

In the gate each jet starts from the result of the one before, which rules out an
overlap between two calls: there the same jet takes 214 to 254 ns.

## Shift of a series

For `exp(t)`, `1/(1-t)`, `1/(1+t)` and `cos(3t)` to order 30 and shifts 0.1 to
0.9, the error of a coefficient is at most 10 `u κ`, with `κ` its condition
number under relative changes of the data. The derived bound is `2n u κ = 60 u κ`.
`κ` is 1 for series of one sign, and reaches 5340 for `1/(1+t)` at `β = 0.3`:
there the shift loses 2 digits (error 2.9e-14), and no method could avoid it.

## BigFloat

`mulcoeff` allocates 1 object per coefficient at orders 10, 50 and 200, where the
generic loop allocates 21, 101 and 401. `chaincoeff` allocates 2, `divcoeff` 3,
`sqrcoeff` 5, `sqrtcoeff` 7. `powcoeff` allocates 4 per term.
