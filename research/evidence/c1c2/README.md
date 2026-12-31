# Evidence for C1 (series) and C2 (jets)

Everything the acceptance floors ask for by way of accuracy, exactness and
operation counts is asserted by the test suite. These scripts produce the
numbers that are not assertions. Run them from the root of the repository.

| Question | Command |
|---|---|
| Does the suite notice a broken implementation? | `scripts/cap python3 -I research/evidence/c1c2/mutations.py ENV` with a Julia environment that develops this package and has `Test`, `SpecialFunctions`, `StaticArrays` |
| Where the time of a jet goes | `scripts/cap julia --project=. research/evidence/c1c2/floors.jl` |
| Accuracy of the shift `t ↦ αt + β` | `scripts/cap julia --project=. research/evidence/c1c2/affine.jl` |
| Allocations in `BigFloat` | `scripts/cap julia --project=. research/evidence/c1c2/bigfloat.jl` |

## Mutations

26 deliberate faults, each caught. The control without a fault passes.
The first failing test is listed; only the files expected to notice were run.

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
