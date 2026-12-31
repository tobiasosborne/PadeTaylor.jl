# ADR 0007 · The floor for the time of a jet is the chain of its recurrence

Accepted 2026-12-31.

`PLAN.md` asks for the order-30 Painlevé I jet "within 3× of a derived
operation-count floor". The recurrence is serial: `U[k+2]` needs `(U²)_k`, which
needs `U[k]`. So the binding count is the longest dependency chain, 15
multiply-adds and 15 products, about 29 ns on the Zen 2 reference machine. The
254 operations in total would take 6 ns at full SIMD throughput. The derivation is in
`benchmarks/cases/jets/painleve1.jl`.

An earlier form of this floor ran the jet on numbers that carry the time at which
they become available. That gives 65 ns, and the jet looked like 2.7 to 3.4×, depending on what else ran on the machine. But
it counts operations of this implementation, such as a separate node for `6u² + z`
and its order of summation, which the recurrence does not need. It remains
useful as a diagnosis, in `research/evidence/c1c2/floors.jl`, and is not the floor.

**First measurement.** Compiled node by node, the jet took 7.5 to 9 times the floor.
What stood between, measured on the parts:

- about 60 ns choose the units, check the germ and restore the result. They buy
  the absence of overflow at scales 1e±150, and exact covariance.
- about 140 ns are the recurrence. Two loads per product and cycle alone take
  52 ns in scalar code, which the model of the floor leaves out.

The same recurrence written out as straight-line scalar code for order 30 takes
55 ns, with the same result to rounding
(`research/evidence/c1c2/straight_line.jl`). That is its 450 loads at two per
cycle. So the rest of the 140 ns was control flow: the length of every sum is
taken apart at run time, 28 times per jet. The floor stands.

Tried on the kernel without a gain in the jet: four-lane sums, a computed jump
instead of the ladder of block lengths, other orders of summation, and
compilation without the vectoriser of straight-line code.

**What meets it.** Pushing each new coefficient into the later sums, instead of
pulling every sum together when it is due, keeps the sums of 32 orders in five
vector registers (`src/jets/push.jl`). There is no length to take apart, and the
order stays a run-time argument. Germ, units and result share one function with
the sweep and cost about 13 ns. The ratio is in the ratchet, the measurements are
in `research/evidence/c2-perf/NOTES.md`. The price is code that writes code, and
one to two seconds of compilation for the first jet of an equation, where the
kernels it replaces took a third of a second.
