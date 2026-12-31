# ADR · Open discs, closed targets, and a finite test for covers

Accepted 2026-12-31.

**Convention.** The discs of a cover are open. Targets are closed. Julia
(`Disc` is open; every `Domain` is closed) and Lean (`Metric.ball`,
`Target.isClosed`) agree on this.

**The criterion as first written is false.** "Every boundary arc of each disc
inside the target is covered by another disc" fails in two ways. For closed
discs it is wrong (`not_criterion_closedBall`). For open discs it misses a target
that no disc meets, and holes that are single points: at a tangency or where
three circles meet, no arc is exposed, only a point. The proved statement is
`subset_iUnion_iff_frontier`: a connected closed target is covered by finitely many
open discs exactly when it meets one of them and every *point* of each disc's
circle that lies in the target lies in another disc.

**What the code tests.** The exposed part of a circle is a finite union of closed
arcs, so it has an end point if it is not empty or a whole circle. So
it is enough to test corners of the target, one point of every circle, crossings of two
circles, and crossings of circles with the boundary of the target
(`Target.covered_iff`). The uncovered ones are kept. A new disc removes those
inside it and adds those on its own circle (`Target.exposed_insert`), so the
cover test is incremental.

**Rejected.** Subdivision with a tolerance: it cannot decide a tangency, and it
needs a length. A power diagram: the same predicates, more structure, and
deletion of nothing we need. A third answer `Undecided`: not needed, since every
target type here is decided exactly.

**One question, one compiled method.** `Cover(target, discs)` has machine code of its own for
each kind of target. `iscovered(target, discs)` and `coverage(target, discs)` with
fewer than 1000 discs, `isdisjoint` and `issubset` share code compiled with the package:
a third of the speed, and no wait of seconds for the compiler at the first call.
