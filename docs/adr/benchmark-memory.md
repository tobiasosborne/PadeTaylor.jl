# ADR · Dependent loads in benchmark floors

2026-12-31 · extends ADR 0002

## Decision

`Work` takes two more integers: `loads`, the loads on the longest path whose address depends
on the argument, and `reach`, the number of bytes they are spread over. `reach` is the least
that must be kept to answer every argument, not what the code keeps. The floor adds
`loads × latency(Chase(reach))`. A `Chase` follows one random cycle through all cache lines
of `reach` bytes; it goes on where it stopped, so a large memory is not cached by being timed.

The harness runs the kernel, instead of an empty loop, for the 0.1 ms before each sample.
Otherwise the chase is timed with warm caches and the kernel with cold ones: a query of
an index of 0.2 MB took 57 ns, and 38 ns with this change. The ratios of the two numeric
cases did not move (0.999 to 1.006, and 2.63 to 3.27 in six runs).

## Why

A query of an index of 10⁶ discs is bound by the memory. Without this term its ratio would
be above 100 and would say nothing about the code.

## Consequences

A load that misses the inner caches costs what the neighbours on the machine leave of the
shared one. In 17 runs a load through the 24 MB of `owner_1e6` cost 43 to 168 ns, most often
about 140, and the ratio was 4.3 to 12.4 while the query itself took 0.60 to 0.83 μs. Asking
for pages of 2 MB did not change that. So limits of cases with `loads` are 1.25 times the
largest of these runs, not of one: 15.52 for `owner_1e6`, 7.92 for `owner_1e3` (6.0 to 6.3)
and 184.4 for `cover_gain` (75 to 147). `scripts/ratchet tighten` proposes less after a quiet
run; do not take it from a single one.
