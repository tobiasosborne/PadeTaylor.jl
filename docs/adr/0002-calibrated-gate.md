# ADR 0002 · Calibrate benchmark gates and share the memory ceiling

Accepted 2026-12-31.

## Timing

A floor is integer operation counts times primitive costs. A file under any depth
of `benchmarks/cases/` returns a `BenchmarkCase` with a `Work`: the derivation in
words, the count of each operation in total, and the count along the longest
dependency chain. The nanoseconds come only from `benchmarks/primitives.jl`. It
measures the latency of dependent operations and the throughput of independent
ones at the best SIMD width. The floor is the larger of the chain at full latency
and the total at full throughput.

An earlier form let each case supply its own primitive. A kernel of 200 sines,
calibrated with a sine, then scored 1.000× of its floor. A case cannot do that
now, and it is loaded in its own module, so it cannot redefine the harness. A
case can still claim too much work. The gate fails a ratio below 0.9, since a
lower bound cannot be beaten. Beyond that the reviewer checks the derivation:
**the counts are what the task needs, not what the code does.** A change to
`primitives.jl` is reviewed as a change to every floor. Memory traffic is not in
the model, so a kernel bound by loads shows a ratio above 1.

On the Zen 2 development machine the calibration gives 0.76 ns for an addition,
1.26 ns for a multiply-add and 0.032 ns per independent operation, which is 3
cycles, 5 cycles and 8 operations per cycle.

Take 200 interleaved samples of about 10 μs, 1 ms apart, and keep the minimum of
each cost and of the kernel separately. Spin for 0.1 ms before each sample,
because an idle core clocks down. With 16 busy loops on the same cores, 20 runs
of Horner gave 0.984 to 1.011×, and 20 runs with 1.3 times the work gave 1.287 to
1.319×. A limit of 1.25 separates them.
The cases also require zero allocated bytes and an inferred return type.

Each case's `benchmark_<name>` metric is a maximum in the ratchet. The full
gate reports and enforces the ratios. `scripts/ratchet tighten` proposes the
larger of the observed ratio and 1× plus 25% headroom, rounded up to the
nearest 0.01. It keeps
a stronger existing maximum when the new reading passes. The usual ADR rule
governs loosening it. `scripts/gate benchmarks` runs the same cases in isolation.
Set `PT_BENCHMARK_TRACE=1` to print the calibrated costs.

## Tests and resource limits

The current Julia runs with forced bounds checking in the fast gate.
The full gate additionally runs current Julia with its default bounds policy.
Top-level tests and each `lib/*/test/runtests.jl` run against the gate environment.
Library suites have separate modules. Use direct Test macro calls so the
oracle check can see their names. The gate checks explicit compatibility
entries for runtime, test and tooling dependencies independently of Aqua.
Julia public bindings and exports use the same documentation checks.

The semantic Lean audit checks persisted declarations. Anonymous examples
also rely on Lean's admission warnings, so library files keep the
`warn.sorry` option under gate control. The lexical check skips comments
and strings and rejects references to the option in Lean code and in
`lakefile.toml`. As with the
rest of the gate, this is a repository policy check for trusted code.

On a host with a systemd user manager, `scripts/cap` puts every new command
from every worktree in the same 30 GiB slice. The memory limit counts actual
cgroup memory usage and swap is disabled. The command fails if the limit is not
in force, for example without a delegated memory controller. When the slice is
full, the kernel kills a process in it, which may belong to another worktree. A per-user lock serializes
top-level commands on hosts without a user manager. That fallback cannot
enforce a hard resident-memory ceiling.
