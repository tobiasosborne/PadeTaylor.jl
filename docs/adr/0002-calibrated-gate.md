# ADR 0002 · Calibrate benchmark gates and share the memory ceiling

Accepted 2026-12-31.

## Timing

A file under any depth of `benchmarks/cases/` returns a `BenchmarkCase`.
Document the operation count and the serial dependency on the kernel.
Calibrate the primitive in the same process, on a dependency chain with
the same number of operations per batch. The Horner and dot kernels use
dependent Float64 multiply-adds. Their floors cover arithmetic latency.
Operand loads, loop overhead and other costs remain in the measured ratio.

Take nine interleaved batches of 2,048 kernel calls. Use the fastest kernel
sample and the fastest primitive sample independently. A delayed calibration
cannot make the ratio look faster. The journal records the sensitivity to
scheduling noise and the justification for nine samples and the margin.
The cases also require zero allocated bytes and an inferred return type.

Each case's `benchmark_<name>` metric is a maximum in the ratchet. The full
gate reports and enforces the ratios. `scripts/ratchet tighten` proposes the
larger of the observed ratio and 1× plus 25% headroom, rounded up to the
nearest 0.01. It keeps
a stronger existing maximum when the new reading passes. The usual ADR rule
governs loosening it. `scripts/gate benchmarks` runs the same cases in isolation.
Set `PT_BENCHMARK_TRACE=1` to print the individual calibration and kernel samples.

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
and strings and rejects references to the option in Lean code. As with the
rest of the gate, this is a repository policy check for trusted code.

On a host with a systemd user manager, `scripts/cap` puts every new command
from every worktree in the same 30 GiB slice. The memory limit counts actual
cgroup memory usage and swap is disabled. A per-user lock serializes
top-level commands on hosts without a user manager. That fallback cannot
enforce a hard resident-memory ceiling.
