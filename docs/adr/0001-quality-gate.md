# ADR 0001 · Pin the quality gate and share dependency caches

Accepted 2026-12-31.

## Checks and environments

Runic provides one deterministic formatter for Julia source, tests, library
extensions, benchmarks and tooling. JuliaSyntax reads actual Julia comment and
macro syntax for the oracle check. Aqua checks the package's public surface,
method hygiene, dependencies and precompilation. SpecialFunctions is available
to the test target for independent Airy references. These tools are pinned in
`quality/julia/` and are outside the package's runtime dependencies.

The gate shares the tooling lockfiles and Julia depot across worktrees. Each
worktree develops its own source path into a local copy of that environment.
Julia may compile the root package again for the new path. Both checked
versions run the actual `test/runtests.jl`, counting passing assertions,
including assertions executed in loops. The Julia minimum comes from the
package's caret compat range. The current version pin lives in the gate and CI.
Export checking uses Julia's loaded module metadata and runs every fenced
`julia` or `jldoctest` example in a fresh module that has loaded PadeTaylor. An
example with `julia>` prompts or a `# output` line has to print exactly what it
shows. Any other example has to run without an error. The indented signature at
the top of a docstring is not an example.

The oracle check also rejects `@test true` and every file under `test/` that
`test/runtests.jl` does not reach through literal `include` paths. Broken and
skipped assertions fail the suite. The minimum Julia has to pass at least
`julia_test_count` assertions. The checks live in their own module, so names
defined by tests in `Main` cannot replace them.

## Limits

`scripts/cap` puts the process tree in a systemd user scope with 30 GB of
memory, no swap, and at most eight Lake threads. The limit is on memory in use.
A 30 GB address-space limit hung `lake build` at 24 modules, because Lake
reserved 44.5 GB of addresses while using 0.8 GB. A host without a systemd user
session, such as a CI runner, gets the core and thread limits and a warning.

## Lean

Lean 4.37.1 and the corresponding Mathlib tag provide the exact revision in
`lean/lake-manifest.json`. The library covers the eight layers and builds every
module below `lean/PadeTaylor/`. Setup locks a cache entry keyed by toolchain
and the entire Lake dependency manifest. It publishes the entry after
`lake exe cache get` and a Lake no-build check. Each checkout owns its Lake
build products and links to the shared dependency checkout and artifacts.
The cache executable and its supporting modules may build during provisioning.
The gate's compiler wrapper refuses source builds outside the library
workspace. To repair an incomplete shared cache, remove its `ready` marker
and run `scripts/lean-setup` again.

The audit visits constants by their originating module, including private
declarations and modules that the public root has yet to import. Lean's
`collectAxioms` supplies the transitive dependency closure. The `lean_sorry`
reading is the larger of the number of declarations reaching `sorryAx` and
the number of Lake-reported sorry warnings, including anonymous examples.
Non-standard axioms count distinct dependencies. There is no list of
exceptions, so `native_decide` fails the gate. Setup compares the shared
checkouts with the manifest on every call.

Metaprograms can add a declaration that the kernel never checked. It depends on
no axiom, so the audit cannot see it. `scripts/gate full` therefore replays every
library declaration through the kernel, on top of the library's external imports.
**A merge needs `full`.** The gate cannot judge whether a theorem says what it
should: a vacuous statement passes, and the reviewer has to catch it.

## Ratchet and timing

Use `scripts/gate fast` for current Julia and Lean, and `scripts/gate full` to
add the minimum Julia and the benchmark registry. Use `scripts/gate selftest`
from a committed snapshot to check the gate with detached throwaway commits. It
takes an optional pattern that selects cases by title.
The gate compares `quality/ratchet.toml` with the one on `main`. A threshold that
is looser, or gone, fails unless its table names a new decision record, as in
`adr = "0007-example.md"`.
`scripts/ratchet tighten` measures again and atomically updates the untimed
thresholds only after the gate passes. `--timings` also measures five warm runs.
A proposed time cap rounds up the largest observed duration plus the larger of
three observed ranges and 15% of the median. The initial limits are the plan's
budgets. The fast timer starts after shared Lean provisioning and after new
proofs have compiled, and stops at ratchet comparison. The suite timer includes loading and executing the tests
in Julia's gate process. Cold workspace and warm gate measurements are
recorded in the journal. `scripts/gate floor` measures a cached Julia startup
and a Lake no-op, operations that the fast gate has to pay for.
