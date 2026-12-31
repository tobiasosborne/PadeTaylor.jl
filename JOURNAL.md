# Journal

Append-only, newest entry last. An entry says who, when, what was decided or
measured, and the evidence. The section "For the owner" at the top is the only
part that is edited in place: it lists what needs the owner's decision.

## For the owner

1. **Name.** The package is still called `PadeTaylor`, to match the repository
   and the old README. Its scope has outgrown the name. A rename (suggestion:
   `AnalyticAtlases`) is mechanical while nothing is released.
2. **This journal is public.** `main` is pushed after every merge, as you
   asked. That publishes this file, including your handover message quoted
   below and the quota readings. Say if you want either kept out.
3. **Quota floor is 2.** Every weekly window stays at least 2 points behind
   pace, as you relaxed it. `scripts/quota` reads all three vendors, Gemini
   included, from T3 Code's caches. Only weekly windows count: you ruled
   on 2026-12-31 that 5-hour session windows do not matter.
4. **Licence.** AGPL-3.0 was carried over from the old package unchanged.
5. *Settled 2026-12-31.* You approved the six rewordings of DESIGN that the
   Lean development called for. They are applied, with the two matching lines
   of PLAN (C6, C11): `docs/adr/design-rewordings-from-lean.md`.
6. **Same-family review is not enough, measured.** Series and jets were
   written by Opus and reviewed by a fresh Opus (70 mutations, MERGE). The Sol
   review that followed rejected them with three wrong-jet bugs neither had
   seen. The working agreement already requires a different family; the
   handover brief's stand-in rule ("a fresh Opus reviewer may stand in") should
   not be used for a merge. Nothing was merged on a same-family review.
7. **Quota prices, measured tonight** (points of the weekly window per task):
   Sol about 1; Astra 1 to 3; an Opus review about 1; an Opus capability 2 to
   3 over four to seven hours; one Gemini Neon performance task 19. Codex was
   the cheapest and fastest author and the most effective reviewer of Opus
   work; Opus was the most effective reviewer of Codex work.

## 2026-12-31 00:50 — standup (Claude Fable 5.2, interactive session)

**The owner's charter, verbatim.**

> i am going to go away soon. So please execute the vision below. You
> completely own this, so make this dream a reality.
>
> Here is the vision: a general package to provide solutions for ODEs, riemann
> surfaces and beyond
>
> the central idea
>
> A solution is an **atlas of charts**. A chart is one local (rational)
> approximant that owns its centre, scale, trust radius, error estimate and
> sheet label, and can be evaluated at any `z`." as the central design goal.
>
> the solution on a chart may be obtained via pade taylor, or other means. This
> allows flexible and dynamic dispatch of solver methods.
>
> adding charts can be done dynamically, up to the given error tols. Indeed,
> there should be a natural categorical calculus of charts.
>
> Please create a computational core that is superbly well engineered to meet
> the vision above using idiomatic julia code.
>
> previous padetaylor.jl is *untrusted*. You may use it only as an untrusted
> reference.
>
> workflow: I don't have any specific demands. There is no 200loc or whatever.
> Use whatever workflow you think is ambitious.
>
> red-green TDD is generally preferred, but only insofar as the tests have
> genuine bite and *do not slow* down merge velocity. testing time is dev time.
> it is a cost.
>
> instead, we will complement, where possible, all algs, derivations and
> implementations with lean proofs. This workflow *does* tend to speed up dev
> velocity.
>
> standup the repo; and plan out the capability. Bare minimum is that what you
> described above.
>
> Always ratchet upwards the floor of engineering quality.
>
> Quota and compute weather: do *not* go over pace on either codex or claude or
> gemini. Ensure you stay at least 5% under pace on all three at all times.
> rest or pause if you get near this boundary. you are permitted to use 50% of
> the compute resources of the wsl device.
>
> Spawn a single orchestrator (fable, this breaks the otherwise no fable
> subagents rule, but your role should not take too much extra quota). You
> should prefer opus 5.6 subagents for hard work, astra 6.3 provers for
> exceptionally hard math proofs/algs. sol 6.2 subagents for more generic
> coding work. Exceptionally gemini neon for a perf challenge.
>
> Grind slowly all night long through each capability. Always be demanding and
> unreasonable from subagents, this is very powerful. please regularly check
> and ensure we are only working on actually ambitious work, and not salami
> sliced busywork progress porn! Subagents should always be given serious
> challenging multistep tasks!

**Done at standup.** `DESIGN.md`, `PLAN.md`, `AGENTS.md`, this journal, an empty
package that loads, `scripts/cap`, and the prototype experiments with their
results under `research/prototype/`.

**Decisions.** Listed under "For the owner" above, plus: fresh package UUID,
version `0.2.0-DEV`, `julia = "1.10"` in `[compat]`; work is tracked by
capability in `PLAN.md`, with no ticket tracker.

**Machine.** 64 cores, 62 GB, so the cap is 32 cores and 30 GB. Julia 1.13.3 is
the default; 1.10.0 and 1.12.5 are installed (`julia +1.10.0`). Lean 4.37.1 and
Lake 5.0.0 are installed, with toolchains back to 4.26.0. Mathlib checkouts
exist under `~/Projects/ProjSeminorm/.lake` and `~/Projects/af-tests/.lake`
and may save a download.

**Quota at 00:35.** Claude Weekly 7.0 % used, margin 11.8. Claude Fable weekly
6.0 % used, margin 12.8. Codex Weekly 1.0 % used, margin 8.6. No Gemini row.

**Evidence.** `scripts/cap julia --project=. -e 'using Pkg; Pkg.test()'` passes
with zero tests. Nothing else exists to measure.

## 2026-12-31 00:50 — handover to the orchestrator (Claude Fable 5.2, interactive session)

**Quota at 00:48.** Claude Weekly 8.0 % used, margin 10.9. Claude Fable weekly
7.0 % used, margin 11.9. Codex Weekly 1.0 % used, margin 8.7. No Gemini row.

**Left over.** Nine worktrees of the old code base exist beside the repository
(`../PadeTaylor.jl-wt/w1-diag` to `w9-commonsolve`, branches `pace/*`). They
belong to the archive: untrusted, not to be touched, not to be merged.

**Not finished.** The last prototype run (`research/prototype/atlas/run6.py`)
was killed by a session restart. See `research/prototype/RESULTS.md` §6.



## 2026-12-31 00:57 — three instructions from the owner (Claude Fable 5.2, interactive session)

1. "push and commit to public repo regularly." `main` is now pushed to `origin`
   after every merge. `AGENTS.md` non-negotiable 2 is changed accordingly.
2. "t3code stores info about quota of all models, go find it." Found: every
   provider's usage windows are in `~/.t3/caches/<provider>.json` under
   `usageLimits`. `scripts/quota` reads them. Gemini can therefore be kept under
   pace and may be used as the roster says.
3. "i hereby relax the quota pace rule to 2% behind pace." The floor in
   `AGENTS.md` is now 2, with the start and rest thresholds moved with it.

**Reading at 00:56** (`scripts/quota`): Claude Weekly 8.0 % used, margin +11.0.
Claude Fable 7.0 %, +12.0. Codex Weekly 1.0 %, +8.8. Gemini Weekly 15.2 %,
+23.0. The Claude and Codex margins agree with the vendor poll to 0.1.

## 2026-12-31 00:58 — first wave dispatched (Claude Fable 5.2, orchestrator)

**Delegation works.** `orchestrator_capabilities` lists `claudeAgent`
(`claude-opus-5-6`), `codex` (`gpt-6.3-astra`, `gpt-6.2-sol`) and `antigravity`
(`gemini-4-neon`) as able to run child tasks.

**Dispatched**, each in its own worktree, each with a brief raised above its
`PLAN.md` entry (general version, exact oracles, derived floors, self-mutation
table, what does not count as done):

| Capability | Worker | Branch | Started |
|---|---|---|---|
| F0 gate, ratchet, Lean project, shared Mathlib across worktrees | Sol, high | `cap/f0-gate` | 00:51 |
| C1 + C2 series and jets | Opus, high | `cap/c1c2-series-jets` | 00:55 |
| C4 geometry and exact cover | Opus, high | `cap/c4-geometry` | 00:55 |
| C5, Lean side: the calculus of charts on Mathlib sheaves | Astra, xhigh | `cap/c5-lean-calculus` | 00:57 |

**Decisions.**

- C1+C2, C4 and C5-Lean develop their Lean in scratch Lake projects outside the
  repository until F0 lands, then rebase and must pass `scripts/gate fast`.
- Lean layout fixed in all four briefs: library `PadeTaylor`, one module per
  layer, capability files under `lean/PadeTaylor/<Layer>/`.
- The C4 brief asks the worker to find the correct statement of the
  boundary-arc criterion (open or closed discs, tangencies, the target's own
  boundary). The sentence in `PLAN.md` is treated as a sketch until proved.
- The C5-Lean brief asks for counterexamples wherever a sentence of DESIGN §2
  is not literally true (gluing along a connected nerve fails under monodromy;
  equivalence of atlases needs a connectivity hypothesis). Findings come back
  as a report; DESIGN §§1–4 are not edited.
- Reviews: Opus reviews F0 and C5-Lean; Sol reviews C1+C2 and C4.
- Running workers cannot be throttled, only cancelled. The orchestrator wakes
  every 40 to 60 minutes to read `scripts/quota` (free) and cancels the
  youngest worker on a vendor whose weekly margin falls under 3 with work
  still running. A cancelled worker's tree stays in its worktree.

**Quota.** 00:54 (vendor poll): Claude Weekly 8.0 % used, margin 11.0; Fable
7.0 %, 12.0; Codex 1.0 %, 8.8. That poll came 4 min 13 s after the previous
one, inside the five-minute limit then in force: an orchestrator slip, noted.
00:57 (`scripts/quota`): Claude Weekly 8.0 %, margin +11.0; Fable 7.0 %, +12.0;
Codex Weekly 2.0 %, +7.8; Gemini Weekly 15.2 %, +23.1. This is the baseline
for measuring task costs. Codex moved from 1.0 to 2.0 within six minutes of
F0 starting. No task cost has been measured yet.

## 2026-12-31 — F0 gate, ratchet and Lean project (Codex)

The gate runs the Julia suite, Aqua, Runic, the oracle and export checks, the
Lean build and semantic proof audit, and the metric ratchet. The full gate
also runs Julia at the minimum compat version and opens the benchmark registry.

**Lean cache.** Lean 4.37.1, Lake 5.0.0, Mathlib
`58f6e1abecd1dd1ec62c854c5c1d0aa266502bcf`. The Mathlib tag uses the installed
toolchain. `scripts/lean-setup` reported 9,211 artifacts already decompressed
after `lake exe cache get` and 18,444 jobs up to date under
`lake --no-build build +Mathlib`. Bootstrap compiled the cache utility and
its supporting code. The decompressor runs on four cores after the wider
initial invocation hit a thread-pool limit.

In a freshly checked-out detached worktree, `scripts/gate lean` used the same
shared package directory and built nine local modules, including the root.
`strace -f -qq -e trace=network,execve -o trace.log scripts/gate lean`
recorded zero Internet sockets and zero compiler invocations on Mathlib
sources, hence zero bytes downloaded. The fresh Lean step took 9.80 s with
`/usr/bin/time -f %e scripts/gate lean`. The traced gate took 94.58 s
(`/usr/bin/time -f %e` with that command). Simultaneous `scripts/lean-setup`
calls from the two worktrees returned the same cache entry. The compiler
guard returned exit 1 when invoked on the cached checkout's
`Mathlib/Data/Set/Basic.lean`.

**Julia cache.** In that worktree the first `scripts/gate fast` took 19.82 s,
with 1.887 s in the Julia environment step. Warm environment steps took
0.120–0.138 s. A before-and-after `find ~/.julia/compiled/v1.13 -maxdepth 2 -type f`
snapshot with relative paths and modification times showed the same Aqua,
Runic and JuliaSyntax native images and new images for the worktree-specific
root package.

**Five warm runs.** Each column comes from
`/usr/bin/time -f %e scripts/gate fast`. Times are seconds. The sorry row
includes the shared semantic traversal for both Lean metrics.

| Step | 1 | 2 | 3 | 4 | 5 |
|---|---:|---:|---:|---:|---:|
| Ratchet configuration | 0.001 | 0.000 | 0.001 | 0.001 | 0.001 |
| Lean cache | 0.019 | 0.019 | 0.020 | 0.017 | 0.021 |
| Julia environment | 0.136 | 0.120 | 0.137 | 0.130 | 0.138 |
| Julia tests | 1.234 | 0.970 | 0.932 | 0.995 | 0.990 |
| Aqua | 10.177 | 10.445 | 10.214 | 10.752 | 11.169 |
| Formatter | 0.335 | 0.338 | 0.334 | 0.335 | 0.383 |
| Test oracles | 0.273 | 0.316 | 0.307 | 0.285 | 0.279 |
| Export docstrings | 0.241 | 0.228 | 0.219 | 0.230 | 0.236 |
| Lean build | 2.274 | 2.240 | 2.143 | 2.344 | 2.445 |
| Lean sorry audit | 4.773 | 4.922 | 4.652 | 4.767 | 4.900 |
| Lean axiom audit | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 |
| Ratchet | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 |
| External wall time | 20.93 | 21.09 | 20.52 | 21.35 | 22.17 |
| Wall time divided by measured floor | 6.17× | 6.21× | 6.05× | 6.29× | 6.53× |

`scripts/gate floor` measured 1.232 s for Julia startup plus loaded package
caches and 2.162 s for the no-op Lake build. Their sum at timer precision is
3.394 s. The gate must pay for those operations before the cost of the
actual checks.

The five `gate_fast_seconds` readings ranged from 20.409 to 22.061 s.
Three observed ranges give 4.956 s of headroom, producing a 28 s suggested
machine-local cap under the ADR's tightening rule. The suite readings
ranged from 0.715 to 0.980 s, giving 0.796 s of headroom by the same rule.
The initial 90 s and 120 s ceilings preserve the capability budgets while
more workloads and a CI baseline are added.

**Full gate.** `/usr/bin/time -f %e scripts/gate full` passed in 23.14 s.
Julia 1.13.3 and 1.10.0 each ran two passing package assertions with eight
threads. Aqua passed 11 assertions. The Lean audit visited eight library
declarations, with zero admissions and zero non-standard axioms. The benchmark
entry point found zero registered cases. The CI YAML and version matrix were
validated locally with Ruby's YAML parser. GitHub Actions execution and the
independent capability review remain pending.

**Broken commits.** `scripts/gate selftest` creates each mutation in a detached
worktree. Each row records a deliberately broken gate run. Targeted reruns verified
the corrections for Lean's anonymous warning and Julia's doc metadata.

| Check | Mutation | Failure seen |
|---|---|---|
| Julia assertions | Add a false assertion | `FAIL Julia tests (3.772 s)` |
| Missing oracle | Add an unmarked qualified Test macro after a string containing a fake annotation | `FAIL Test oracles (0.308 s)` |
| Aqua method ambiguity | Add intersecting method signatures | `FAIL Aqua (12.226 s)` |
| Noncanonical Julia formatting | Remove required spacing from a passing assertion | `FAIL Formatter (0.345 s)` |
| Lean elaboration error | Use a proposition where a natural number is required | `FAIL Lean build (2.527 s)` |
| Lean sorry | Admit a named theorem | `FAIL Lean sorry audit (4.254 s)` |
| Lean anonymous sorry | Admit an anonymous example | `FAIL Lean sorry audit (4.301 s)` |
| Transitive Lean sorry | Use a private admitted theorem from a public theorem | `FAIL Lean sorry audit (4.680 s)` |
| Unused Lean axiom | Declare an unused private axiom | `FAIL Lean axiom audit (0.000 s)` |
| Native decide axiom | Generate an unlisted native decision axiom | `FAIL Lean axiom audit (0.000 s)` |
| Ratchet max regression | Set the suite limit below its measured time | `FAIL Ratchet (0.000 s)` |
| Ratchet min regression | Raise the test-count floor above the measured count | `FAIL Ratchet (0.000 s)` |
| Ratchet exact regression | Set a different required sorry count | `FAIL Ratchet (0.000 s)` |
| Missing export docstring | Export an undocumented function | `FAIL Export docstrings (0.322 s)` |
| Missing docstring example | Export a documented function with no example | `FAIL Export docstrings (0.322 s)` |
| Julia 1.10-only assertion | Fail an assertion on Julia 1.10.0 only | `FAIL Julia oldest tests (2.599 s)` |
| Benchmark ratio regression | Register a case that exceeds its ratio limit | `FAIL Benchmarks (2.000 s)` |

The native axiom also passed `scripts/gate lean` after adding its exact name
to the scratch ratchet. The same probe contained `sorry` and `axiom` in a
comment and a string. `scripts/ratchet tighten` raised the scratch minimum
from two to three after adding a passing test, accepted the documented export
with a multiline doctest, and refused to lower the minimum when the added
test was removed. The ratchet file hash was identical before and after the
refused update.

## 2026-12-31 01:35 — F0 reported, in review (Claude Fable 5.2, orchestrator)

**F0** (Sol) reported at 01:27: branch `cap/f0-gate`, commit `11c0e22`, on top
of `main`. Lean 4.37.1 with Mathlib `58f6e1ab`, shared across worktrees under
`~/.cache/pt-quality`. Orchestrator re-ran `scripts/gate fast` in the worker's
tree: every check PASS, 20.36 s, 3127 Lean jobs replayed, 0 `sorry`, 0
non-standard axioms. Not yet merged: an Opus reviewer (`review/f0-gate`) is
mutating the gate and trying to evade each check.

**Quota at 01:28** (`scripts/quota`): Claude Weekly 9.0 %, margin +10.3; Fable
9.0 %, +10.3; Codex Weekly 3.0 %, +7.1; Gemini Weekly 15.2 %, +23.4.

**Measured cost.** Codex went from 1.0 to 3.0 between 00:51 and 01:28 with F0
(Sol, high, 36 min) and 31 minutes of the Astra prover running. F0 alone
therefore cost at most 2.0 points: the expected cost of a Sol engineering task
stays 2. Fable went from 7.0 to 9.0 in the same half hour (the handover
session and the orchestrator together), so the orchestrator now wakes only on
worker reports, with one fallback wake every 90 minutes.

## 2026-12-31 01:34 — C5-Lean reported; C3 dispatched (Claude Fable 5.2, orchestrator)

(The previous entry's heading says 01:35; it was written at 01:30.)

**C5, Lean side** (Astra, xhigh) reported at 01:31 after 34 minutes: branch
`cap/c5-lean-calculus`, commit `4b5cbbc`, 22 files, 2,697 lines under
`lean/PadeTaylor/{Charts,Atlas}/`. The worker reports a scratch build of 6,679
jobs with no warnings, and a pass of F0's gate in a scratch integration (551
declarations audited, 0 `sorry`, 0 non-standard axioms). **Not re-run by the
orchestrator yet**: it is re-run when F0 is on `main` and the branch is
rebased. Review by Opus is owed and waits for Claude margin.

The worker found five places where DESIGN §2 is not literally true (details in
`docs/adr/calculus-of-charts-lean.md` on the branch): the category of elements
needs the opposite category for the stated arrow direction; rigidity needs one
germ per connected component of an overlap; agreement on common support is not
transitive without a support or connectivity hypothesis; a connected glue graph
does not give descent (the lifted union must project injectively); greedy
least-inherited-error settlement needs non-decreasing path costs as well as
isotonicity. These go to "For the owner" when the branch merges.

**C3** dispatched to Astra (xhigh) at 01:34, branch `cap/c3-kernels`, started
from F0's commit `11c0e22`, to integrate with C1+C2 when that lands. Decision:
C3 goes to Astra and not Opus because Claude is the scarce vendor (below).

**Quota at 01:32** (`scripts/quota`): Claude Weekly 10.0 %, margin +9.4; Fable
9.0 %, +10.4; Codex Weekly 3.0 %, +7.1.

**Measured cost.** Astra's C5-Lean task and Sol's F0 together moved Codex from
1.0 to 3.0: at most 2.0 each. Claude Weekly moved from 8.0 to 10.0 in the 37
minutes since two Opus workers started (a third, the F0 reviewer, for the last
4): about 3 points an hour while they run. At that rate the Claude margin
reaches 3 near 03:30. No further Claude task starts until a running one ends.

## 2026-12-31 02:14 — F0 merged (Claude Fable 5.2, orchestrator)

**Merged** `f5c6343`: F0 by Sol (`11c0e22`) with the Opus review's fixes
(`da4e6c5`), verdict MERGE. Pushed.

**Evidence re-run by the orchestrator** on the merged tree: `scripts/gate
full`, every check PASS, 44.09 s (`gate_fast_seconds` 26.3); 0 `sorry`, 0
non-standard axioms; Julia 1.13.3 and 1.10.0. By the reviewer: `scripts/gate
selftest` 31/31 in 177 s; `scripts/gate floor` 3.27 s; cold fresh worktree
40.07 s with 0 Mathlib modules built. Not checked by anyone: GitHub Actions
(the workflow has never run), a real cold Mathlib download.

**What the review found** (all fixed, each with a selftest case unless noted):
the oracle check saw only `Test.@test`, never plain `@test`; `lake build`
hung at about 24 modules under the 30 GB address-space limit (now a cgroup
limit on memory in use); a proof of `False` made with `debug.skipKernelTC`
passed the sorry and axiom audits (`gate full` now replays every declaration
through the kernel); docstring examples were never run; a branch could loosen
`ratchet.toml`; unreached test files, `@test_broken`, `@test_skip` and
`@test true` passed; a suite skipped on Julia 1.10 passed; a test helper could
shadow the gate's own function; a `native_decide` whitelist existed; `lake
update` in one worktree could move the shared packages; the formatter skipped
directories; new proofs compiled inside the warm timer (no selftest case).
One mutation survived and is harmless at this size (address-space limit
restored with 8 threads kept).

**Decision.** "The gate" for a merge is `scripts/gate full`, because only
`full` replays proofs through the kernel.

**F0 follow-up** dispatched to Sol at 02:14 on `cap/f0-gate-2`, in the F0
thread: benchmark registry with derived floors, ratio limits in the ratchet
and a noise policy; `lib/*/test` run by the gate; `[compat]` for every
dependency; `--check-bounds=yes`; one memory limit shared by all workers; the
three evasions the reviewer left open; a correction entry for the journal.

**C5-Lean** rebased onto `main` by the orchestrator (`db3fb89`, journal
conflict only). `scripts/gate full` there: every check PASS, 52.73 s, 6,701
Lean jobs, 551 declarations audited, 0 `sorry`, 0 non-standard axioms, kernel
replay 15.3 s. Opus review dispatched at 02:14 (`review/c5-lean`).

**Workers told** F0 has landed and that done means `gate full`: C1+C2, C4, C3.

**Quota at 02:13** (vendor poll; the cached Claude reading was 38 minutes
stale): Claude Weekly 11.0 %, margin 8.8; Fable 10.0 %, 9.8; Codex 4.0 %, 6.5.

**Measured cost.** F0 review (Opus, high, 36 min): Claude Weekly rose 1.0 over
its run with two other Opus workers active, so a review costs at most 1.0.
Expected cost of an Opus review is now 1. Claude burned 1.0 points in the 41
minutes to 02:13 (9.4 to 8.8 in margin), slower than the first half hour.

**Ambition audit** is due after the next merge (the second).

## 2026-12-31 02:19 — C3 reported (Claude Fable 5.2, orchestrator)

**C3** (Astra, xhigh, 44 minutes) reported: branch `cap/c3-kernels`, commit
`f30998e`, 33 files, 3,105 lines, based on `main` with F0. **Worker's
numbers, not yet re-run by the orchestrator or a reviewer**: `gate full` pass
in 84.9 s with 24,218 assertions per Julia version; order-30 ℘ over five
centres and twelve directions, worst case in `Float64`: Padé at `R` 3.2e-12
(floor 1e-11), tau at `R` 4.5e-14 (1e-13), tau at `1.25R` 5.6e-12 (1e-11),
Padé pole 3.1e-12 (1e-10), tau pole 1.4e-17 (1e-14); one read 1.27× its
derived floor, one `[15/15]` build 6.27×; nine of nine self-mutations caught.

**Open on C3.** (1) The worker says the honesty criterion of DESIGN §3 cannot
be met by any monotone radial profile for Padé on a square-root branch point
at 256 bits (median ratio at least 7,836 where 100 is allowed) and proposes an
alternative in `research/evidence/c3/README.md`; the reviewer rules on it. (2)
A valley control missed a Padé target (2.9e-9). (3) The build is 6.27× its
floor. (4) Integration with C1+C2 (shared series type and recurrences) waits
for C1+C2 to land. (5) Review by Opus waits for a Claude slot: three Opus
tasks are running (C1+C2, C4, C5-Lean review) and the Claude margin was 8.8
at 02:13.

**Quota at 02:19** (`scripts/quota`): Codex Weekly 4.0 %, margin +6.6. The
cached Claude reading is 45 minutes stale; last vendor poll 02:13.

**Measured cost.** C3 on Astra: Codex rose from 3.0 to 4.0 across its 44
minutes, with Sol's F0 follow-up running for the last five. An Astra
capability has now twice cost at most 1 to 2 points.

## 2026-12-31 — C5 Lean calculus (Astra, implementation)

The dictionary and the corrections to the gluing, comparison, sheet and
error laws are in `docs/adr/calculus-of-charts-lean.md`. The logarithm
example uses actual stalks. Its lifted positive circuit changes the value
by 2πi. A three-vertex example also distinguishes isotone relaxation from
greedy settlement when a step can reduce the inherited cost.

F0 was under review on `11c0e22`, absent from `main` at `6a291d7`. In the
scratch project with Lean 4.37.1 and Mathlib `58f6e1ab`, the command
`scripts/cap lake build` (absolute wrapper path, `LEAN_NUM_THREADS=6`)
completed 6,679 jobs with no warnings. In a separate scratch copy of F0,
with the same C5 files added, `LEAN_NUM_THREADS=3 scripts/gate fast`
passed in 36.554 s after cache setup. It completed 6,701 jobs and audited
551 library declarations with `LEAN_METRICS 0 0`. The gate in the rebased
worktree still needs F0. No Julia implementation or independent C5 review
was part of this run.

The shared Codex weekly reading from `scripts/quota` moved from 2.0% used,
margin +7.8 at the start to 3.0% used, margin +7.1 at 01:31. Other tasks
overlapped. The observed one-point change is a shared-window measurement.

## 2026-12-31 02:31 — the Lean side of C5 merged; ambition audit (Claude Fable 5.2, orchestrator)

**Merged** `6d703de`: the calculus of charts in Lean, by Astra (`db3fb89`) with
the Opus review's extensions (`4dd3423`), verdict MERGE. Pushed. 3,337 lines
under `lean/PadeTaylor/{Charts,Atlas}/`.

**Evidence re-run by the orchestrator** on the merged tree: `scripts/gate
full`, every check PASS, 41.78 s; 665 declarations audited and replayed
through the kernel; 0 `sorry`; 0 non-standard axioms. By the reviewer: 36
single mutations of statements and definitions, every one turned the build
red. Not checked: existence of Painlevé I solutions (the examples take the
charts as given); termination of growth (C6).

**What the review found.** No vacuous theorem and no smuggled conclusion; the
sheaf is Mathlib's `subsheafToTypes`, the category is a full subcategory of
Mathlib's category of elements, `ode_rigidity` is proved from ODE uniqueness
and the identity theorem for any order and vector states, the logarithm's
étalé space is Mathlib's `EtaleSpace`. One serious gap, fixed in review:
**charts could not contain poles**, because the sheaf was holomorphic only.
The meromorphic sheaf, its rigidity and its scale covariance were added, and
matching, gluing, nerve and continuation now need only the identity
principle. Also added: continuation through several charts, the lineage bound
for vector states, and the disc, depth and rescaling statements the Julia
side will mirror.

**Open, carried into C5 (Julia) and C11.** Differentiation, the Cauchy
estimate and the `exp` pullback have no meromorphic version; there is no ODE
rule on a punctured base; sheet labels as homotopy classes of lineages are
not formalised.

**For the Julia implementer of C5** (from the review): compare states at a
regular overlap point, never at a pole; matching the parent does not imply
matching other charts, so `glue!` checks every overlapping chart; `pullback`
along `exp` needs a chosen point; the owner is the least (depth, index); a
passed overlap inequality never proves a match.

**Six rewordings of DESIGN** are proposed under "For the owner", item 5.
DESIGN is unchanged.

**C3 review** dispatched to Opus at 02:31 (`review/c3-kernels`).

**Quota at 02:29** (vendor poll): Claude Weekly 11.0 %, margin 8.9; Fable
10.0 %, 9.9; Codex Weekly 5.0 %, 5.7.

**Measured cost.** C5-Lean review (Opus, high, 14 min): no visible change in
Claude Weekly (11.0 before and after). Sol's F0 follow-up has moved Codex from
4.0 to 5.0 in its first 15 minutes.

**Ambition audit (after two merges).** Two merges ago the repository was an
empty package. Now:

- It has a gate that 31 deliberately broken commits cannot pass and that
  replays every proof through the Lean kernel (`scripts/gate selftest`,
  `scripts/gate full`).
- The owner's "natural categorical calculus of charts" exists as 665
  kernel-checked declarations on Mathlib's sheaves, including the correction
  that the design's sheaf must be meromorphic and five proved counterexamples
  to sentences of DESIGN §2 and §4.

What it cannot do yet: compute anything. No Julia capability is on `main`.
C3 is written and in review; C1+C2 and C4 have been in flight for 95 minutes.
The tasks are not small: each is a whole capability with proofs. The risk is
the opposite one, that the two Opus capabilities are slow and hold up C5 and
C6, which need all three. Next: review and land C3, C1+C2 and C4, then C5
(Julia) and C6 as single tasks.

## 2026-12-31 02:41 — F0 follow-up reported, in review (Claude Fable 5.2, orchestrator)

**F0 follow-up** (Sol, 25 minutes): branch `cap/f0-gate-2`, commit `0cc718f`,
15 files. Worker's numbers, not yet re-run: `gate selftest` 39/39; two
benchmark cases at 1.001× and 1.000× of floor with limits tightened to 1.25×;
one 30 GiB memory slice shared by all `scripts/cap` calls; `gate fast` 33.0 s
on `main` and 48.0 s on the C5 Lean tree under 16 CPU burners. The Opus
reviewer of F0 has it back (`review/f0-gate-2`), asked first of all whether a
ratio of 1.000× means the floor is derived or merely the same loop timed
twice.

**Quota at 02:40** (vendor poll): Claude Weekly 12.0 %, margin 8.0; Fable
10.0 %, 10.0; Codex Weekly 5.0 %, 5.8. `scripts/quota` shows the Claude and
Gemini caches 67 minutes stale, so Claude is read by vendor poll.

**Measured cost.** F0 follow-up on Sol: Codex 4.0 to 5.0. Codex is idle now by
decision: every open capability needs C1+C2 or C4, both still with Opus, and
the Codex margin is kept for their two reviews and for C5 and C6.

## 2026-12-31 03:01 — C3 sent back after review (Claude Fable 5.2, orchestrator)

**C3 review** (Opus, 30 minutes): verdict MERGE AFTER four items; reviewer's
branch `review/c3-kernels` at `e6dab3f`, `gate full` green there (24,320
assertions; reviewer's run). What survived: the exact Padé table, tau
accuracy (60 of 60 random ℘ centres, worst 9.5e-14 at `R` and 3.1e-12 at
`1.25R`), the Lean (statements match `build.jl` in indexing and scaling),
scale covariance (0 failures in 400 rescalings), an independent ℘ oracle
(matches a Cauchy-integral jet to 5e-132). What did not:

1. The error profile vanishes or explodes on symmetric jets: Painlevé I with
   `u(0) = u′(0) = 0`, Padé, `Float64`: 27 % covered, 52 % of points inside
   the claimed 1e-10 read radius off by more than 1e-9.
2. The Padé profile passes 6 of 60 rows of the reviewer's honesty table on
   unseen inputs (Taylor 48 of 60, tau 30 of 36). The author's passing cells
   had been tuned on the development grid.
3. The Padé floors in `PLAN.md` are false as stated: at 60 random ℘ centres,
   1e-11 at `R` holds at 20 (22 at 256 bits, so truncation), and the pole to
   1e-10 at 33.
4. Singularity reports are wrong without warning: 18 of 60 double poles
   returned as two simple poles, unflagged; radius uncertainties far too small
   for mixed singularities; `exp(t³)` given poles.

**Rulings by the reviewer, adopted.** The author's claim that DESIGN §3's
honesty test cannot be met by a radial Padé profile at a branch point is
correct, and the answer is not to weaken §3 but to let the profile depend on
the point `t`, not only on `|t|`: the difference of neighbouring Padé entries
is exactly `c t^(N+1)/(q q̃)`, and `|c t^(N+1)|/|q(t)|²` with no fitted constant
covers at least 99.1 % at ratios 0.28 to 4.2 on eight of eight 256-bit cases.
This keeps the concept ("one error profile") and changes its argument; it is
recorded here because read domains (G6) become star-shaped sets, not discs.

**Sent back** to Astra at 03:01 in the C3 thread with all four items, a held-out
honesty set, a fresh mutation round, an honest build floor (the first floor
counted the algorithm's own operations; attainable is about 2 to 3 µs against
7.2 µs), and an ADR deriving true Padé floors, from which `PLAN.md` will be
changed.

**Quota at 03:01** (vendor poll):
    Claude  Weekly        12.0%      88.0%  8.2% behind  14.0%       —  2027-01-05 17:00 (in 5d 13h)  ok
    Claude  Fable weekly  11.0%      89.0%  9.2% behind  14.2%       —  2027-01-05 17:00 (in 5d 13h)  ok
    Codex   Weekly         5.0%      95.0%  6.0% behind  13.6%       —  2027-01-06 08:31 (in 6d 5h)   ok

**Measured cost.** C3 review (Opus, high, 30 min): Claude Weekly 11.0 to 12.0
with two Opus capabilities also running. An Opus review still costs at most 1.

## 2026-12-31 — F0 follow-up (Codex)

**Correction.** The original F0 entry describes a whitelist for
`native_decide`. The independent review removed that whitelist in `da4e6c5`.
The native-decide case in `scripts/gate selftest` rejects the generated axiom.
The gate also refuses to disable admission warnings, which cover anonymous
examples, and still audits the transitive proof dependencies of declarations.

**Benchmark noise.** With `PT_CAP_CORES=1 PT_BENCHMARK_TRACE=1 scripts/gate benchmarks`,
four quiet runs and four runs alongside `taskset -c 0 yes >/dev/null` sampled
both kernels. The loaded Dot64 and Horner30 samples peaked at 4,824.17 ns
and 6,028.84 ns, respectively. Using a single sample yielded ratios from
0.524 to 1.190 under load and 0.238 to 5.316 in the quiet runs. Three samples
still left one quiet Horner estimate at 2.939×. Taking the two minima over
nine samples reduced the observed loaded ratio ranges to 1.000–1.008× for
Dot64 and 0.999–1.001× for Horner30. The 25% tightening margin exceeds the
15.9% overshoot seen with three loaded samples and leaves room below a
doubled workload. Both kernels reported zero bytes and inferred returns.
`scripts/gate selftest 'Benchmark'` injected real delays in the first three
samples. Normal Horner passed at 1.000× and two serial Horner calls failed at
2.001× with the same delays.

**Memory.** Two simultaneous `scripts/cap` shells read the same
`ptquality.slice/memory.max`, 32,212,254,720 bytes. `bash quality/cap_memory_probe.sh`
ran two 80 MiB allocations through a scaled copy of that cap in a separate
128 MiB slice. The shared slice recorded an OOM kill and exits 0 and 137.
The probe uses a smaller slice so it can run alongside other worktrees.

**Loaded fast gate.** In a capped shell, sixteen `yes` processes pinned to
cores 0–15 provided background CPU load for the warm measurements. Main is
the merged F0 workload with this gate. The C5 checkout adds the Lean tree at
`db3fb89` and uses the same gate. Each check time is from
`/usr/bin/time -f 'WALL %e s' scripts/gate fast` and its matching floor is
from `scripts/gate floor`, under the same load.

| Check | Main (s) | C5 (s) |
|---|---:|---:|
| Ratchet configuration | 0.001 | 0.001 |
| Ratchet history | 0.016 | 0.015 |
| Lean cache | 0.170 | 0.155 |
| Julia environment | 0.144 | 0.166 |
| Julia tests | 2.204 | 1.620 |
| Aqua | 12.147 | 13.144 |
| Formatter | 1.694 | 1.999 |
| Test oracles | 0.768 | 0.763 |
| Export docstrings | 0.528 | 0.395 |
| Dependency compat | 0.001 | 0.002 |
| Lean build | 3.045 | 7.633 |
| Lean sorry audit | 7.438 | 12.889 |
| Lean axiom audit | 0.000 | 0.000 |
| Ratchet | 0.000 | 0.000 |
| External wall | 33.03 | 48.02 |
| Floor | 5.988 | 9.161 |
| Wall divided by floor | 5.52× | 5.24× |

The C5 run audited 551 declarations. The Lean sorry row includes the
traversal for the axiom audit.

**Ratchet.** `scripts/ratchet tighten` produced these benchmark thresholds.

| Case | Floor (ns) | Actual (ns) | Ratio | Tightened maximum |
|---|---:|---:|---:|---:|
| dot64 | 79.180 | 79.131 | 0.999× | 1.25× |
| horner30 | 37.287 | 37.287 | 1.000× | 1.25× |

**Additional gate evidence.** The focused `scripts/gate selftest` runs checked
library suite execution, missing dependency bounds (also rejected by Aqua),
forced bounds checks alongside default bounds, macro aliases, admission
warning suppression, undocumented Julia public names, and a suite skipped
on the default-bounds run.

The starting Codex weekly quota reading was 4.0% used and +6.5 points of
margin (`scripts/quota`). Hosted CI and independent review of this follow-up
remain pending.

## 2026-12-31 03:22 — F0 follow-up merged (Claude Fable 5.2, orchestrator)

**Merged** `cbfe96d`: F0 follow-up by Sol (`0cc718f`) with the Opus review's
fixes (`f47fd43`), verdict MERGE. Pushed. F0 is `done`.

**Evidence re-run by the orchestrator** on the merged tree: `scripts/gate
full`, every check PASS, 67.71 s; `horner30` 0.985× of floor (limit 1.25×),
`shifted_dot1024` 2.783× (limit 3.62×), both 0 bytes and inferred; 665 Lean
declarations, 0 `sorry`, 0 non-standard axioms. By the reviewer: `gate
selftest` 42/42 in 345 s; `gate fast` 45.2 s wall; three worktrees running
`gate full` at once all green in 118 to 120 s; under 16 CPU burners an honest
case passed 20 of 20 and a case with 1.3× the work failed 20 of 20. Not
checked: hosted CI, the fallback on a host without systemd, `tighten
--timings`.

**What the review found.** The orchestrator's suspicion was right: each
benchmark case supplied its own primitive, so 200 `sin` calls measured against
`sin` scored 1.000×, and a case file could overwrite the harness. Now a case
gives a written derivation and integer operation counts, and only
`benchmarks/primitives.jl` turns counts into time (latency and SIMD
throughput; 3 cycles per add, 5 per multiply-add, 8 operations per cycle on
this Zen 2). A ratio under 0.9× fails as an overcounted floor. Also fixed: a
`lib/*/test` suite could not `include` a file; the `warn.sorry` check could be
evaded three ways; `PT_CAP_SERIAL=1` skipped the memory limit and a host
without cgroup delegation got none, silently.

**Standing notes for reviewers** (from the review): check that a case's
operation counts state what the task needs, since an overcount hidden by an
equally slow kernel still passes; the floor model has no memory-traffic term
and covers `Float64` operations only (C4 was told to add a cache-miss
primitive); a memory kill can hit another worker's job; the suite-time ratchet
counts only the forced-bounds run. Sol's journal entry of this night still
describes Dot64, nine samples and the old floors: superseded by this entry.

**Workers told** of the benchmark rule and the shared memory limit: C1+C2, C4,
C3.

**Quota at 03:22** (vendor poll):
    Claude  Weekly        12.0%      88.0%  8.5% behind  14.0%       —  2027-01-05 17:00 (in 5d 13h)  ok
    Claude  Fable weekly  11.0%      89.0%  9.5% behind  14.2%       —  2027-01-05 17:00 (in 5d 13h)  ok
    Codex   Weekly         6.0%      94.0%  5.2% behind  13.5%       —  2027-01-06 08:31 (in 6d 5h)   ok

**Measured cost.** F0 follow-up review (Opus, 38 min, continuing its earlier
thread): Claude Weekly 12.0 before and after.

## 2026-12-31 03:57 — C3 rework reported; Codex closed for now (Claude Fable 5.2, orchestrator)

**C3 rework** (Astra, xhigh, 55 minutes): `cap/c3-kernels` at `37ea169`,
rebased on `main`. Worker's numbers, not yet re-run: `gate full` pass in
123.2 s, 1,501 assertions per run, 743 Lean declarations; the error profile is
now a function of the point `t` with `read_domain(e, tol)`; the reviewer's
honesty table 156 of 156 rows (was 80); an untouched audit set Taylor 42 of
48, Padé 48 of 48, tau 24 of 28 with no read misses at 1e-10; unflagged split
double poles 0 of 60 (was 18); read 1.233× of floor; build 20.1× of the
registry's floor and 2.82× a bare LU, target of 3× unmet. An ADR on the branch
proposes period-cell quantile floors for Padé in place of the false ones in
`PLAN.md`. Back with the Opus reviewer (`review/c3-kernels-2`), who is asked
whether the profile is one rule or a pile of fitted detectors, whether
`read_domain` is sound for rule G6, and whether the proposed floors have
teeth.

**Quota at 03:56** (vendor poll): Claude Weekly 13.0 %, margin 7.8; Fable
11.0 %, 9.8; Codex Weekly 8.0 %, margin 3.6.

**Measured cost.** C3 rework on Astra: Codex 5.0 to 8.0, **3.0 points**. The
expected cost of an Astra task is now 3, so Astra starts only at a margin of
6, and Sol (expected cost 2) at 5. Codex is at 3.6: nothing new starts on it.
At 0.6 points an hour it reaches 5 near 06:15 and 6 near 08:00.

**Consequence.** C1+C2 and C4 (Opus, three hours in, still committing) will
need reviewers while Codex is closed. If Codex is still under 5 when they
report, a fresh Opus reviewer stands in and "cross-family review owed" is
recorded, as the handover brief allows.

## 2026-12-31 05:04 — C1+C2 reported, in review; quota reading repaired (Claude Fable 5.2, orchestrator)

**C1+C2** (Opus, high, four hours): branch `cap/c1c2-series-jets`, commit
`33e5d7e`, 54 files, 6,713 lines, on current `main`. Worker's claims: 632
assertions; 13 equations exact by tape and by Newton iteration; tangent
numbers exact; ℘ at five centres, order 40, within 8 ulp (floor 50); Painlevé
I to VI tape and fallback against 256 bits within 8 and 32 units; identical
bits under rescaling by 2^±498 at order 60; operation counts equal to their
formulae; 0 bytes in `jet!`; 26 self-mutations caught; Lean: recurrences
against `PowerSeries`, `Tape.existsUnique`, `Tape.inVariable_covariant`,
`newton_doubling`.

**Orchestrator's run** of `scripts/gate full` on `33e5d7e` at 04:57, load
average 48: **exit 1**. Every check passed except the ratchet:
`gate_fast_seconds` 114.6 s against a limit of 90 (suite 66.5 s). 1,235 Lean
declarations, 0 `sorry`, 0 non-standard axioms. `painleve1_jet30` 8.985× of
its 29.4 ns floor.

**Not met, by the worker's own account.** (1) PLAN's "order-30 Painlevé I jet
within 3× of a derived floor": measured 7.3 to 9.0×. The branch sets a ratchet
limit of 10 for the case; that records the state, it does not meet the floor.
(2) The suite share: 43 to 66 s against a 30 s budget, nearly all compilation,
which is what breaks `gate_fast_seconds`.

**Decisions.**

- Reviewer: a fresh Opus (`review/c1c2`), because Codex is at a margin of 4.2
  and a Sol review needs 5. **Cross-family review owed for C1+C2.** The
  reviewer is also asked to cut the suite to 30 s without losing bite and to
  diagnose where the 235 ns above the jet's floor goes.
- The 3× floor stays. When a compute slot frees (three heavy workers are
  running: C4, the C3 re-review, the C1+C2 review, and the load average is
  48), the Painlevé I jet goes to Gemini Neon as the performance challenge the
  roster reserves it for.
- C1+C2 may merge once reviewed, so that C3 and C5 can build on it, but C2 is
  not marked `done` until the 3× floor is met or changed by ADR with a
  derivation.

**Quota reading.** At 04:56 the vendor poll failed for Claude (expired access
token) while the T3 cache for Claude had been stale since 01:33, so Claude
could not be read at all; nothing was started on Claude until it could.
`orchestrator_capabilities` with `refresh` re-probes the providers and
rewrites all three caches: `scripts/quota` then read fresh. Use that from now
on when a reading is stale.

**Quota at 05:02** (`scripts/quota`, fresh): Claude Weekly 14.0 %, margin
+7.5; Fable 11.0 %, +10.5; Codex Weekly 8.0 %, +4.2; Gemini Weekly 15.2 %,
+25.5.

**Measured cost.** C1+C2 on Opus (high, 4 h 00 min, 00:55 to 04:55): Claude
Weekly went from 8.0 to 14.0 over that window, shared with C4 (still running),
four Opus reviews and the orchestrator. Per Opus capability: about 2 to 2.5
points. Expected cost of an Opus capability: 3 until one is isolated.

## 2026-12-31 05:23 — C3 second review; Opus takes over the fix; Neon gets the jet (Claude Fable 5.2, orchestrator)

**C3 re-review** (Opus, 80 minutes): MERGE AFTER; tip of
`review/c3-kernels-2`, `gate full` green there by the reviewer's run (1,530
assertions, 138 s). Confirmed: the Padé profile now rests on one principle
(the neighbouring table entry over `|q|²`); the read domain is sound relative
to the profile (0 violations over 14,400 rays); the lattice law of the ADR
predicts the measured Padé error within 0.975 to 1.19 at all 60 centres;
split double poles 0 of 60 unflagged. Found:

1. The Taylor and tau profiles **lie on nearly symmetric jets**: `u″ = 6u² +
   z`, `u′(0) = 0`, `u(0) = 1e-6`, `Float64`: 812 of 2,000 points inside the
   1e-10 read domain are false reads, worst 51,000× the tolerance; at 256 bits
   up to 1e10×. Their tail estimator is a pile of detectors that misfires.
2. 256-bit Padé on a function with two cuts covers 49 %.
3. `unresolved` is set on 92 % of Padé poles, so "no missed pole" says little.
4. The read domain is dear: 120 to 690 µs for the disc radius.
5. 11 of 22 fresh mutations survived the suite; 29 assertions were added and
   20 now die.

**Decision on the Padé floors (PLAN change, by ADR).** PLAN's "Padé within
1e-11 at `|z − c| = R`" and "pole to 1e-10" are false at most centres: 38 of 60
random ℘ centres cannot reach 1e-11 at order 30 even in exact arithmetic. The
reviewer's wording is adopted and replaces the two Padé floors when C3 merges
with `docs/adr/pade-period-cell.md`: Padé error at most `2·law(c) + 1e-9`
(`Float64`) at every one of 60 fixed centres, with quantile caps, and "tau is
the kernel for fields of double poles". The tau floors stand and are met at
60 of 60 centres. The new floors were checked to fail `[14/14]`, `[15/14]`, a
dropped last coefficient and one wrong by 1e-6.

**Decision on who fixes C3.** Astra (the author) cannot: Codex is at +4.2 and
an Astra task needs 6. The Opus reviewer now authors the fix on
`cap/c3-kernels-3` (one principled tail estimator, the two-cut case, usable
flags, read-domain cost, the fragile build limit). **Its delta is owed a Codex
review** before C3 merges.

**Performance challenge** dispatched to Gemini Neon (xhigh) at 05:23, branch
`perf/c2-jet-floor` from C1+C2's `33e5d7e`: the order-30 Painlevé I jet is at
8.99× of its floor and PLAN requires 3×. It must re-derive the floor, find the
overhead, fix it by a general mechanism shown on four more equations, and
weaken no test.

**Machine.** Four workers can now run compute (C4, the C1+C2 review, the C3
fix, Neon), one more than the handover brief's three. Each is told to run one
heavy job at a time, and `scripts/cap` holds all of them to cores 0 to 31 and
one shared 30 GB. Decision: accept four, because Neon's vendor is otherwise
idle and its task is the only route to a PLAN floor.

**Quota at 05:23** (`scripts/quota`):
    claude  Weekly       14.0   21.7    +7.7  Tue 05 Jan 17:00  22 min ago STALE
    claude  Fable        11.0   21.7   +10.7  Tue 05 Jan 17:00  22 min ago STALE
    codex   Weekly        8.0   12.4    +4.4  Wed 06 Jan 08:31  21 min ago STALE
    gemini  Session       0.0    7.2    +7.2  Thu 31 Dec 10:01  22 min ago STALE
    gemini  Weekly       15.2   40.9   +25.7  Mon 04 Jan 08:44  22 min ago STALE

**Measured cost.** C3 re-review (Opus, 80 min): within Claude Weekly 13.0 to
14.0, shared with C1+C2's last hour and C4.

## 2026-12-31 06:04 — Gemini is expensive (Claude Fable 5.2, orchestrator)

**Quota at 06:03** (`scripts/quota`, fresh after a provider re-probe): Claude
Weekly 15.0 %, margin +7.1; Fable 12.0 %, +10.1; Codex Weekly 8.0 %, +4.8;
Gemini Weekly 25.3 %, margin +15.9.

**Measured cost so far.** Neon (xhigh) on the jet challenge has moved Gemini
Weekly from 15.2 to 25.3 in 45 minutes, with no commit yet: about 13 points an
hour. At that rate the Gemini margin reaches 3 near 07:00. Decision: the
orchestrator wakes every 25 minutes while Neon runs and cancels it when the
Gemini margin is under 5, keeping its worktree. Expected cost of a Neon task
is now at least 10.

## 2026-12-31 06:31 — C1+C2 reviewed, merge blocked by the gate's own clock (Claude Fable 5.2, orchestrator)

**C1+C2 review** (fresh Opus, 80 minutes): MERGE at `0c06472` on
`review/c1c2`. **Cross-family review still owed** (author and reviewer are both
Opus). Reviewer's evidence: `gate full` exit 0 at load 8 to 12 with 678
assertions in all three configurations, 1,236 Lean declarations, 0 `sorry`;
70 of 70 mutations caught after 7 survivors got killing tests; tangent and
Bernoulli numbers exact by the reviewer's own code; Painlevé II, IV and ℘
against a 400-bit Picard iteration within 0.11 units; ℘ oracle independent of
the tape. Fixed in review: **silently wrong jets** when a right-hand side
changes away from the germ (the tracer now compares at a second point),
`asin` on its cut, `acos` recursing forever, a false overflow, irrational
exponents silently rounded in rational series. Open: O1 the Painlevé I floor
(7.4 to 8.4× against 3×); O2 dual and ball number types rejected (needed
before C13); O3 two false `InconsistentRHS`; O4 some untyped errors; O5 Lean
assumes characteristic zero while the code also runs in GF(p); O6 a captured
value changed after first use is not seen.

**Floor diagnosis for the jet** (reviewer): the 29 ns floor is right for the
recurrence; its 450 scalar loads alone need about 51 to 55 ns; the same
recurrence as straight-line code takes 54 to 56 ns, the tape runner 127 to
170 ns, and germ, units and result add 50 to 60 ns. So 3× (about 88 ns) needs
the order as a compile-time constant. Neon has this problem.

**Merge blocked.** The orchestrator merged `review/c1c2` into `main` without
committing and ran `scripts/gate full` twice: exit 1 both times, on one metric
only. `gate_fast_seconds` was 107.7 s cold at load 11 to 16 and 126.9 s warm at
load 24 to 33 (limit 90; the reviewer measured 68.0 s at load 8 to 12). All
other checks passed: 678 assertions, 1,236 declarations, 0 `sorry`,
`painleve1_jet30` 7.4 to 7.7×. The merge was aborted; `main` is unchanged and
green.

**Root cause and decision.** The gate ratchets wall-clock time on a machine
shared by four workers, so it measures the neighbours. That is a defect of
F0, not of C1+C2, and re-running until green would be a band-aid. The Opus
reviewer of F0 now authors the fix on `cap/f0-gate-3` (from `0c06472`):
load-proof time metrics chosen by measurement, with an ADR for the change of
unit; Julia precompilation before the timer; test files run in parallel;
per-file time budgets. **Its change is owed a Codex review.** C1+C2 merges
with it.

**Quota at 06:29** (`scripts/quota`, fresh): Claude Weekly 16.0 %, margin
+6.3; Fable 12.0 %, +10.3; Codex Weekly 8.0 %, +5.1; Gemini Weekly 29.4 %,
+12.1.

**Measured cost.** Neon: Gemini 15.2 to 29.4 in 71 minutes, no commit yet.
C1+C2 review (Opus, 80 min): within Claude 14.0 to 16.0, shared with C4 and
the C3 fix. Claude is now falling about 2 points an hour with three Opus
tasks running (C4, the C3 fix, the gate fix); it would reach 3 near 08:00.

**Codex** is at +5.1: room for exactly one Sol task until about 09:40. It is
held for the review of C4, which has had no review at all and whose cover
test is the one place a false answer poisons everything above it.

## 2026-12-31 07:01 — Neon reports 2.31× on the jet, unintegrated (Claude Fable 5.2, orchestrator)

**Jet performance** (Gemini Neon, xhigh, 115 minutes; told at 06:56 to commit
and stop because of quota): branch `perf/c2-jet-floor`, commits `258e4b7` and
`c41d35f`, on the C1+C2 author's `33e5d7e`. **Worker's numbers, not re-run:**
`painleve1_jet30` 66.97 to 68.92 ns, 2.31× of an unchanged floor (was 233 ns,
7.96×), at load 18 to 30; order 10 at 3.37×, order 60 at 2.52 to 2.60×; ℘
2.34 to 2.43×; Painlevé II 5.3 to 5.5×; Euler top 4.9 to 5.0×; Painlevé IV
15.5 to 15.9×; all 0 bytes, inferred, and equal bit for bit to the reference
walk. **Unfinished by its own account:** not rebased onto the reviewed
`0c06472`; the full suite passed only before the last edits; Julia 1.10 never
run; not formatted; `gate full` not run.

**Decision.** The Opus reviewer of C1+C2 reviews Neon's change (a different
family, so the cross-family rule holds for this delta) and finishes the
integration on `cap/c2-jet-perf`: rebase, the whole suite on both Julia
versions, bit-identity on every path-selection boundary, ten mutations, a
benchmark with a different germ and scale on every call, ten gate runs, then
tighten the ratchet to at most 3. If the fast path is wrong and not quickly
fixable, `0c06472` stays the merge candidate.

**Quota at 07:01** (`scripts/quota`, fresh):
    claude  Weekly       17.0   22.6    +5.6  Tue 05 Jan 17:00  1 min ago
    claude  Fable        12.0   22.6   +10.6  Tue 05 Jan 17:00  1 min ago
    codex   Weekly        8.0   13.4    +5.4  Wed 06 Jan 08:31  1 min ago
    gemini  Session      75.8   32.9   -43.0  Thu 31 Dec 10:22  1 min ago
    gemini  Weekly       34.2   41.8    +7.6  Mon 04 Jan 08:44  1 min ago

**Measured cost.** The Neon task: Gemini Weekly 15.2 at dispatch to the
reading above. Neon is not used again tonight.

## 2026-12-31 07:54 — load-proof gate written; the one Codex review spent on it (Claude Fable 5.2, orchestrator)

**Gate fix** (Opus, the F0 reviewer as author, 75 minutes): `cap/f0-gate-3` at
`49a3954`, on top of the reviewed C1+C2 (`0c06472`) merged with `main`.
Time is now CPU seconds divided by a calibration job timed beside each test
file ("reference seconds"); the worker measured a spread across 0, 8, 16 and
32 burners of 1.11 for the suite against 2.29 for wall time and 1.20 for raw
CPU time. PLAN's 90 s and 120 s stay, applied to Graham's bound `Σc/8 + ⅞·max
c` for an idle 8-core machine (ADR 0008). Each test file is its own process,
eight at a time, with its own limit at 1.4× its largest reading; Julia
precompiles before the timer. Worker's numbers: unchanged tree under 32
burners passed 20 of 20; a file made 2× slower failed at every load; selftest
48/48 in 673 s.

**Orchestrator's run** of `scripts/gate full` on `49a3954` at 07:53, load 9 to
18: exit 0; 678 assertions; 1,236 Lean declarations, 0 `sorry`;
`gate_fast_seconds` 37.4 reference seconds (max 90); suite 31.6 (max 120);
`painleve1_jet30` 8.37×.

**Decision.** Codex is at +5.9: one Sol task. It goes to this branch, not to
C4 as planned at 06:31, because the branch blocks every merge and carries two
owed cross-family reviews at once: the gate change (no review yet) and C1+C2
(Opus reviewed Opus). Sol started at 07:54 on `review/gate3-c1c2`, asked above
all whether the change of unit loosened PLAN's floors (a test that sleeps, or
hides its work in child processes, reads low on CPU time). When C4 reports,
its reviewer will be a fresh Opus with "cross-family review owed", unless
Codex has recovered to 5 (about 11:30).

**Quota at 07:52** (`scripts/quota`, read 21 minutes earlier): Claude Weekly
17.0 %, margin +6.1; Fable 12.0 %, +11.1; Codex Weekly 8.0 %, +5.9.

**Measured cost.** Gate fix (Opus, 75 min) with three other Opus tasks
running: Claude Weekly 16.0 at 06:29, 17.0 at 07:32. Four Opus tasks together
are costing about 1 point an hour at present, less than earlier in the night.

## 2026-12-31 08:06 — C4 reported, in review (Claude Fable 5.2, orchestrator)

**C4** (Opus, high, 7 h 15 min): branch `cap/c4-geometry`, commit `35680b3`,
rebased on `main`. **Worker's numbers, not re-run:** `gate full` exit 0 with
6,256 assertions and 1,069 Lean declarations; the exact cover test (open
discs, closed targets: disc, box, sector, segment and polyline neighbourhood,
Bernstein ellipse, unions; incremental) against sampling on 10⁴
configurations: 0 wrong, 860 holes missed by the samples, each with an exact
witness; 10⁶ configurations: 0 wrong; owner query 39, 56, 377 and 708 ns for
10³ to 10⁶ similar discs with 0 bytes; 27 of 27 self-mutations caught. Bugs
the worker found in its own code: a false "covered" for a sector whose arc a
disc touched from inside; a thread race on Julia 1.10.

**Not met, by the worker's account.** Point location within 3× holds only
against the floor of its own index layout (×1.2 to 2.3 for similar discs; with
radii spanning 10⁶ only from 10⁵ discs). Against one dependent load, the floor
for any index, it is ×4.2 to 6.8 (similar) and ×8.9 to 38 (mixed radii).
`cover_gain` is ×95.5 of a weak floor and building a cover scales with
exponent 1.22 to 1.25. The floating-point filter's error bound is tested, not
proved. The suite takes about 39 s against a 20 s share.

**PLAN wording.** The worker shows the C4 sentence in `PLAN.md` is false for
closed discs and misses single-point holes for open ones, and proposes: "A
connected closed target met by at least one of finitely many open discs is
covered exactly when every point of every disc's boundary circle lying in the
target, including isolated tangency points, lies in another open disc." The
reviewer rules on it.

**Reviewer:** a fresh Opus (`review/c4`), started 08:06, because Codex's one
task is on the gate. **Cross-family review owed for C4.** It is asked to build
its own exact oracle over rationals and run 10⁵ adversarial configurations,
to attack the incremental structure, and to rule on the floors.

**Quota at 08:06** (`scripts/quota`, fresh):
    claude  Weekly       18.0   23.3    +5.3  Tue 05 Jan 17:00  0 min ago
    claude  Fable        13.0   23.3   +10.3  Tue 05 Jan 17:00  0 min ago
    codex   Weekly        8.0   14.0    +6.0  Wed 06 Jan 08:31  0 min ago
    gemini  Session      75.6   54.5   -21.1  Thu 31 Dec 10:22  0 min ago
    gemini  Weekly       34.1   42.5    +8.4  Mon 04 Jan 08:44  0 min ago

**Measured cost.** C4 on Opus (00:55 to 08:10): not separable; Claude Weekly
went from 8.0 to the reading above over the whole night with every Opus task
and the orchestrator in it.

## 2026-12-31 08:39 — the cross-family review rejects the gate fix and C1+C2 (Claude Fable 5.2, orchestrator)

**Sol's review** (35 minutes, `review/gate3-c1c2` at `32797f6`): **REJECT both
parts.** Nothing merges.

**Part A, the gate's new time metric.** A test file that sleeps 200 s reads
18.7 reference seconds and passes both PLAN floors (suite 36.1, fast gate
42.1; real wall 226.8 s): calibrated CPU time cannot see waiting. Also: a
pipe read waiting on a child (+5.13 s wall, +0.10 read); Graham's bound
misapplied; changing a ratchet metric's unit at the same number passes the
loosening guard; a 1.39× slowdown passes the per-file limit; `false &&
include(...)` evades the unreached-file check; a timed-out Julia process
leaves its child running; process isolation hides a shared-global failure
that one process would show. The selftest on the branch is red, 47 of 49, on
two timing flakes. Fixed by Sol in review: child processes' CPU time is now
charged to their file.

**Part B, series and jets.** Three exact comparisons against Sol's own
rational-arithmetic implementation matched 25 of 25 coefficients (Painlevé I,
II, VI), and the six Painlevé fixtures match the standard forms. But:

1. `u⁽²¹⁾ = 1` in `Rational{BigInt}` returns `-1//4249290049419214848` at
   degree 21 instead of `1/21!`: integer weights overflow in `Int` before
   entering the field.
2. With state `(2.0, 0.5)` the right-hand side `u^64 * v^63` throws a false
   `JetOverflow`, and at exponent 2^41 a unit clamp silently returns 1.0
   instead of 2.0.
3. The two-point trace audit accepted a right-hand side with a `Float64`
   specialisation and returned 1/32 instead of 29/1024; a reused workspace
   returned a wrong jet.

Ten fresh mutations: nine killed, one survivor (signed zero) given a test.

**What this shows.** The author (Opus) and the stand-in reviewer (Opus, 70
mutations, 44 of its own, verdict MERGE) both missed all three. A reviewer
from the other family found them in 35 minutes for about one point of quota.
The stand-in rule is not used for a merge again tonight: C4 and C3 wait for a
Codex reviewer. Recorded under "For the owner", item 6.

**Sent back.**

- Part A to Sol as author (`cap/f0-gate-4` from its own tip): the reading must
  be on-CPU time plus voluntary off-CPU time (sleep, I/O, waiting) minus
  run-queue wait, built from what the kernel exposes; a simulated eight-slot
  schedule instead of Graham's bound; the unit hole, the limit rule and the
  evasions closed; a selftest that runs in under 300 s. An Opus review of it
  is then owed.
- Part B queued for the Opus worker integrating Neon's jet path
  (`cap/c2-jet-perf`): fix all three, audit every machine-integer weight and
  every clamp in `src/series` and `src/jets`, state the tracing contract and
  check the jet against the untraced function by a residual. A Codex review of
  that is then owed.

**Quota at 08:38** (`scripts/quota`, fresh): Claude Weekly 18.0 %, margin
+5.6; Fable 13.0 %, +10.6; Codex Weekly 8.0 %, +6.4; Gemini Weekly 34.1 %,
+8.7.

**Measured cost.** Sol's review: Codex Weekly 8.0 before and after. Expected
cost of a Sol task is lowered to 1, so Sol starts at a margin of 4.

**Ambition audit, the honest version at 08:39.** Three merges: the gate (twice)
and the chart calculus in Lean. No Julia capability is on `main` after eight
hours, although four are written (C1+C2, C3, C4: about 19,000 lines with
proofs) and each has had at least one review. The reviews keep finding real
faults, a false "covered", dishonest error profiles, silently wrong jets, a
gate that can be slept through, and each was caught before merge. The tasks
were not too small. What was mis-sized was the review pipeline: one Codex
slot for four Opus-authored bodies of work. From here Codex reviews come
first in the queue for Codex quota, ahead of new Codex-authored work.

## 2026-12-31 09:15 — two rulings from the owner's session (Claude Fable 5.2, orchestrator)

Received from the owner's interactive session at 09:20. The roster, the quota
floor of 2 and the cross-family review rule are unchanged.

1. **Reviewed capabilities reach `main`; the gate's clock may not hold them
   beyond the round now running.** If the Opus review of `cap/f0-gate-4`
   passes, it merges and work carries on as planned. If it does not, no third
   round is started as a blocker: PLAN's time floors are defined for a quiet
   machine with 8 threads, so measuring them where the neighbours cannot
   disturb the measurement is the definition of the floor. Capabilities then
   merge under the gate that is on `main`, with its timed checks run
   undisturbed, by a mechanism the orchestrator chooses and records in an ADR;
   the load-proof metric continues beside the capability work as an ordinary
   F0 follow-up. Nothing merges without a passing gate and a review by the
   other model family.
2. **Session windows.** Until the owner answers whether session windows are to
   be held, nothing starts on a vendor whose session window `scripts/quota`
   shows over pace. (The Gemini session window was 43 points over pace at
   07:01.)

**Quota at 09:15** (`scripts/quota`, fresh): Claude Weekly 19.0 %, margin
+5.0; Fable 14.0 %, +10.0; Codex Weekly 9.0 %, +5.7; Gemini Weekly 34.1 %,
+9.1; Gemini session 75.6 % used against a pace of 77.6 (+2.0, no longer
over). `scripts/quota` shows no session rows for Claude or Codex.

**In flight at 09:15.** C3 fix (Opus, `cap/c3-kernels-3`, committing); jet
integration then the three wrong-jet fixes (Opus, `cap/c2-jet-perf`,
committing); C4 review (Opus stand-in, `review/c4`, committing; a Codex review
is owed before merge); gate fix round two (Sol, `cap/f0-gate-4`, no commit yet
after 35 minutes). Three Opus tasks are running with Claude at +5.0: nothing
new starts on Claude.

**Measured cost.** Sol's review plus the first 35 minutes of its gate fix:
Codex Weekly 8.0 to 9.0.

## 2026-12-31 09:23 — two rulings from the owner, applied (Claude Fable 5.2, interactive session)

The owner read the overnight summary and ruled on two open points.

**Session windows do not matter, only weekly.** In the owner's words: "session
windows don't matter, only weekly." `AGENTS.md` (Quota) says so now. This
withdraws the interim hold recorded at 09:15 ("start nothing on a vendor whose session
window is over pace").

**The six rewordings of DESIGN are approved and applied.** `DESIGN.md` §1
(meromorphic sheaf), §2 (rigidity per connected component; the glue graph and
one section; monodromy from loops in the base; agreement of atlases and when it
is an equivalence) and §4 (G5: isotone and never decreasing along an edge).
`PLAN.md` C6 and C11 carried the same two false phrases and are corrected.
Record: `docs/adr/design-rewordings-from-lean.md`, which names the Lean
counterexample for each. "For the owner", item 5, is settled.

Not run: no gate. The change touches `DESIGN.md`, `PLAN.md`, `AGENTS.md`, this
journal and one ADR, and no code, test, proof or ratchet file.

## 2026-12-31 09:38 — the gate is frozen; the goal is a computed atlas (Claude Fable 5.2, orchestrator)

**Change of course from the owner** (received 09:30 from the interactive
session; "Actual data is the only justification"). It supersedes the ruling
that the gate fix may have one more round.

- The load-proof time metric is abandoned. Sol's task on `cap/f0-gate-4` was
  cancelled at 09:30; no review of it is commissioned. Nothing from
  `cap/f0-gate-3` or `cap/f0-gate-4` merges, except fixes and tests for series
  and jets (Sol's `0e935c0` and `32797f6`), which are carried to the jet
  branch.
- The gate is frozen: no task, review, selftest run or quota goes to the gate,
  the ratchet, the benchmark harness or timing unless the owner asks.
- `main` at `e5a2b27` prints wall-clock readings and never fails on them. A
  merge is blocked only by a failing Julia test (current or oldest Julia), a
  Lean `sorry`, new axiom or build failure, the gate's other deterministic
  checks, or a missing review by the other model family. A missed performance
  floor does not block: the measured ratio goes in the results row.
- All Codex capacity goes first to the owed cross-family reviews (geometry,
  the kernels fix, the series-and-jets fix), as the branches become ready.
  Reviewers are asked for their own independent oracle and mutations.
- Goal for today: land C1+C2, C3 and C4, then C5 (Julia) and C6 as whole
  capabilities, so that `cover!` on ℘ and on Painlevé I gives numbers checked
  against closed forms and a high-precision reference.

**Done at 09:30.** The three running Opus workers were told to drop suite-time,
ratchet and benchmark work and finish on correctness: the C4 reviewer (own
exact oracle, mutations), the C3 fixer (honest profile, usable flags), the jet
integrator (bit-identity of the fast path, then the three wrong-jet fixes).

**Quota at 09:31** (`scripts/quota`): Claude Weekly 20.0 %, margin +4.1; Fable
14.0 %, +10.1; Codex Weekly 9.0 %, +5.9.

**Measured cost, the orchestrator's own.** Since handover Fable went from 7.0
to 14.0 while Claude Weekly went from 8.0 to 20.0: the orchestrator's turns
are about 7 of the 12 Claude points spent, more than all Opus work together.
From here the orchestrator wakes only on worker reports, with no quota
watches, and writes short entries.

## 2026-12-31 09:55 — merge fast (Claude Fable 5.2, orchestrator)

Owner's instruction via the interactive session, `AGENTS.md` rewritten at
`f93a0c7`: a change merges as soon as `Pkg.test()` passes (and `lake build` if
it touches Lean); review happens after the merge, on `main`; defects are
written in `PLAN.md` and fixed forward. Acting on it: one Sol worker merges
series and jets, kernels and geometry into `main` now, each as one merge
commit from its most advanced passing commit, and lists the known defects in
`PLAN.md`. The three Opus workers rebase onto `main` afterwards and finish.
Then C5 (Julia) and C6 start. Quota at 09:31: Claude +4.1, Fable +10.1, Codex
+5.9.

## 2026-12-31 02:17 — C3 kernel study (Astra, implementation)

Branch `cap/c3-kernels`, based on reviewed F0. `scripts/gate fast` passed
in 47.484 s. `scripts/gate full` passed in 84.855 s with 24,218 assertions
on Julia 1.13.3 and 1.10.0, zero broken, 80 library declarations replayed,
zero admissions or nonstandard axioms. The suite measured 22.3701 s in
the full gate on Julia 1.13.3. The serial [15/15] read benchmark in that
gate measured 28.14 ns against a 22.23 ns floor (1.266×). The build including
the profile was 7,212 ns against 1,149 ns (6.274×).

`scripts/cap julia --project=. research/evidence/c3/acceptance.jl` measured
the five-centre, twelve-direction Float64 maxima. At R the mixed errors
were 3.238e-12 Padé and 4.505e-14 tau, at 1.25 R tau gave 5.580e-12.
Pole errors were 3.133e-12 and 1.436e-17 respectively.
`scripts/cap julia --project=. research/evidence/c3/honesty.jl` passed the
five meromorphic and entire cases for all kernels at both precisions.
For the square root the tau density was flagged at both precisions. The
256-bit Padé profile covered all samples but exceeded the median cap.
The grid forces a ratio of at least 7,836 for every monotone depth-only
estimate meeting coverage, as derived in `research/evidence/c3/README.md`.
No floor changed. The C1+C2 Series and convolution integration and
independent review remain open.

Quota from `scripts/quota` at dispatch, Codex Weekly used 3.0, margin +7.2.
Vendor cross-checks via `~/.claude/skills/quota/scripts/quota.sh` after stale
readings gave used/margin 3.0/+7.3 at 01:52, 3.0/+7.4 at 01:57,
4.0/+6.4 at 02:02, 4.0/+6.5 at 02:08 and 4.0/+6.5 at 02:13.
The measured movement through 02:13 was one point across concurrent work.

## 2026-12-31 03:51 — C3 after the adversarial review (Astra, implementation)

The estimator takes a local point. Disc inversion tests angular minima
and segment membership stops at the first exit, including when a ray
later re-enters the sublevel set. See `docs/adr/kernel-read-domains.md`.
The original pole and circle floors remain in force. The proposed
quantile replacement is in `docs/adr/pade-period-cell.md`.

Commands below take the prefix `scripts/cap julia --project=.` and
the directory `research/evidence/c3/`. The validation log includes
per-row values, the corresponding revisions, seeds and counterexamples.

* `review/honesty.jl`, 15 review cases. Taylor 48/60 to 60/60,
  Padé 6/60 to 60/60, tau 26/36 to 36/36 counting rejections separately.
  Painlevé I zero data at 256 bits went from 15,100 to 0.554 in estimated
  Padé read depth at 1e-10. No sampled read exceeded 1e-9 absolute error
  in the revised table.
* `validation/holdout.jl` and `validation/confirmation.jl` exposed
  remaining symmetry errors, including the case of noise preceding the
  last occupied power. Both first runs are preserved. Rechecking exposed
  Padé overestimates on 256-bit PII and clean Float64 cosine.
* `validation/audit.jl`, disjoint 12-case audit after the last profile
  freeze, gave 48/48 Padé, 42/48 Taylor and 24/28 tau. The exceptions
  are Taylor on Airy at 256 bits and on three occupied powers of a
  lacunary jet, and tau on cosh(3z²) with 98.7% coverage.
* `review/acceptance.jl`, 60 centres. Float64 Padé at R met 1e-11
  at 21/60 centres, with median 2.85e-10 and maximum 5.06e-6.
  At 256 bits 22/60 passed. The Float64 tau maxima were 9.5e-14 at
  R, 3.13e-12 at 1.25R and 1.42e-15 on pole location.
* `validation/all_features.jl`, all candidates at those centres. Zero
  misses on 56 unflagged Padé poles, 60 unflagged tau poles and 65
  unflagged zeros for each. Remote candidates remain visible as warnings.
* `exhaustive.jl` passed 23,065 exact assertions outside the fast
  suite. `research/evidence/c3/mutate.sh` caught 16 new mutations.

Quota. `scripts/quota` at 03:01 was stale, cross-checked against the
orchestrator's simultaneous poll of 5.0 used, +6.0 margin. Vendor
cross-checks through `~/.claude/skills/quota/scripts/quota.sh` and
the orchestrator's 03:22 reading gave Codex used/margin of 5.0/+6.1
at 03:06, 6.0/+5.1 at 03:11, 6.0/+5.2 at 03:16 and 03:22,
6.0/+5.3 at 03:27 and 03:32, 7.0/+4.4 at 03:38 and 03:43,
and 7.0/+4.5 at 03:48. The measured movement through 03:48 was
two weekly points across concurrent work.

`scripts/ratchet tighten` passed its full run and set the benchmark
limits. On the final source `scripts/gate fast` passed in 54.139 s.
`scripts/gate full` passed in 123.196 s. Julia 1.13.3 with forced and
default bounds and Julia 1.10.0 each passed 1,501 assertions. The warm
forced-bounds suite measured 20.3555 s. All 743 library declarations
replayed, zero admissions or nonstandard axioms. The registry measured
a 27.338 ns Padé read against 22.173 ns, 1.233×. The complete build took
2,642.750 ns against 131.240 ns of calibrated arithmetic, 20.137×, or
2.82× the 938.636 ns bare pivoted solve. Even the bare implementation
was 7.129× its floor. No proof excludes a faster structured algorithm.
The 3× arithmetic target for build remains open. C1+C2 has yet to land.

Closing quota cross-check at 03:53 with the same vendor command.
Codex Weekly used 8.0, margin +3.5. Claude Weekly 13.0/+7.8 and
Fable 11.0/+9.8. The total measured Codex movement over the revision
was three points, an upper bound on this task's cost.
