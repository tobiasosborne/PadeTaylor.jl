# Journal

Append-only, newest entry last. An entry says who, when, what was decided or
measured, and the evidence. The section "For the owner" at the top is the only
part that is edited in place: it lists what needs the owner's decision.

## For the owner

1. **Name.** The package is still called `PadeTaylor`, to match the repository
   and the old README. Its scope has outgrown the name. A rename (suggestion:
   `AnalyticAtlases`) is mechanical while nothing is released.
2. **Nothing has been pushed.** The repository is public. All work is local
   commits on this machine until you push.
3. **Gemini is not being used.** The quota tool shows no Gemini row, so its
   pace cannot be checked.
4. **Licence.** AGPL-3.0 was carried over from the old package unchanged.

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

