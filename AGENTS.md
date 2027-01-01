# Founding principles

1. **Build the thing.** The package is the atlas of charts described in
   `DESIGN.md`. Progress is what `main` can compute, and nothing else counts.
2. **Merge first, test on `main`.** A change goes to `main` as soon as its
   author believes it works; nothing has to pass beforehand. The full tests run
   on `main` afterwards. A failure is fixed forward or the merge is reverted,
   at once.
3. **No other rules.** Adding one takes the owner's say-so and data showing it
   is needed.

---

# Workflow and weather: guidelines, not rules

Everything below this line describes how we are working at the moment. It is
fluid: it changes from session to session, as the specs shift and drift and as
we learn. That is a feature, not a bug. Nothing below is a rule, and none of it
may be read as one, enforced as one or used to hold work up. Where it gets in
the way, do the sensible thing and change this text.

## Workflow

- **Work is a target computation**: "`main` computes X, checked against Y."
  For example, an atlas of Weierstrass ℘ on a box, read against the closed
  form.
- **One driver takes a target end to end**, through whatever layers it needs.
  Others work behind it on the same path: deepening a layer the driver already
  uses, or attacking what has landed.
- **Everyone merges their own work, often**: whole pieces of a target, straight
  to `main`, and pushed. The full tests are `Pkg.test()` (`test_args = ["atlas"]` runs one group) and `lake build` in
  `lean/`. While many agents merge at once, each runs the tests of what it
  touched, and the orchestrator runs the full tests on `main` around the clock.
- **`main` may be red.** Nobody waits for green. Whoever sees a failure fixes it
  forward.
- **Attack on `main`.** An agent from a different model family builds its own
  oracle, tries to break what has landed, and fixes what it finds.
- **Progress is a script's output.** Each target has a runnable example on
  `main` that prints the comparison. The git log is the record.
- **The design follows the code.** When code or a proof shows `DESIGN.md` is
  wrong, edit it. Use Lean where the mathematics is in doubt or a proved law
  makes a good test oracle.
- **Visual work follows `design/package/DESIGN.md`.** Read it first. Take every
  colour and face from `design/package/tokens.css`. After building, use the
  design-package skill's checks.

## Weather

Quota and compute are weather, and so is which model does what. They are
discussed at the start of a session and updated as it goes. Ask, or look with
`scripts/quota`, before assuming.

As last discussed, on 2027-01-01 at 11:00, with the owner back after a night away:

- **Quota.** The owner's word: at or under pace on every vendor, watched
  closely. `scripts/quota` shows the margin, and a positive margin is room.
  What the night measured, per agent: one Opus 5.6 worker with the
  orchestrator's turns uses about 0.75 points of Claude's week an hour against
  a pace of 0.6, so one worker runs and a second only when there are 2.5
  points of room. One GPT-6.3 Astra at extra high uses a point of Codex's week
  in about 55 minutes, three times pace, so it works in stints and pauses
  when the window is over pace (no Astra at `persistent` effort: the owner's
  word). One Gemini 4 Neon agent took a point of Gemini's week in five
  minutes: no Gemini agents without the owner's say-so. T3 Code refreshes the
  readings only while its window is in use, so at night the orchestrator
  forces a refresh before it trusts one; `scripts/quota-watch` waits for a
  change that needs the orchestrator, reads Codex's window from the live
  session log, and logs every reading to
  `~/.cache/pt-quality/orchestrator/quota.log`.
- **Compute.** Since the night of 1 January, nine tenths of the machine: CPUs
  3-31 and 35-63 and 100 GB, shared by everything this project runs, until
  the owner says otherwise (before: CPUs 16-31 and 48-63, 60 GB). The other
  project still runs on the rest and needs its memory, which is why the memory
  share stops at 100 GB. `scripts/cap` runs a command inside the share: put it
  in front of every build, test and computation. It gives Julia 12 threads;
  `PT_CAP_THREADS=58` or `julia -t 58` gives one run the whole share. Every
  call of `scripts/cap` sets the memory limit again, so a worktree with an
  older copy puts the older limit back: merge `main` when the share changes.
- **Who does what.** Fable 5.2 owns the project and orchestrates. The goal is
  in `PRD.md`: the Painlevé Project. On `main` since the night: the Airy edge
  with 1000 pole curves (S1), the general solutions of P III, P V and P VI on
  their Riemann surfaces (L5), the connection maps of all six equations,
  zeros, τ functions and Hamiltonians, Bäcklund transformations as `map` on
  an atlas, 25 named solutions, two theorems checked by Lean's kernel from
  certificates that Julia writes (V2 from a germ, V4 from the tritronquée's
  condition at infinity), and the launch design package (`design/package/`)
  with the README, the web viewer and `docs/padetaylor-architecture.pdf`
  made from it. Three agents work. One GPT-6.3 Astra (the prover) has the
  first pole of the tritronquée in Lean, unfinished on its branch, and then
  the derivation of the P III and P V connection formulae, which are checked
  numerically and not derived. One Opus 5.6 (the engine) has "a Painlevé
  transcendent as one would get a Bessel function": a fast first value,
  reads at any argument out to infinity, and tables generated from atlases
  (items 3, 4 and 8 of the PRD). One Opus 5.6 builds views of the
  many-sheeted solutions for the web viewer, at the owner's request, and
  publishes them (live since 11:23; it is now on a fault the owner saw, the
  surface vanishing when the solution is changed). One Opus 5.6 orchestrates
  a launch film of one minute in `film/`, with the sound from Codex: for the
  film alone the owner allows Claude and Codex up to one point over pace.
  To leave it that room, the prover pauses when Codex reaches pace and the
  engine pauses when Claude's weekly margin falls under 0.3. Waiting for the owner's word: the
  scope in `PRD.md`, design leads 2 and 3 on the branch
  `t3/launch-design-package`, a documentation site and registration, and
  whether a Gemini agent may attack. The connection library is tested by its
  author alone, and nothing from the night has been attacked by a third
  model family (A2). The test lanes run as systemd user units
  (`pt-lane-julia`, `-lean`, `-examples`) and write to
  `~/.cache/pt-quality/main/results.tsv`; they do not survive a restart of
  the machine, and `~/.cache/pt-quality/main/start-lanes.sh` starts them
  again. Two `salvage/*` branches hold drafts that still fail (the L1/L3
  library, the `Twofold` jet).
- **Scale.** The targets in `PLAN.md` are meant to be outrageous. In November
  the Riemann hypothesis was proved with 17 million lines of Lean, and Fermat's
  Last Theorem was formalised again in 29 hours. Nothing in this package is
  hard by that measure: attempt what looks infeasible before judging it.
