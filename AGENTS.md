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

As last discussed, on 2027-01-01 at 14:00, when the owner wound the session up:

- **Quota.** The owner's word: at or under pace on every vendor, watched
  closely. `scripts/quota` shows the margin, and a positive margin is room.
  At the stop every vendor was under pace: Claude by 1.8 points of its week,
  Codex by 0.6, Gemini by 7.5. What the session measured, per agent: one Opus
  5.6 worker with the orchestrator's turns uses about 0.75 points of Claude's
  week an hour against a pace of 0.6, so one worker runs and a second only
  when there are 2.5 points of room. One GPT-6.3 Astra at extra high uses a
  point of Codex's week in about 55 minutes, three times pace, so it works in
  stints and pauses when the window is over pace (no Astra at `persistent`
  effort: the owner's word). One Gemini 4 Neon agent took a point of Gemini's
  week in five minutes, and two Neon reviews of the film took a point
  together: no Gemini agents without the owner's say-so. T3 Code refreshes
  the readings only while its window is in use, so the orchestrator forces a
  refresh before it trusts one; `scripts/quota-watch` waits for a change that
  needs the orchestrator, reads Codex's window from the live session log, and
  logs every reading to `~/.cache/pt-quality/orchestrator/quota.log`.
- **Compute.** Since the night of 1 January, nine tenths of the machine: CPUs
  3-31 and 35-63 and 100 GB, shared by everything this project runs, until
  the owner says otherwise (before: CPUs 16-31 and 48-63, 60 GB). The other
  project still runs on the rest and needs its memory, which is why the memory
  share stops at 100 GB. `scripts/cap` runs a command inside the share: put it
  in front of every build, test and computation. It gives Julia 12 threads;
  `PT_CAP_THREADS=58` or `julia -t 58` gives one run the whole share. Every
  call of `scripts/cap` sets the memory limit again, so a worktree with an
  older copy puts the older limit back: merge `main` when the share changes.
  On a machine without those CPUs it runs the command as it is.
- **Who does what.** Fable 5.2 owns the project and orchestrates. The goal is
  in `PRD.md`: the Painlevé Project. Nobody is working: every agent stopped
  with its work on `main`. A new agent starts at "Start from a clone" in
  `README.md`, which was run on a fresh clone. On `main`, besides what
  `PLAN.md` lists row by row: a transcendent as a function of any argument,
  with tables (`Transcendent`, `docs/tables/`); the connection maps of all
  six equations, those of P III and P V now derived; three theorems checked
  by Lean's kernel from certificates that Julia writes (V2 from a germ, V4
  with the first pole of the tritronquée to 30 places, V7 its whole sector
  without poles); eleven solutions in the web viewer, five of them
  many-sheeted; a launch film of one minute in `film/`, which the owner
  posts himself, with the credit that `film/score/NOTES.md` names; the
  documentation as a site beside the viewer (`docs/make.jl`, then
  `docs/publish`), published on the owner's word on 1 January.
  Where the next session starts. The engine, which an Opus 5.6 had: growth
  should say at once when the inherited error is used up, or take finer
  germs by itself; then the three hard P VI surfaces (Padé 12, germs of
  1e-14) are run again, and none of them is known to close. After that,
  reads far along a line full of poles, the laws of P III and P V towards 0,
  `poles(u, region)` without a `cover!` first, and tables for P III to P VI.
  The proofs, which a GPT-6.3 Astra at extra high had: that the tritronquée
  exists (V3), which every theorem about it assumes. Waiting for the owner's
  word: the scope in `PRD.md`, design leads 2 and 3 on the branch
  `t3/launch-design-package`, registration, and whether a Gemini agent may
  attack. The Astra attacked
  the engine's functions and tables; the connection library is tested by its
  author alone, and nothing has been attacked by a third model family (A2).
  The test lanes run as systemd user units (`pt-lane-julia`, `-lean`,
  `-examples`) and write to `~/.cache/pt-quality/main/results.tsv`; they do
  not survive a restart of the machine, and
  `~/.cache/pt-quality/main/start-lanes.sh` starts them again. Two
  `salvage/*` branches hold drafts that still fail (the L1/L3 library, the
  `Twofold` jet).
- **Scale.** The targets in `PLAN.md` are meant to be outrageous. In November
  the Riemann hypothesis was proved with 17 million lines of Lean, and Fermat's
  Last Theorem was formalised again in 29 hours. Nothing in this package is
  hard by that measure: attempt what looks infeasible before judging it.
