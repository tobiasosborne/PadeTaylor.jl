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

As last discussed, on 2027-01-01 at 02:40, for the night:

- **Quota.** The owner's word for the night: at or under pace on every vendor,
  watched closely. `scripts/quota` shows the margin, and a positive margin is
  room; `scripts/quota-watch` waits for a change that needs the orchestrator
  and logs every reading to `~/.cache/pt-quality/orchestrator/quota.log`.
  Codex was reset at 02:33 on 1 January: a new weekly window, shared with
  another project, so its pace starts from nothing. The owner's word on it: no
  Astra at `persistent` effort, which would use the window up; one Astra 6.3
  at extra high, paused when it runs ahead of pace. Claude's pace gives 0.6
  points an hour, which is less than one Opus 5.6 worker uses: Claude workers
  run one at a time in stints of about half an hour, between pauses. Gemini's
  weekly window has 3 points of room: no Gemini agents for now.
- **Compute.** For this night, nine tenths of the machine: CPUs 3-31 and 35-63
  and 100 GB, shared by everything this project runs. The other project still
  runs on the rest and needs its memory, which is why the memory share stops at
  100 GB. Afterwards it is half again (CPUs 16-31 and 48-63, 60 GB) unless the
  owner says otherwise. `scripts/cap` runs a command inside the share: put it
  in front of every build, test and computation. It gives Julia 12 threads;
  `PT_CAP_THREADS=58` or `julia -t 58` gives one run the whole share. Every
  call of `scripts/cap` sets the memory limit again, so a worktree with an
  older copy puts the older limit back: merge `main` when the share changes.
  Growth (`cover!`), `poles`, `defects` and reads of many points use every
  thread, and the atlas does not depend on how many: ℘ over 100,425 poles
  takes 53 s on 32 threads.
- **Who does what.** Fable 5.2 owns the project and orchestrates through the
  night. The goal is in `PRD.md`: the Painlevé Project. Padé charts contain
  their poles (`DESIGN.md` §3): E1, E5's growth, L2, L4 and M2 (the
  tritronquée from its asymptotics alone) are on `main`. One Opus 5.6 has S1,
  the pole curves of the Airy edge, in hand. A second Opus 5.6 orchestrates
  the launch design package with the owner's `design-package` skill, its child
  agents one at a time: the atlas-sheets lead goes through to the package, and
  from it come the README, the shaders of the web viewer and a print document
  on the architecture. The test lanes run as systemd user units
  (`pt-lane-julia`, `-lean`, `-examples`) and write to
  `~/.cache/pt-quality/main/results.tsv`: started from a shell, they died
  with the session, twice. They do not survive a restart of the machine
  either: `~/.cache/pt-quality/main/start-lanes.sh` starts them again. The
  machine was restarted at about 01:40 on 1 January, which also ended every
  running computation and the orchestrator's `scripts/quota-watch`. Two `salvage/*` branches hold drafts that still
  fail (the L1/L3 library, the `Twofold` jet). One GPT-6.3 Astra at extra high effort has the hardest open
  problem, the connection problem as a computable function (`PRD.md`, goal
  item 5). One Opus 5.6 takes the general solutions of P III, P V and P VI on
  their Riemann surfaces (goal item 1), in turn with the design worker.
  Gemini 4 Neon attacks what lands when its window has room.
- **Scale.** The targets in `PLAN.md` are meant to be outrageous. In November
  the Riemann hypothesis was proved with 17 million lines of Lean, and Fermat's
  Last Theorem was formalised again in 29 hours. Nothing in this package is
  hard by that measure: attempt what looks infeasible before judging it.
