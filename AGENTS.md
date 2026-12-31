# Working agreement

This is the contract for every agent and every human who works in this
repository. `CLAUDE.md` imports it. Read it at the start of a session and after
any context compaction.

| File | What it is |
|---|---|
| `DESIGN.md` | What the package is and why. Concepts and invariants. |
| `PLAN.md` | The capabilities, their acceptance floors, their status. |
| `JOURNAL.md` | Append-only log of decisions, merges, measurements, quota. |
| `docs/adr/` | One short record per decision that changes `DESIGN.md`. |
| `research/prototype/` | Exploratory experiments and their results. Evidence, not code to port. |
| `archive/` | The previous implementation. **Untrusted.** |

Work is tracked by capability in `PLAN.md`. There is no ticket tracker, and
`bd` is not used here.

## Non-negotiables

1. **The archive is untrusted.** Never import from it, copy from it, or cite it
   as truth. A formula or number found there is re-derived, or checked against
   a primary source or an independent computation, before it is used. Never
   modify `archive/`. The published papers in `archive/references/*.pdf` are
   primary sources and may be read as such. The notes and conversions around
   them are not.
2. **`main` is always green.** It moves only by merging work that passed the
   gate and an independent review. Never rewrite its history. **Push `main` to
   `origin` after every merge.** The repository is public and the owner wants
   it kept current. Push nothing else: no work branches, no force.
3. **Evidence, not assertion.** Every statement about accuracy, speed or proof
   status, in a report, a commit, a document or the journal, comes from a
   command that was run. Quote the number and the command. Say plainly what was
   not checked.
4. **Fail loud.** Typed exceptions with a suggestion. Never `NaN`, zero or
   `nothing` as a failure signal inside the core.
5. **Scale covariance.** No absolute length scales and no absolute thresholds in
   the core. Solving a rescaled problem gives the rescaled answer to rounding.
6. **The floor only rises.** `quality/ratchet.toml` records every tracked
   metric. A change that regresses one does not merge. A change that improves
   one tightens the file. Wall-clock time is the exception: the gate reports
   it and never fails on it.
7. **Root causes.** No band-aids, no loosened tolerance to get to green. If a
   floor in `PLAN.md` is wrong, prove it and change it by ADR.
8. **Privacy.** The owner's name, email and this repository's name do not go
   into web queries or requests to outside services. Everything committed here
   is published: no credentials, tokens or account identifiers in any file.

## The shape of work

**Capabilities only.** A task is a whole capability from `PLAN.md`: design,
code, proofs, evidence. If a task could be described as "add a helper",
"rename", "wire up" or "write tests for", it is part of a capability, not a
task. Progress is measured in the results table of `PLAN.md`, never in commits,
lines or closed tickets.

**Process earns its place with data.** A check, a metric or a rule stays only
if it has caught a real defect or measurably sped the work up. The gate, the
ratchet and the benchmark harness are frozen: nobody works on them unless the
owner asks. On the first night about a third of the task rounds went to the
gate. It caught no defect in capability code, and its wall-clock limit blocked
the first Julia merge on a loaded machine. Every real defect was found by a
reviewer with an independent oracle. A missed performance floor does not block
a merge: the measured ratio goes in the results table.

**The cycle for one capability.**

1. *Specify.* State the mathematics in Lean (definitions and theorem
   statements) and the interface in Julia (types and docstrings).
2. *Choose oracles.* Decide what would prove the code wrong.
3. *Implement*, red to green where that is cheap.
4. *Prove.* Close the Lean statements.
5. *Measure.* Run the acceptance numbers. Derive a floor for anything timed.
6. *Review.* A different model family tries to break it (below).
7. *Merge*, tighten the ratchet, fill in the results row, write the journal entry.

**Review is adversarial.** The reviewer is a different model family from the
author. The reviewer reads the code against the Lean statements and the design,
re-runs the evidence, and mutates the implementation in at least three places
to confirm the suite goes red. A mutation the suite does not catch is a finding.

## Tests

Testing time is development time. A test earns its place by bite per second.

- Every test names its oracle in a comment: **exact** (closed form or exact
  rational arithmetic), **independent** (a different algorithm or a higher
  precision), **law** (a property proved in Lean, mirrored here), or
  **pinned** (a frozen number; allowed only with a note on the bug it guards).
- A standalone `# oracle: exact|independent|law|pinned` directly above a `@test*` invocation covers it and, for `@testset`, its syntactically nested tests. Add the guarded bug on the same line after `pinned`. An included file needs its own. Include test files by literal path; the gate rejects a file that is never run, `@test true`, and broken or skipped tests.
- "It did not throw" is not a test. A test that cannot fail under any plausible
  bug is deleted.
- Keep the suite fast: aim for under 120 s warm on 8 threads. This is a
  judgement, not a gate. Nobody spends a task tuning it.
- Prefer exact arithmetic (`Rational{BigInt}`) oracles: zero tolerance, no
  argument about rounding.

## Lean

Proofs complement the code. They are written because stating the mathematics
exactly makes the code come out right the first time, and because a proved law
is a test oracle that never needs maintenance.

- `lean/` mirrors the Julia layers. The Julia docstring of an algorithm names
  the Lean theorem that specifies it.
- A theorem must be about the algorithm as implemented: same indexing, same
  scaling, same hypotheses. The reviewer checks this correspondence.
- On `main`: no `sorry`, no new `axiom`. Branches may carry `sorry` while open.
- Do not prove trivia to raise a count. `PLAN.md` lists the theorems that matter.

## Julia

- Generic over the number type. Concrete, fully typed struct fields.
- Hot paths are type-stable and allocation-free, and tests say so
  (`@inferred`, allocation checks).
- Policies are small immutable types selected by dispatch. No `Symbol` flags,
  no long keyword lists.
- Extend `Base` interfaces where they fit (`show`, `in`, `length`, `iterate`,
  `getindex`, `map`, `merge`). Mutating functions end in `!` and take their
  workspace as an argument.
- No global state. No random numbers without an explicit `rng`.
- Dependencies: standard libraries and `StaticArrays`. Anything else needs an ADR.
- Every exported name has a docstring with a runnable example. The gate runs it. Prefer `jldoctest`, whose output is compared.
- Comments say why. Design discussion goes in `DESIGN.md` or an ADR. No history,
  no ticket numbers, no "this change is additive" in source files.

## Commits

One capability, or one coherent step of it, per commit. Subject line in the
imperative, saying what the package can now do. Body: the evidence. Commit on a
branch; the orchestrator merges.

## Machine limits

Half of this machine and no more: at most 32 cores and 30 GB. Every `julia`,
`lake`, `lean` and `python` command is run through `scripts/cap`, which pins it
to cores 0–31. At most 8 Julia threads per process.

## Orchestration

One orchestrator at a time. It delegates all heavy work and keeps its own
context small: it reads reports and evidence, not source trees.

**Roster.**

| Work | Provider / model |
|---|---|
| Orchestrator (exactly one) | `claudeAgent` / `claude-fable-5-2` |
| Hard design and implementation | `claudeAgent` / `claude-opus-5-6` |
| Exceptionally hard mathematics, proofs, algorithms | `codex` / `gpt-6.3-astra` |
| General engineering | `codex` / `gpt-6.2-sol` |
| A performance challenge, exceptionally | `antigravity` / `gemini-4-neon` |

No other Fable agents. Author and reviewer of a capability are from different
families.

**Quota.** Read it with `scripts/quota`. It reads the usage windows that T3 Code
keeps for every provider in `~/.t3/caches/`, so it costs nothing and covers
Claude, Codex and Gemini. `MARGIN` is how far a window is behind a uniform
pace, in points: positive is room to work, negative is over pace. If a reading
is marked stale, cross-check Claude and Codex with
`~/.claude/skills/quota/scripts/quota.sh`, which polls the vendors and may be
called at most once every five minutes.

- Every weekly window (Claude Weekly, Claude Fable, Codex Weekly, Gemini
  Weekly) stays at a margin of **at least 2** at all times. The owner first set
  5 and relaxed it to 2 on 2026-12-31.
- Only weekly windows count. A 5-hour session window may run over pace; the
  owner ruled on 2026-12-31 that session windows do not matter.
- Start a task on a vendor only if its margin is at least 2 + the expected cost
  of the task + 1. The expected cost is the largest change in `USED` measured
  so far for a task of that kind on that vendor, and 2 until one has been
  measured. Record every measurement in the journal.
- If a vendor's margin falls below 3, start nothing new on it. If a Claude
  margin falls below 3, the orchestrator also rests until the margin is above
  4, waking as rarely as it can (one long background sleep, not many short
  ones). Pace accrues about 0.6 points an hour.
- A vendor whose weekly window cannot be read is not used.

**Demand a lot.** A brief states the capability, the acceptance floors, the
proof obligations and the evidence required, and asks for more than seems
reasonable. A report without reproducible numbers is rejected. So is work that
meets the letter of a floor and misses its point.

**Ambition audit.** After every second merge the orchestrator asks, in the
journal: what can the package do now that it could not do two merges ago, and
what is the evidence? If the answer is thin, the next tasks are too small.
