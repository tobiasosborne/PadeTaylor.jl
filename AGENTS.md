# Working agreement

Short on purpose. Everything here is the owner's own instruction. Rules, checks
and thresholds accrete and get in the way of the work, so do not add any, here
or anywhere else, unless the owner asks. `CLAUDE.md` imports this file.

`DESIGN.md` says what the package is. `PLAN.md` lists the capabilities.
`JOURNAL.md` is the log. `archive/` is the previous implementation.

## The aim

A superbly engineered computational core, in idiomatic Julia, for the vision in
`DESIGN.md`: a solution is an atlas of charts. Progress is what the package can
compute, shown with data.

## Merge fast

Merge and development velocity come first. A change merges to `main` as soon as
its tests pass: `Pkg.test()`, and `lake build` if it touches Lean. Nothing else
is required before a merge: no gate, no review, no performance target, no
timing, no formatting.

The one requirement is that a bug, a regression or a failure is easy to detect,
and is then fixed forward or reverted:

- One merge commit per change, so that it can be reverted on its own.
- If the tests on `main` fail after a merge, fix it at once or revert the merge.
- A known defect is written where it will be seen (a broken test, or a line in
  `PLAN.md`) and fixed forward.
- Review happens after the merge, on `main`. What it finds is fixed forward.

Push `main` to `origin` after every merge. The repository is public, so no
credentials, tokens or account identifiers go in any file.

When the workflow redirects the work, the workflow has failed. Change the
workflow.

## The owner's constraints

- **The archive is untrusted.** Use it only as an untrusted reference, and do
  not modify it.
- **Tests.** Red to green is preferred, but only where a test has real bite and
  does not slow merging. Testing time is development time.
- **Lean.** Algorithms, derivations and implementations are complemented with
  Lean proofs where possible, because that speeds development up.
- **Ambitious tasks.** A subagent gets a serious, challenging, multi-step task:
  a whole capability. No salami slices and no busywork. Briefs are demanding.
- **Data.** Actual data is the only justification for a rule, a check or a
  number.
- **Quality.** The floor of engineering quality only goes up, by better code
  and not by more checks.
- **Quota.** Every weekly window (Claude, Claude Fable, Codex, Gemini) stays at
  least 2 points behind pace. Rest near that boundary. Session windows do not
  matter. `scripts/quota` reads all of them.
- **Compute.** At most half of this machine. Run heavy commands through
  `scripts/cap`.
- **Privacy.** The owner's name, email and this repository's name do not go
  into web queries or requests to outside services.

## Models

One orchestrator, and no other Fable agent.

| Work | Provider / model |
|---|---|
| Orchestrator | `claudeAgent` / `claude-fable-5-2` |
| Hard work | `claudeAgent` / `claude-opus-5-6` |
| Exceptionally hard mathematics, proofs, algorithms | `codex` / `gpt-6.3-astra` |
| General engineering | `codex` / `gpt-6.2-sol` |
| A performance challenge, exceptionally | `antigravity` / `gemini-4-neon` |
