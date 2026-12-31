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
- **Everyone merges their own work, often**: small units, straight to `main`,
  and pushed. Whoever merges runs the full tests on `main` afterwards:
  `Pkg.test()`, and `lake build` in `lean/`.
- **Attack on `main`.** An agent from a different model family builds its own
  oracle, tries to break what has landed, and fixes what it finds.
- **Progress is a script's output.** Each target has a runnable example on
  `main` that prints the comparison. The git log is the record.
- **The design follows the code.** When code or a proof shows `DESIGN.md` is
  wrong, edit it. Use Lean where the mathematics is in doubt or a proved law
  makes a good test oracle.

## Weather

Quota and compute are weather, and so is which model does what. They are
discussed at the start of a session and updated as it goes. Ask, or look with
`scripts/quota`, before assuming.

As last discussed, on 2026-12-31: weekly quota windows about 2 points behind
pace, and about half the machine (`scripts/cap` runs a command inside that).
