# Working on the spectral theory of universality

These conventions apply to the working research notes here. The
[2026 snapshot](2026-12-29/) preserves the original exploratory presentation.
Keep it intact. Record corrections and later studies separately.

## One place for each kind of information

- [Notation](db/notation.toml) gives each shared symbol one name and type.
  Introduce local dummy indices inside the proof.
- [Definitions](db/definitions.toml) give terms precise meanings and refer
  to symbols by ID. [Sources](db/sources.toml) give external statements or
  context, including hypotheses and locators.
- [Results](db/results.toml) record the scope, dependencies, standing and
  evidence for each claim. The generated [DAG](dag.md) includes open
  goals. Its edges describe the stated route. A diagnostic may test a
  claim but cannot be a premise of a proof.
- [The programme](programme.md) is the big picture. A study answers one
  question. Keep proof steps, background, possible extensions and
  numerical evidence visibly separate.

## A proof and one review

State named inputs with their types, assumptions and sources, then the
precise output. Use Lamport steps `⟨1⟩1`, `⟨1⟩2` and so on. Each makes one
claim and gives its justification on a **Proof.** line or in a nested proof.
Close each level with **QED** and identify the steps that discharge the goal.
Keep quantifiers and orders of limits explicit. See [R1](proofs/replicas.md).

A new argument is **proposed**. A question with no complete argument is
**open**. An experiment is a **diagnostic**. A **reviewed** argument
requires a signed report from an independent reader who did not write the
argument. For model reviews use a different model. Review the exact
statement, inputs and proof. Pin the revision and cite the step, including
its parent for a nested step. Record the verdict, scope and any repairs.
Fix local slips directly. A gap leaves the result proposed or open.
A changed argument or hypothesis needs its own verdict. Recheck dependants
when a result, source or definition changes. Keep earlier reports.

For a reviewed row add `review` with the local path of the signed Markdown
report under `reviews/`. Record the author and reviewer there. The initial
four structured drafts were written by GPT-6.3 Astra on 29 December 2026.
A reviewed implication retains all its hypotheses. Conditional
arguments can be reviewed while their physical premises remain open.
The checker can check paths and dependencies. Only a reader can judge
the mathematics and the independence of a review.

## Updating the record

From the repository root, after editing the TOML files, run

```sh
python3 -B research/check.py --write
python3 -B research/check.py
python3 -B -m unittest discover -s research/tests
```

The first command regenerates the human-readable DAG and glossary and
updates the numerical data embedded in the offline figures. The second
also verifies the frozen ZIP and the individual files. Use the
[reproduction guide](2026-12-29/README.md) in a separate extracted copy
to rerun the experiments. These checks complement the repository's Julia
gates. No numerical threshold promotes a proof.
