# ADR · Six sentences of DESIGN corrected by the Lean development

2026-12-31 · DESIGN §1, §2, §4 · Approved by the owner

## Decision

Six sentences of `DESIGN.md` were false or incomplete as written. The Lean
development under `lean/PadeTaylor/{Charts,Atlas}/` proves each point with a
counterexample (author Astra, confirmed by the Opus review). The owner approved
the corrected wording, and `DESIGN.md` now carries it. Local names below have
prefix `PadeTaylor.`.

| Where | Was | Now | Lean evidence |
|---|---|---|---|
| §1 Problem | `𝒮(U)` is the set of solutions on `U` | the set of *meromorphic* solutions; a Padé or tau chart contains poles, and no holomorphic solution exists on a disc that contains one | `PoleExamples.no_holomorphic_chart` |
| §2 Rigidity | agreement near one point of a connected overlap | adds: in general, check one germ in each connected component of the overlap | `LogBranches.disconnected_overlap`, `matches_iff_components` |
| §2 Sheets | the glue graph models the Riemann surface | adds: a connected glue graph gives one section on the base only if no two of its charts disagree over a common point | `LogBranches.connected_nerve_failure`, `LogBranches.no_glue` |
| §2 Sheets | "the monodromy is its holonomy around cycles" | monodromy appears when a loop in the base lifts to a path in the graph whose end charts lie over the same region and disagree | `LogBranches.circuit_eq`, `LogBranches.one_turn` |
| §2 Laws | two atlases are equivalent exactly when their defect vanishes on the common support | two atlases *agree* when it vanishes; that is an equivalence relation on atlases with the same cover, and not transitive otherwise | `LogBranches.not_transitive`, `Atlas.same_cover`, `Atlas.equivalent_trans` |
| §4 G5 | a shortest-path tree for an isotone cost | a shortest-path tree; greedy settlement needs a cost that is isotone and never decreases along an edge | `Contracting.isotone_insufficient`, `dijkstra_settle` |

## Why each sentence was wrong

* **Holonomy.** A closed walk in the glue graph passes only through charts
  that match, so it returns to the germ it started from. Monodromy is seen in
  the base: a loop there lifts to an open path in the graph.
* **Equivalence.** Three atlases can agree pairwise on common supports that do
  not meet, so the outer two may still disagree.
* **G5.** An inherited-error step `δ ↦ Lδ + e` is isotone for every `L ≥ 0`.
  With `L < 1` it can make the cost smaller along an edge, and then a label
  that greedy settlement has fixed can still be improved.

## Consequences

* `PLAN.md` C6 states its optimality theorem for a cost that is isotone and
  never decreases along an edge. Growth (C6) either keeps the inherited error
  from decreasing along an edge or uses a queue that corrects settled labels.
* `PLAN.md` C11 no longer speaks of holonomy of the glue graph.
* Not yet formalised, and still open for C5 (Julia) and C11: differentiation,
  the Cauchy estimate and the `exp` pullback for the meromorphic sheaf; an ODE
  on a punctured base; sheet labels as homotopy classes of lineages.
