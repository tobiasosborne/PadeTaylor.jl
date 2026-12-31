# ADR · Calculus of charts in Lean

2026-12-31 · C5 · Independently reviewed, with the additions marked † made in review

## Decision

Use Mathlib's function sheaves, the opposite category of elements of their
presheaves, and Mathlib stalks for exact germs. Use the holomorphic
sheaf on regular domains and the meromorphic one (†) for charts whose disc
contains poles. Keep numerical data separate
from the exact section they claim to approximate. Use the same restriction,
overlap and base maps for both. All local names below have prefix
`PadeTaylor.`. The two concrete proof fixtures are in
`PadeTaylor.Atlas.Examples` and `PadeTaylor.Atlas.LogCover`.
Import those modules together to check the whole dictionary.

| DESIGN §2 and Julia | Lean definition and property-test oracle |
|---|---|
| Problem, germ | `Rule` abbreviates `TopCat.LocalPredicate`. `onGerms` accepts a germ-invariant condition. `hol`, `solutionSheaf`, `inclusion_mono`, `system`, `ode`, `algebraic`, `germ`. For open bases use `holOn`, `domainRule`, `solutionOn`. |
| Chart with poles † | `mero`, `meroSolution`, `meroODE`, `HasIdentity`, `meroODE_rigidity`, `meroODE_disc_rigidity`, `mero_scale_covariance`, `meroInclusion`, `tauMero`. Compare states at a regular point. |
| Chart and restriction | `Chart`, `chart_hom_iff`, `chartThin`, `forgetChart`, `restrict`, `restrict_restrict`, `restrictFunctor`, `restrictionArrow`, `restrict_comp`. |
| Continuation | `rigidity`, `disc_rigidity`, `domain_rigidity`, `system_rigidity`, `ode_rigidity`. Compare the raw derivatives `state d` from order 0 through d − 1. A lineage of charts: `Continues.chart`, `Continues.trans`, `Matches.liftGerm_eq`, `Continues.unique` †. |
| Atlas and `glue!` | `ChartAtlas`, `Atlas`, `FiniteAtlas`, `matching_iff_compatible`, `matching_iff_glue`, `Atlas.glue`, `Atlas.restrict_glue`, `Atlas.glue_unique`, `Atlas.extendChecked`, `Atlas.extend_cover`, `Atlas.extend_glue`, `disc_matching`. |
| Owner and read | `depthOwner_spec` minimizes (depth, index) lexicographically. `Atlas.read_glue` and `matching_iff_read_independent` cover every legal choice. Depth of a disc: `depth`, `mem_disc_iff`; ownership is unchanged by a pullback: `depthOwner_pullback` †. |
| `pullback` | `Transports`, `pullbackNat`, `pullbackFunctor`, `pullback_restrict`, `pullback_id`, `pullback_comp`, `Atlas.pullback_glue`, `domain_pullback`, `scale_covariance`, `exp_pullback`. For discs: `affine_disc`, `depth_affine`. Inverse rescaling: `scaled_scaled`, `scaled_id`. A connected component of the preimage: `componentChart`, `pullbackChart` †. |
| `map` | `sheafMap`, `mapFunctor`, `map_restrict`, `map_id`, `map_comp`, `Atlas.map_glue`, `differentiate`, `tauMap`, `tau_log`, `tau_identity`. State of an order `d` solution: `jetMap`, `jetMap_zero`, `odeExp` †. |
| Defect and `compare` | `defect`, `cech_zero_iff`, `defect_cocycle`, `Atlas.compare_zero_iff`, `Atlas.same_cover`, `Atlas.equivalent_trans`. |
| `merge` | `Atlas.merge` keeps both index sets. `Atlas.graph_eq_iff`, `Atlas.merge_assoc`, `Atlas.merge_comm`, `Atlas.merge_idem` compare both domains and values. |
| `nerve` | `nerve_iff_sheet`, `nerve_connected_iff`, `nerve_connected_lifted`, `matching_iff_injective`, `component_glue`, `matching_of_fibre_paths`, `Atlas.lifted_glue`. |
| Numerical checks | `Numerical`, `Thickens`, `common_bound`, `violation`, `read_bound`, `Thickens.restrict`, `Thickens.pullback`, `Thickens.map`, `Thickens.differentiate`, `child_error`, `lineage_bound`, `lineage_error` †. |

## Exact meaning and limits

* **Variance and domains.** Mathlib takes elements of a covariant functor.
  The presheaf already has domain `(Opens X)ᵒᵖ`. Taking the opposite of its
  elements points the arrow from the restriction to its parent. `Piece` allows
  any open, and `Chart` is the full subcategory on connected, nonempty opens.
  Cutting and taking preimages can leave this subcategory, even for z ↦ z²
  and the right half-plane (`LogBranches.disconnected_preimage`).
  Use `onCharts` on admissible inputs or split into connected components.
  An arbitrary atlas glues to a section. It gives one connected chart
  precisely when a presentation by connected charts has connected nerve.
* **Germs and overlap checks.** Equality near a point is decisive on its
  connected component. Use one germ per component (`matches_iff_components`).
  A shared value suffices for a regular first-order system. Higher order
  requires the full state and a locally regular right hand side. For the
  equation y² = x² the roots ±x agree at zero but determine different germs
  (`Examples.root_not_germ`). `LogBranches.disconnected_overlap` uses connected
  slit planes whose logarithms coincide above the real axis and differ below.
* **Base change.** Precomposition is a natural transformation into the
  direct image of the new problem's sheaf. It requires a transported equation.
  For z = aζ + b with a nonzero, derivative k gains a factor aᵏ.
  Recover the old state by dividing each component by its own factor and
  multiply the right hand side by aᵈ. For z = exp ζ a first-order right hand
  side gains exp ζ. These are exact identities, independent of jet rounding.
* **Equivalence and defect.** Subtract in the ambient additive space, since
  solutions may form a nonlinear sheaf. Use first minus second throughout.
  Agreement on common support is symmetric and reflexive. Even nonempty
  pairwise intersections do not ensure transitivity (`LogBranches.not_transitive`).
  Transitivity holds on fixed support, or if the middle support meets every
  component of the outer overlap. Graph equality includes equal support and
  yields unconditional equivalence of presentations.
* **Sheets.** The glue graph is the one-skeleton of the nerve of lifted
  charts for connected overlaps. Its connectivity detects connectivity of
  their union in the étalé space. Four convex half-planes carrying branches
  of log yield a connected graph with no global section restricting to those
  branches (`LogBranches.connected_nerve_failure`, `LogBranches.no_glue`).
  Descent requires injectivity of projection on the lifted union. A matching
  atlas on the base cannot carry two disagreeing sheets there.
  `lift_openEmbedding`, `projection_localHomeomorph` and `projection_separated`
  give uniqueness of continuation. `monodromy` and `domain_monodromy` assume
  each path of a fixed-endpoint homotopy lifts from the same germ.
  `monodromyFunctor` assumes uniform local extension of all germs.
  Homotopy classes describe paths.
  Different classes may act identically on a germ. A graph cycle alone
  supplies neither the continuation maps nor a homotopy classification.
  For log, `LogBranches.logSpace` identifies the étalé space with ℂ.
  `LogBranches.log_cover` gives the covering of the punctured plane.
  The action of the positive circuit adds 2πi to every lift
  (`LogBranches.circuit_eq`, `LogBranches.one_turn`).
* **Poles †.** A section of `solution` is holomorphic on its whole domain, so
  the natural disc of a Padé chart with a pole inside is not a chart of that
  sheaf (`PoleExamples.no_holomorphic_chart`). `mero` holds meromorphic
  functions in normal form: value 0 at a pole, no removable singularity. The
  equation holds on a punctured neighbourhood of each point. Matching,
  gluing, the nerve, descent and continuation use only `HasIdentity`, so they
  hold for both. Not yet stated for `mero`: differentiation, Cauchy
  estimates, `exp` pullback, and an ODE on a base with punctures.
* **Preimages of discs †.** An affine map gives a disc. Under `exp` even a
  small disc has a disconnected preimage (`exp_disconnects`), one component per
  sheet, so the operation must be told a point: `pullbackChart`.
* **Error and growth.** Passing an overlap inequality is necessary for honest
  estimates of a common solution. Finite samples cannot certify it on a whole
  domain. A violation can also reflect incompatible initial data on a
  single-valued problem. Value maps need a Lipschitz bound covering both
  inputs. Differentiation uses a uniform larger-disc error M and costs
  M/(R − r) on the smaller disc. A nonlinear flow needs a bound over the
  perturbed states. Its linearization at just one state may underestimate it.
  `optimal_of_relaxed` certifies feasible labels satisfying every relaxation.
  `dijkstra_settle` also requires nondecreasing cost along each path.
  An isotone contracting update can defeat greedy settlement, as shown by
  `Contracting.isotone_insufficient`. C6 still owns the queue and termination.
