module

public import PadeTaylor.Charts.Etale
public import PadeTaylor.Charts.Domains
public import Mathlib.Topology.Homotopy.Lifting

/-!
# Continuation as path lifting

Test continuation by lifting through an exact chart (`continueIn`), checking
`continuation_unique` and `monodromy` on homotopies along which continuation exists.
A general sheaf does not give a covering map. `monodromyFunctor` assumes uniform local
extendibility of germs. In numerical comparisons use both lineages' propagated errors.
-/

@[expose] public section

open CategoryTheory TopologicalSpace TopCat Opposite Filter Metric unitInterval
open scoped Topology
noncomputable section

namespace PadeTaylor

variable {X : TopCat.{0}} {E : Type} {P : Rule X E}

abbrev projection (P : Rule X E) : Etale P → X :=
  Presheaf.EtaleSpace.base

theorem projection_localHomeomorph (P : Rule X E) : IsLocalHomeomorph (projection P) := by
  intro g
  obtain ⟨U, hx, s, hs⟩ := (sections P).exists_germ_eq g.germ
  change Sec P U at s
  have hc : IsLocalHomeomorph (projection P ∘ liftGerm s) :=
    (Opens.isOpenEmbedding _).isLocalHomeomorph
  have ho := hc.isLocalHomeomorphOn.of_comp_right (s := Set.univ)
    (lift_openEmbedding s).isLocalHomeomorph.isLocalHomeomorphOn
  rw [Set.image_univ, range_lift] at ho
  exact ho g ⟨hx, hs.symm⟩

/-- Continuation through a single chart is always available. -/
def continueIn {U : Opens X} (s : Sec P U) (γ : C(I, U)) : C(I, Etale P) :=
  ⟨liftGerm s ∘ γ, (lift_continuous s).comp γ.continuous⟩

theorem continueIn_lifts {U : Opens X} (s : Sec P U) (γ : C(I, U)) :
    projection P ∘ continueIn s γ = Subtype.val ∘ γ := rfl

/-- A common neighbourhood for extending every germ above it gives a genuine
action on fibres of the fundamental groupoid, even on a punctured base. -/
def monodromyFunctor (P : Rule X E)
    (h : ∀ x, ∃ U : Opens X, x ∈ U ∧ ∀ y (hy : y ∈ U),
      Function.Bijective ((sections P).germ U y hy)) : FundamentalGroupoid X ⥤ Type :=
  (Presheaf.EtaleSpace.isCoveringMap_base (F := sections P) h).monodromyFunctor

/-- A section over a connected open is determined by one of its germs. -/
def Rigid (P : Rule X E) : Prop :=
  ∀ (U : Opens X), IsConnected (U : Set X) → ∀ x (hx : x ∈ U),
    Function.Injective ((sections P).germ U x hx)

/-- Given rigidity it suffices to check existence, uniformly on each open,
to get functorial continuation of every germ. -/
def Rigid.transport {P : Rule X E} (h : Rigid P)
    (ex : ∀ x, ∃ U : Opens X, x ∈ U ∧ IsConnected (U : Set X) ∧ ∀ y (hy : y ∈ U),
      Function.Surjective ((sections P).germ U y hy)) : FundamentalGroupoid X ⥤ Type :=
  monodromyFunctor P fun x ↦ by
    obtain ⟨U, hx, hc, he⟩ := ex x
    exact ⟨U, hx, fun y hy ↦ ⟨h U hc y hy, he y hy⟩⟩

theorem Rigid.separated [LocallyConnectedSpace X] {Q : Rule X E} (rigid : Rigid Q) :
    IsSeparatedMap (projection Q) := by
  rintro ⟨x, a⟩ ⟨y, b⟩ he hne
  change x = y at he
  subst y
  obtain ⟨U, hu, s, es⟩ := (sections Q).exists_germ_eq a
  obtain ⟨V, hv, t, et⟩ := (sections Q).exists_germ_eq b
  change Sec Q U at s
  change Sec Q V at t
  let W : Opens X := ⟨connectedComponentIn (↑U ∩ ↑V : Set X) x,
    (U.isOpen.inter V.isOpen).connectedComponentIn⟩
  have hx : x ∈ W := mem_connectedComponentIn ⟨hu, hv⟩
  have hc : IsConnected (W : Set X) := ⟨⟨x, hx⟩, isPreconnected_connectedComponentIn⟩
  have hi : W ≤ U := (connectedComponentIn_subset _ _).trans Set.inter_subset_left
  have hj : W ≤ V := (connectedComponentIn_subset _ _).trans Set.inter_subset_right
  have ea : germ (restrict hi s) x hx = a :=
    ((sections Q).germ_res_apply (homOfLE hi) x hx s).trans es
  have eb : germ (restrict hj t) x hx = b :=
    ((sections Q).germ_res_apply (homOfLE hj) x hx t).trans et
  refine ⟨_, _, sheet_open (restrict hi s), sheet_open (restrict hj t),
    ⟨hx, ea.symm⟩, ⟨hx, eb.symm⟩, Set.disjoint_left.mpr ?_⟩
  intro g hg hg'
  obtain ⟨z, hz, _, eq⟩ := (sheets_intersect _ _).mp ⟨g, hg, hg'⟩
  have e := ea.symm.trans ((congrArg (fun u : Sec Q W ↦ germ u x hx)
    (rigid W hc z hz eq)).trans eb)
  exact hne (congrArg (fun u ↦ Presheaf.EtaleSpace.mk (F := sections Q) x u) e)

section Analytic
variable [NormedAddCommGroup E] [NormedSpace ℂ E] (Q : Rule Plane E) [IsHol Q]

theorem rigid_analytic : Rigid Q := by
  intro U hc x hx s t e
  have h : IsPreconnected (↑U ∩ ↑U : Set ℂ) := by rw [Set.inter_self]; exact hc.2
  exact Subtype.ext (funext fun y ↦ rigidity (s := s) (t := t) (hz := hx) (hw := hx) h e
    y y.property y.property)

theorem projection_separated : IsSeparatedMap (projection Q) := (rigid_analytic Q).separated

/-- Same base path and same initial germ force the same continuation. -/
theorem continuation_unique {a b : C(I, Etale Q)}
    (hp : projection Q ∘ a = projection Q ∘ b) (h : a 0 = b 0) : a = b :=
  DFunLike.ext' ((projection_separated Q).eq_of_comp_eq
    (projection_localHomeomorph Q).isLocallyInjective a.continuous b.continuous hp 0 h)

/-- No joint continuity of the lifted family is assumed, only continuation along
each path of the endpoint-preserving homotopy from one fixed germ. -/
theorem monodromy {a b : C(I, ℂ)} (H : a.HomotopyRel b {0, 1})
    (Γ : I → C(I, Etale Q)) (lifts : ∀ t u, projection Q (Γ t u) = H (t, u))
    (start : ∀ t, Γ t 0 = Γ 0 0) : Γ 1 1 = Γ 0 1 :=
  (projection_localHomeomorph Q).monodromy_theorem (projection_separated Q) H Γ lifts start 1

variable {D : Opens Plane} (R : Rule (Domain D) E) [IsHolOn D R]

theorem rigid_domain : Rigid R := by
  intro U hc x hx s t e
  have h : IsPreconnected (↑U ∩ ↑U : Set (Domain D)) := by rw [Set.inter_self]; exact hc.2
  exact Subtype.ext (funext fun y ↦ domain_rigidity (s := s) (t := t) (hu := hx) (hv := hx) h e
    y y.property y.property)

/-- The same theorem with a homotopy constrained to an open base, e.g. avoiding punctures. -/
theorem domain_monodromy {a b : C(I, Domain D)} (H : a.HomotopyRel b {0, 1})
    (Γ : I → C(I, Etale R)) (lifts : ∀ t u, projection R (Γ t u) = H (t, u))
    (start : ∀ t, Γ t 0 = Γ 0 0) : Γ 1 1 = Γ 0 1 := by
  let _ : LocallyConnectedSpace (Domain D) := D.isOpen.locallyConnectedSpace
  exact (projection_localHomeomorph R).monodromy_theorem (rigid_domain R).separated H Γ
    lifts start 1

end Analytic
end PadeTaylor
