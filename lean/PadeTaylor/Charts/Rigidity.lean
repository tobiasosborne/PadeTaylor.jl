module

public import PadeTaylor.Charts.Category
public import Mathlib.Analysis.Analytic.IsolatedZeros

/-!
# Rigidity and the overlap check for `glue!`

Matching follows from a shared germ (`rigidity`), on intersecting discs too (`disc_rigidity`);
on general domains see `matches_iff_components`. A single shared value is insufficient.
Everything here needs only the identity principle `HasIdentity`, so it also covers charts with
poles (`PadeTaylor.Charts.Meromorphic`).
For approximate pieces `overlap_bound` is one implication: a finite sample of small residuals
does not imply exact agreement.
-/

@[expose] public section

open CategoryTheory TopologicalSpace TopCat Opposite Filter Metric
open scoped Topology
noncomputable section

namespace PadeTaylor

section Germs
variable {X : TopCat.{0}} {E : Type} {P : Rule X E} {U V : Opens X}

abbrev germ (s : Sec P U) (x : X) (hx : x ∈ U) := (sections P).germ U x hx s

theorem Matches.germ_eq {s : Sec P U} {t : Sec P V} (h : Matches s t)
    {x : X} (hx : x ∈ U) (hy : x ∈ V) : germ s x hx = germ t x hy := by
  have he := (matches_iff s t).mp h
  exact ((sections P).germ_res_apply (U.infLELeft V) x ⟨hx, hy⟩ s).symm.trans
    ((congrArg (fun u : Sec P (U ⊓ V) ↦ germ u x ⟨hx, hy⟩) he).trans
      ((sections P).germ_res_apply (U.infLERight V) x ⟨hx, hy⟩ t))

theorem germ_eventuallyEq [Zero E] {s : Sec P U} {t : Sec P V}
    {x : X} {hx : x ∈ U} {hy : x ∈ V} (h : germ s x hx = germ t x hy) :
    rep s.val =ᶠ[𝓝 x] rep t.val := by
  obtain ⟨W, hw, i, j, e⟩ := (sections P).germ_eq x hx hy s t h
  change restrict i.le s = restrict j.le t at e
  filter_upwards [W.isOpen.mem_nhds hw] with y hwy
  rw [rep_eq _ (i.le hwy), rep_eq _ (j.le hwy)]
  exact congrFun (congrArg Subtype.val e) ⟨y, hwy⟩

end Germs

variable {E : Type} [NormedAddCommGroup E] [NormedSpace ℂ E]

/-- The extra assumption on a local rule used for analytic continuation. -/
class IsHol (P : Rule Plane E) : Prop where
  analyticOn : ∀ {U : Opens Plane} (s : Sec P U), AnalyticOnNhd ℂ (rep s.val) (U : Set ℂ)

instance : IsHol (hol E) := ⟨analytic⟩
instance (P : Rule Plane E) : IsHol (solution P) := ⟨solution_analytic⟩

/-- The identity principle, which is all that matching, descent and continuation use.
Holomorphic problems have it, and so do meromorphic ones (`IsMero`), whose charts may
contain poles. -/
class HasIdentity {E : Type} [Zero E] (P : Rule Plane E) : Prop where
  eqOn : ∀ {U V : Opens Plane} (s : Sec P U) (t : Sec P V) {L : Set ℂ}, IsPreconnected L →
    L ⊆ U → L ⊆ V → ∀ {z : ℂ}, z ∈ L → rep s.val =ᶠ[𝓝 z] rep t.val →
      Set.EqOn (rep s.val) (rep t.val) L

instance (P : Rule Plane E) [IsHol P] : HasIdentity P :=
  ⟨fun s t _ hL hU hV _ hz he ↦
    ((IsHol.analyticOn s).mono hU).eqOn_of_preconnected_of_eventuallyEq
      ((IsHol.analyticOn t).mono hV) hL hz he⟩

variable {E : Type} [Zero E] {P : Rule Plane E} [HasIdentity P]
  {U V : Opens Plane} {s : Sec P U} {t : Sec P V}

theorem rigidity_near (hc : IsPreconnected (↑U ∩ ↑V : Set ℂ)) {z : ℂ}
    (hz : z ∈ U) (hw : z ∈ V) (he : rep s.val =ᶠ[𝓝 z] rep t.val) : Matches s t :=
  (matches_iff_rep s t).mpr <|
    HasIdentity.eqOn s t hc Set.inter_subset_left Set.inter_subset_right ⟨hz, hw⟩ he

theorem rigidity (hc : IsPreconnected (↑U ∩ ↑V : Set ℂ)) {z : ℂ}
    {hz : z ∈ U} {hw : z ∈ V} (he : germ s z hz = germ t z hw) : Matches s t :=
  rigidity_near hc hz hw (germ_eventuallyEq he)

theorem convex_rigidity (hu : Convex ℝ (U : Set ℂ)) (hv : Convex ℝ (V : Set ℂ))
    {z : ℂ} {hz : z ∈ U} {hw : z ∈ V} (he : germ s z hz = germ t z hw) : Matches s t :=
  rigidity (hu.inter hv).isPreconnected he

def disc (c : ℂ) (r : ℝ) : Opens Plane := ⟨ball c r, isOpen_ball⟩

theorem disc_rigidity {a b : ℂ} {r q : ℝ} {u : Sec P (disc a r)} {v : Sec P (disc b q)}
    {z : ℂ} {hz : z ∈ disc a r} {hw : z ∈ disc b q} (he : germ u z hz = germ v z hw) :
    Matches u v :=
  convex_rigidity (convex_ball _ _) (convex_ball _ _) he

/-- A witness in each connected component. Repeated witnesses are allowed. -/
def ComponentCheck (s : Sec P U) (t : Sec P V) : Prop :=
  ∀ x ∈ (↑U ∩ ↑V : Set ℂ), ∃ y ∈ connectedComponentIn (↑U ∩ ↑V : Set ℂ) x,
    ∃ (hu : y ∈ U) (hv : y ∈ V), germ s y hu = germ t y hv

theorem matches_iff_components : Matches s t ↔ ComponentCheck s t := by
  refine ⟨fun h x hx ↦ ⟨x, mem_connectedComponentIn hx, hx.1, hx.2, h.germ_eq hx.1 hx.2⟩, ?_⟩
  intro h
  apply (matches_iff_rep s t).mpr
  intro x hx
  obtain ⟨y, hy, hu, hv, e⟩ := h x hx
  have sub := connectedComponentIn_subset (↑U ∩ ↑V : Set ℂ) x
  exact HasIdentity.eqOn s t isPreconnected_connectedComponentIn
    (sub.trans Set.inter_subset_left) (sub.trans Set.inter_subset_right) hy (germ_eventuallyEq e)
    (mem_connectedComponentIn hx)

/-- Equality of neighbourhood representatives is also sufficient for equality in
Mathlib's stalk. The representatives are compared only inside the common open. -/
theorem germ_of_eventuallyEq {X : TopCat.{0}} {B : Type} [Zero B] {Q : Rule X B}
    {A D : Opens X} {u : Sec Q A} {v : Sec Q D} {x : X} (ha : x ∈ A) (hd : x ∈ D)
    (h : rep u.val =ᶠ[𝓝 x] rep v.val) : germ u x ha = germ v x hd := by
  obtain ⟨S, he, ho, hx⟩ := eventually_nhds_iff.mp
    (h.and ((A.isOpen.eventually_mem ha).and (D.isOpen.eventually_mem hd)))
  let W : Opens X := ⟨S, ho⟩
  have i : W ≤ A := fun _ hy ↦ (he _ hy).2.1
  have j : W ≤ D := fun _ hy ↦ (he _ hy).2.2
  have e : restrict i u = restrict j v := by
    refine Subtype.ext (funext fun y ↦ ?_)
    exact (rep_eq u.val (i y.property)).symm.trans
      (((he _ y.property).1).trans (rep_eq v.val (j y.property)))
  exact ((sections Q).germ_res_apply (homOfLE i) x hx u).symm.trans
    ((congrArg (fun w : Sec Q W ↦ germ w x hx) e).trans
      ((sections Q).germ_res_apply (homOfLE j) x hx v))

end PadeTaylor
