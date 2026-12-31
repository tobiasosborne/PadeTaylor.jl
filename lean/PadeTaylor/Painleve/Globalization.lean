module

public import PadeTaylor.Atlas.Gluing
public import PadeTaylor.Charts.Continuation
public import Mathlib.Analysis.Normed.Affine.Convex
public import Mathlib.Analysis.Normed.Module.Convex

/-!
# From uniform progress to a section on the plane

A chart may have poles between its centre and its next regular handover. We only
need control at the handover distance. The distance may vary with the state, but
on a bounded journey it must have a positive lower bound. Glue successive charts
on a convex neighbourhood of a segment, then glue all those neighbourhoods at the
initial germ. The resulting section gives continuation even along paths of
infinite length.
-/

@[expose] public section
noncomputable section

open CategoryTheory TopologicalSpace Filter Metric Set
open scoped Topology

namespace PadeTaylor.Painleve

variable {E : Type} [Zero E] {P : Rule Plane E}
  {c x w y : ℂ} {f : ℂ → E}

private theorem segment_union {U V : Set ℂ} (hu : Convex ℝ U) (hv : Convex ℝ V)
    (hx : x ∈ U) (hw : w ∈ U) (hw' : w ∈ V) (hy : y ∈ V)
    (hs : w ∈ segment ℝ x y) : segment ℝ x y ⊆ U ∪ V := by
  rw [segment_eq_image_lineMap] at hs
  refine (openSegment_subset_iff_segment_subset (Or.inl hx : x ∈ U ∪ V)
    (Or.inr hy : y ∈ U ∪ V)).mp ?_
  intro z hz
  rcases openSegment_subset_union x y (image_subset_range _ _ hs) hz with rfl | hz | hz
  · exact Or.inl hw
  · exact Or.inl (hu.segment_subset hx hw (openSegment_subset_segment ℝ _ _ hz))
  · exact Or.inr (hv.segment_subset hw' hy (openSegment_subset_segment ℝ _ _ hz))

/-- A section over a convex open neighbourhood of a segment with the specified initial germ. -/
def Reaches (P : Rule Plane E) (x y : ℂ) (f : ℂ → E) : Prop :=
  ∃ (U : Opens Plane) (s : Sec P U), Convex ℝ (U : Set ℂ) ∧ x ∈ U ∧ y ∈ U ∧
    rep s.val =ᶠ[𝓝 x] f

variable [HasIdentity P]

private theorem reaches_extend {U : Opens Plane} (s : Sec P U)
    (hu : Convex ℝ (U : Set ℂ)) (hx : x ∈ U) (hw : w ∈ U)
    (hs : w ∈ segment ℝ x y) (he : rep s.val =ᶠ[𝓝 x] f)
    (ht : Reaches P w y (rep s.val)) : Reaches P x y f := by
  obtain ⟨V, t, hv, hw', hy, h⟩ := ht
  have hm : Matches s t := rigidity_near (hu.inter hv).isPreconnected hw hw' h.symm
  let A := (Atlas.single (piece s)).extend (piece t) (fun _ ↦ hm)
  have hU : U ≤ A.cover := le_support A.pieces (some ())
  have hV : V ≤ A.cover := le_support A.pieces none
  have hsub : segment ℝ x y ⊆ (A.cover : Set ℂ) :=
    (segment_union hu hv hx hw hw' hy hs).trans (union_subset hU hV)
  have hcomp : IsCompact (segment ℝ x y) := by
    rw [segment_eq_image_lineMap]
    apply isCompact_Icc.image
    change Continuous (fun t : ℝ ↦ AffineMap.lineMap x y t)
    simp only [AffineMap.lineMap_apply_module]
    fun_prop
  obtain ⟨δ, hδ, hcover⟩ := hcomp.exists_thickening_subset_open A.cover.isOpen hsub
  let W : Opens Plane := ⟨thickening δ (segment ℝ x y), isOpen_thickening⟩
  have hwsub : W ≤ A.cover := hcover
  have hseg : segment ℝ x y ⊆ (W : Set ℂ) := self_subset_thickening hδ _
  have xw : x ∈ W := hseg (left_mem_segment ℝ x y)
  refine ⟨W, restrict hwsub A.glue, (convex_segment x y).thickening δ, xw,
    hseg (right_mem_segment ℝ x y), EventuallyEq.trans ?_ he⟩
  filter_upwards [W.isOpen.mem_nhds xw, U.isOpen.mem_nhds hx] with z hz hz'
  rw [rep_eq _ hz, rep_eq _ hz', restrict_apply]
  exact A.glue_apply (some ()) z hz'

/-- The state invariant `A t x g` at distance travelled `t` can be renewed on a
sphere of radius `r` inside a larger chart. For each journey length `L` the charts
need only have a common positive lower bound `δ` on those radii. -/
def DiscProgress (P : Rule Plane E) (c : ℂ) (f : ℂ → E) : Prop :=
  ∀ L : ℝ, 0 < L → ∃ δ > 0, ∃ A : ℝ → ℂ → (ℂ → E) → Prop, A 0 c f ∧
    ∀ t : ℝ, 0 ≤ t → t ≤ L → ∀ x : ℂ, dist c x ≤ t → ∀ g, A t x g →
      ∃ r ≥ δ, ∃ s : Sec P (disc x (2*r)), rep s.val =ᶠ[𝓝 x] g ∧
        ∀ w : ℂ, dist x w = r → A (t+r) w (rep s.val)

/-- Uniform progress implies continuation to a convex neighbourhood of every segment. -/
theorem DiscProgress.reaches (h : DiscProgress P c f) (y : ℂ) : Reaches P c y f := by
  let L := dist c y + 1
  obtain ⟨δ, hδ, A, ha, step⟩ := h L (by unfold L; positivity)
  have march (n : ℕ) (t : ℝ) (x : ℂ) (g : ℂ → E) (ht : 0 ≤ t)
      (hx : dist c x ≤ t) (hg : A t x g) (htL : t + dist x y ≤ L)
      (hn : dist x y < n*δ) : Reaches P x y g := by
    induction n generalizing t x g with
    | zero =>
      simp only [Nat.cast_zero, zero_mul] at hn
      exact False.elim (not_lt_of_ge dist_nonneg hn)
    | succ n ih =>
      obtain ⟨r, hr, s, he, next⟩ := step t ht (by linarith [dist_nonneg (x := x) (y := y)])
        x hx g hg
      have hr0 : 0 < r := hδ.trans_le hr
      have hu : Convex ℝ (disc x (2*r) : Set ℂ) := convex_ball x _
      have hx' : x ∈ disc x (2*r) := mem_ball_self (by positivity)
      by_cases hxy : dist x y < r
      · exact ⟨_, s, hu, hx', mem_ball.mpr (by rw [dist_comm]; linarith), he⟩
      have hseg := (convex_segment (𝕜 := ℝ) x y).isPreconnected
      obtain ⟨w, hw, hw'⟩ := hseg.intermediate_value
        (left_mem_segment ℝ x y) (right_mem_segment ℝ x y)
        (f := fun z ↦ dist x z) (by fun_prop)
        (show r ∈ Icc (dist x x) (dist x y) from ⟨by simpa using hr0.le, le_of_not_gt hxy⟩)
      change dist x w = r at hw'
      have hsum := dist_add_dist_of_mem_segment hw
      have hwx : w ∈ disc x (2*r) := mem_ball.mpr (by rw [dist_comm, hw']; linarith)
      refine reaches_extend s hu hx' hwx hw he (ih (t+r) w _ (by positivity)
        (by linarith [dist_triangle c x w]) (next w hw') (by linarith) ?_)
      rw [Nat.cast_succ, add_mul, one_mul] at hn
      linarith
  obtain ⟨n, hn⟩ := exists_nat_gt (dist c y / δ)
  exact march n 0 c f le_rfl (dist_self _).le ha (by unfold L; linarith)
    ((div_lt_iff₀ hδ).mp hn)

/-- Uniform progress gives a unique section of the sheaf on the whole plane, agreeing
with the specified germ. The proof uses the package's atlas gluing operation. -/
theorem DiscProgress.global (h : DiscProgress P c f) :
    ∃! s : Sec P ⊤, rep s.val =ᶠ[𝓝 c] f := by
  choose U s hcv hstart hend he using h.reaches
  let A : Atlas P ℂ := ⟨fun y ↦ piece (s y), fun i j ↦
    rigidity_near ((hcv i).inter (hcv j)).isPreconnected (hstart i) (hstart j)
      ((he i).trans (he j).symm)⟩
  have hc : (⊤ : Opens Plane) ≤ A.cover := fun z _ ↦ mem_support.mpr ⟨z, hend z⟩
  have heq : rep (restrict hc A.glue).val =ᶠ[𝓝 c] f := by
    refine EventuallyEq.trans ?_ (he c)
    filter_upwards [(U c).isOpen.mem_nhds (hstart c)] with z hz
    rw [rep_eq _ (Opens.mem_top z), rep_eq _ hz, restrict_apply]
    exact A.glue_apply c z hz
  refine ⟨_, heq, fun t ht ↦ ?_⟩
  apply rigid_analytic P ⊤ (by rw [Opens.coe_top]; exact isConnected_univ) c (Opens.mem_top c)
  exact germ_of_eventuallyEq _ _ (ht.trans heq.symm)

/-- All paths with the same endpoints terminate at the same germ of the global section.
The path can be arbitrary continuous, regardless of length or intersections with poles. -/
theorem continues_iff_global {U : Opens Plane} {s : Sec P U} {S : Sec P ⊤} (hx : x ∈ U)
    (he : rep s.val =ᶠ[𝓝 x] rep S.val) (γ : Path x y) (g : Etale P) :
    Continues γ (liftGerm s ⟨x, hx⟩) g ↔ g = liftGerm S ⟨y, Opens.mem_top y⟩ := by
  have germEq : liftGerm s ⟨x, hx⟩ = liftGerm S ⟨x, Opens.mem_top x⟩ :=
    congrArg (TopCat.Presheaf.EtaleSpace.mk (F := sections P) x)
      (germ_of_eventuallyEq hx (Opens.mem_top x) he)
  rw [germEq]
  have lift := Continues.chart S γ (fun _ ↦ Opens.mem_top _)
  exact ⟨fun h ↦ Continues.unique P h lift, fun h ↦ h.symm ▸ lift⟩

end PadeTaylor.Painleve
