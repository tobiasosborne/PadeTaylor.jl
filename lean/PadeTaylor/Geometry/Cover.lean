module

public import Mathlib

/-!
# The boundary-arc criterion for covers by open discs

Convention, shared with `src/geometry/`: the discs of a family are **open**
(`Metric.ball`), the targets are **closed**. A point where only boundary circles
pass is not covered.

* `subset_iUnion_iff_frontier` : a nonempty connected target is covered by finitely many
  open sets exactly when it meets one of them and every boundary point inside the target
  lies in another member. Nothing has to be checked on the boundary of the target.
* `subset_iUnion_ball_iff` : the same for discs.
* `not_criterion_closedBall`, `not_criterion_disconnected` : it is false for closed discs, and
  for a target in two pieces.
* `gate_subset_iff_tests` : the reduction to finitely many test points. This is the
  statement the Julia functions `iscovered`, `push!`, `extends` and `gain` implement. The *gate* `G`
  is the whole plane for the cover question, and the candidate disc for the gain question.
-/

open Set Metric Topology

@[expose] public noncomputable section

namespace PadeTaylor.Geometry

section General

variable {X ι : Type*} [TopologicalSpace X] [Finite ι] {D : ι → Set X}

/-- A point of the closure of a finite open union which is not in the union is a boundary
point of one of the members. -/
theorem exists_mem_frontier_of_mem_closure_iUnion (hD : ∀ i, IsOpen (D i)) {x : X}
    (hx : x ∈ closure (⋃ i, D i)) (hxU : x ∉ ⋃ i, D i) : ∃ i, x ∈ frontier (D i) := by
  rw [closure_iUnion_of_finite, mem_iUnion] at hx
  obtain ⟨i, hi⟩ := hx
  exact ⟨i, by
    rw [(hD i).frontier_eq]
    exact ⟨hi, fun h => hxU (mem_iUnion.2 ⟨i, h⟩)⟩⟩

/-- **Boundary-arc criterion.** A nonempty connected target `T` is covered by finitely many
open sets if and only if it meets one of them and every point of every boundary that lies in
`T` belongs to *another* member. -/
theorem subset_iUnion_iff_frontier (hD : ∀ i, IsOpen (D i)) {T : Set X}
    (hT : IsPreconnected T) (hne : T.Nonempty) :
    T ⊆ ⋃ i, D i ↔
      (T ∩ ⋃ i, D i).Nonempty ∧ ∀ i, ∀ x ∈ frontier (D i) ∩ T, ∃ j, j ≠ i ∧ x ∈ D j := by
  constructor
  · intro h
    refine ⟨hne.mono fun x hx => ⟨hx, h hx⟩, fun i x hx => ?_⟩
    obtain ⟨j, hj⟩ := mem_iUnion.1 (h hx.2)
    refine ⟨j, ?_, hj⟩
    rintro rfl
    exact ((hD j).frontier_eq ▸ hx.1).2 hj
  · rintro ⟨hmeet, hfr⟩
    refine hT.subset_of_closure_inter_subset (isOpen_iUnion hD) hmeet ?_
    rintro x ⟨hxc, hxT⟩
    by_contra hxU
    obtain ⟨i, hi⟩ := exists_mem_frontier_of_mem_closure_iUnion hD hxc hxU
    obtain ⟨j, -, hj⟩ := hfr i x ⟨hi, hxT⟩
    exact hxU (mem_iUnion.2 ⟨j, hj⟩)

end General

/-- With closed discs the criterion fails: two copies of the closed unit disc contain each
other's boundary circle and meet the connected target `closedBall 0 2`, which they do not
cover. -/
theorem not_criterion_closedBall :
    ∃ (D : Bool → Set ℂ) (T : Set ℂ), (∀ i, D i = closedBall 0 1) ∧ IsConnected T ∧
      (T ∩ ⋃ i, D i).Nonempty ∧ (∀ i, ∀ x ∈ frontier (D i) ∩ T, ∃ j, j ≠ i ∧ x ∈ D j) ∧
      ¬ T ⊆ ⋃ i, D i := by
  refine ⟨fun _ => closedBall 0 1, closedBall 0 2, fun _ => rfl, ?_, ⟨0, by simp⟩, ?_, ?_⟩
  · exact (convex_closedBall (0 : ℂ) 2).isConnected ⟨0, by simp⟩
  · rintro i x ⟨hx, -⟩
    exact ⟨!i, by simp, isClosed_closedBall.frontier_subset hx⟩
  · intro h
    have := h (show (2 : ℂ) ∈ closedBall 0 2 by simp)
    simp at this

/-- **The boundary criterion for discs**, the sentence of `PLAN.md`: a connected closed target
met by at least one of finitely many open discs is covered exactly when every point of every
boundary circle that lies in the target lies in another disc. A single point where circles
touch counts. The finite form that the code decides is `Target.covered_iff`. -/
theorem subset_iUnion_ball_iff {ι : Type*} [Finite ι] (c : ι → ℂ) (r : ι → ℝ)
    (hr : ∀ i, 0 < r i) {T : Set ℂ} (_ : IsClosed T) (hT : IsConnected T)
    (hmeet : (T ∩ ⋃ i, ball (c i) (r i)).Nonempty) :
    T ⊆ ⋃ i, ball (c i) (r i) ↔
      ∀ i, ∀ x ∈ sphere (c i) (r i) ∩ T, ∃ j, j ≠ i ∧ x ∈ ball (c j) (r j) := by
  rw [subset_iUnion_iff_frontier (fun _ => isOpen_ball) hT.isPreconnected hT.nonempty,
    and_iff_right hmeet]
  simp only [fun i => frontier_ball (c i) (hr i).ne']

/-- Without "connected" it is false: two points and one disc around the first. -/
theorem not_criterion_disconnected :
    ∃ (D : Unit → Set ℂ) (T : Set ℂ), (∀ i, IsOpen (D i)) ∧ IsClosed T ∧
      (T ∩ ⋃ i, D i).Nonempty ∧ (∀ i, ∀ x ∈ frontier (D i) ∩ T, ∃ j, j ≠ i ∧ x ∈ D j) ∧
      ¬ T ⊆ ⋃ i, D i := by
  refine ⟨fun _ => ball 0 1, {0, 3}, fun _ => isOpen_ball, (Set.toFinite _).isClosed,
    ⟨0, by simp⟩, ?_, ?_⟩
  · rintro i x ⟨hx, h | h⟩ <;> rw [frontier_ball _ one_ne_zero] at hx <;> subst h <;> norm_num at hx
  · intro h
    have := h (show (3 : ℂ) ∈ ({0, 3} : Set ℂ) by simp)
    norm_num at this

section Discs

variable {ι : Type*} {c : ι → ℂ} {r : ι → ℝ}

/-- The part of the plane covered by a family of open discs. -/
def cover (c : ι → ℂ) (r : ι → ℝ) : Set ℂ := ⋃ i, ball (c i) (r i)

theorem isOpen_cover : IsOpen (cover c r) := isOpen_iUnion fun _ => isOpen_ball

theorem mem_cover {x : ℂ} : x ∈ cover c r ↔ ∃ i, x ∈ ball (c i) (r i) := mem_iUnion

theorem mem_sphere_of_closure_ball {x a : ℂ} {ρ : ℝ} (h : x ∈ closure (ball a ρ))
    (h' : x ∉ ball a ρ) : x ∈ sphere a ρ := by
  have h1 := closure_ball_subset_closedBall h
  simp only [mem_closedBall, mem_ball, mem_sphere, not_lt] at *
  exact le_antisymm h1 h'

/-- `T` meets the circle `sphere a ρ` in a set whose ends (its boundary relative to the
circle) are these points. They are the only points of `sphere a ρ ∩ T` that a cover test has
to know about besides the crossings with other circles. -/
def arcEnds (T : Set ℂ) (a : ℂ) (ρ : ℝ) : Set ℂ := {x ∈ sphere a ρ ∩ T | x ∈ closure (sphere a ρ \ T)}

/-- Every point of `Y` can be joined, inside `Y`, to a point of `S`. -/
def Reaches (Y S : Set ℂ) : Prop :=
  ∀ x ∈ Y, ∃ K ⊆ Y, IsPreconnected K ∧ x ∈ K ∧ (K ∩ S).Nonempty

variable [Finite ι]

/-- If a gated target has a test point in every component, then it is covered, or else an
uncovered point of it lies on one of the circles. -/
theorem exists_uncovered_on_circle {Y S : Set ℂ} (hY : Reaches Y S)
    (hS : ∀ t ∈ S, t ∈ Y → t ∈ cover c r) {x : ℂ} (hx : x ∈ Y) (hxU : x ∉ cover c r) :
    ∃ i, ∃ y ∈ sphere (c i) (r i), y ∈ Y ∧ y ∉ cover c r := by
  obtain ⟨K, hKY, hK, hxK, s, hsK, hsS⟩ := hY x hx
  by_contra hcon
  push Not at hcon
  refine hxU (hK.subset_of_closure_inter_subset isOpen_cover
    ⟨s, hsK, hS s hsS (hKY hsK)⟩ ?_ hxK)
  rintro y ⟨hyc, hyK⟩
  by_contra hyU
  rw [cover, closure_iUnion_of_finite, mem_iUnion] at hyc
  obtain ⟨i, hi⟩ := hyc
  exact hyU (hcon i y (mem_sphere_of_closure_ball hi fun h => hyU (mem_cover.2 ⟨i, h⟩))
    (hKY hyK))

/-- **Test-point criterion.** `T` is a closed target, `G` a gate, `S` a set of test points
which contains

* a point in every component of `G ∩ T` (`hY`),
* a point in every component of `sphere (c i) (r i) ∩ G`, for every `i` (`hC`),
* the ends of the arcs `sphere (c i) (r i) ∩ T` (`hE`),
* the crossings of any two different circles (`hX`).

Then `G ∩ T` is covered exactly when the test points in `G ∩ T` are. Any test point that
fails is a witness. -/
theorem gate_subset_iff_tests {T G S : Set ℂ} (hT : IsClosed T)
    (hY : Reaches (G ∩ T) S) (hC : ∀ i, Reaches (sphere (c i) (r i) ∩ G) S)
    (hE : ∀ i, arcEnds T (c i) (r i) ∩ G ⊆ S)
    (hX : ∀ i j, sphere (c i) (r i) ≠ sphere (c j) (r j) →
      sphere (c i) (r i) ∩ sphere (c j) (r j) ∩ (G ∩ T) ⊆ S) :
    G ∩ T ⊆ cover c r ↔ ∀ t ∈ S, t ∈ G ∩ T → t ∈ cover c r := by
  refine ⟨fun h t _ ht => h ht, fun hS x hx => ?_⟩
  by_contra hxU
  obtain ⟨i, y, hyi, hyY, hyU⟩ := exists_uncovered_on_circle hY hS hx hxU
  obtain ⟨K, hKY, hK, hyK, s, hsK, hsS⟩ := hC i y ⟨hyi, hyY.1⟩
  set N := (sphere (c i) (r i) ∩ T) \ cover c r with hN
  have hNc : IsClosed N := (isClosed_sphere.inter hT).sdiff isOpen_cover
  have hsN : s ∉ N := fun h => h.2 (hS s hsS ⟨(hKY hsK).2, h.1.2⟩)
  obtain ⟨z, hzK, hzN, hzN'⟩ := isPreconnected_closed_iff.1 hK N (closure (sphere (c i) (r i) \ N))
    hNc isClosed_closure
    (fun z hz => by
      by_cases h : z ∈ N
      · exact Or.inl h
      · exact Or.inr (subset_closure ⟨(hKY hz).1, h⟩))
    ⟨y, hyK, ⟨hyi, hyY.2⟩, hyU⟩ ⟨s, hsK, subset_closure ⟨(hKY hsK).1, hsN⟩⟩
  have hzY : z ∈ G ∩ T := ⟨(hKY hzK).2, hzN.1.2⟩
  have hsub : sphere (c i) (r i) \ N ⊆
      (sphere (c i) (r i) \ T) ∪ ⋃ j, sphere (c i) (r i) ∩ ball (c j) (r j) := by
    rintro w ⟨hw, hwN⟩
    by_cases hwT : w ∈ T
    · right
      by_contra hcon
      refine hwN ⟨⟨hw, hwT⟩, fun h => hcon ?_⟩
      obtain ⟨j, hj⟩ := mem_cover.1 h
      exact mem_iUnion.2 ⟨j, hw, hj⟩
    · exact Or.inl ⟨hw, hwT⟩
  have hz := closure_mono hsub hzN'
  rw [closure_union, closure_iUnion_of_finite] at hz
  rcases hz with hz | hz
  · exact hzN.2 (hS z (hE i ⟨⟨hzN.1, hz⟩, hzY.1⟩) hzY)
  · obtain ⟨j, hj⟩ := mem_iUnion.1 hz
    have hzj : z ∈ sphere (c j) (r j) :=
      mem_sphere_of_closure_ball (closure_mono inter_subset_right hj)
        fun h => hzN.2 (mem_cover.2 ⟨j, h⟩)
    have hne : sphere (c i) (r i) ≠ sphere (c j) (r j) := by
      intro h
      obtain ⟨w, hw, hwb⟩ := closure_nonempty_iff.1 ⟨z, hj⟩
      rw [h] at hw
      exact absurd (mem_sphere.1 hw) (ne_of_lt (mem_ball.1 hwb))
    exact hzN.2 (hS z (hX i j hne ⟨⟨hzN.1.1, hzj⟩, hzY⟩) hzY)

/-- **Test-point criterion for thin targets** (points, segments, paths): when the test points
contain all of `sphere (c i) (r i) ∩ T`, neither the crossings of circles with each other nor
the components of the circles have to be known. -/
theorem gate_subset_iff_tests_thin {T G S : Set ℂ} (hY : Reaches (G ∩ T) S)
    (hE : ∀ i, sphere (c i) (r i) ∩ (G ∩ T) ⊆ S) :
    G ∩ T ⊆ cover c r ↔ ∀ t ∈ S, t ∈ G ∩ T → t ∈ cover c r := by
  refine ⟨fun h t _ ht => h ht, fun hS x hx => ?_⟩
  by_contra hxU
  obtain ⟨i, y, hyi, hyY, hyU⟩ := exists_uncovered_on_circle hY hS hx hxU
  exact hyU (hS y (hE i ⟨hyi, hyY⟩) hyY)

omit [Finite ι] in
/-- A cover of a compact target by open discs has room to spare: all radii can shrink by a
common positive amount. "Covered" is therefore stable under small perturbations; only "not
covered" can hang on a single point. -/
theorem exists_margin {T : Set ℂ} (hT : IsCompact T) (h : T ⊆ cover c r) :
    ∃ δ > 0, T ⊆ cover c fun i => r i - δ := by
  obtain ⟨δ, hδ, hL⟩ := lebesgue_number_lemma_of_metric hT (fun i => isOpen_ball) h
  refine ⟨δ / 2, half_pos hδ, fun x hx => ?_⟩
  obtain ⟨i, hi⟩ := hL x hx
  refine mem_cover.2 ⟨i, ?_⟩
  by_cases hxc : x = c i
  · subst hxc
    have h1 : c i + ((δ / 2 : ℝ) : ℂ) ∈ ball (c i) δ := by
      simp [abs_of_pos hδ]
      linarith
    have := hi h1
    simp [abs_of_pos hδ] at this
    simpa using this
  · have hpos : 0 < ‖x - c i‖ := norm_pos_iff.2 (sub_ne_zero.2 hxc)
    have h1 : x + ((δ / 2 / ‖x - c i‖ : ℝ) : ℂ) * (x - c i) ∈ ball x δ := by
      simp only [mem_ball, dist_eq_norm, add_sub_cancel_left, norm_mul, Complex.norm_real,
        Real.norm_eq_abs, abs_div, abs_norm]
      rw [div_mul_cancel₀ _ hpos.ne', abs_of_pos hδ, abs_of_pos two_pos]
      linarith
    have h2 := hi h1
    have h3 : x + ((δ / 2 / ‖x - c i‖ : ℝ) : ℂ) * (x - c i) - c i
        = ((1 + δ / 2 / ‖x - c i‖ : ℝ) : ℂ) * (x - c i) := by push_cast; ring
    rw [mem_ball, dist_eq_norm, h3, norm_mul, Complex.norm_real, Real.norm_eq_abs,
      abs_of_pos (by positivity), add_mul, one_mul, div_mul_cancel₀ _ hpos.ne'] at h2
    rw [mem_ball, dist_eq_norm]
    linarith

end Discs

end PadeTaylor.Geometry

end
