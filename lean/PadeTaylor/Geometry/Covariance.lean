module

public import Mathlib
public import PadeTaylor.Geometry.Target
public import PadeTaylor.Geometry.Depth

/-!
# Invariance under similarities

Nothing in the geometry layer depends on a length scale or an origin: the cover test, its
witnesses, depth and ownership are carried along by `z ↦ l z + m`.
-/

open Set Metric Topology

@[expose] public noncomputable section

namespace PadeTaylor.Geometry

variable {ι : Type*} {c : ι → ℂ} {r : ι → ℝ} {l m : ℂ}

theorem mem_ball_similarity (hl : l ≠ 0) {z a : ℂ} {ρ : ℝ} :
    l * z + m ∈ ball (l * a + m) (‖l‖ * ρ) ↔ z ∈ ball a ρ := by
  rw [mem_ball, mem_ball, dist_eq_norm, dist_eq_norm, add_sub_add_right_eq_sub, ← mul_sub, norm_mul,
    mul_lt_mul_iff_right₀ (norm_pos_iff.2 hl)]

theorem mem_sphere_similarity (hl : l ≠ 0) {z a : ℂ} {ρ : ℝ} :
    l * z + m ∈ sphere (l * a + m) (‖l‖ * ρ) ↔ z ∈ sphere a ρ := by
  rw [mem_sphere, mem_sphere, dist_eq_norm, dist_eq_norm, add_sub_add_right_eq_sub, ← mul_sub,
    norm_mul, mul_right_inj' (norm_ne_zero_iff.2 hl)]

theorem mem_cover_similarity (hl : l ≠ 0) {z : ℂ} :
    l * z + m ∈ cover (fun i => l * c i + m) (fun i => ‖l‖ * r i) ↔ z ∈ cover c r := by
  simp only [mem_cover, mem_ball_similarity hl]

/-- **The cover question is invariant.** -/
theorem cover_similarity (hl : l ≠ 0) (T : Set ℂ) :
    (fun z => l * z + m) '' T ⊆ cover (fun i => l * c i + m) (fun i => ‖l‖ * r i) ↔
      T ⊆ cover c r := by
  rw [image_subset_iff]
  exact ⟨fun h z hz => (mem_cover_similarity hl).1 (h hz),
    fun h z hz => (mem_cover_similarity hl).2 (h hz)⟩

/-- **The gain question is invariant.** -/
theorem gain_similarity (hl : l ≠ 0) (T : Set ℂ) (b : ℂ) (R : ℝ) :
    ball (l * b + m) (‖l‖ * R) ∩ (fun z => l * z + m) '' T ⊆
        cover (fun i => l * c i + m) (fun i => ‖l‖ * r i) ↔
      ball b R ∩ T ⊆ cover c r := by
  constructor
  · rintro h z ⟨hz, hzT⟩
    exact (mem_cover_similarity hl).1 (h ⟨(mem_ball_similarity hl).2 hz, z, hzT, rfl⟩)
  · rintro h _ ⟨hz, z, hzT, rfl⟩
    exact (mem_cover_similarity hl).2 (h ⟨(mem_ball_similarity hl).1 hz, hzT⟩)

/-- Crossings go to crossings, so witnesses go to witnesses. -/
theorem crossing_similarity (hl : l ≠ 0) {z a b : ℂ} {ρ σ : ℝ} :
    l * z + m ∈ sphere (l * a + m) (‖l‖ * ρ) ∩ sphere (l * b + m) (‖l‖ * σ) ↔
      z ∈ sphere a ρ ∩ sphere b σ :=
  and_congr (mem_sphere_similarity hl) (mem_sphere_similarity hl)

/-- Depth in a disc is invariant. -/
theorem depth_similarity (hl : l ≠ 0) (a z : ℂ) (R : ℝ) :
    depth (l * a + m) (‖l‖ * R) (l * z + m) = depth a R z := by
  rw [depth_eq, depth_eq, add_sub_add_right_eq_sub, ← mul_sub, norm_mul,
    mul_div_mul_left _ _ (norm_ne_zero_iff.2 hl)]

/-- **Ownership is invariant.** -/
theorem isOwner_similarity [LinearOrder ι] (hl : l ≠ 0) {z : ℂ} {i : ι} :
    IsOwner (fun i => depth (l * c i + m) (‖l‖ * r i)) (l * z + m) i ↔
      IsOwner (fun i => depth (c i) (r i)) z i := by
  simp only [IsOwner, depth_similarity hl]

/-- The similarity `z ↦ l z + m` as a homeomorphism. -/
def simHomeo (hl : l ≠ 0) (m : ℂ) : ℂ ≃ₜ ℂ :=
  (Homeomorph.mulLeft₀ l hl).trans (Homeomorph.addRight m)

theorem infDist_similarity (hl : l ≠ 0) (S : Set ℂ) (hS : S.Nonempty) (z : ℂ) :
    infDist (l * z + m) ((fun w => l * w + m) '' S) = ‖l‖ * infDist z S := by
  have hpos : 0 < ‖l‖ := norm_pos_iff.2 hl
  have hd : ∀ w, dist (l * z + m) (l * w + m) = ‖l‖ * dist z w := fun w => by
    rw [dist_eq_norm, dist_eq_norm, add_sub_add_right_eq_sub, ← mul_sub, norm_mul]
  refine le_antisymm ?_ ?_
  · rw [← div_le_iff₀' hpos]
    refine (le_infDist hS).2 fun w hw => ?_
    rw [div_le_iff₀' hpos, ← hd]
    exact infDist_le_dist_of_mem ⟨w, hw, rfl⟩
  · refine (le_infDist (hS.image _)).2 ?_
    rintro _ ⟨w, hw, rfl⟩
    rw [hd]
    exact mul_le_mul_of_nonneg_left (infDist_le_dist_of_mem hw) hpos.le

/-- **The distance gauge is invariant.** -/
theorem distGauge_similarity (hl : l ≠ 0) (T : Set ℂ) (hT : T.Nonempty)
    (hfr : (frontier T).Nonempty) (p z : ℂ) :
    distGauge ((fun w => l * w + m) '' T) (l * p + m) (l * z + m) = distGauge T p z := by
  have hpos : ‖l‖ ≠ 0 := norm_ne_zero_iff.2 hl
  have hf : frontier ((fun w => l * w + m) '' T) = (fun w => l * w + m) '' frontier T :=
    ((simHomeo hl m).image_frontier T).symm
  have hinj : Function.Injective fun w => l * w + m := (simHomeo hl m).injective
  have hd : dist (l * z + m) (l * p + m) = ‖l‖ * dist z p := by
    rw [dist_eq_norm, dist_eq_norm, add_sub_add_right_eq_sub, ← mul_sub, norm_mul]
  unfold distGauge
  rw [hf, infDist_similarity hl _ hfr, infDist_similarity hl _ hfr, infDist_similarity hl _ hT, hd]
  have hmem : (l * z + m ∈ (fun w => l * w + m) '' T) ↔ z ∈ T :=
    hinj.mem_set_image (f := fun w => l * w + m)
  by_cases hz : z ∈ T
  · rw [ite_eq_left (hmem.2 hz), ite_eq_left hz, ← mul_add, mul_div_mul_left _ _ hpos]
  · rw [ite_eq_right (fun h => hz (hmem.1 h)), ite_eq_right hz, mul_div_mul_left _ _ hpos]

end PadeTaylor.Geometry

end
