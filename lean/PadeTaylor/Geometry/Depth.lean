module

public import Mathlib
public import PadeTaylor.Geometry.Ellipse
public import PadeTaylor.Geometry.Ownership

/-!
# Depth: the gauge of a domain

`depth(domain, z)` in `src/geometry/depth.jl` is

* for a convex domain, the Minkowski gauge about its centre (`depth_convex_*`), computed by
  the closed forms `gauge_closedBall_eq`, `gauge_boxSet`, `gauge_ellipse_le_iff`, and for the
  stadium a root of a quadratic checked against `convexDepth_le_iff`;
* for the other domains, the *distance gauge* `distGauge`.

Both are continuous, `0` at the centre, `1` exactly on the boundary, `< 1` exactly in the
interior, and invariant under similarities.
-/

open Set Metric Topology Pointwise

@[expose] public noncomputable section

namespace PadeTaylor.Geometry

/-- Minkowski gauge of `K` about `c`. -/
def convexDepth (K : Set ℂ) (c z : ℂ) : ℝ := gauge ((fun w => w - c) '' K) (z - c)

section Convex

variable {K : Set ℂ} {c : ℂ}

theorem convex_shift (hK : Convex ℝ K) : Convex ℝ ((fun w => w - c) '' K) := by
  have := hK.translate (-c)
  simpa [sub_eq_add_neg, add_comm] using this

theorem shift_mem_nhds (hc : c ∈ interior K) : (fun w => w - c) '' K ∈ 𝓝 (0 : ℂ) := by
  have h := (Homeomorph.subRight c).image_interior K
  have h2 : (0 : ℂ) ∈ interior ((Homeomorph.subRight c) '' K) := by
    rw [← h]; exact ⟨c, hc, by simp⟩
  exact mem_interior_iff_mem_nhds.1 h2

/-- Continuity of the depth of a convex domain. -/
theorem depth_convex_continuous (hK : Convex ℝ K) (hc : c ∈ interior K) :
    Continuous (convexDepth K c) :=
  (continuous_gauge (convex_shift hK) (shift_mem_nhds hc)).comp (continuous_id.sub continuous_const)

theorem depth_convex_center : convexDepth K c c = 0 := by simp [convexDepth]

/-- Depth one is exactly the boundary. -/
theorem depth_convex_eq_one_iff (hK : Convex ℝ K) (hc : c ∈ interior K) (z : ℂ) :
    convexDepth K c z = 1 ↔ z ∈ frontier K := by
  rw [convexDepth, gauge_eq_one_iff_mem_frontier (convex_shift hK) (shift_mem_nhds hc)]
  have h := (Homeomorph.subRight c).image_frontier K
  change z - c ∈ frontier ((Homeomorph.subRight c) '' K) ↔ _
  rw [← h]
  constructor
  · rintro ⟨w, hw, h'⟩
    have : w = z := by simpa using h'
    exact this ▸ hw
  · intro hz; exact ⟨z, hz, rfl⟩

/-- Depth below one is exactly the interior. -/
theorem depth_convex_lt_one_iff (hK : Convex ℝ K) (hc : c ∈ interior K) (z : ℂ) :
    convexDepth K c z < 1 ↔ z ∈ interior K := by
  rw [convexDepth, gauge_lt_one_iff_mem_interior (convex_shift hK) (shift_mem_nhds hc)]
  have h := (Homeomorph.subRight c).image_interior K
  change z - c ∈ interior ((Homeomorph.subRight c) '' K) ↔ _
  rw [← h]
  constructor
  · rintro ⟨w, hw, h'⟩
    have : w = z := by simpa using h'
    exact this ▸ hw
  · intro hz; exact ⟨z, hz, rfl⟩

/-- **Invariance**: the image of the domain under `z ↦ l z + m` has the same depth function. -/
theorem depth_convex_similarity (l m : ℂ) (hl : l ≠ 0) (z : ℂ) :
    convexDepth ((fun w => l * w + m) '' K) (l * c + m) (l * z + m) = convexDepth K c z := by
  unfold convexDepth gauge
  congr 1
  ext t
  simp only [mem_ofPred_eq, and_congr_right_iff]
  intro ht
  have e : ∀ S : Set ℂ, ∀ x : ℂ, x ∈ t • S ↔ (t : ℂ)⁻¹ * x ∈ S := by
    intro S x
    rw [mem_smul_set_iff_inv_smul_mem₀ ht.ne', Complex.real_smul]; simp
  rw [e, e]
  constructor
  · rintro ⟨_, ⟨w, hw, rfl⟩, h⟩
    refine ⟨w, hw, ?_⟩
    have : l * (w - c) = l * ((t : ℂ)⁻¹ * (z - c)) := by linear_combination h
    exact mul_left_cancel₀ hl this
  · rintro ⟨w, hw, h⟩
    refine ⟨l * w + m, ⟨w, hw, rfl⟩, ?_⟩
    simp only at h ⊢
    linear_combination l * h

end Convex

/-! ### Closed forms

A depth is characterised by its sublevel sets: `convexDepth K c z ≤ t` iff `z - c ∈ t (K - c)`
for `t > 0`. The closed forms are checked in this form. -/

theorem convexDepth_le_iff {K : Set ℂ} {c : ℂ} (hK : Convex ℝ K) (hcl : IsClosed K)
    (hc : c ∈ interior K) {t : ℝ} (ht : 0 < t) (z : ℂ) :
    convexDepth K c z ≤ t ↔ c + (t : ℂ)⁻¹ * (z - c) ∈ K := by
  have h1 : convexDepth K c (c + (t : ℂ)⁻¹ * (z - c)) = t⁻¹ * convexDepth K c z := by
    unfold convexDepth
    have : c + (t : ℂ)⁻¹ * (z - c) - c = t⁻¹ • (z - c) := by
      rw [Complex.real_smul]; push_cast; ring
    rw [this, gauge_smul_of_nonneg (inv_nonneg.2 ht.le), smul_eq_mul]
  have h2 : c + (t : ℂ)⁻¹ * (z - c) ∈ K ↔ convexDepth K c (c + (t : ℂ)⁻¹ * (z - c)) ≤ 1 := by
    rw [le_iff_lt_or_eq, depth_convex_lt_one_iff hK hc, depth_convex_eq_one_iff hK hc]
    constructor
    · intro h
      by_cases hi : c + (t : ℂ)⁻¹ * (z - c) ∈ interior K
      · exact Or.inl hi
      · exact Or.inr ⟨subset_closure h, hi⟩
    · rintro (h | h)
      · exact interior_subset h
      · exact hcl.frontier_subset h
  rw [h2, h1, inv_mul_le_iff₀ ht, mul_one]

/-- Disc: `|z - c| / R`, which is `PadeTaylor.depth`. -/
theorem gauge_closedBall_eq (c z : ℂ) {R : ℝ} (hR : 0 < R) :
    convexDepth (closedBall c R) c z = depth c R z := by
  have hc : c ∈ interior (closedBall c R) := by
    rw [interior_closedBall c hR.ne']; exact mem_ball_self hR
  have key : ∀ t : ℝ, 0 < t → (convexDepth (closedBall c R) c z ≤ t ↔ depth c R z ≤ t) := by
    intro t ht
    rw [convexDepth_le_iff (convex_closedBall c R) isClosed_closedBall hc ht, depth_eq,
      mem_closedBall, dist_eq_norm, add_sub_cancel_left, norm_mul, norm_inv, Complex.norm_real,
      Real.norm_eq_abs, abs_of_pos ht, inv_mul_le_iff₀ ht, div_le_iff₀ hR]
  have h0 : 0 ≤ convexDepth (closedBall c R) c z := gauge_nonneg _
  have h0' : 0 ≤ depth c R z := by unfold depth; positivity
  refine le_antisymm (le_of_forall_gt_imp_ge_of_dense fun t ht => ?_)
    (le_of_forall_gt_imp_ge_of_dense fun t ht => ?_)
  · exact (key t (h0'.trans_lt ht)).2 ht.le
  · exact (key t (h0.trans_lt ht)).1 ht.le

/-- Box: `max (|x - x_c| / h_x) (|y - y_c| / h_y)` with half widths `h_x`, `h_y`. -/
theorem gauge_boxSet {xc yc hx hy : ℝ} (hx0 : 0 < hx) (hy0 : 0 < hy) (z : ℂ) :
    convexDepth (boxSet (xc - hx) (xc + hx) (yc - hy) (yc + hy)) ⟨xc, yc⟩ z =
      max (|z.re - xc| / hx) (|z.im - yc| / hy) := by
  set K := boxSet (xc - hx) (xc + hx) (yc - hy) (yc + hy) with hK
  have hc : (⟨xc, yc⟩ : ℂ) ∈ interior K := by
    refine mem_interior.2 ⟨{w : ℂ | (xc - hx < w.re ∧ w.re < xc + hx) ∧
      yc - hy < w.im ∧ w.im < yc + hy}, ?_, ?_, by simp [hx0, hy0]⟩
    · rintro w ⟨⟨w1, w2⟩, w3, w4⟩; exact ⟨⟨w1.le, w2.le⟩, w3.le, w4.le⟩
    · exact ((isOpen_lt continuous_const Complex.continuous_re).inter
        (isOpen_lt Complex.continuous_re continuous_const)).inter
        ((isOpen_lt continuous_const Complex.continuous_im).inter
          (isOpen_lt Complex.continuous_im continuous_const))
  have key : ∀ t : ℝ, 0 < t → (convexDepth K ⟨xc, yc⟩ z ≤ t ↔
      max (|z.re - xc| / hx) (|z.im - yc| / hy) ≤ t) := by
    intro t ht
    rw [convexDepth_le_iff (convex_boxSet _ _ _ _) (isClosed_boxSet _ _ _ _) hc ht, max_le_iff,
      div_le_iff₀ hx0, div_le_iff₀ hy0, abs_le, abs_le]
    have e1 : ((t : ℂ)⁻¹ * (z - ⟨xc, yc⟩)).re = t⁻¹ * (z.re - xc) := by
      rw [← Complex.ofReal_inv, Complex.re_ofReal_mul]; simp
    have e2 : ((t : ℂ)⁻¹ * (z - ⟨xc, yc⟩)).im = t⁻¹ * (z.im - yc) := by
      rw [← Complex.ofReal_inv, Complex.im_ofReal_mul]; simp
    simp only [boxSet, mem_ofPred_eq, Complex.add_re, Complex.add_im, e1, e2]
    have s1 : ∀ x h : ℝ, -h ≤ t⁻¹ * x ↔ -(t * h) ≤ x := by
      intro x h
      rw [← mul_le_mul_iff_right₀ ht, ← mul_assoc, mul_inv_cancel₀ ht.ne', one_mul, mul_neg]
    have s2 : ∀ x h : ℝ, t⁻¹ * x ≤ h ↔ x ≤ t * h := fun x h => inv_mul_le_iff₀ ht
    constructor
    · rintro ⟨⟨a1, a2⟩, a3, a4⟩
      exact ⟨⟨(s1 _ _).1 (by linarith), (s2 _ _).1 (by linarith)⟩,
        (s1 _ _).1 (by linarith), (s2 _ _).1 (by linarith)⟩
    · rintro ⟨⟨a1, a2⟩, a3, a4⟩
      have b1 := (s1 _ _).2 a1; have b2 := (s2 _ _).2 a2
      have b3 := (s1 _ _).2 a3; have b4 := (s2 _ _).2 a4
      exact ⟨⟨by linarith, by linarith⟩, by linarith, by linarith⟩
  have h0 : 0 ≤ convexDepth K ⟨xc, yc⟩ z := gauge_nonneg _
  have h0' : 0 ≤ max (|z.re - xc| / hx) (|z.im - yc| / hy) := le_max_of_le_left (by positivity)
  refine le_antisymm (le_of_forall_gt_imp_ge_of_dense fun t ht => ?_)
    (le_of_forall_gt_imp_ge_of_dense fun t ht => ?_)
  · exact (key t (h0'.trans_lt ht)).2 ht.le
  · exact (key t (h0.trans_lt ht)).1 ht.le

/-- Ellipse: the square root of the quadratic form of the membership test, normalised to one
on the boundary. -/
theorem gauge_ellipse_le_iff {a b : ℂ} {ρ : ℝ} (hρ : 1 < ρ) (hab : a ≠ b)
    {t : ℝ} (ht : 0 < t) (z : ℂ) :
    convexDepth (ellipseSet a b ρ) ((a + b) / 2) z ≤ t ↔
      16 * ρ ^ 2 * (idot (b - a) (z - (a + b) / 2) ^ 2 * (ρ ^ 2 - 1) ^ 2 +
        cross (b - a) (z - (a + b) / 2) ^ 2 * (ρ ^ 2 + 1) ^ 2) ≤
      t ^ 2 * (Complex.normSq (b - a) ^ 2 * (ρ ^ 2 + 1) ^ 2 * (ρ ^ 2 - 1) ^ 2) := by
  have hc : (a + b) / 2 ∈ interior (ellipseSet a b ρ) := by
    refine mem_interior.2 ⟨{w | dist w a + dist w b < dist b a * (ρ + ρ⁻¹) / 2},
      fun w hw => le_of_lt (mem_ofPred_eq ▸ hw),
      isOpen_lt ((continuous_id.dist continuous_const).add (continuous_id.dist continuous_const))
        continuous_const, ?_⟩
    have h0 : 0 < ρ := by linarith
    have e1 : dist ((a + b) / 2) a = dist b a / 2 := by
      rw [dist_eq_norm, dist_eq_norm, show (a + b) / 2 - a = (b - a) / 2 by ring, norm_div]; simp
    have e2 : dist ((a + b) / 2) b = dist b a / 2 := by
      rw [dist_eq_norm, dist_eq_norm, show (a + b) / 2 - b = -((b - a) / 2) by ring, norm_neg,
        norm_div]; simp
    have hd : 0 < dist b a := dist_pos.2 hab.symm
    have h2 : 2 < ρ + ρ⁻¹ := by
      have : 0 < (ρ - 1) ^ 2 / ρ := div_pos (pow_pos (by linarith) 2) h0
      have e : (ρ - 1) ^ 2 / ρ = ρ + ρ⁻¹ - 2 := by field_simp; ring
      linarith
    rw [mem_ofPred_eq, e1, e2]
    have := mul_lt_mul_of_pos_left h2 hd
    linarith
  rw [convexDepth_le_iff (convex_ellipseSet a b ρ) (isClosed_ellipseSet a b ρ) hc ht,
    mem_ellipseSet_iff hρ hab, add_sub_cancel_left]
  set p := z - (a + b) / 2
  have e1 : idot (b - a) ((t : ℂ)⁻¹ * p) = t⁻¹ * idot (b - a) p := by
    rw [← Complex.ofReal_inv]
    simp only [idot, Complex.re_ofReal_mul, Complex.im_ofReal_mul]; ring
  have e2 : cross (b - a) ((t : ℂ)⁻¹ * p) = t⁻¹ * cross (b - a) p := by
    rw [← Complex.ofReal_inv]
    simp only [cross, Complex.re_ofReal_mul, Complex.im_ofReal_mul]; ring
  rw [e1, e2, ← inv_mul_le_iff₀ (pow_pos ht 2)]
  have e3 : ∀ X Y P Q : ℝ, 16 * ρ ^ 2 * ((t⁻¹ * X) ^ 2 * P + (t⁻¹ * Y) ^ 2 * Q)
      = (t ^ 2)⁻¹ * (16 * ρ ^ 2 * (X ^ 2 * P + Y ^ 2 * Q)) := by
    intro X Y P Q; rw [mul_pow, mul_pow, inv_pow]; ring
  rw [e3]

/-! ### The distance gauge -/

/-- The gauge used for sectors and annuli, about an interior point `p` of the domain `T`:
inside, `|z - p| / (|z - p| + dist z ∂T)`; outside, `1 + dist z T / dist p ∂T`. -/
def distGauge (T : Set ℂ) (p z : ℂ) : ℝ :=
  open Classical in
  if z ∈ T then dist z p / (dist z p + infDist z (frontier T))
  else 1 + infDist z T / infDist p (frontier T)

section Dist

variable {T : Set ℂ} {p : ℂ}

theorem infDist_frontier_pos (hfr : (frontier T).Nonempty) (hp : p ∈ interior T) :
    0 < infDist p (frontier T) :=
  (isClosed_frontier.notMem_iff_infDist_pos hfr).1 fun h => h.2 hp

theorem distGauge_center (hp : p ∈ interior T) : distGauge T p p = 0 := by
  simp [distGauge, interior_subset hp]

theorem distGauge_lt_one_iff (hfr : (frontier T).Nonempty) (hp : p ∈ interior T) (z : ℂ) :
    distGauge T p z < 1 ↔ z ∈ interior T := by
  unfold distGauge
  split_ifs with h
  · constructor
    · intro hlt
      by_contra hi
      have hz : z ∈ frontier T := ⟨subset_closure h, hi⟩
      have hzp : z ≠ p := fun e => hi (e ▸ hp)
      rw [infDist_zero_of_mem hz, add_zero, div_self (dist_pos.2 hzp).ne'] at hlt
      exact lt_irrefl _ hlt
    · intro hi
      have := infDist_frontier_pos hfr hi
      rw [div_lt_one (by positivity)]; linarith
  · constructor
    · intro hlt
      have : 0 ≤ infDist z T / infDist p (frontier T) := div_nonneg infDist_nonneg infDist_nonneg
      linarith
    · intro hi; exact absurd (interior_subset hi) h

theorem distGauge_eq_one_iff (hT : IsClosed T) (hfr : (frontier T).Nonempty)
    (hp : p ∈ interior T) (z : ℂ) : distGauge T p z = 1 ↔ z ∈ frontier T := by
  constructor
  · intro h
    have hni : z ∉ interior T := fun hi => by
      have := (distGauge_lt_one_iff hfr hp z).2 hi; linarith
    refine ⟨?_, hni⟩
    by_contra hz
    have hzT : z ∉ T := fun h' => hz (subset_closure h')
    have h1 : 0 < infDist z T := (hT.notMem_iff_infDist_pos ⟨p, interior_subset hp⟩).1 hzT
    have h2 := infDist_frontier_pos hfr hp
    simp only [distGauge, hzT, ite_false] at h
    have := div_pos h1 h2
    linarith
  · intro hz
    have hzT := hT.frontier_subset hz
    have hzp : z ≠ p := fun e => hz.2 (e ▸ hp)
    simp [distGauge, hzT, infDist_zero_of_mem hz, div_self (dist_pos.2 hzp).ne']

theorem distGauge_continuous (hT : IsClosed T) (hfr : (frontier T).Nonempty)
    (hp : p ∈ interior T) : Continuous (distGauge T p) := by
  classical
  unfold distGauge
  refine Continuous.if ?_ ?_ ?_
  · intro z hz
    have hz' : z ∈ frontier T := hz
    have hzT := hT.frontier_subset hz'
    have hzp : z ≠ p := fun e => hz'.2 (e ▸ hp)
    simp [infDist_zero_of_mem hz', infDist_zero_of_mem hzT, div_self (dist_pos.2 hzp).ne']
  · refine Continuous.div (by fun_prop) ((by fun_prop : Continuous fun z => dist z p).add
      (continuous_infDist_pt _)) fun z => ?_
    by_cases hzp : z = p
    · subst hzp
      show dist z z + infDist z (frontier T) ≠ 0
      rw [dist_self, zero_add]; exact (infDist_frontier_pos hfr hp).ne'
    · exact (add_pos_of_pos_of_nonneg (dist_pos.2 hzp) infDist_nonneg).ne'
  · exact continuous_const.add ((continuous_infDist_pt _).div_const _)

end Dist

/-! ### Annuli -/

/-- The depth in the annulus `r₀ ≤ |z - c| ≤ r₁`: the distance from the middle circle over
half the width. -/
def annulusDepth (c : ℂ) (r₀ r₁ : ℝ) (z : ℂ) : ℝ :=
  |2 * dist z c - (r₀ + r₁)| / (r₁ - r₀)

theorem annulusDepth_eq_one_iff {c z : ℂ} {r₀ r₁ : ℝ} (h : r₀ < r₁) :
    annulusDepth c r₀ r₁ z = 1 ↔ dist z c = r₀ ∨ dist z c = r₁ := by
  have hw : 0 < r₁ - r₀ := sub_pos.2 h
  rw [annulusDepth, div_eq_one_iff_eq hw.ne', abs_eq hw.le]
  constructor
  · rintro (h | h)
    · right; linarith
    · left; linarith
  · rintro (h | h)
    · right; linarith
    · left; linarith

theorem annulusDepth_lt_one_iff {c z : ℂ} {r₀ r₁ : ℝ} (h : r₀ < r₁) :
    annulusDepth c r₀ r₁ z < 1 ↔ r₀ < dist z c ∧ dist z c < r₁ := by
  have hw : 0 < r₁ - r₀ := sub_pos.2 h
  rw [annulusDepth, div_lt_one hw, abs_lt]
  constructor <;> rintro ⟨h1, h2⟩ <;> constructor <;> linarith

theorem annulusDepth_continuous (c : ℂ) (r₀ r₁ : ℝ) : Continuous (annulusDepth c r₀ r₁) := by
  unfold annulusDepth; fun_prop

/-- The depth in an annulus moves with the annulus, also when it is turned. -/
theorem annulusDepth_similarity {l : ℂ} (hl : l ≠ 0) (m c z : ℂ) (r₀ r₁ : ℝ) :
    annulusDepth (l * c + m) (‖l‖ * r₀) (‖l‖ * r₁) (l * z + m) = annulusDepth c r₀ r₁ z := by
  have hn : 0 < ‖l‖ := norm_pos_iff.2 hl
  have hd : dist (l * z + m) (l * c + m) = ‖l‖ * dist z c := by
    rw [dist_eq_norm, dist_eq_norm, ← norm_mul]; congr 1; ring
  rw [annulusDepth, annulusDepth, hd, ← mul_sub,
    show 2 * (‖l‖ * dist z c) - (‖l‖ * r₀ + ‖l‖ * r₁) = ‖l‖ * (2 * dist z c - (r₀ + r₁)) by ring,
    abs_mul, abs_of_pos hn, mul_div_mul_left _ _ hn.ne']

end PadeTaylor.Geometry

end
