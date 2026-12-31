module

public import Mathlib
public import PadeTaylor.Geometry.Cover

/-!
# Circles: arcs, crossings and the exact predicates

The lemmas here justify the algebra of `src/geometry/predicates.jl`.

* `reaches_sphere_inter_ball` : the part of a circle inside a disc is an arc that contains
  the point of the circle nearest to the centre of the disc (`near`).
* `reaches_segment_inter_ball` : likewise for segments (`nearSeg`).
* `mem_sphere_inter_sphere_iff` : the two crossings of two circles, with coordinates in a
  quadratic extension.
* `mem_sphere_inter_line_iff` : the crossings of a circle and a line.
* `side_eq`, `mem_ball_iff_side` : "inside the disc" is the sign of a form that is linear in
  the lifted point `(x, y, w, q)`.
* `surd_neg_iff`, `surd_pos_iff` : the sign of `A + B √Δ` from signs of ring expressions.
-/

open Set Metric Topology
open scoped ComplexConjugate

@[expose] public noncomputable section

namespace PadeTaylor.Geometry

/-- Direction of `z`, with the convention `dir 0 = 1`. -/
def dir (z : ℂ) : ℂ := if z = 0 then 1 else z / ‖z‖

theorem norm_dir (z : ℂ) : ‖dir z‖ = 1 := by
  unfold dir
  split_ifs with h
  · simp
  · have : ‖z‖ ≠ 0 := norm_ne_zero_iff.2 h
    simp [this]

theorem norm_mul_dir (z : ℂ) : (‖z‖ : ℂ) * dir z = z := by
  unfold dir
  split_ifs with h
  · simp [h]
  · have : (‖z‖ : ℂ) ≠ 0 := by exact_mod_cast norm_ne_zero_iff.2 h
    field_simp

/-- The point of the circle `sphere a ρ` nearest to `b` (the point at angle zero if `b` is the
centre). -/
def near (a : ℂ) (ρ : ℝ) (b : ℂ) : ℂ := a + ρ * dir (b - a)

theorem near_mem_sphere {a b : ℂ} {ρ : ℝ} (hρ : 0 ≤ ρ) : near a ρ b ∈ sphere a ρ := by
  simp [near, norm_dir, abs_of_nonneg hρ]

theorem dist_sq_circle (a b : ℂ) (ρ t : ℝ) :
    ‖a + ρ * dir (b - a) * Complex.exp (t * Complex.I) - b‖ ^ 2
      = ρ ^ 2 + ‖b - a‖ ^ 2 - 2 * ρ * ‖b - a‖ * Real.cos t := by
  have h1 : a + ρ * dir (b - a) * Complex.exp (t * Complex.I) - b
      = dir (b - a) * (ρ * Complex.exp (t * Complex.I) - ‖b - a‖) := by
    linear_combination (norm_mul_dir (b - a))
  rw [h1, norm_mul, norm_dir, one_mul, ← Complex.normSq_eq_norm_sq, Complex.normSq_apply,
    Complex.exp_mul_I]
  simp only [Complex.sub_re, Complex.mul_re, Complex.ofReal_re, Complex.add_re, Complex.cos_ofReal_re,
    Complex.sin_ofReal_re, Complex.I_re, Complex.sin_ofReal_im, Complex.I_im, Complex.ofReal_im,
    Complex.sub_im, Complex.mul_im, Complex.add_im, Complex.cos_ofReal_im]
  nlinarith [Real.sin_sq_add_cos_sq t]

/-- Walk along `f` from a point of the closed set `T` while staying in `P`: either the whole
walk is in `T`, or it reaches a point of `T` that is a limit of points of `P` outside `T`. -/
theorem exists_walk {P T : Set ℂ} (hT : IsClosed T) {f : ℝ → ℂ} (hf : Continuous f)
    (hP : ∀ t ∈ Icc (0 : ℝ) 1, f t ∈ P) (h0 : f 0 ∈ T) :
    ∃ K ⊆ P ∩ T, IsPreconnected K ∧ f 0 ∈ K ∧ (f 1 ∈ K ∨ ∃ y ∈ K, y ∈ closure (P \ T)) := by
  by_cases hall : ∀ t ∈ Icc (0 : ℝ) 1, f t ∈ T
  · refine ⟨f '' Icc 0 1, ?_, isPreconnected_Icc.image f hf.continuousOn,
      ⟨0, by simp, rfl⟩, Or.inl ⟨1, by simp, rfl⟩⟩
    rintro _ ⟨t, ht, rfl⟩
    exact ⟨hP t ht, hall t ht⟩
  · push Not at hall
    obtain ⟨t₁, ht₁, hbad⟩ := hall
    set B := {t | t ∈ Icc (0 : ℝ) 1 ∧ f t ∉ T} with hB
    have hBne : B.Nonempty := ⟨t₁, ht₁, hbad⟩
    have hBb : BddBelow B := ⟨0, fun t ht => ht.1.1⟩
    set s := sInf B with hs
    have hs0 : 0 ≤ s := le_csInf hBne fun t ht => ht.1.1
    have hs1 : s ≤ 1 := (csInf_le hBb ⟨ht₁, hbad⟩).trans ht₁.2
    have hlt : ∀ t, 0 ≤ t → t < s → f t ∈ T := by
      intro t ht0 hts
      by_contra h
      exact absurd (csInf_le hBb ⟨⟨ht0, hts.le.trans hs1⟩, h⟩) (not_le.2 hts)
    have hsT : f s ∈ T := by
      rcases hs0.eq_or_lt with h | h
      · rw [← h]; exact h0
      · have hcl : s ∈ closure (Ico 0 s) := by
          rw [closure_Ico h.ne]; exact ⟨h.le, le_rfl⟩
        have := map_mem_closure hf hcl (t := T) fun t ht => hlt t ht.1 ht.2
        rwa [hT.closure_eq] at this
    refine ⟨f '' Icc 0 s, ?_, isPreconnected_Icc.image f hf.continuousOn,
      ⟨0, by simp [hs0], rfl⟩, Or.inr ⟨f s, ⟨s, by simp [hs0], rfl⟩, ?_⟩⟩
    · rintro _ ⟨t, ht, rfl⟩
      refine ⟨hP t ⟨ht.1, ht.2.trans hs1⟩, ?_⟩
      rcases ht.2.eq_or_lt with h | h
      · rw [h]; exact hsT
      · exact hlt t ht.1 h
    · exact map_mem_closure hf (csInf_mem_closure hBne hBb) fun t ht => ⟨hP t ht.1, ht.2⟩

/-- Along a circle one can walk to the point nearest to `b` without leaving a disc about `b`. -/
theorem exists_circle_walk {a b x : ℂ} {ρ R : ℝ} (hρ : 0 ≤ ρ)
    (hx : x ∈ sphere a ρ ∩ ball b R) :
    ∃ f : ℝ → ℂ, Continuous f ∧ (∀ t ∈ Icc (0 : ℝ) 1, f t ∈ sphere a ρ ∩ ball b R) ∧
      f 0 = x ∧ f 1 = near a ρ b := by
  obtain ⟨hxs, hxb⟩ := hx
  set u := dir (b - a) with hu
  have hu1 : ‖u‖ = 1 := norm_dir _
  have hu0 : u ≠ 0 := by intro h; simp [h] at hu1
  set θ := Complex.arg ((x - a) / u) with hθ
  have hxa : ‖x - a‖ = ρ := by simpa [dist_eq_norm] using hxs
  have hxe : x = a + ρ * u * Complex.exp (θ * Complex.I) := by
    have h1 := Complex.norm_mul_exp_arg_mul_I ((x - a) / u)
    rw [norm_div, hu1, div_one, hxa, ← hθ] at h1
    have h2 : x - a = u * (ρ * Complex.exp (θ * Complex.I)) := by
      rw [h1]; field_simp
    linear_combination h2
  refine ⟨fun t => a + ρ * u * Complex.exp (((1 - t) * θ : ℝ) * Complex.I), by fun_prop, ?_,
    by simp [← hxe], by simp [near, hu]⟩
  rintro t ⟨ht0, ht1⟩
  constructor
  · simp only [mem_sphere, dist_eq_norm, add_sub_cancel_left, norm_mul, hu1,
      Complex.norm_exp_ofReal_mul_I, mul_one, Complex.norm_real, Real.norm_eq_abs, abs_of_nonneg hρ]
  · have h1 := dist_sq_circle a b ρ ((1 - t) * θ)
    have h2 := dist_sq_circle a b ρ θ
    have hcos : Real.cos θ ≤ Real.cos ((1 - t) * θ) := by
      rw [← Real.cos_abs θ, ← Real.cos_abs ((1 - t) * θ)]
      refine Real.cos_le_cos_of_nonneg_of_le_pi (abs_nonneg _) (Complex.abs_arg_le_pi _) ?_
      rw [abs_mul, abs_of_nonneg (by linarith : (0 : ℝ) ≤ 1 - t)]
      nlinarith [abs_nonneg θ]
    have hle : ‖a + ρ * u * Complex.exp (((1 - t) * θ : ℝ) * Complex.I) - b‖ ^ 2 ≤ ‖x - b‖ ^ 2 := by
      rw [h1]
      conv_rhs => rw [hxe]
      rw [h2]
      have := mul_nonneg (mul_nonneg hρ (norm_nonneg (b - a))) (sub_nonneg.2 hcos)
      nlinarith
    have hxb' : ‖x - b‖ < R := by simpa [dist_eq_norm] using hxb
    rw [mem_ball, dist_eq_norm]
    exact (pow_le_pow_iff_left₀ (norm_nonneg _) (norm_nonneg _) two_ne_zero).1 hle |>.trans_lt hxb'

/-- The part of a circle inside a disc is connected and contains `near`. -/
theorem reaches_sphere_inter_ball {a b : ℂ} {ρ R : ℝ} (hρ : 0 ≤ ρ) :
    Reaches (sphere a ρ ∩ ball b R) {near a ρ b} := by
  intro x hx
  obtain ⟨f, hf, hfP, h0, h1⟩ := exists_circle_walk hρ hx
  refine ⟨f '' Icc 0 1, ?_, isPreconnected_Icc.image f hf.continuousOn, ⟨0, by simp, h0⟩,
    near a ρ b, ⟨1, by simp, h1⟩, rfl⟩
  rintro _ ⟨t, ht, rfl⟩
  exact hfP t ht

/-- A whole circle is connected and contains its point at angle zero. -/
theorem reaches_sphere {a : ℂ} {ρ : ℝ} (hρ : 0 ≤ ρ) : Reaches (sphere a ρ) {a + ρ} := by
  intro x hx
  have h := reaches_sphere_inter_ball (a := a) (b := a) (R := ρ + 1) hρ x
    ⟨hx, by rw [mem_ball, mem_sphere.1 hx]; linarith⟩
  obtain ⟨K, hK, hKc, hxK, s, hs, hs'⟩ := h
  refine ⟨K, fun y hy => (hK hy).1, hKc, hxK, s, hs, ?_⟩
  simpa [near, dir] using hs'

/-- A closed part `γ` of a circle, seen through a disc: every component contains an end of `γ`
or the nearest point of the circle. -/
theorem reaches_arc_inter_ball {a b : ℂ} {ρ R : ℝ} (hρ : 0 ≤ ρ) {γ : Set ℂ} (hγ : IsClosed γ)
    (hsub : γ ⊆ sphere a ρ) : Reaches (ball b R ∩ γ) (arcEnds γ a ρ ∪ {near a ρ b}) := by
  rintro x ⟨hxb, hxγ⟩
  obtain ⟨f, hf, hfP, h0, h1⟩ := exists_circle_walk hρ ⟨hsub hxγ, hxb⟩
  obtain ⟨K, hK, hKc, hxK, hend⟩ := exists_walk hγ hf hfP (h0 ▸ hxγ)
  rw [h0] at hxK
  refine ⟨K, fun y hy => ⟨(hK hy).1.2, (hK hy).2⟩, hKc, hxK, ?_⟩
  rcases hend with h | ⟨y, hy, hyc⟩
  · exact ⟨_, h, Or.inr h1⟩
  · exact ⟨y, hy, Or.inl ⟨⟨(hK hy).1.1, (hK hy).2⟩,
      closure_mono (sdiff_subset_sdiff_left inter_subset_left) hyc⟩⟩

/-- Parameter on `[0, 1]` of the point of the segment from `a` to `b` nearest to `p`. -/
def segParam (a b p : ℂ) : ℝ :=
  max 0 (min 1 (((p - a) * conj (b - a)).re / Complex.normSq (b - a)))

/-- The point of the segment from `a` to `b` nearest to `p`: an end or the foot of the
perpendicular. -/
def nearSeg (a b p : ℂ) : ℂ := a + segParam a b p * (b - a)

theorem segParam_mem (a b p : ℂ) : segParam a b p ∈ Icc (0 : ℝ) 1 :=
  ⟨le_max_left _ _, max_le zero_le_one (min_le_left _ _)⟩

theorem mem_segment_iff {a b x : ℂ} : x ∈ segment ℝ a b ↔ ∃ t ∈ Icc (0 : ℝ) 1, x = a + t * (b - a) := by
  rw [segment_eq_image']
  constructor
  · rintro ⟨t, ht, rfl⟩; exact ⟨t, ht, by simp⟩
  · rintro ⟨t, ht, rfl⟩; exact ⟨t, ht, by simp⟩

theorem nearSeg_mem (a b p : ℂ) : nearSeg a b p ∈ segment ℝ a b :=
  mem_segment_iff.2 ⟨_, segParam_mem a b p, rfl⟩

theorem dist_nearSeg_le {a b p x : ℂ} (hx : x ∈ segment ℝ a b) :
    dist (nearSeg a b p) p ≤ dist x p := by
  obtain ⟨t, ⟨ht0, ht1⟩, rfl⟩ := mem_segment_iff.1 hx
  by_cases hab : b - a = 0
  · simp [nearSeg, hab]
  have hN : 0 < Complex.normSq (b - a) := Complex.normSq_pos.2 hab
  set τ := ((p - a) * conj (b - a)).re / Complex.normSq (b - a) with hτ
  have key : ∀ s : ℝ, ‖a + s * (b - a) - p‖ ^ 2
      = Complex.normSq (b - a) * (s - τ) ^ 2 + (‖p - a‖ ^ 2 - Complex.normSq (b - a) * τ ^ 2) := by
    intro s
    have h1 : Complex.normSq (b - a) * τ = ((p - a) * conj (b - a)).re := by
      rw [hτ]; field_simp
    have h2 : ‖a + s * (b - a) - p‖ ^ 2 = Complex.normSq (b - a) * s ^ 2
        - 2 * s * ((p - a) * conj (b - a)).re + ‖p - a‖ ^ 2 := by
      rw [← Complex.normSq_eq_norm_sq, ← Complex.normSq_eq_norm_sq]
      simp only [Complex.normSq_apply, Complex.sub_re, Complex.sub_im, Complex.add_re,
        Complex.add_im, Complex.mul_re, Complex.mul_im, Complex.ofReal_re, Complex.ofReal_im,
        Complex.conj_re, Complex.conj_im]
      ring
    rw [h2, ← h1]; ring
  have hcl : (segParam a b p - τ) ^ 2 ≤ (t - τ) ^ 2 := by
    rw [sq_le_sq]
    have : segParam a b p = max 0 (min 1 τ) := rfl
    rw [this]
    rcases le_total τ 0 with h | h
    · rw [min_eq_right (h.trans zero_le_one), max_eq_left h]
      rw [abs_of_nonneg (by linarith), abs_of_nonneg (by linarith)]; linarith
    · rcases le_total τ 1 with h' | h'
      · rw [min_eq_right h', max_eq_right h]; simp
      · rw [min_eq_left h', max_eq_right zero_le_one, abs_of_nonpos (by linarith),
          abs_of_nonpos (by linarith)]; linarith
  rw [dist_eq_norm, dist_eq_norm]
  refine (pow_le_pow_iff_left₀ (norm_nonneg _) (norm_nonneg _) two_ne_zero).1 ?_
  rw [nearSeg, key, key]
  have := mul_le_mul_of_nonneg_left hcl hN.le
  linarith

/-- The part of a segment inside a disc is connected and contains `nearSeg`. -/
theorem reaches_segment_inter_ball {a b p : ℂ} {R : ℝ} :
    Reaches (ball p R ∩ segment ℝ a b) {nearSeg a b p} := by
  rintro x ⟨hxb, hxs⟩
  have hn : nearSeg a b p ∈ ball p R := (dist_nearSeg_le hxs).trans_lt hxb
  exact ⟨segment ℝ x (nearSeg a b p),
    subset_inter ((convex_ball p R).segment_subset hxb hn)
      ((convex_segment a b).segment_subset hxs (nearSeg_mem a b p)),
    (convex_segment _ _).isPreconnected, left_mem_segment ℝ _ _,
    _, right_mem_segment ℝ _ _, rfl⟩

/-! ### Exact predicates -/

/-- **Crossings of two circles.** In coordinates centred on the first circle, with
`d` the other centre, `D = |d|²`, `N = D + ρ₁² - ρ₂²` and `Δ = 4 D ρ₁² - N²`, the common points
are `(N ± i √Δ) d / (2 D)`, and there are none when `Δ < 0`. Squared radii enter only. -/
theorem mem_sphere_inter_sphere_iff {a b z : ℂ} {r₁ r₂ : ℝ} (h₁ : 0 ≤ r₁) (h₂ : 0 ≤ r₂)
    (hab : a ≠ b) :
    let D := Complex.normSq (b - a)
    let N := D + r₁ ^ 2 - r₂ ^ 2
    let Δ := 4 * D * r₁ ^ 2 - N ^ 2
    z ∈ sphere a r₁ ∩ sphere b r₂ ↔
      0 ≤ Δ ∧ (z = a + (N + √Δ * Complex.I) * (b - a) / (2 * D) ∨
        z = a + (N - √Δ * Complex.I) * (b - a) / (2 * D)) := by
  intro D N Δ
  have hD : 0 < D := Complex.normSq_pos.2 (sub_ne_zero.2 hab.symm)
  have hd0 : b - a ≠ 0 := sub_ne_zero.2 hab.symm
  have hDc : (D : ℂ) ≠ 0 := by exact_mod_cast hD.ne'
  -- coordinates of `z - a` along `b - a`
  set ζ := (z - a) * conj (b - a) with hζ
  have hzζ : z = a + 2 * ζ * (b - a) / (2 * D) := by
    have : (D : ℂ) = conj (b - a) * (b - a) := by
      rw [← Complex.normSq_eq_conj_mul_self]
    rw [hζ, this]
    have h1 : conj (b - a) ≠ 0 := (map_ne_zero _).2 hd0
    field_simp
    ring
  have hζn : Complex.normSq ζ = Complex.normSq (z - a) * D := by
    rw [hζ, Complex.normSq_mul, Complex.normSq_conj]
  have hzb : Complex.normSq (z - b) = Complex.normSq (z - a) - 2 * ζ.re + D := by
    simp only [hζ, D, Complex.normSq_apply, Complex.sub_re, Complex.sub_im, Complex.mul_re,
      Complex.conj_re, Complex.conj_im]
    ring
  have hs₁ : z ∈ sphere a r₁ ↔ Complex.normSq (z - a) = r₁ ^ 2 := by
    rw [mem_sphere, dist_eq_norm, Complex.normSq_eq_norm_sq,
      pow_left_inj₀ (norm_nonneg _) h₁ two_ne_zero]
  have hs₂ : z ∈ sphere b r₂ ↔ Complex.normSq (z - b) = r₂ ^ 2 := by
    rw [mem_sphere, dist_eq_norm, Complex.normSq_eq_norm_sq,
      pow_left_inj₀ (norm_nonneg _) h₂ two_ne_zero]
  have hinj : ∀ w : ℂ, z = a + w * (b - a) / (2 * D) ↔ 2 * ζ = w := by
    intro w
    constructor
    · intro h
      have h3 : 2 * ζ * (b - a) / (2 * D) = w * (b - a) / (2 * D) := by
        have := hzζ.symm.trans h
        linear_combination this
      field_simp at h3
      exact h3
    · rintro rfl; exact hzζ
  rw [mem_inter_iff, hs₁, hs₂, hinj, hinj, hzb]
  have hre : (2 * ζ).re = 2 * ζ.re := by simp
  have him : (2 * ζ).im = 2 * ζ.im := by simp
  have hnn : Complex.normSq ζ = ζ.re ^ 2 + ζ.im ^ 2 := by rw [Complex.normSq_apply]; ring
  constructor
  · rintro ⟨e1, e2⟩
    have hN : 2 * ζ.re = N := by simp only [N]; linarith
    have hΔ : (2 * ζ.im) ^ 2 = Δ := by
      have := hζn
      rw [e1, hnn] at this
      simp only [Δ]; rw [← hN]; nlinarith
    refine ⟨hΔ ▸ sq_nonneg _, ?_⟩
    rcases le_total 0 (2 * ζ.im) with h | h
    · left
      apply Complex.ext
      · rw [hre, hN]; simp
      · rw [him, ← hΔ, Real.sqrt_sq h]; simp
    · right
      apply Complex.ext
      · rw [hre, hN]; simp
      · rw [him, ← hΔ, Real.sqrt_sq_eq_abs, abs_of_nonpos h]; simp
  · rintro ⟨hΔ, h⟩
    have hN : 2 * ζ.re = N := by
      rcases h with h | h <;> · rw [← hre, h]; simp
    have hI : (2 * ζ.im) ^ 2 = Δ := by
      rcases h with h | h <;> · rw [← him, h]; simp [Real.sq_sqrt hΔ]
    have e1 : Complex.normSq (z - a) = r₁ ^ 2 := by
      have h4 : 4 * (Complex.normSq (z - a) * D) = 4 * (r₁ ^ 2 * D) := by
        rw [← hζn, hnn]
        have : 4 * (ζ.re ^ 2 + ζ.im ^ 2) = N ^ 2 + Δ := by rw [← hN, ← hI]; ring
        rw [this]; simp only [Δ]; ring
      exact mul_right_cancel₀ hD.ne' (by linarith)
    refine ⟨e1, ?_⟩
    rw [e1, hN]; simp only [N]; ring

/-- **Crossings of a circle and a line.** The line `{z | cross z u = k}` (`cross z u = Im (z̄ u)`)
meets the circle of radius `ρ` about the origin in `(±√Δ - i k) u / |u|²` with
`Δ = |u|² ρ² - k²`. -/
theorem mem_sphere_inter_line_iff {u z : ℂ} {k ρ : ℝ} (hρ : 0 ≤ ρ) (hu : u ≠ 0) :
    let U := Complex.normSq u
    let Δ := U * ρ ^ 2 - k ^ 2
    (z ∈ sphere (0 : ℂ) ρ ∧ (conj z * u).im = k) ↔
      0 ≤ Δ ∧ (z = (√Δ - k * Complex.I) * u / U ∨ z = (-√Δ - k * Complex.I) * u / U) := by
  intro U Δ
  have hU : 0 < U := Complex.normSq_pos.2 hu
  have hUc : (U : ℂ) ≠ 0 := by exact_mod_cast hU.ne'
  set ζ := z * conj u with hζ
  have hzζ : z = ζ * u / U := by
    have : (U : ℂ) = conj u * u := by rw [← Complex.normSq_eq_conj_mul_self]
    have h1 : conj u ≠ 0 := by simpa using hu
    rw [hζ, this]; field_simp
  have hinj : ∀ w : ℂ, z = w * u / U ↔ ζ = w := by
    intro w
    constructor
    · intro h
      have h3 : ζ * u / U = w * u / U := hzζ.symm.trans h
      field_simp at h3
      exact h3
    · rintro rfl; exact hzζ
  have him : (conj z * u).im = -ζ.im := by
    simp only [hζ, Complex.mul_im, Complex.conj_re, Complex.conj_im]; ring
  have hn : Complex.normSq ζ = Complex.normSq z * U := by
    rw [hζ, Complex.normSq_mul, Complex.normSq_conj]
  have hnn : Complex.normSq ζ = ζ.re ^ 2 + ζ.im ^ 2 := by rw [Complex.normSq_apply]; ring
  have hs : z ∈ sphere (0 : ℂ) ρ ↔ Complex.normSq z = ρ ^ 2 := by
    rw [mem_sphere, dist_zero_right, Complex.normSq_eq_norm_sq,
      pow_left_inj₀ (norm_nonneg _) hρ two_ne_zero]
  rw [hs, him, hinj, hinj]
  constructor
  · rintro ⟨e1, e2⟩
    have hΔ : ζ.re ^ 2 = Δ := by
      rw [e1, hnn] at hn; simp only [Δ]; rw [← e2]; nlinarith
    refine ⟨hΔ ▸ sq_nonneg _, ?_⟩
    rcases le_total 0 ζ.re with h | h
    · left
      apply Complex.ext
      · rw [← hΔ, Real.sqrt_sq h]; simp
      · simp [← e2]
    · right
      apply Complex.ext
      · rw [← hΔ, Real.sqrt_sq_eq_abs, abs_of_nonpos h]; simp
      · simp [← e2]
  · rintro ⟨hΔ, h⟩
    have h1 : -ζ.im = k := by rcases h with h | h <;> · rw [h]; simp
    have h2 : ζ.re ^ 2 = Δ := by rcases h with h | h <;> · rw [h]; simp [Real.sq_sqrt hΔ]
    refine ⟨?_, h1⟩
    have : Complex.normSq z * U = ρ ^ 2 * U := by
      rw [← hn, hnn, h2]; simp only [Δ]; rw [← h1]; ring
    exact mul_right_cancel₀ hU.ne' this

/-- The lifted form of a disc with centre `b` and radius `r` at the lifted point
`(x, y, w, q)`. It is linear in the point. -/
def side (b : ℂ) (r x y w q : ℝ) : ℝ :=
  q - 2 * (x * b.re + y * b.im) + w * (b.re ^ 2 + b.im ^ 2 - r ^ 2)

/-- For the homogeneous point `p = (x + i y) / w` with `q = |p|² w` the form is
`w (|p - b|² - r²)`. -/
theorem side_eq {b p : ℂ} {r w : ℝ} :
    side b r (w * p.re) (w * p.im) w (w * Complex.normSq p)
      = w * (Complex.normSq (p - b) - r ^ 2) := by
  simp only [side, Complex.normSq_apply, Complex.sub_re, Complex.sub_im]; ring

/-- **Point in open disc** is the sign of `side`. -/
theorem mem_ball_iff_side {b p : ℂ} {r w : ℝ} (hr : 0 ≤ r) (hw : 0 < w) :
    p ∈ ball b r ↔ side b r (w * p.re) (w * p.im) w (w * Complex.normSq p) < 0 := by
  rw [side_eq, mem_ball, dist_eq_norm, Complex.normSq_eq_norm_sq]
  rw [← pow_lt_pow_iff_left₀ (norm_nonneg _) hr two_ne_zero]
  constructor
  · intro h; exact mul_neg_of_pos_of_neg hw (by linarith)
  · intro h; by_contra hc; have := mul_nonneg hw.le (sub_nonneg.2 (not_lt.1 hc)); linarith

/-- **Sign of a surd.** `A + B √Δ < 0`, decided without a root. -/
theorem surd_neg_iff {A B Δ : ℝ} (hΔ : 0 ≤ Δ) :
    A + B * √Δ < 0 ↔ (A < 0 ∧ (B ≤ 0 ∨ B ^ 2 * Δ < A ^ 2)) ∨ (0 ≤ A ∧ B < 0 ∧ A ^ 2 < B ^ 2 * Δ) := by
  have hs := Real.sqrt_nonneg Δ
  have hq : (B * √Δ) ^ 2 = B ^ 2 * Δ := by rw [mul_pow, Real.sq_sqrt hΔ]
  rw [← hq]
  constructor
  · intro h
    rcases lt_or_ge A 0 with hA | hA
    · refine Or.inl ⟨hA, ?_⟩
      rcases le_or_gt B 0 with hB | hB
      · exact Or.inl hB
      · right; have := mul_nonneg hB.le hs; nlinarith
    · have hB : B < 0 := by
        by_contra hB; push Not at hB; have := mul_nonneg hB hs; linarith
      exact Or.inr ⟨hA, hB, by nlinarith⟩
  · rintro (⟨hA, hB | hB⟩ | ⟨hA, hB, h⟩)
    · have := mul_nonneg_of_nonpos_of_nonpos hB (neg_nonpos.2 hs); nlinarith
    · nlinarith [abs_lt_of_sq_lt_sq' (by simpa using hB : (B * √Δ) ^ 2 < (-A) ^ 2) (by linarith)]
    · have h0 : B * √Δ ≤ 0 := mul_nonpos_of_nonpos_of_nonneg hB.le hs
      nlinarith

theorem surd_pos_iff {A B Δ : ℝ} (hΔ : 0 ≤ Δ) :
    0 < A + B * √Δ ↔ (0 < A ∧ (0 ≤ B ∨ B ^ 2 * Δ < A ^ 2)) ∨ (A ≤ 0 ∧ 0 < B ∧ A ^ 2 < B ^ 2 * Δ) := by
  have h := surd_neg_iff (A := -A) (B := -B) hΔ
  have e : -A + -B * √Δ = -(A + B * √Δ) := by ring
  rw [e, neg_lt_zero] at h
  rw [h]; simp

end PadeTaylor.Geometry

end
