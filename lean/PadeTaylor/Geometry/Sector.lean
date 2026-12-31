module

public import Mathlib
public import PadeTaylor.Geometry.Domains

/-!
# Sectors and annuli as targets

A sector is given by its apex, two radii `0 ≤ r₀ < r₁` and two directions; it runs
counterclockwise from the first to the second. `mem_sectorSet_iff_convex` and
`mem_sectorSet_iff_reflex` give the inequalities the code evaluates for angles up to `π` and
beyond `π`.
-/

open Set Metric Topology

@[expose] public noncomputable section

namespace PadeTaylor.Geometry

/-- The point with polar coordinates `(ρ, θ)` about `c`. -/
def polar (c : ℂ) (ρ θ : ℝ) : ℂ := c + ρ * Complex.exp (θ * Complex.I)

@[fun_prop] theorem continuous_polar (c : ℂ) : Continuous fun p : ℝ × ℝ => polar c p.1 p.2 := by
  unfold polar; fun_prop

theorem dist_polar {c : ℂ} {ρ θ : ℝ} (hρ : 0 ≤ ρ) : dist (polar c ρ θ) c = ρ := by
  simp [polar, dist_eq_norm, Complex.norm_exp_ofReal_mul_I, abs_of_nonneg hρ]

/-- Every point has polar coordinates with an angle in `[α, α + 2π)`. -/
theorem exists_polar (c z : ℂ) (α : ℝ) :
    ∃ θ, α ≤ θ ∧ θ < α + 2 * Real.pi ∧ z = polar c (dist z c) θ := by
  have h2 := Real.two_pi_pos
  refine ⟨toIcoMod h2 α (Complex.arg (z - c)), ?_, ?_, ?_⟩
  · exact (toIcoMod_mem_Ico h2 α _).1
  · exact (toIcoMod_mem_Ico h2 α _).2
  · have h := Complex.norm_mul_exp_arg_mul_I (z - c)
    have h3 : Complex.exp ((toIcoMod h2 α (Complex.arg (z - c)) : ℝ) * Complex.I)
        = Complex.exp ((Complex.arg (z - c) : ℝ) * Complex.I) := by
      rw [toIcoMod, zsmul_eq_mul]
      push_cast
      rw [sub_mul, mul_assoc]
      exact Complex.exp_periodic.sub_int_mul_eq _
    rw [polar, h3, dist_eq_norm, h]; ring

theorem cross_polar (c : ℂ) (s ρ α θ : ℝ) :
    cross (s * Complex.exp (α * Complex.I)) (polar c ρ θ - c) = s * ρ * Real.sin (θ - α) := by
  simp only [cross, polar, add_sub_cancel_left, Complex.mul_re, Complex.mul_im, Complex.ofReal_re,
    Complex.ofReal_im, Complex.exp_ofReal_mul_I_re, Complex.exp_ofReal_mul_I_im, Real.sin_sub]
  ring

theorem cross_swap (u z : ℂ) : cross z u = -cross u z := by simp only [cross]; ring

/-- The closed sector with apex `c`, radii `[r₀, r₁]`, angles `[α, β]`. -/
def sectorSet (c : ℂ) (r₀ r₁ α β : ℝ) : Set ℂ :=
  (fun p : ℝ × ℝ => polar c p.1 p.2) '' (Icc r₀ r₁ ×ˢ Icc α β)

theorem isCompact_sectorSet (c : ℂ) (r₀ r₁ α β : ℝ) : IsCompact (sectorSet c r₀ r₁ α β) :=
  (isCompact_Icc.prod isCompact_Icc).image (continuous_polar c)

theorem isPreconnected_sectorSet (c : ℂ) (r₀ r₁ α β : ℝ) :
    IsPreconnected (sectorSet c r₀ r₁ α β) :=
  (isPreconnected_Icc.prod isPreconnected_Icc).image _ (continuous_polar c).continuousOn

/-- The angular condition for an opening of at most `π`: left of `u` and right of `v`. -/
def coneConvex (u v p : ℂ) : Prop := 0 ≤ cross u p ∧ 0 ≤ cross p v
/-- The angular condition for an opening beyond `π`: left of `u` or right of `v`. -/
def coneReflex (u v p : ℂ) : Prop := 0 ≤ cross u p ∨ 0 ≤ cross p v

section Cone

variable {c : ℂ} {r₀ r₁ α β s t ρ θ : ℝ}

theorem cross_u (hs : 0 < s) (hρ : 0 < ρ) :
    (0 ≤ cross (s * Complex.exp (α * Complex.I)) (polar c ρ θ - c) ↔ 0 ≤ Real.sin (θ - α)) ∧
      (0 < cross (s * Complex.exp (α * Complex.I)) (polar c ρ θ - c) ↔ 0 < Real.sin (θ - α)) := by
  rw [cross_polar]
  exact ⟨mul_nonneg_iff_of_pos_left (mul_pos hs hρ), mul_pos_iff_of_pos_left (mul_pos hs hρ)⟩

theorem cross_v (ht : 0 < t) (hρ : 0 < ρ) :
    (0 ≤ cross (polar c ρ θ - c) (t * Complex.exp (β * Complex.I)) ↔ 0 ≤ Real.sin (β - θ)) ∧
      (0 < cross (polar c ρ θ - c) (t * Complex.exp (β * Complex.I)) ↔ 0 < Real.sin (β - θ)) := by
  have h : cross (polar c ρ θ - c) (t * Complex.exp (β * Complex.I))
      = t * ρ * Real.sin (β - θ) := by
    rw [cross_swap, cross_polar, ← neg_sub β θ, Real.sin_neg]; ring
  rw [h]
  exact ⟨mul_nonneg_iff_of_pos_left (mul_pos ht hρ), mul_pos_iff_of_pos_left (mul_pos ht hρ)⟩

/-- For an angle `θ ∈ [α, α + 2π)`: within the opening iff both sines are nonnegative. -/
theorem angle_iff_convex (hαβ : α < β) (hβ : β ≤ α + Real.pi) (h1 : α ≤ θ)
    (h2 : θ < α + 2 * Real.pi) :
    θ ≤ β ↔ 0 ≤ Real.sin (θ - α) ∧ 0 ≤ Real.sin (β - θ) := by
  have hpi := Real.pi_pos
  constructor
  · intro h
    exact ⟨Real.sin_nonneg_of_nonneg_of_le_pi (by linarith) (by linarith),
      Real.sin_nonneg_of_nonneg_of_le_pi (by linarith) (by linarith)⟩
  · rintro ⟨h3, h4⟩
    by_contra hcon
    push Not at hcon
    rcases le_or_gt (θ - α) Real.pi with h | h
    · -- `β < θ ≤ α + π`
      have : Real.sin (β - θ) < 0 := Real.sin_neg_of_neg_of_neg_pi_lt (by linarith) (by linarith)
      linarith
    · have : 0 < Real.sin (θ - α - Real.pi) :=
        Real.sin_pos_of_pos_of_lt_pi (by linarith) (by linarith)
      rw [Real.sin_sub_pi] at this
      linarith

theorem angle_iff_reflex (hβ : α + Real.pi < β) (hβ2 : β < α + 2 * Real.pi) (h1 : α ≤ θ)
    (h2 : θ < α + 2 * Real.pi) :
    θ ≤ β ↔ 0 ≤ Real.sin (θ - α) ∨ 0 ≤ Real.sin (β - θ) := by
  have hpi := Real.pi_pos
  constructor
  · intro h
    rcases le_or_gt (θ - α) Real.pi with h' | h'
    · exact Or.inl (Real.sin_nonneg_of_nonneg_of_le_pi (by linarith) h')
    · exact Or.inr (Real.sin_nonneg_of_nonneg_of_le_pi (by linarith) (by linarith))
  · intro h3
    by_contra hcon
    push Not at hcon
    have a1 : 0 < Real.sin (θ - α - Real.pi) :=
      Real.sin_pos_of_pos_of_lt_pi (by linarith) (by linarith)
    rw [Real.sin_sub_pi] at a1
    have a2 : Real.sin (β - θ) < 0 :=
      Real.sin_neg_of_neg_of_neg_pi_lt (by linarith) (by linarith)
    rcases h3 with h | h <;> linarith

theorem mem_sectorSet_of {z : ℂ} (h0 : 0 ≤ r₀) :
    z ∈ sectorSet c r₀ r₁ α β ↔ ∃ ρ θ, (r₀ ≤ ρ ∧ ρ ≤ r₁) ∧ (α ≤ θ ∧ θ ≤ β) ∧ 0 ≤ ρ ∧
      z = polar c ρ θ := by
  constructor
  · rintro ⟨⟨ρ, θ⟩, ⟨h1, h2⟩, rfl⟩
    exact ⟨ρ, θ, h1, h2, h0.trans h1.1, rfl⟩
  · rintro ⟨ρ, θ, h1, h2, -, rfl⟩
    exact ⟨⟨ρ, θ⟩, ⟨h1, h2⟩, rfl⟩

/-- **Membership in a sector of opening at most `π`**, as the code evaluates it. -/
theorem mem_sectorSet_iff_convex (h0 : 0 ≤ r₀) (hs : 0 < s) (ht : 0 < t) (hαβ : α < β)
    (hβ : β ≤ α + Real.pi) (z : ℂ) :
    z ∈ sectorSet c r₀ r₁ α β ↔ (r₀ ≤ dist z c ∧ dist z c ≤ r₁) ∧
      coneConvex (s * Complex.exp (α * Complex.I)) (t * Complex.exp (β * Complex.I)) (z - c) := by
  have hpi := Real.pi_pos
  rw [mem_sectorSet_of h0]
  constructor
  · rintro ⟨ρ, θ, h1, ⟨h2, h3⟩, h4, rfl⟩
    rw [dist_polar h4]
    refine ⟨h1, ?_⟩
    have hh := (angle_iff_convex hαβ hβ h2 (by linarith)).1 h3
    rcases h4.eq_or_lt with h | h
    · subst h; simp [coneConvex, polar, cross]
    · exact ⟨(cross_u hs h).1.2 hh.1, (cross_v ht h).1.2 hh.2⟩
  · rintro ⟨h1, h2⟩
    obtain ⟨θ, t1, t2, hz⟩ := exists_polar c z α
    rcases (dist_nonneg (x := z) (y := c)).eq_or_lt with h | h
    · refine ⟨dist z c, α, h1, ⟨le_rfl, hαβ.le⟩, dist_nonneg, ?_⟩
      have : z = c := dist_eq_zero.1 h.symm
      simp [this, polar]
    · refine ⟨dist z c, θ, h1, ⟨t1, ?_⟩, h.le, hz⟩
      rw [hz] at h2
      exact (angle_iff_convex hαβ hβ t1 t2).2 ⟨(cross_u hs h).1.1 h2.1, (cross_v ht h).1.1 h2.2⟩

/-- **Membership in a sector of opening beyond `π`**, as the code evaluates it. -/
theorem mem_sectorSet_iff_reflex (h0 : 0 ≤ r₀) (hs : 0 < s) (ht : 0 < t)
    (hβ : α + Real.pi < β) (hβ2 : β < α + 2 * Real.pi) (z : ℂ) :
    z ∈ sectorSet c r₀ r₁ α β ↔ (r₀ ≤ dist z c ∧ dist z c ≤ r₁) ∧
      coneReflex (s * Complex.exp (α * Complex.I)) (t * Complex.exp (β * Complex.I)) (z - c) := by
  have hpi := Real.pi_pos
  rw [mem_sectorSet_of h0]
  constructor
  · rintro ⟨ρ, θ, h1, ⟨h2, h3⟩, h4, rfl⟩
    rw [dist_polar h4]
    refine ⟨h1, ?_⟩
    have hh := (angle_iff_reflex hβ hβ2 h2 (by linarith)).1 h3
    rcases h4.eq_or_lt with h | h
    · subst h; simp [coneReflex, polar, cross]
    · exact hh.imp (cross_u hs h).1.2 (cross_v ht h).1.2
  · rintro ⟨h1, h2⟩
    obtain ⟨θ, t1, t2, hz⟩ := exists_polar c z α
    rcases (dist_nonneg (x := z) (y := c)).eq_or_lt with h | h
    · refine ⟨dist z c, α, h1, ⟨le_rfl, by linarith⟩, dist_nonneg, ?_⟩
      have : z = c := dist_eq_zero.1 h.symm
      simp [this, polar]
    · refine ⟨dist z c, θ, h1, ⟨t1, ?_⟩, h.le, hz⟩
      rw [hz] at h2
      exact (angle_iff_reflex hβ hβ2 t1 t2).2 (h2.imp (cross_u hs h).1.1 (cross_v ht h).1.1)

/-- Around a point with an angle strictly inside the opening there is an open cone inside the
opening. This holds for every opening below `2π`. -/
theorem exists_open_cone (hαβ : α < β) (hβ2 : β < α + 2 * Real.pi) (hρ : 0 < ρ) (h1 : α < θ)
    (h2 : θ < β) :
    ∃ O : Set ℂ, IsOpen O ∧ polar c ρ θ ∈ O ∧ ∀ z ∈ O, ∃ φ, α ≤ φ ∧ φ ≤ β ∧
      z = polar c (dist z c) φ := by
  have hpi := Real.pi_pos
  have one : (0 : ℝ) < 1 := one_pos
  rcases le_or_gt β (α + Real.pi) with hc | hc
  · refine ⟨{z | 0 < cross ((1 : ℝ) * Complex.exp (α * Complex.I)) (z - c)} ∩
      {z | 0 < cross (z - c) ((1 : ℝ) * Complex.exp (β * Complex.I))}, ?_, ?_, ?_⟩
    · exact (isOpen_lt continuous_const ((continuous_cross_right _).comp (by fun_prop))).inter
        (isOpen_lt continuous_const ((continuous_cross_left _).comp (by fun_prop)))
    · exact ⟨(cross_u one hρ).2.2 (Real.sin_pos_of_pos_of_lt_pi (by linarith) (by linarith)),
        (cross_v one hρ).2.2 (Real.sin_pos_of_pos_of_lt_pi (by linarith) (by linarith))⟩
    · rintro z ⟨z1, z2⟩
      simp only [mem_ofPred_eq] at z1 z2
      obtain ⟨φ, t1, t2, hz⟩ := exists_polar c z α
      have hd : 0 < dist z c := by
        rcases (dist_nonneg (x := z) (y := c)).eq_or_lt with h | h
        · rw [dist_eq_zero.1 h.symm] at z1; simp [cross] at z1
        · exact h
      rw [hz] at z1 z2
      exact ⟨φ, t1, (angle_iff_convex hαβ hc t1 t2).2
        ⟨((cross_u one hd).2.1 z1).le, ((cross_v one hd).2.1 z2).le⟩, hz⟩
  · refine ⟨{z | 0 < cross ((1 : ℝ) * Complex.exp (α * Complex.I)) (z - c)} ∪
      {z | 0 < cross (z - c) ((1 : ℝ) * Complex.exp (β * Complex.I))}, ?_, ?_, ?_⟩
    · exact (isOpen_lt continuous_const ((continuous_cross_right _).comp (by fun_prop))).union
        (isOpen_lt continuous_const ((continuous_cross_left _).comp (by fun_prop)))
    · rcases lt_or_ge (θ - α) Real.pi with h | h
      · exact Or.inl ((cross_u one hρ).2.2 (Real.sin_pos_of_pos_of_lt_pi (by linarith) h))
      · exact Or.inr ((cross_v one hρ).2.2
          (Real.sin_pos_of_pos_of_lt_pi (by linarith) (by linarith)))
    · intro z hz'
      obtain ⟨φ, t1, t2, hz⟩ := exists_polar c z α
      have hd : 0 < dist z c := by
        rcases (dist_nonneg (x := z) (y := c)).eq_or_lt with h | h
        · rw [dist_eq_zero.1 h.symm] at hz'; simp [cross] at hz'
        · exact h
      refine ⟨φ, t1, (angle_iff_reflex hc hβ2 t1 t2).2 ?_, hz⟩
      rcases hz' with z1 | z1
      · simp only [mem_ofPred_eq] at z1; rw [hz] at z1
        exact Or.inl ((cross_u one hd).2.1 z1).le
      · simp only [mem_ofPred_eq] at z1; rw [hz] at z1
        exact Or.inr ((cross_v one hd).2.1 z1).le

end Cone

/-- The arc of a sector at radius `ρ`. -/
def polarArc (c : ℂ) (ρ α β : ℝ) : Set ℂ := (fun θ => polar c ρ θ) '' Icc α β

theorem polarArc_spec {c : ℂ} {r₀ r₁ α β ρ : ℝ} (hρ : 0 < ρ) (h0 : r₀ ≤ ρ) (h1 : ρ ≤ r₁)
    (hαβ : α < β) (hβ2 : β < α + 2 * Real.pi) :
    0 < ρ ∧ IsClosed (polarArc c ρ α β) ∧ polarArc c ρ α β ⊆ sphere c ρ ∧
      polarArc c ρ α β ⊆ sectorSet c r₀ r₁ α β ∧
      arcEnds (polarArc c ρ α β) c ρ ⊆ {polar c ρ α, polar c ρ β} := by
  have hcont : Continuous fun θ => polar c ρ θ := by unfold polar; fun_prop
  refine ⟨hρ, (isCompact_Icc.image hcont).isClosed, ?_, ?_, ?_⟩
  · rintro _ ⟨θ, -, rfl⟩; exact dist_polar hρ.le
  · rintro _ ⟨θ, hθ, rfl⟩; exact ⟨(ρ, θ), ⟨⟨h0, h1⟩, hθ⟩, rfl⟩
  · rintro _ ⟨⟨-, θ, ⟨t1, t2⟩, rfl⟩, hcl⟩
    rcases t1.eq_or_lt with h | h
    · subst h; simp
    rcases t2.eq_or_lt with h' | h'
    · subst h'; simp
    exfalso
    obtain ⟨O, hO, hxO, hsub⟩ := exists_open_cone (c := c) hαβ hβ2 hρ h h'
    obtain ⟨z, hzO, hzs, hzn⟩ := mem_closure_iff.1 hcl O hO hxO
    obtain ⟨φ, p1, p2, hz⟩ := hsub z hzO
    rw [mem_sphere.1 hzs] at hz
    exact hzn ⟨φ, ⟨p1, p2⟩, hz.symm⟩

/-- The sector as a target: two sides, the outer arc, and the inner arc unless the sector
reaches its apex. -/
def sectorTarget (c : ℂ) (r₀ r₁ α β : ℝ) (h0 : 0 ≤ r₀) (h01 : r₀ < r₁) (hαβ : α < β)
    (hβ2 : β < α + 2 * Real.pi) : Target :=
  Target.ofPieces (sectorSet c r₀ r₁ α β) (isCompact_sectorSet _ _ _ _ _).isClosed
    (isPreconnected_sectorSet _ _ _ _ _)
    {polar c r₀ α, polar c r₁ α, polar c r₁ β, polar c r₀ β}
    (by
      rintro z (rfl | rfl | rfl | rfl)
      · exact ⟨(r₀, α), ⟨⟨le_rfl, h01.le⟩, ⟨le_rfl, hαβ.le⟩⟩, rfl⟩
      · exact ⟨(r₁, α), ⟨⟨h01.le, le_rfl⟩, ⟨le_rfl, hαβ.le⟩⟩, rfl⟩
      · exact ⟨(r₁, β), ⟨⟨h01.le, le_rfl⟩, ⟨hαβ.le, le_rfl⟩⟩, rfl⟩
      · exact ⟨(r₀, β), ⟨⟨le_rfl, h01.le⟩, ⟨hαβ.le, le_rfl⟩⟩, rfl⟩)
    ⟨_, Or.inl rfl⟩
    [(polar c r₀ α, polar c r₁ α), (polar c r₀ β, polar c r₁ β)]
    (⟨c, r₁, polarArc c r₁ α β⟩ :: if 0 < r₀ then [⟨c, r₀, polarArc c r₀ α β⟩] else [])
    (by
      have hray : ∀ θ ∈ Icc α β, segment ℝ (polar c r₀ θ) (polar c r₁ θ) ⊆
          sectorSet c r₀ r₁ α β := by
        intro θ hθ z hz
        obtain ⟨t, ⟨t0, t1⟩, rfl⟩ := mem_segment_iff.1 hz
        refine ⟨(r₀ + t * (r₁ - r₀), θ), ⟨⟨?_, ?_⟩, hθ⟩, ?_⟩
        · nlinarith
        · nlinarith
        · simp only [polar]; push_cast; ring
      simp only [List.mem_cons, List.not_mem_nil, or_false]
      rintro s (rfl | rfl)
      · exact hray α ⟨le_rfl, hαβ.le⟩
      · exact hray β ⟨hαβ.le, le_rfl⟩)
    (by
      intro A hA
      rcases List.mem_cons.1 hA with rfl | hA
      · obtain ⟨h1, h2, h3, h4, h5⟩ :=
          polarArc_spec (c := c) (h0.trans_lt h01) h01.le le_rfl hαβ hβ2
        exact ⟨h1, h2, h3, h4, h5.trans (by rintro z (rfl | rfl) <;> simp)⟩
      · split_ifs at hA with h
        · obtain rfl := List.mem_singleton.1 hA
          obtain ⟨h1, h2, h3, h4, h5⟩ := polarArc_spec (c := c) h le_rfl h01.le hαβ hβ2
          exact ⟨h1, h2, h3, h4, h5.trans (by rintro z (rfl | rfl) <;> simp)⟩
        · simp at hA)
    (by
      intro z hz
      obtain ⟨⟨ρ, θ⟩, ⟨⟨p1, p2⟩, t1, t2⟩, rfl⟩ :=
        (isCompact_sectorSet c r₀ r₁ α β).isClosed.frontier_subset hz
      simp only at p1 p2 t1 t2 hz ⊢
      have hside : ∀ φ, polar c ρ φ ∈ segment ℝ (polar c r₀ φ) (polar c r₁ φ) := by
        intro φ
        have hne : r₁ - r₀ ≠ 0 := by linarith
        refine mem_segment_iff.2 ⟨(ρ - r₀) / (r₁ - r₀), ⟨div_nonneg (by linarith) (by linarith),
          by rw [div_le_one (by linarith)]; linarith⟩, ?_⟩
        have hne' : (r₁ : ℂ) - r₀ ≠ 0 := by exact_mod_cast hne
        simp only [polar]; push_cast; field_simp; ring
      simp only [Set.mem_union, mem_iUnion, exists_prop]
      rcases t1.eq_or_lt with h | h
      · exact Or.inl ⟨_, List.mem_cons_self, by rw [← h]; exact hside α⟩
      rcases t2.eq_or_lt with h' | h'
      · exact Or.inl ⟨(polar c r₀ β, polar c r₁ β), by simp, by rw [h']; exact hside β⟩
      rcases p2.eq_or_lt with h'' | h''
      · exact Or.inr ⟨_, List.mem_cons_self, by rw [h'']; exact ⟨θ, ⟨t1, t2⟩, rfl⟩⟩
      rcases h0.eq_or_lt with g | g
      · -- the sector reaches its apex
        rcases (g ▸ p1 : 0 ≤ ρ).eq_or_lt with g' | g'
        · refine Or.inl ⟨_, List.mem_cons_self, ?_⟩
          have : polar c ρ θ = polar c ρ α := by simp [polar, ← g']
          rw [this]; exact hside α
        · exfalso
          obtain ⟨O, hO, hxO, hsub⟩ := exists_open_cone (c := c) hαβ hβ2 g' h h'
          refine not_mem_frontier_of_isOpen (hO.inter (isOpen_ball (x := c) (ε := r₁))) ?_
            ⟨hxO, by rw [mem_ball, dist_polar g'.le]; exact h''⟩ hz
          rintro w ⟨hwO, hwb⟩
          obtain ⟨φ, q1, q2, hw⟩ := hsub w hwO
          exact ⟨(dist w c, φ), ⟨⟨by rw [← g]; exact dist_nonneg, (mem_ball.1 hwb).le⟩, q1, q2⟩,
            hw.symm⟩
      · rcases p1.eq_or_lt with g' | g'
        · refine Or.inr ⟨⟨c, r₀, polarArc c r₀ α β⟩, by simp [g], ?_⟩
          rw [← g']; exact ⟨θ, ⟨t1, t2⟩, rfl⟩
        · exfalso
          have hρ := g.trans g'
          obtain ⟨O, hO, hxO, hsub⟩ := exists_open_cone (c := c) hαβ hβ2 hρ h h'
          refine not_mem_frontier_of_isOpen ((hO.inter (isOpen_ball (x := c) (ε := r₁))).inter
            (isClosed_closedBall (x := c) (ε := r₀)).isOpen_compl) ?_
            ⟨⟨hxO, by rw [mem_ball, dist_polar hρ.le]; exact h''⟩, by
              simp only [mem_compl_iff, mem_closedBall, dist_polar hρ.le]; linarith⟩ hz
          rintro w ⟨⟨hwO, hwb⟩, hwn⟩
          obtain ⟨φ, q1, q2, hw⟩ := hsub w hwO
          simp only [mem_compl_iff, mem_closedBall, not_le] at hwn
          exact ⟨(dist w c, φ), ⟨⟨hwn.le, (mem_ball.1 hwb).le⟩, q1, q2⟩, hw.symm⟩)

theorem isClosed_annulus (c : ℂ) (r₀ r₁ : ℝ) :
    IsClosed {z : ℂ | r₀ ≤ dist z c ∧ dist z c ≤ r₁} :=
  (isClosed_le continuous_const (continuous_id.dist continuous_const)).inter
    (isClosed_le (continuous_id.dist continuous_const) continuous_const)

/-- The closed annulus as a target, bounded by two whole circles. -/
def annulusTarget (c : ℂ) (r₀ r₁ : ℝ) (h0 : 0 < r₀) (h01 : r₀ < r₁) : Target :=
  Target.ofPieces {z | r₀ ≤ dist z c ∧ dist z c ≤ r₁}
    (isClosed_annulus c r₀ r₁)
    (by
      convert isPreconnected_sectorSet c r₀ r₁ 0 (2 * Real.pi) using 1
      ext z
      rw [mem_sectorSet_of h0.le]
      constructor
      · intro hz
        obtain ⟨θ, t1, t2, h⟩ := exists_polar c z 0
        exact ⟨_, θ, hz, ⟨t1, by linarith⟩, dist_nonneg, h⟩
      · rintro ⟨ρ, θ, h1, -, h2, rfl⟩
        simpa [dist_polar h2] using h1)
    {c + (r₁ : ℂ)}
    (by rintro z rfl; simp [abs_of_pos (h0.trans h01), h01.le])
    ⟨_, rfl⟩ [] [⟨c, r₁, sphere c r₁⟩, ⟨c, r₀, sphere c r₀⟩] (by simp)
    (by
      simp only [List.mem_cons, List.not_mem_nil, or_false]
      rintro A (rfl | rfl)
      · refine ⟨h0.trans h01, isClosed_sphere, subset_rfl, ?_, ?_⟩
        · intro z hz; rw [mem_sphere] at hz; simp [hz, h01.le]
        · rintro x ⟨-, hx⟩; simp at hx
      · refine ⟨h0, isClosed_sphere, subset_rfl, ?_, ?_⟩
        · intro z hz; rw [mem_sphere] at hz; simp [hz, h01.le]
        · rintro x ⟨-, hx⟩; simp at hx)
    (by
      intro z hz
      obtain ⟨p1, p2⟩ := (isClosed_annulus c r₀ r₁).frontier_subset hz
      simp only [Set.mem_union, mem_iUnion, exists_prop]
      right
      rcases p2.eq_or_lt with h | h
      · exact ⟨_, List.mem_cons_self, h⟩
      rcases p1.eq_or_lt with h' | h'
      · exact ⟨⟨c, r₀, sphere c r₀⟩, by simp, h'.symm⟩
      · exfalso
        refine not_mem_frontier_of_isOpen (O := {z : ℂ | r₀ < dist z c ∧ dist z c < r₁})
          ((isOpen_lt continuous_const (continuous_id.dist continuous_const)).inter
            (isOpen_lt (continuous_id.dist continuous_const) continuous_const)) ?_ ⟨h', h⟩ hz
        rintro w ⟨w1, w2⟩; exact ⟨w1.le, w2.le⟩)

end PadeTaylor.Geometry

end
