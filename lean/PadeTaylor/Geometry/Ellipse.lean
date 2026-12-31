module

public import Mathlib
public import PadeTaylor.Geometry.Domains

/-!
# The Bernstein ellipse as a target

The ellipse with foci `a`, `b` and parameter `ρ > 1` is the set where the sum of the distances
to the foci is at most `|b - a| (ρ + 1/ρ) / 2`. The code decides membership with
`mem_ellipseSet_iff` (rational in the data) and finds the crossings of its boundary with a
circle as roots of a quartic, obtained from the rational parametrisation `ellipse_param`.
-/

open Set Metric Topology

@[expose] public noncomputable section

namespace PadeTaylor.Geometry

/-- The closed Bernstein ellipse. -/
def ellipseSet (a b : ℂ) (ρ : ℝ) : Set ℂ :=
  {z | dist z a + dist z b ≤ dist b a * (ρ + ρ⁻¹) / 2}

theorem isClosed_ellipseSet (a b : ℂ) (ρ : ℝ) : IsClosed (ellipseSet a b ρ) :=
  isClosed_le ((continuous_id.dist continuous_const).add (continuous_id.dist continuous_const))
    continuous_const

theorem convex_ellipseSet (a b : ℂ) (ρ : ℝ) : Convex ℝ (ellipseSet a b ρ) := by
  have h := ((convexOn_univ_dist a).add (convexOn_univ_dist b)).convex_le
    (dist b a * (ρ + ρ⁻¹) / 2)
  simpa [ellipseSet] using h

/-- The two sides of the code's inequality differ by a positive multiple of
`(ℓ² - s²) (ℓ² - δ²)` with `s`, `δ` the sum and difference of the focal distances. -/
theorem ellipse_identity (a b z : ℂ) (ρ : ℝ) (hρ : 0 < ρ) :
    let h := b - a
    let p := z - (a + b) / 2
    let L := Complex.normSq h
    let ℓ := dist b a * (ρ + ρ⁻¹) / 2
    L ^ 2 * (ρ ^ 2 + 1) ^ 2 * (ρ ^ 2 - 1) ^ 2 -
        16 * ρ ^ 2 * (idot h p ^ 2 * (ρ ^ 2 - 1) ^ 2 + cross h p ^ 2 * (ρ ^ 2 + 1) ^ 2) =
      16 * ρ ^ 4 * ((ℓ ^ 2 - (dist z a + dist z b) ^ 2) * (ℓ ^ 2 - (dist z a - dist z b) ^ 2)) := by
  intro h p L ℓ
  have hd : ∀ x y : ℂ, dist x y ^ 2 = Complex.normSq (x - y) := fun x y => by
    rw [dist_eq_norm, Complex.normSq_eq_norm_sq]
  have hL : dist b a ^ 2 = L := hd b a
  have e1 : dist z a ^ 2 + dist z b ^ 2 = 2 * Complex.normSq p + L / 2 := by
    rw [hd, hd]
    simp only [p, L, h, Complex.normSq_apply, Complex.sub_re, Complex.sub_im, Complex.div_ofNat_re,
      Complex.div_ofNat_im, Complex.add_re, Complex.add_im]; ring
  have e2 : dist z a ^ 2 - dist z b ^ 2 = 2 * idot h p := by
    rw [hd, hd]
    simp only [p, h, idot, Complex.normSq_apply, Complex.sub_re, Complex.sub_im, Complex.div_ofNat_re,
      Complex.div_ofNat_im, Complex.add_re, Complex.add_im]; ring
  have e3 : idot h p ^ 2 + cross h p ^ 2 = L * Complex.normSq p := by
    simp only [L, idot, cross, Complex.normSq_apply]; ring
  have e4 : 4 * ρ ^ 2 * ℓ ^ 2 = L * (ρ ^ 2 + 1) ^ 2 := by
    rw [← hL]; simp only [ℓ]; field_simp; ring
  have e5 : (ℓ ^ 2 - (dist z a + dist z b) ^ 2) * (ℓ ^ 2 - (dist z a - dist z b) ^ 2)
      = ℓ ^ 4 - 2 * (dist z a ^ 2 + dist z b ^ 2) * ℓ ^ 2 + (dist z a ^ 2 - dist z b ^ 2) ^ 2 := by
    ring
  rw [e5, e1, e2]
  have e6 : cross h p ^ 2 = L * Complex.normSq p - idot h p ^ 2 := by linarith
  rw [e6]
  linear_combination (-(4 * ρ ^ 2 * ℓ ^ 2) - L * (ρ ^ 2 + 1) ^ 2
    + 16 * ρ ^ 2 * Complex.normSq p + 4 * ρ ^ 2 * L) * e4

/-- **Membership in the ellipse**, as the code evaluates it, with `m` the midpoint of the
foci. -/
theorem mem_ellipseSet_iff {a b z : ℂ} {ρ : ℝ} (hρ : 1 < ρ) (hab : a ≠ b) :
    z ∈ ellipseSet a b ρ ↔
      16 * ρ ^ 2 * (idot (b - a) (z - (a + b) / 2) ^ 2 * (ρ ^ 2 - 1) ^ 2 +
        cross (b - a) (z - (a + b) / 2) ^ 2 * (ρ ^ 2 + 1) ^ 2) ≤
      Complex.normSq (b - a) ^ 2 * (ρ ^ 2 + 1) ^ 2 * (ρ ^ 2 - 1) ^ 2 := by
  have h0 : 0 < ρ := by linarith
  have key := ellipse_identity a b z ρ h0
  simp only at key
  set ℓ := dist b a * (ρ + ρ⁻¹) / 2 with hℓ
  have hd : 0 < dist b a := dist_pos.2 hab.symm
  have hgt : dist b a < ℓ := by
    have : 2 < ρ + ρ⁻¹ := by
      have : 0 < (ρ - 1) ^ 2 / ρ := div_pos (pow_pos (by linarith) 2) h0
      have e : (ρ - 1) ^ 2 / ρ = ρ + ρ⁻¹ - 2 := by field_simp; ring
      linarith
    rw [hℓ]; nlinarith
  have hδ : |dist z a - dist z b| ≤ dist b a := by
    rw [dist_comm b a]; simpa [dist_comm] using abs_dist_sub_le a b z
  have h2 : 0 < ℓ ^ 2 - (dist z a - dist z b) ^ 2 := by
    have : (dist z a - dist z b) ^ 2 < ℓ ^ 2 := by
      rw [sq_lt_sq, abs_of_pos (hd.trans hgt)]; exact hδ.trans_lt hgt
    linarith
  have hs : 0 ≤ dist z a + dist z b := by positivity
  show dist z a + dist z b ≤ ℓ ↔ _
  rw [← sub_nonneg (a := Complex.normSq (b - a) ^ 2 * (ρ ^ 2 + 1) ^ 2 * (ρ ^ 2 - 1) ^ 2), key,
    mul_nonneg_iff_of_pos_left (by positivity), mul_nonneg_iff_of_pos_right h2, sub_nonneg,
    pow_le_pow_iff_left₀ hs (hd.trans hgt).le two_ne_zero]

/-- The ends of the long axis. -/
def ellipseVertex (a b : ℂ) (ρ σ : ℝ) : ℂ :=
  (a + b) / 2 + ((σ * (ρ + ρ⁻¹) / 4 : ℝ) : ℂ) * (b - a)

theorem ellipseVertex_mem {a b : ℂ} {ρ σ : ℝ} (hρ : 1 < ρ) (hab : a ≠ b) (hσ : σ ^ 2 = 1) :
    ellipseVertex a b ρ σ ∈ ellipseSet a b ρ := by
  rw [mem_ellipseSet_iff hρ hab, ellipseVertex, add_sub_cancel_left]
  have h0 : 0 < ρ := by linarith
  have e1 : idot (b - a) (((σ * (ρ + ρ⁻¹) / 4 : ℝ) : ℂ) * (b - a))
      = σ * (ρ + ρ⁻¹) / 4 * Complex.normSq (b - a) := by
    generalize σ * (ρ + ρ⁻¹) / 4 = t
    simp only [idot, Complex.normSq_apply, Complex.mul_re, Complex.mul_im, Complex.ofReal_re,
      Complex.ofReal_im]; ring
  have e2 : cross (b - a) (((σ * (ρ + ρ⁻¹) / 4 : ℝ) : ℂ) * (b - a)) = 0 := by
    generalize σ * (ρ + ρ⁻¹) / 4 = t
    simp only [cross, Complex.mul_re, Complex.mul_im, Complex.ofReal_re, Complex.ofReal_im]; ring
  rw [e1, e2]
  apply le_of_eq
  have e3 : 16 * ρ ^ 2 * (σ * (ρ + ρ⁻¹) / 4) ^ 2 = (ρ ^ 2 + 1) ^ 2 := by
    rw [div_pow, mul_pow, hσ]; field_simp; ring
  linear_combination Complex.normSq (b - a) ^ 2 * (ρ ^ 2 - 1) ^ 2 * e3

/-- The ellipse as a target. `probe` is the point the gain query computes; all that matters
is that it lies in the candidate disc and in the ellipse whenever they meet. -/
def ellipseTarget (a b : ℂ) (ρ : ℝ) (hρ : 1 < ρ) (hab : a ≠ b) (probe : ℂ → ℝ → ℂ)
    (hprobe : ∀ p R, (ball p R ∩ ellipseSet a b ρ).Nonempty →
      probe p R ∈ ball p R ∩ ellipseSet a b ρ) : Target :=
  Target.ofConvex (ellipseSet a b ρ) (isClosed_ellipseSet a b ρ) (convex_ellipseSet a b ρ)
    {ellipseVertex a b ρ 1, ellipseVertex a b ρ (-1)}
    (by rintro z (rfl | rfl) <;> exact ellipseVertex_mem hρ hab (by norm_num))
    ⟨_, Or.inl rfl⟩ probe hprobe

/-- On the frontier the defining inequality is an equality. -/
theorem frontier_ellipseSet {a b z : ℂ} {ρ : ℝ} (hz : z ∈ frontier (ellipseSet a b ρ)) :
    dist z a + dist z b = dist b a * (ρ + ρ⁻¹) / 2 := by
  refine le_antisymm ((isClosed_ellipseSet a b ρ).frontier_subset hz) ?_
  by_contra h
  push Not at h
  refine not_mem_frontier_of_isOpen (O := {z | dist z a + dist z b < dist b a * (ρ + ρ⁻¹) / 2})
    (isOpen_lt ((continuous_id.dist continuous_const).add (continuous_id.dist continuous_const))
      continuous_const) ?_ h hz
  intro w hw
  exact le_of_lt (mem_ofPred_eq ▸ hw)

/-- Rational parametrisation: a point of the unit circle other than `-1` is
`((1 - s²) + 2 s i) / (1 + s²)`. -/
theorem unit_param {x y : ℝ} (h : x ^ 2 + y ^ 2 = 1) (hx : x ≠ -1) :
    ∃ s : ℝ, x = (1 - s ^ 2) / (1 + s ^ 2) ∧ y = 2 * s / (1 + s ^ 2) := by
  have h1 : 1 + x ≠ 0 := fun h' => hx (by linarith)
  refine ⟨y / (1 + x), ?_, ?_⟩
  · have hy : y ^ 2 = (1 - x) * (1 + x) := by linarith
    have : 1 + (y / (1 + x)) ^ 2 = 2 / (1 + x) := by
      rw [div_pow, hy]; field_simp; ring
    rw [this, div_pow, hy]; field_simp; ring
  · have hy : y ^ 2 = (1 - x) * (1 + x) := by linarith
    have : 1 + (y / (1 + x)) ^ 2 = 2 / (1 + x) := by
      rw [div_pow, hy]; field_simp; ring
    rw [this]; field_simp

/-- **The boundary of the ellipse is a rational curve.** Every boundary point other than the
vertex `σ = -1` (which is a mark) is `m + (A (1 - s²) + 2 B s i) / (1 + s²) · (b - a) / 2` for
some real `s`, with `A = (ρ + 1/ρ)/2`, `B = (ρ - 1/ρ)/2`. Substituted into the equation of a
circle this is a quartic in `s`; its real roots are the crossings. -/
theorem ellipse_param {a b z : ℂ} {ρ : ℝ} (hρ : 1 < ρ) (hab : a ≠ b)
    (hz : z ∈ frontier (ellipseSet a b ρ)) (hv : z ≠ ellipseVertex a b ρ (-1)) :
    ∃ s : ℝ, z = (a + b) / 2 + (((ρ + ρ⁻¹) / 2 * ((1 - s ^ 2) / (1 + s ^ 2)) : ℝ) +
      ((ρ - ρ⁻¹) / 2 * (2 * s / (1 + s ^ 2)) : ℝ) * Complex.I) * ((b - a) / 2) := by
  have h0 : 0 < ρ := by linarith
  have hdl := frontier_ellipseSet hz
  have key := ellipse_identity a b z ρ h0
  simp only at key
  rw [hdl, sub_self, zero_mul, mul_zero] at key
  have hh : b - a ≠ 0 := sub_ne_zero.2 hab.symm
  set L := Complex.normSq (b - a) with hL
  have hLpos : 0 < L := Complex.normSq_pos.2 hh
  set X := idot (b - a) (z - (a + b) / 2) with hX
  set Y := cross (b - a) (z - (a + b) / 2) with hY
  have hA : 0 < ρ ^ 2 + 1 := by positivity
  have hB : 0 < ρ ^ 2 - 1 := by nlinarith
  -- `z - m` along and across the axis
  have hzz : z = (a + b) / 2 + (((2 * X / L : ℝ) : ℂ) + ((2 * Y / L : ℝ) : ℂ) * Complex.I)
      * ((b - a) / 2) := by
    have h3 : ((X : ℂ) + Y * Complex.I) * (b - a) = L * (z - (a + b) / 2) := by
      apply Complex.ext <;>
        simp only [hX, hY, hL, idot, cross, Complex.normSq_apply, Complex.mul_re, Complex.mul_im,
          Complex.add_re, Complex.add_im, Complex.ofReal_re, Complex.ofReal_im, Complex.I_re,
          Complex.I_im] <;> ring
    have hLc : (L : ℂ) ≠ 0 := by exact_mod_cast hLpos.ne'
    push_cast
    field_simp
    linear_combination -2 * h3
  obtain ⟨s, h1, h2⟩ := unit_param (x := 4 * ρ * X / (L * (ρ ^ 2 + 1)))
    (y := 4 * ρ * Y / (L * (ρ ^ 2 - 1))) (by
      field_simp
      linear_combination -key) (by
      intro hx
      have hX' : 4 * ρ * X = -(L * (ρ ^ 2 + 1)) := by
        rw [div_eq_iff (by positivity)] at hx; linarith
      have hY' : Y = 0 := by
        have : 16 * ρ ^ 2 * (ρ ^ 2 + 1) ^ 2 * Y ^ 2 = 0 := by
          have : (4 * ρ * X) ^ 2 = (L * (ρ ^ 2 + 1)) ^ 2 := by rw [hX']; ring
          linear_combination -key - (ρ ^ 2 - 1) ^ 2 * this
        have h5 : 16 * ρ ^ 2 * (ρ ^ 2 + 1) ^ 2 ≠ 0 := by positivity
        simpa [h5] using this
      apply hv
      rw [hzz, hY', ellipseVertex]
      have : 2 * X / L = -1 * (ρ + ρ⁻¹) / 4 * 2 := by
        field_simp; linear_combination hX'
      rw [this]; push_cast; ring)
  refine ⟨s, ?_⟩
  rw [← h1, ← h2]
  have e1 : (ρ + ρ⁻¹) / 2 * (4 * ρ * X / (L * (ρ ^ 2 + 1))) = 2 * X / L := by field_simp; ring
  have e2 : (ρ - ρ⁻¹) / 2 * (4 * ρ * Y / (L * (ρ ^ 2 - 1))) = 2 * Y / L := by
    field_simp; ring
  rw [e1, e2]; exact hzz

end PadeTaylor.Geometry

end
