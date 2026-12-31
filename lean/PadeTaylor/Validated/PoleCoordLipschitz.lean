module

public import PadeTaylor.Validated.PoleCoordBasic
public import Mathlib.Analysis.Normed.Group.Constructions

/-!
# An explicit Lipschitz constant for the polynomial pole field

On a tube `‖q‖ ≤ Q`, `‖p‖ ≤ P`, take absolute values of the partial derivatives
of each component, then add along rows. We prove the resulting bound directly
by differences, so the two endpoints suffice.
-/

@[expose] public section

noncomputable section
namespace PadeTaylor.Validated

/-- Sup norm Lipschitz constant in the state variables, when `‖a‖ ≤ A`,
`‖t‖ ≤ T`, `‖q‖ ≤ Q` and `‖p‖ ≤ P`. -/
def poleLipschitz (A T Q P : ℝ) : ℝ :=
  let B := A * T + A * Q + 4 * Q ^ 2 * P
  let D := A * T + 2 * A * Q + 12 * Q ^ 2 * P
  let LB := A + 4 * (2 * Q * P + Q ^ 2)
  let LD := 2 * A + 12 * (2 * Q * P + Q ^ 2)
  max ((Q ^ 4 * LB + 4 * Q ^ 3 * B) / 4) ((Q * D * LB + (D + Q * LD) * B) / 16)

private structure PairBound (δ A L : ℝ) (x y : ℂ) : Prop where
  left : ‖x‖ ≤ A
  right : ‖y‖ ≤ A
  change_le : ‖x - y‖ ≤ L * δ

namespace PairBound

variable {δ A B L N : ℝ} {x y u v : ℂ}

private theorem const (δ : ℝ) (h : ‖x‖ ≤ A) : PairBound δ A 0 x x :=
  ⟨h, h, by simp⟩

private theorem add (h : PairBound δ A L x y) (k : PairBound δ B N u v) :
    PairBound δ (A + B) (L + N) (x + u) (y + v) := by
  refine ⟨(norm_add_le _ _).trans (add_le_add h.left k.left),
    (norm_add_le _ _).trans (add_le_add h.right k.right), ?_⟩
  rw [add_sub_add_comm, add_mul]
  exact (norm_add_le _ _).trans (add_le_add h.change_le k.change_le)

private theorem neg (h : PairBound δ A L x y) : PairBound δ A L (-x) (-y) := by
  refine ⟨by simpa using h.left, by simpa using h.right, ?_⟩
  rw [neg_sub_neg, norm_sub_rev]
  exact h.change_le

private theorem mul (h : PairBound δ A L x y) (k : PairBound δ B N u v) :
    PairBound δ (A * B) (A * N + B * L) (x * u) (y * v) := by
  have ha := (norm_nonneg x).trans h.left
  refine ⟨by rw [norm_mul]; exact mul_le_mul h.left k.left (norm_nonneg _) ha,
    by rw [norm_mul]; exact mul_le_mul h.right k.right (norm_nonneg _) ha, ?_⟩
  rw [show x * u - y * v = x * (u - v) + v * (x - y) by ring, add_mul, mul_assoc, mul_assoc]
  refine (norm_add_le _ _).trans ?_
  rw [norm_mul, norm_mul]
  have hb := (norm_nonneg v).trans k.right
  exact add_le_add (mul_le_mul h.left k.change_le (norm_nonneg _) ha)
    (mul_le_mul k.right h.change_le (norm_nonneg _) hb)

private theorem sq (h : PairBound δ A L x y) :
    PairBound δ (A ^ 2) (2 * A * L) (x ^ 2) (y ^ 2) := by
  rw [pow_two, pow_two, pow_two, show 2 * A * L = A * L + A * L by ring]
  exact h.mul h

private theorem inv_lower {d : ℝ} (hd : 0 < d) (hx : d ≤ ‖x‖) (hy : d ≤ ‖y‖)
    (he : ‖x - y‖ ≤ δ) : PairBound δ d⁻¹ (1 / d ^ 2) x⁻¹ y⁻¹ := by
  refine ⟨by rw [norm_inv]; exact inv_anti₀ hd hx, by rw [norm_inv]; exact inv_anti₀ hd hy, ?_⟩
  rw [inv_sub_inv (norm_pos_iff.mp (hd.trans_le hx)) (norm_pos_iff.mp (hd.trans_le hy)),
    norm_div, norm_mul, norm_sub_rev, div_mul_eq_mul_div, one_mul]
  exact div_le_div₀ ((norm_nonneg _).trans he) he (pow_pos hd 2)
    (by rw [pow_two]; exact mul_le_mul hx hy hd.le (norm_nonneg _))

end PairBound

theorem poleField_lipschitz {a t : ℂ} {v w : ℂ × ℂ} {A T Q P : ℝ}
    (ha : ‖a‖ ≤ A) (ht : ‖t‖ ≤ T)
    (hq : ‖v.1‖ ≤ Q) (hp : ‖v.2‖ ≤ P) (hq' : ‖w.1‖ ≤ Q) (hp' : ‖w.2‖ ≤ P) :
    ‖poleField a t v - poleField a t w‖ ≤ poleLipschitz A T Q P * ‖v - w‖ := by
  let δ := ‖v - w‖
  have q : PairBound δ Q 1 v.1 w.1 := ⟨hq, hq', by rw [one_mul]; exact norm_fst_le (v - w)⟩
  have p : PairBound δ P 1 v.2 w.2 := ⟨hp, hp', by rw [one_mul]; exact norm_snd_le (v - w)⟩
  have a₀ := PairBound.const δ ha
  have t₀ := PairBound.const δ ht
  have h₂ := PairBound.const δ (show ‖(2 : ℂ)‖ ≤ 2 by norm_num)
  have h₄ := PairBound.const δ (show ‖(4 : ℂ)‖ ≤ 4 by norm_num)
  have h₁₂ := PairBound.const δ (show ‖(12 : ℂ)‖ ≤ 12 by norm_num)
  have hB := ((a₀.mul t₀).add (a₀.mul q)).add ((h₄.mul q.sq).mul p)
  have hD := ((a₀.mul t₀).add ((h₂.mul a₀).mul q)).add ((h₁₂.mul q.sq).mul p)
  have q₄ : PairBound δ (Q ^ 4) (4 * Q ^ 3) (v.1 ^ 4) (w.1 ^ 4) := by
    convert q.sq.sq using 1 <;> ring
  unfold poleLipschitz
  dsimp only
  rw [max_mul_of_nonneg _ _ (norm_nonneg _)]
  apply norm_prod_le_iff.mpr
  constructor
  · apply le_max_of_le_left
    simp only [poleField, Prod.fst_sub, add_sub_add_left_eq_sub, ← sub_div, norm_div]
    rw [show ‖(4 : ℂ)‖ = 4 by norm_num]
    refine (div_le_div_of_nonneg_right (q₄.mul hB).change_le (by norm_num : (0 : ℝ) ≤ 4)).trans ?_
    dsimp [δ]
    exact le_of_eq (by ring)
  · apply le_max_of_le_right
    simp only [poleField, Prod.snd_sub, ← sub_div, norm_div]
    rw [show ‖(16 : ℂ)‖ = 16 by norm_num]
    refine (div_le_div_of_nonneg_right ((q.neg.mul hD).mul hB).change_le
      (by norm_num : (0 : ℝ) ≤ 16)).trans ?_
    dsimp [δ]
    exact le_of_eq (by ring)

/-- The state-to-data map near a regular germ. The lower bound on both
endpoint denominators suffices, even if the line between them crosses zero. -/
theorem poleValue_lipschitz {v w : ℂ × ℂ} {d : ℝ} (hd : 0 < d)
    (hv : d ≤ ‖v.1‖) (hw : d ≤ ‖w.1‖) :
    ‖poleValue v - poleValue w‖ ≤ 2 / d ^ 3 * ‖v - w‖ := by
  have B := PairBound.inv_lower hd hv hw (norm_fst_le (v - w))
  simp only [poleValue, one_div, ← inv_pow]
  exact B.sq.change_le.trans (le_of_eq (by field_simp))

/-- The cost of the transition from one sign of the inverse square root to the other. -/
def poleSwitchLipschitz (A T d : ℝ) : ℝ := 1 + 12 / d ^ 7 + A * T / d ^ 3

theorem poleSwitch_lipschitz {a t : ℂ} {v w : ℂ × ℂ} {A T d : ℝ} (hd : 0 < d)
    (ha : ‖a‖ ≤ A) (ht : ‖t‖ ≤ T) (hv : d ≤ ‖v.1‖) (hw : d ≤ ‖w.1‖) :
    ‖poleSwitch a t v - poleSwitch a t w‖ ≤ poleSwitchLipschitz A T d * ‖v - w‖ := by
  have hA := (norm_nonneg _).trans ha
  have hT := (norm_nonneg _).trans ht
  apply norm_prod_le_iff.mpr
  constructor
  · rw [Prod.fst_sub, poleSwitch_fst, poleSwitch_fst, neg_sub_neg, norm_sub_rev]
    refine (norm_fst_le (v - w)).trans (le_mul_of_one_le_left (norm_nonneg _) ?_)
    unfold poleSwitchLipschitz
    exact (le_add_of_nonneg_right (by positivity)).trans (le_add_of_nonneg_right (by positivity))
  · let δ := ‖v - w‖
    have B := PairBound.inv_lower hd hv hw (norm_fst_le (v - w))
    have h₆ : PairBound δ (d⁻¹ ^ 6) (6 / d ^ 7) ((v.1)⁻¹ ^ 6) ((w.1)⁻¹ ^ 6) := by
      convert (B.sq.mul B).sq using 1 <;> first | ring1 | (field_simp; ring)
    have h₂ := PairBound.const δ (show ‖(-2 : ℂ)‖ ≤ 2 by norm_num)
    have hAt : ‖a * t / 2‖ ≤ A * T / 2 := by
      rw [norm_div, norm_mul, show ‖(2 : ℂ)‖ = 2 by norm_num]
      exact div_le_div_of_nonneg_right (mul_le_mul ha ht (norm_nonneg _) hA) zero_le_two
    have p : PairBound δ (max ‖v.2‖ ‖w.2‖) 1 v.2 w.2 :=
      ⟨le_max_left _ _, le_max_right _ _, by rw [one_mul]; exact norm_snd_le (v - w)⟩
    have num := ((h₂.mul h₆).add ((PairBound.const δ hAt).neg.mul B.sq)).add p.neg
    have ident (x : ℂ × ℂ) : (poleSwitch a t x).2 =
        -2 * (x.1⁻¹ ^ 6) + -(a * t / 2) * (x.1⁻¹ ^ 2) + -x.2 := by
      simp only [poleSwitch, div_eq_mul_inv, mul_inv, inv_pow]
      ring
    rw [Prod.snd_sub, ident, ident]
    refine num.change_le.trans (le_of_eq ?_)
    unfold poleSwitchLipschitz
    dsimp [δ]
    field_simp
    ring

/-- Turn an enclosure relative to the proposed germ into the lower bound used in
the value and transition estimates. -/
theorem poleCoord_lower {v w : ℂ × ℂ} {e d : ℝ}
    (h : ‖v - w‖ ≤ e) (hw : d + e ≤ ‖w.1‖) : d ≤ ‖v.1‖ := by
  have hv : ‖v.1 - w.1‖ ≤ e := (norm_fst_le (v - w)).trans h
  have he := norm_sub_norm_le w.1 v.1
  rw [norm_sub_rev] at he
  exact sub_nonpos.mp (by linarith)

end PadeTaylor.Validated
