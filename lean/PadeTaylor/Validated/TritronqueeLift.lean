module

public import PadeTaylor.Validated.TritronqueeRight
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring

/-! # Move the weak tail to any fixed height -/

@[expose] public section
open Complex Filter Set
open scoped Topology
noncomputable section
namespace PadeTaylor.Validated.Tritronquee.Boutroux

variable {b : Scale} {u : ℂ → ℂ} {t : ℂ}

variable {s : Direction} {A y w z Q₀ : ℝ}

private theorem geometry (s : Direction) (hw : 0 < -w) (hz : 0 ≤ z) (hz' : z ≤ -w) :
    q (across s 0 w) ≤ q (across s z w) ∧ q (across s z w) ≤ 2*q (across s 0 w) := by
  have a : across s 0 w ∈ slitPlane := line_slit _ (.inl hw)
  have b : across s z w ∈ slitPlane := line_slit _ (.inl hw)
  have he := q_sq a
  have hf := q_sq b
  rw [norm_across] at he hf
  have h0 : r 0 w = -w := by
    unfold r
    rw [zero_pow (by decide : 2 ≠ 0),add_zero,Real.sqrt_sq_eq_abs,abs_of_neg (by linarith)]
  rw [h0] at he
  have lo : -w ≤ r z w := (neg_le_abs _).trans (r_abs _ _)
  have hi : r z w ≤ 4*(-w) := by nlinarith [r_sq z w]
  constructor <;> nlinarith [q_pos (across s 0 w),q_pos (across s z w)]

private theorem slow (h0 : 1 ≤ Q₀) (h1 : Q₀ ≤ q t)
    (he : ‖E b u t‖ ≤ 1) : ‖F b u t‖ < 2*‖E b u t‖ + 1/Q₀^3 := by
  have hq := h0.trans h1
  have hE := norm_nonneg (E b u t)
  have hd : ‖D b u t‖ ≤ ‖E b u t‖ := le_max_left _ _
  refine F_le.trans_lt (lt_of_le_of_lt (add_le_add_right (N_le hd) _) ?_)
  have ha : ‖E b u t‖/(4*q t^4) ≤ ‖E b u t‖/(4*1^4) := by gcongr
  have hb : ‖E b u t‖^2/(2*q t) ≤ ‖E b u t‖^2/(2*1) := by gcongr
  have hc : 392/(625*q t^7) < 1/Q₀^3 := by
    have hg : Q₀^3 ≤ q t^7 := (show Q₀^3 ≤ q t^3 by gcongr).trans
      (pow_le_pow_right₀ hq (by decide))
    apply (div_lt_div_iff₀ (by positivity) (by positivity)).mpr
    nlinarith [show 0 < Q₀^3 by positivity]
  nlinarith

private def B (A Q₀ z : ℝ) := (A+1)*Real.exp (3*z)/Q₀^3

private theorem lift (h : Tritronquee u) (ha : 0 ≤ A) (hy : 0 ≤ y)
    (hw : 0 < -w) (hy' : y ≤ -w) (hq : 1 ≤ q (across s 0 w))
    (hcap : (A+1)*Real.exp (3*y) < q (across s 0 w)^3)
    (init : safe b u (across s 0 w) (A/q (across s 0 w)^3)) :
    safe b u (across s y w) (B A (q (across s 0 w)) y) := by
  let a := q (across s 0 w)
  have h0 : 1 ≤ a := hq
  have hd (z : ℝ) (_ : z ∈ Icc 0 y) : HasDerivAt (B A a) (3*B A a z) z := by
    convert ((((hasDerivAt_id' z).const_mul 3).exp.const_mul (A+1)).div_const (a^3)) using 1
    · rfl
    · unfold B
      ring
  have hc (z : ℝ) (hz : z ∈ Icc 0 y) : B A a z < 1 := by
    unfold B
    rw [div_lt_iff₀ (by positivity : 0 < a^3),one_mul]
    exact lt_of_le_of_lt (by gcongr; exact hz.2) hcap
  have start : safe b u (line s (-w) 0) (B A a 0) := by
    refine ⟨init.1,init.2.trans ?_⟩
    simp only [B,mul_zero,Real.exp_zero,mul_one,a]
    exact div_le_div_of_nonneg_right (by linarith) (pow_nonneg (q_pos _).le _)
  refine fence h s.unit.le hy (fun z _ ↦ line_y s (-w) z) hd
    (fun z _ ↦ line_slit s (.inl hw)) hc start ?_
  intro z hz he
  refine (slow hq (geometry s hw hz.1 (hz.2.trans hy')).1 (he.le.trans (hc z hz).le)).trans_le ?_
  change ‖E b u (across s z w)‖ = B A a z at he
  rw [he]
  have hl : 1 / a^3 ≤ B A a z := by
    apply div_le_div_of_nonneg_right _ (by positivity)
    apply one_le_mul_of_one_le_of_one_le (by linarith)
    exact Real.one_le_exp_iff.mpr (by linarith [hz.1])
  change 2 * B A a z + 1/a^3 ≤ _
  linarith

theorem weak_of_axis (h : Tritronquee u) (ha : weak s b u 0) (hy : 0 ≤ y) :
    weak s b u y := by
  obtain ⟨A,hA,h0⟩ := ha
  refine ⟨8*((A+1)*Real.exp (3*y)),by positivity,?_⟩
  have lim := q_far s 0
  have lim3 := (tendsto_pow_atTop (by decide : 3 ≠ 0)).comp lim
  filter_upwards [h0,eventually_lt_atBot (-y),lim.eventually (eventually_ge_atTop 1),
    lim3.eventually (eventually_gt_atTop ((A+1)*Real.exp (3*y)))] with w hi hw hq hcap
  have he := lift h hA hy (by linarith) (by linarith) hq hcap hi
  refine ⟨he.1,he.2.trans ?_⟩
  have hp := q_pos (across s y w)
  have hh := (geometry s (z := y) (w := w) (by linarith) hy (by linarith)).2
  unfold B
  rw [show 8*((A+1)*Real.exp (3*y))/q (across s y w)^3 =
    (A+1)*Real.exp (3*y)/(q (across s y w)/2)^3 by ring]
  gcongr
  linarith

end PadeTaylor.Validated.Tritronquee.Boutroux
