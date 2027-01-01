module

public import PadeTaylor.Validated.PainleveResidual
public import PadeTaylor.Validated.PoleCoordLipschitz
public import PadeTaylor.Validated.APosteriori
import Mathlib.Tactic.NormNum
import Mathlib.Analysis.Calculus.FDeriv.Mul
import Mathlib.Tactic.Positivity

/-! # From integer residuals to exact PI sections on overlapping discs -/

@[expose] public section

namespace PadeTaylor.Validated.PIBox
open Packed

def scale : ℕ := 10^100
def radix : ℕ := 2^4864
def limit : ℕ := 327680000000000 * scale^6 * 10^8

structure Budget where
  input : ℕ
  radius : ℕ
  Q : ℕ
  P : ℕ
  L : ℕ

namespace Row

def mass (cs : List ℤ) := (Pack.ofList (B := radix) cs).weight

def budgets (r : Row) (b : Budget) : Prop :=
  r.k ≤ 112 ∧
  1000 * (mass r.q + b.radius) ≤ b.Q * scale ∧
  1000 * (mass r.p + b.radius) ≤ b.P * scale ∧
  b.L ≤ 256 ∧
  (b.input + 10^8) * 256^16 ≤ b.radius * (256 - b.L)^16

instance (r : Row) (b : Budget) : Decidable (r.budgets b) := by unfold budgets; infer_instance

noncomputable section

def centre (r : Row) : ℂ := r.k/16
def approxAt (r : Row) (t : ℂ) := r.approx scale ((t-r.centre)/(1/8:ℂ))

def Local (r : Row) (b : Budget) (w : ℂ → ℂ × ℂ) : Prop :=
  PoleCoord (1/100000) (disc r.centre (1/8)) w ∧
  ∀ t ∈ disc r.centre (1/8), ‖w t - r.approxAt t‖ ≤ (b.radius:ℝ)/scale

theorem time_le {r : Row} (hk : r.k ≤ 112) {z : ℂ} (hz : ‖z‖ ≤ 1) :
    ‖r.centre + 1/8*z‖ ≤ 8 := by
  apply (norm_add_le _ _).trans
  unfold centre
  have hh : (r.k:ℝ) ≤ 112 := by exact_mod_cast hk
  rw [norm_div, Complex.norm_natCast, norm_mul]
  norm_num
  linarith

theorem component_bound (cs : List ℤ) {z y : ℂ} {n Q : ℕ}
    (h : 1000 * (mass cs + n) ≤ Q * scale) (hz : ‖z‖ ≤ 1)
    (hy : ‖y - eval cs z / scale‖ ≤ (n:ℝ) / scale) :
    ‖y‖ ≤ (Q:ℝ)/1000 := by
  have hs : (0:ℝ) < scale := by unfold scale; positivity
  have hx : ‖eval cs z‖ ≤ (mass cs:ℝ) := (Represents.ofList (B := radix) cs).weight_bound hz
  have he : 1000 * ((mass cs:ℝ) + n) ≤ Q * (scale:ℝ) := by exact_mod_cast h
  apply (norm_le_norm_sub_add y (eval cs z / scale)).trans
  rw [norm_div, Complex.norm_natCast]
  apply (add_le_add hy (div_le_div_of_nonneg_right hx hs.le)).trans
  rw [← add_div, div_le_div_iff₀ hs (by norm_num)]
  linarith

set_option maxHeartbeats 800000 in
theorem propagate {r : Row} {b : Budget} {Y : ℂ × ℂ}
    (hc : r.checkResidual radix scale limit = true) (hb : r.budgets b)
    (hl : poleLipschitz (1/100000) 8 (b.Q/1000) (b.P/1000) ≤ (b.L:ℝ)/2)
    (hy : ‖r.approx scale 0 - Y‖ ≤ (b.input:ℝ)/scale) :
    ∃ w, r.Local b w ∧ w r.centre = Y := by
  obtain ⟨hk,hq,hp,hL,hfit⟩ := hb
  have hs : 0 < scale := by unfold scale; positivity
  have hsc : (0:ℝ) < scale := by exact_mod_cast hs
  have hlip : ∀ z : ℂ, ‖z‖ < 1 → ∀ u v : ℂ × ℂ,
      ‖u - r.approx scale z‖ ≤ (b.radius:ℝ)/scale →
      ‖v - r.approx scale z‖ ≤ (b.radius:ℝ)/scale →
      ‖r.rhs z u - r.rhs z v‖ ≤ (b.L:ℝ)/16 * ‖u - v‖ := by
    intro z hz u v hu hv
    have ha : ‖(1/100000:ℂ)‖ ≤ (1/100000:ℝ) := by norm_num
    have h := poleField_lipschitz ha (time_le hk hz.le)
      (component_bound r.q hq hz.le ((norm_fst_le _).trans hu))
      (component_bound r.p hp hz.le ((norm_snd_le _).trans hu))
      (component_bound r.q hq hz.le ((norm_fst_le _).trans hv))
      (component_bound r.p hp hz.le ((norm_snd_le _).trans hv))
    unfold rhs
    rw [← smul_sub, norm_smul]
    apply (mul_le_mul_of_nonneg_left (h.trans (mul_le_mul_of_nonneg_right hl (norm_nonneg _)))
      (norm_nonneg (1/8:ℂ))).trans
    norm_num
    exact le_of_eq (by ring)
  have he : (b.input:ℝ)/scale + 10^8/scale ≤
      (b.radius:ℝ)/scale * (1-(b.L:ℝ)/16/16)^16 := by
    have hh : ((b.input:ℝ) + 10^8) * 256^16 ≤ b.radius * (256-(b.L:ℝ))^16 := by
      exact_mod_cast (show ((b.input:ℤ)+10^8)*256^16 ≤ b.radius*(256-(b.L:ℤ))^16 from by
        have := Int.ofNat_le.mpr hfit
        push_cast [Int.ofNat_sub hL] at this
        exact this)
    rw [show (1-(b.L:ℝ)/16/16) = (256-b.L)/256 by ring, div_pow, ← add_div,
      div_mul_div_comm, div_le_div_iff₀ hsc (by positivity)]
    simpa only [mul_assoc, mul_comm, mul_left_comm] using mul_le_mul_of_nonneg_right hh hsc.le
  have hd : (limit:ℝ)/(327680000000000*(scale:ℝ)^7) = 10^8/(scale:ℝ) := by
    unfold limit
    push_cast
    field_simp
    norm_num
  have hf : ∀ z : ℂ, ‖z‖ < 1 → ∀ u, ‖u - r.approx scale z‖ ≤ (b.radius:ℝ)/scale →
      DifferentiableAt ℂ (Function.uncurry r.rhs) (z,u) := by
    intro z _ u _
    have ht : AnalyticAt ℂ (fun x : ℂ × (ℂ × ℂ) ↦ r.centre + 1/8*x.1) (z,u) :=
      analyticAt_const.add (analyticAt_const.mul analyticAt_fst)
    exact (poleField_analytic_comp (1/100000) ht analyticAt_snd).differentiableAt.const_smul (1/8:ℂ)
  have hn : (b.L:ℝ) / 16 ≤ ↑(16:ℕ) := by
    have h : (b.L:ℝ) ≤ 256 := by exact_mod_cast hL
    norm_num
    linarith
  obtain ⟨y,h0,h⟩ := picard_pow 16 hf (fun z _ ↦ (r.approx_deriv scale z).differentiableAt)
    hy (fun z hz ↦ (residual_bound hs hc hz.le).trans_eq hd)
    hlip (by positivity) (by positivity) hn (by simpa using he)
  have eq := PoleCoord.of_step (a := 1/100000) (c := r.centre) (h := 1/8)
    (by norm_num) (fun z hz ↦ (h z hz).1) (fun z hz ↦ (h z hz).2.1)
  have hn8 : ‖(1/8:ℂ)‖ = 1/8 := by norm_num
  rw [hn8] at eq
  refine ⟨_, ⟨eq,fun t ht ↦ (h _ ?_).2.2⟩, by simpa using h0⟩
  rw [norm_div, hn8, div_lt_one (by norm_num), ← dist_eq_norm]
  exact ht

end
end Row
end PadeTaylor.Validated.PIBox
