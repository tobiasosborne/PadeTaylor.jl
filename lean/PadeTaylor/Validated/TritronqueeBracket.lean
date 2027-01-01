module

public import PadeTaylor.Validated.TritronqueeLaurent
import Mathlib.Tactic.FieldSimp

/-! # Exact signed inequalities at the regular end of the Laurent barriers -/

@[expose] public section
open Set
noncomputable section

namespace PadeTaylor.Validated.Tritronquee.Laurent
open Packed RealRow

abbrev N : ℤ := 884168769568816639299145852449
def good (c : Laurent) (a : Negative) (k : ℤ) : Prop :=
  (k = 1 ∨ k = -1) ∧ c.n = N-k ∧
  10^47*c.n^2*10^60 <
    k*(10^206+c.n^4*c.p.sum - c.n^2*10^60*alternate a.p) ∧
  3*10^47*c.n^3*10^30 <
    k*(4*alternate a.q*c.n^3*10^30 + 6*10^206 - 3*c.n^4*(2*c.p.sum+c.q.sum))

instance (c : Laurent) (a : Negative) (k : ℤ) : Decidable (c.good a k) := by
  unfold good; infer_instance

variable {c : Laurent} {a : Negative} {k : ℤ}

theorem size (h : c.good a k) : 0 < c.r ∧ c.r ≤ 1 := by
  rcases h.1 with h'|h' <;> norm_num [r,h.2.1,h',N]

theorem signed (h : c.good a k) (hc : c.check = true) {t : ℝ} (ht : t ∈ Ioc (0:ℝ) 1) :
    0 ≤ k*c.defect t := by
  have d := (correct hc (t := t) (abs_le.mpr ⟨by linarith [ht.1],ht.2⟩)).2.2
  rw [abs_le] at d
  rcases h.1 with h'|h' <;> norm_num [r,h.2.1,h',N,J] at d ⊢ <;> linarith

theorem positive (h : c.good a k) (hc : c.check = true) {t : ℝ} (ht : t ∈ Ioc (0:ℝ) 1) :
    1/(c.r*t)^2 - 1/2 ≤ c.Y t ∧ 0 < c.Y t := by
  have d := (correct hc (t := t) (abs_le.mpr ⟨by linarith [ht.1],ht.2⟩)).2.1
  obtain ⟨hr,hu⟩ := size h
  have hp := mul_pos hr ht.1
  have hb := pow_le_one₀ hp.le ((mul_le_of_le_one_left ht.1.le hu).trans ht.2) (n:=2)
  have he := mul_le_of_le_one_left (abs_nonneg (val (poly c.p) t)) hb
  have hh : -(D:ℝ)/2 ≤ (c.r*t)^2*val (poly c.p) t := by
    have e := (mul_le_mul_of_nonneg_left (neg_le_abs (val (poly c.p) t)) (sq_nonneg (c.r*t))).trans he
    rw [mul_neg] at e
    rw [neg_div,neg_le]
    exact e.trans ((le_div_iff₀' (by norm_num : (0:ℝ) < 2)).mpr d)
  have hh' : -(1:ℝ)/2 ≤ (c.r*t)^2*val (poly c.p) t / D := by
    rw [le_div_iff₀ (by norm_num [D] : (0:ℝ) < D)]
    linarith
  have hi : 1 ≤ 1/(c.r*t)^2 := by rw [le_div_iff₀ (by positivity)]; simpa only [one_mul] using hb
  unfold Y
  constructor <;> linarith

theorem start (h : c.good a k) {y v : ℝ}
    (hy : |y-(alternate a.p:ℝ)/D| ≤ 1/10^39)
    (hv : |v-4*(alternate a.q:ℝ)/(3*D)| ≤ 1/10^39) :
    0 < k*(c.Y 1-y) ∧ 0 < k*(v-c.V 1) := by
  have hn : (0:ℝ) < c.n := by
    rcases h.1 with h'|h' <;> norm_num [h.2.1,h',N]
  have h₁ : 10^47*(c.n:ℝ)^2*10^60 <
      k*(10^206+(c.n:ℝ)^4*c.p.sum-(c.n:ℝ)^2*10^60*alternate a.p) := by
    exact_mod_cast h.2.2.1
  have h₂ : 3*10^47*(c.n:ℝ)^3*10^30 <
      k*(4*(alternate a.q:ℝ)*c.n^3*10^30+6*10^206-3*(c.n:ℝ)^4*(2*c.p.sum+c.q.sum)) := by
    exact_mod_cast h.2.2.2
  have b₁ : 1/10^39 < k*(c.Y 1-(alternate a.p:ℝ)/D) := by
    rw [Y,r,val_one]
    norm_num only [D,Nat.cast_pow,Nat.cast_ofNat,mul_one,one_mul]
    field_simp
    ring_nf at h₁ h₂ ⊢
    linarith
  have b₂ : 1/10^39 < k*(4*(alternate a.q:ℝ)/(3*D)-c.V 1) := by
    rw [V,r,val_one,val_one]
    norm_num only [D,Nat.cast_pow,Nat.cast_ofNat,mul_one,one_mul]
    field_simp
    ring_nf at h₁ h₂ ⊢
    linarith
  rw [abs_le] at hy hv
  rcases h.1 with h'|h' <;> rw [h'] at b₁ b₂ ⊢ <;> norm_num at b₁ b₂ ⊢ <;>
    constructor <;> linarith

end PadeTaylor.Validated.Tritronquee.Laurent
