module

public import PadeTaylor.Validated.TritronqueeCompactLink
public import PadeTaylor.Validated.TritronqueeSector
import Mathlib.Algebra.Order.Round
import Mathlib.Tactic.Linarith

/-! # The 375 cells and their reflections cover the sector to radius four -/

@[expose] public section
open Complex
open scoped ComplexConjugate
noncomputable section

namespace PadeTaylor.Validated.Tritronquee.Compact

def needed (i j : ℤ) := i^2+j^2 ≤ 280 ∧ 7*i+10*j ≥ -9
instance (i j : ℤ) : Decidable (needed i j) := by unfold needed; infer_instance

def Cell (i j : ℤ) : Prop :=
  needed i j → ∀ u, Tritronquee u → ∀ z : ℂ, ‖4*z-Row.embed (i,j)‖ ≤ 1 →
    AnalyticAt ℂ u z ∧ AnalyticAt ℂ u (conj z)

theorem skip {i j : ℤ} (h : ¬ needed i j) : Cell i j := fun ht ↦ (h ht).elim

theorem cell {r : Row} {n : ℕ} (a : r.valid n) : Cell r.i r.j := by
  intro _ u H z hz
  have b := a u H _ hz
  have e : Row.pt r.i r.j + (4*z-Row.embed (r.i,r.j))/4 = z := by
    unfold Row.pt Row.embed
    dsimp
    ring
  rw [e] at b
  exact ⟨b.1.1,b.2.1⟩

def Strip (j lo : ℤ) := ∀ i, lo ≤ i → i ≤ 16 → Cell i j
def Grid (lo : ℤ) := ∀ j, lo ≤ j → j ≤ 16 → Strip j (-16)

theorem stripEnd (j : ℤ) : Strip j 17 := by intro i a b; omega
theorem gridEnd : Grid 17 := by intro j a b; omega

theorem stripStep {i j : ℤ} (h : Cell i j) (tail : Strip j (i+1)) : Strip j i := by
  intro k a b
  rcases a.eq_or_lt with rfl | l
  · exact h
  · exact tail k (by omega) b

theorem gridStep {j : ℤ} (h : Strip j (-16)) (tail : Grid (j+1)) : Grid j := by
  intro k a b
  rcases a.eq_or_lt with rfl | l
  · exact h
  · exact tail k (by omega) b

private theorem angular {z : ℂ} (ha : |z.arg| < 4*Real.pi/5) :
    0 ≤ 7*z.re+10*|z.im| := by
  by_cases hx : 0 ≤ z.re
  · positivity
  have hn : z ≠ 0 := by intro eq; simp [eq] at hx
  have h := Real.cos_le_cos_of_nonneg_of_le_pi (abs_nonneg z.arg)
    (show 4*Real.pi/5 ≤ Real.pi by linarith [Real.pi_pos]) ha.le
  rw [show 4*Real.pi/5 = Real.pi-Real.pi/5 by ring,Real.cos_pi_sub,
    Real.cos_pi_div_five,Real.cos_abs,Complex.cos_arg hn] at h
  have hs : Real.sqrt 5 ≤ 56/25 := by
    nlinarith [Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 5),Real.sqrt_nonneg 5]
  have hc : -z.re ≤ 81/100*‖z‖ := by
    have hh : -(81/100) ≤ z.re/‖z‖ := by linarith
    linarith [(le_div_iff₀ (norm_pos_iff.mpr hn)).mp hh]
  have sq := pow_le_pow_left₀ (by linarith : 0 ≤ -z.re) hc 2
  by_contra! hbad
  have bad : 10*|z.im| < -7*z.re := by linarith
  have bad' := pow_lt_pow_left₀ bad (by positivity) (by decide : (2:ℕ) ≠ 0)
  rw [mul_pow, sq_abs] at bad'
  nlinarith [Complex.sq_norm_sub_sq_re z, sq_nonneg z.re]

private theorem choose_cell (z : ℂ) (hz : ‖z‖ ≤ 4) (hy : 0 ≤ z.im)
    (hc : 0 ≤ 7*z.re+10*z.im) :
    ∃ i j : ℤ, -16 ≤ i ∧ i ≤ 16 ∧ 0 ≤ j ∧ j ≤ 16 ∧ needed i j ∧
      ‖4*z-Row.embed (i,j)‖ ≤ 1 := by
  let i := round (4*z.re)
  let j := round (4*z.im)
  have ex : |4*z.re-(i:ℝ)| ≤ 1/2 := abs_sub_round _
  have ey : |4*z.im-(j:ℝ)| ≤ 1/2 := abs_sub_round _
  have hp : (-17:ℝ) < i ∧ (i:ℝ) < 17 ∧ (-1:ℝ) < j ∧ (j:ℝ) < 17 ∧
      (-9:ℝ) ≤ 7*i+10*j := by
    have a := abs_le.mp ex
    have b := abs_le.mp ey
    have c := abs_le.mp ((Complex.abs_re_le_norm z).trans hz)
    have d := abs_le.mp ((Complex.abs_im_le_norm z).trans hz)
    refine ⟨?_,?_,?_,?_,?_⟩ <;> linarith
  have hi : -17 < i ∧ i < 17 ∧ -1 < j ∧ j < 17 ∧ -9 ≤ 7*i+10*j := by exact_mod_cast hp
  let p := Row.embed (i,j)
  have px : p.re = i := by simp [p,Row.embed]
  have py : p.im = j := by simp [p,Row.embed]
  have eq (w : ℂ) : ‖w‖^2 = w.re^2 + w.im^2 := by linarith [Complex.sq_norm_sub_sq_re w]
  have e : ‖4*z-p‖ ≤ 71/100 := by
    have e' : ‖4*z-p‖^2 ≤ 1/2 := by
      rw [eq,sub_re,sub_im,px,py,show ((4:ℂ)*z).re = 4*z.re by norm_num,
        show ((4:ℂ)*z).im = 4*z.im by norm_num]
      have a := pow_le_pow_left₀ (abs_nonneg _) ex 2
      have b := pow_le_pow_left₀ (abs_nonneg _) ey 2
      rw [sq_abs] at a b
      linarith
    nlinarith [norm_nonneg (4*z-p)]
  have he : ‖p‖ ≤ 16+71/100 := by
    rw [norm_sub_rev] at e
    have f := norm_sub_norm_le p (4*z)
    rw [norm_mul,show ‖(4:ℂ)‖ = 4 by norm_num] at f
    linarith
  have hsq : (i:ℝ)^2+(j:ℝ)^2 ≤ 280 := by
    rw [← px,← py,← eq]
    exact (pow_le_pow_left₀ (norm_nonneg _) he 2).trans (by norm_num)
  exact ⟨i,j,by omega,by omega,by omega,by omega,⟨by exact_mod_cast hsq,hi.2.2.2.2⟩,
    e.trans (by norm_num)⟩

theorem compact (h : Grid 0) : ∀ u, Tritronquee u → ∀ z : ℂ, ‖z‖ ≤ 4 →
    |z.arg| < 4 * Real.pi / 5 → AnalyticAt ℂ u z := by
  intro u H z hz ha
  have hc := angular ha
  rcases le_total 0 z.im with hy | hy
  · rw [abs_of_nonneg hy] at hc
    obtain ⟨i,j,a,b,c,d,e,f⟩ := choose_cell z hz hy hc
    exact (h j c d i a b e u H z f).1
  · rw [abs_of_nonpos hy] at hc
    obtain ⟨i,j,a,b,c,d,e,f⟩ := choose_cell (conj z) (by simpa) (by simpa) (by simp; linarith)
    simpa using (h j c d i a b e u H (conj z) f).2

end PadeTaylor.Validated.Tritronquee.Compact
