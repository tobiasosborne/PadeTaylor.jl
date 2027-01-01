module

public import PadeTaylor.Validated.TritronqueePolynomial
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.LinearCombination

/-!
# An inverse-power certificate on the whole half-ray z ≥ 75/2

The variable s=(5/(2r))⁵ runs from 1 down to zero. A checked
polynomial identity factors s^(n+1) out of the residual. Its
vanishing at infinity at that order is essential to attaching a
barrier of size 10⁻⁵⁴ sⁿ/r.
-/

@[expose] public section
open Set Polynomial
noncomputable section

namespace PadeTaylor.Validated.Tritronquee.Expansion
open Packed

def S (r : ℝ) := 3125/(32*r^5)
def M (c : Expansion) (r : ℝ) := -(r*val c.P (S r))/c.D
def W (c : Expansion) (r : ℝ) := -val c.Q (S r)/(12*r*c.D)
def radius (c : Expansion) (r : ℝ) := (S r)^c.n/(10^54*r)
def defect (c : Expansion) (r : ℝ) :=
  (S r)^c.n*val (poly c.h) (S r)/(12*r^2*(c.D:ℝ)^2)

variable {r : ℝ} {c : Expansion} {b : ℕ}

theorem S_pos (hr : 5/2 ≤ r) : 0 < S r := by
  have : 0 < r := by linarith
  unfold S
  positivity

theorem S_le (hr : 5/2 ≤ r) : S r ≤ 1 := by
  have : 0 < r := by linarith
  rw [S, div_le_iff₀ (by positivity)]
  linarith [pow_le_pow_left₀ (by norm_num : (0:ℝ) ≤ 5/2) hr 5]

theorem S_identity (hr : 5/2 ≤ r) : S r * r^5 = 3125/32 := by
  have : 0 < r := by linarith
  unfold S
  field_simp

theorem S_deriv (hr : 5/2 ≤ r) : HasDerivAt S (-5*S r/r) r := by
  have : 0 < r := by linarith
  unfold S
  convert (hasDerivAt_const r (3125:ℝ)).div (((hasDerivAt_id' r).pow 5).const_mul 32)
    (by dsimp; positivity) using 1
  norm_num
  field_simp

theorem radius_deriv (hr : 5/2 ≤ r) :
    HasDerivAt c.radius (-(5*c.n+1)*c.radius r/r) r := by
  have : 0 < r := by linarith
  have hs := S_pos hr
  unfold radius
  convert ((S_deriv hr).pow c.n).div ((hasDerivAt_id' r).const_mul (10^54))
    (by dsimp; positivity) using 1
  dsimp
  cases h : c.n with
  | zero => norm_num; field_simp
  | succ n => simp only [Nat.succ_sub_one,Nat.cast_succ,pow_succ]; field_simp; ring

theorem M_deriv (hr : 5/2 ≤ r) (hc : c.check b = true) :
    HasDerivAt c.M (12*r*c.W r) r := by
  have hp : 0 < r := by linarith
  have h := (c.correct hc (by rw [abs_of_pos (S_pos hr)]; exact S_le hr)).1
  have d := (val_deriv c.P (S r)).comp r (S_deriv hr)
  unfold M W
  convert (((hasDerivAt_id' r).mul d).neg.div_const (c.D:ℝ)) using 1
  all_goals try rfl
  simp only [Function.comp_apply,one_mul]
  rw [← h]
  ring_nf
  field_simp
  ring

theorem W_deriv (hr : 5/2 ≤ r) (hc : c.check b = true) (hs : c.small b) :
    HasDerivAt c.W (12*r*(6*c.M r^2-ray r)+c.defect r) r := by
  have hp : 0 < r := by linarith
  have hd : (0:ℝ) < c.D := by exact_mod_cast hs.1
  have h := (c.correct hc (by rw [abs_of_pos (S_pos hr)]; exact S_le hr)).2
  have hh : (c.D:ℝ)*(val c.Q (S r)+5*S r*val (derivative c.Q) (S r)) -
      864*r^5*(val c.P (S r)^2-(c.D:ℝ)^2) = S r^c.n*val (poly c.h) (S r) := by
    apply mul_left_cancel₀ (S_pos hr).ne'
    linear_combination h - 864*(val c.P (S r)^2-(c.D:ℝ)^2)*(S_identity hr)
  have d := (val_deriv c.Q (S r)).comp r (S_deriv hr)
  unfold W
  convert d.neg.div (((hasDerivAt_id' r).const_mul 12).mul_const (c.D:ℝ))
    (by dsimp; positivity) using 1
  all_goals try rfl
  dsimp [M,ray,defect,Function.comp_def]
  rw [← hh]
  field_simp
  ring

theorem defect_bound (hr : 5/2 ≤ r) (hs : c.small b) : 4*r*|c.defect r| ≤ c.radius r := by
  have hp : 0 < r := by linarith
  have hd : (0:ℝ) < c.D := by exact_mod_cast hs.1
  have h := S_pos hr
  have hu := c.residual hs ⟨h.le,S_le hr⟩
  rw [defect, radius, abs_div, abs_mul, abs_of_pos (show 0 < S r^c.n by positivity),
    abs_of_pos (show 0 < 12*r^2*(c.D:ℝ)^2 by positivity)]
  field_simp
  nlinarith [sq_nonneg (c.D:ℝ)]

theorem approx_bounds (hr : 5/2 ≤ r) (hs : c.small b) :
    |c.M r+r| ≤ r*S r/2 ∧ |12*r*c.W r+1| ≤ S r/2 := by
  have hp : 0 < r := by linarith
  have hd : (0:ℝ) < c.D := by exact_mod_cast hs.1
  have p := c.deviation hs.2.1 ⟨(S_pos hr).le,S_le hr⟩
  have q := c.deviation hs.2.2.1 ⟨(S_pos hr).le,S_le hr⟩
  have em : c.M r + r = -(r*(val c.P (S r)-c.D))/c.D := by
    unfold M
    field_simp
    ring
  have ew : 12*r*c.W r + 1 = -(val c.Q (S r)-c.D)/c.D := by
    unfold W
    field_simp
    ring
  rw [em,ew,abs_div,abs_div,abs_neg,abs_neg,abs_mul,abs_of_pos hp,abs_of_pos hd,
      div_le_iff₀ hd,div_le_iff₀ hd]
  exact ⟨(mul_le_mul_of_nonneg_left p hp.le).trans_eq (by ring),q.trans_eq (by ring)⟩

theorem certified (hc : c.check b = true) (hs : c.small b) :
    Tail (5/2) c.M c.W c.radius := by
  refine ⟨by norm_num,?_,⟨50,?_⟩,?_⟩
  · intro r hr
    have hp : 0 < r := by linarith
    have h := S_pos hr
    obtain ⟨hu,hw⟩ := approx_bounds hr hs
    have hu' := abs_le.mp hu
    have hw' := abs_le.mp hw
    have h1 := mul_le_mul_of_nonneg_left (S_le hr) hp.le
    refine ⟨by linarith,by linarith,?_,?_,?_⟩
    · apply nonpos_of_mul_nonpos_right _ (show 0 < 12*r by positivity)
      linarith [S_le hr]
    · unfold radius
      positivity
    · unfold radius
      field_simp
      linarith [pow_le_one₀ h.le (S_le hr) (n := c.n)]
  · intro r hr
    have hp : 0 < r := by linarith
    obtain ⟨hu,hw⟩ := approx_bounds hr hs
    constructor
    · have h := mul_le_mul_of_nonneg_right hu (show 0 ≤ r^4 by positivity)
      linarith [S_identity hr]
    · have h := mul_le_mul_of_nonneg_right hw (show 0 ≤ r^5 by positivity)
      linarith [S_identity hr]
  · intro r hr
    refine ⟨M_deriv hr hc,_,_,W_deriv hr hc hs,radius_deriv hr,defect_bound hr hs,?_⟩
    have hp : 0 < r := by linarith
    have h := S_pos hr
    have hB : 0 < c.radius r := by unfold radius; positivity
    field_simp
    nlinarith [show 0 ≤ (c.n:ℝ)*c.radius r by positivity]

end PadeTaylor.Validated.Tritronquee.Expansion
