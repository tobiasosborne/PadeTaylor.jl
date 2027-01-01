module

public import PadeTaylor.Validated.TritronqueeOrigin
import Mathlib.Tactic.FieldSimp

/-! # The real arc on which the tritronquée changes sign -/

@[expose] public section
open Set Polynomial
noncomputable section

namespace PadeTaylor.Validated.Tritronquee
open Packed

structure Negative where
  p : List ℤ
  q : List ℤ

namespace Negative
open RealRow
variable (c : Negative)

def z (t : ℝ) := 3*(t-1)/4
def m (t : ℝ) := val (poly c.p) t / D
def w (t : ℝ) := 4*val (poly c.q) t / (3*D)
def radius (t : ℝ) := ((17-t)/16)^192/10^49

def check : Bool :=
  let p := Pack.jet (B := b) c.p
  let q := Pack.jet (B := b) c.q
  let d : Pack b := .C D
  (p.2-q.1).check 0 &&
    (Pack.C 64*d*q.2 - Pack.C 216*p.1^2 +
      Pack.C 27*d^2*(Pack.X-Pack.C 1)).check (10^116) &&
    decide (p.1.weight ≤ 2*D)

variable {c} {t : ℝ}

theorem correct (hc : c.check = true) (ht : |t| ≤ 1) :
    val (derivative (poly c.p)) t = val (poly c.q) t ∧
    |64*(D:ℝ)*val (derivative (poly c.q)) t - 216*val (poly c.p) t^2 +
      27*(D:ℝ)^2*(t-1)| ≤ 10^116 ∧ |c.m t| ≤ 2 := by
  have p := Represents.jet (B := b) c.p
  have q := Represents.jet (B := b) c.q
  have d := Represents.C (B := b) D
  have r := ((((Represents.C 64).mul d).mul q.2).sub ((Represents.C 216).mul (p.1.pow 2))).add
    (((Represents.C 27).mul (d.pow 2)).mul (Represents.X.sub (Represents.C 1)))
  simp only [check, Bool.and_eq_true, decide_eq_true_eq] at hc
  have h := val_zero (p.2.sub q.1) hc.1.1 ht
  have g := (val_bound _ ht).trans (Nat.cast_le.mpr (r.mass_le hc.1.2))
  refine ⟨?_,?_,?_⟩
  · simpa [val,sub_eq_zero] using h
  · norm_num [val,eval₂_pow,D] at g ⊢
    exact g
  · have u := (val_bound _ ht).trans (Nat.cast_le.mpr (p.1.weight.trans hc.2))
    have hd : (0:ℝ) < D := by norm_num [D]
    rw [m,abs_div,abs_of_pos hd,div_le_iff₀ hd]
    simpa using u

theorem radius_bounds (ht : |t| ≤ 1) : 1/10^49 ≤ radius t ∧ radius t ≤ 1/10^39 := by
  have h := abs_le.mp ht
  have hl : (1:ℝ) ≤ (17-t)/16 := by linarith
  have hu : (17-t)/16 ≤ 9/8 := by linarith
  unfold radius
  constructor
  · exact div_le_div_of_nonneg_right (one_le_pow₀ hl) (by norm_num)
  · exact (div_le_div_of_nonneg_right (pow_le_pow_left₀ (by linarith) hu 192)
      (by norm_num : (0:ℝ) ≤ 10^49)).trans (by norm_num)

theorem dr (ht : |t| ≤ 1) :
    HasDerivAt radius (-(192/(17-t))*radius t) t := by
  have h : 0 < 17-t := by linarith [(abs_le.mp ht).2]
  unfold radius
  convert ((((hasDerivAt_id' t).const_sub 17).div_const 16).pow 192).div_const (10^49) using 1
  norm_num only [Nat.cast_ofNat,Nat.reduceSub]
  rw [show (192:ℕ) = 191+1 by rfl, pow_succ]
  field_simp

private theorem inward {x y m R d B : ℝ}
    (hm : |m| ≤ 2) (hr : 1/10^49 ≤ R) (hu : R ≤ 1/10^39)
    (hd : |d| ≤ 1/10^52) (hb : B ≤ -10*R) (he : y^2+x^2-R^2 = 0) :
    0 < (3/4)*(1+12*m)*(2*x*y) + 2*y*((9/2)*x^2-d)-2*R*B := by
  have hp : 0 < R := by linarith
  have hy : |y| ≤ R := by
    rw [← sq_le_sq₀ (abs_nonneg _) hp.le,sq_abs]
    linarith [sq_nonneg x]
  have hx : |2*x*y| ≤ R^2 := by
    rw [abs_le]
    constructor <;> nlinarith [sq_nonneg (x-y),sq_nonneg (x+y)]
  have hw : |1+12*m| ≤ 25 := by rw [abs_le] at *; constructor <;> linarith
  have ht := mul_le_mul hw hx (abs_nonneg _) (by norm_num)
  have hz : |(9/2)*x^2-d| ≤ R/4 := by
    have hh := mul_le_mul_of_nonneg_right hu hp.le
    rw [abs_le] at hd ⊢
    constructor <;> nlinarith [sq_nonneg y,sq_nonneg x]
  have hv := mul_le_mul hy hz (abs_nonneg _) hp.le
  rw [← abs_mul,abs_le] at ht hv
  linarith [mul_le_mul_of_nonneg_left hb hp.le,sq_pos_of_pos hp]

def err (c : Negative) (u : ℂ → ℂ) (t : ℝ) :=
  (v u (z t)-c.w t)^2 + (y u (z t)-c.m t)^2 - radius t^2

theorem dz (t : ℝ) : HasDerivAt z (3/4) t := by
  convert (((hasDerivAt_id' t).sub_const 1).const_mul 3).div_const 4 using 1
  all_goals first | rfl | norm_num

theorem deriv_err {u : ℂ → ℂ} (H : Tritronquee u) (hc : c.check = true)
    (ht : |t| ≤ 1) (ha : reg u (z t)) :
    ∃ B, HasDerivAt (c.err u) B t ∧ (c.err u t = 0 → 0 < B) := by
  obtain ⟨eq,h,hm⟩ := correct hc ht
  let d := (64*(D:ℝ)*val (derivative (poly c.q)) t - 216*val (poly c.p) t^2 +
    27*(D:ℝ)^2*(t-1))/(48*(D:ℝ)^2)
  have hD : (0:ℝ) < D := by norm_num [D]
  have hd : |d| ≤ 1/10^52 := by
    unfold d
    rw [abs_div,abs_of_pos (by positivity : 0 < 48*(D:ℝ)^2),div_le_iff₀ (by positivity)]
    exact h.trans (by norm_num [D])
  have dm : HasDerivAt c.m (3/4*c.w t) t := by
    unfold m w
    convert (val_deriv (poly c.p) t).div_const (D:ℝ) using 1
    rw [eq]
    ring
  have dw : HasDerivAt c.w (3/4*(6*c.m t^2-z t)+d) t := by
    unfold m w z
    convert ((val_deriv (poly c.q) t).const_mul 4).div_const (3*(D:ℝ)) using 1
    unfold d
    field_simp
    ring
  let x := y u (z t)-c.m t
  let y' := v u (z t)-c.w t
  let B := -(192/(17-t))*radius t
  refine ⟨(3/4)*(1+12*c.m t)*(2*x*y') + 2*y'*((9/2)*x^2-d)-2*radius t*B,?_,?_⟩
  · have a := ((dy ha).comp t (dz t)).sub dm
    have b := ((H.dv ha).comp t (dz t)).sub dw
    unfold err
    convert ((b.pow 2).add (a.pow 2)).sub ((dr ht).pow 2) using 1
    all_goals try rfl
    dsimp [x,y',B]
    ring
  · obtain ⟨hr,hu⟩ := radius_bounds ht
    apply inward hm hr hu hd
    have h' := abs_le.mp ht
    have hv : 10 ≤ 192/(17-t) := by rw [le_div_iff₀ (by linarith)]; linarith
    exact mul_le_mul_of_nonneg_right (neg_le_neg hv) (by linarith)

variable {Y V : ℤ}

def start (c : Negative) (Y V : ℤ) : Prop :=
  |c.p.sum-Y*10^36| ≤ 10^36 ∧ |4*c.q.sum-3*V*10^36| ≤ 3*10^36

instance (c : Negative) (Y V : ℤ) : Decidable (c.start Y V) := by unfold start; infer_instance

theorem arc (h : TritronqueeOrigin Y V) (hc : c.check = true) (hi : c.start Y V)
    {u : ℂ → ℂ} (H : Tritronquee u) :
    (∀ x ≥ -(3:ℝ)/2, reg u x) ∧
    |y u (-3/2) - (alternate c.p:ℝ)/D| ≤ 1/10^39 ∧
    |v u (-3/2) - 4*(alternate c.q:ℝ)/(3*D)| ≤ 1/10^39 := by
  obtain ⟨hr,hy,hv⟩ := h u H
  have ha := hr 0 le_rfl
  rw [← Complex.ofReal_zero,H.y_real ha,
      show (Y:ℂ)/10^50 = ((Y/(10:ℝ)^50:ℝ):ℂ) by push_cast; rfl,
      ← Complex.ofReal_sub,Complex.norm_real,Real.norm_eq_abs] at hy
  rw [← Complex.ofReal_zero,H.v_real ha,
      show (V:ℂ)/10^50 = ((V/(10:ℝ)^50:ℝ):ℂ) by push_cast; rfl,
      ← Complex.ofReal_sub,Complex.norm_real,Real.norm_eq_abs] at hv
  have hp : |(c.p.sum:ℝ)-Y*10^36| ≤ 10^36 := by exact_mod_cast hi.1
  have hq : |4*(c.q.sum:ℝ)-3*V*10^36| ≤ 3*10^36 := by exact_mod_cast hi.2
  have hs : |y u 0 - c.m 1| ≤ 2/10^50 := by
    rw [m,val_one,abs_le]
    rw [abs_le] at hy hp
    simp only [D,Nat.cast_pow,Nat.cast_ofNat]
    constructor <;> linarith
  have ht : |v u 0 - c.w 1| ≤ 2/10^50 := by
    rw [w,val_one,abs_le]
    rw [abs_le] at hv hq
    simp only [D,Nat.cast_pow,Nat.cast_ofNat]
    constructor <;> linarith
  have initial : reg u (z 1) ∧ c.err u 1 ≤ 0 := by
    have hs' := pow_le_pow_left₀ (abs_nonneg _) hs 2
    have ht' := pow_le_pow_left₀ (abs_nonneg _) ht 2
    rw [sq_abs] at hs' ht'
    unfold err
    rw [show z 1 = 0 by norm_num [z],show radius 1 = 1/10^49 by norm_num [radius]]
    exact ⟨ha,by linarith⟩
  have bound {t : ℝ} (ht : |t| ≤ 1) (he : c.err u t ≤ 0) :
      |y u (z t)-c.m t| ≤ 1/10^39 ∧ |v u (z t)-c.w t| ≤ 1/10^39 := by
    obtain ⟨hl,hu⟩ := radius_bounds ht
    have hsq := pow_le_pow_left₀ (by linarith : 0 ≤ radius t) hu 2
    unfold err at he
    constructor <;> rw [← sq_le_sq₀ (abs_nonneg _) (by norm_num), sq_abs] <;>
      linarith [sq_nonneg (y u (z t)-c.m t),sq_nonneg (v u (z t)-c.w t)]
  have along : ∀ t ∈ Icc (-1:ℝ) 1, reg u (z t) ∧ c.err u t ≤ 0 := by
    refine H.barrier (M := fun _ ↦ 3) (fun t _ ↦ ⟨_,by norm_num,dz t⟩)
      (fun _ _ ↦ continuousAt_const) ?_ ?_ ?_ initial
    · intro t h' _ he
      have h₁ := (bound (abs_le.mpr h') he).1
      have h₂ := (correct hc (abs_le.mpr h')).2.2
      rw [abs_le] at *
      constructor <;> linarith
    · intro t h' ha'
      obtain ⟨_,hd,_⟩ := deriv_err H hc (abs_le.mpr h') ha'
      exact hd.continuousAt
    · intro t h' ha' he
      obtain ⟨_,hd,hp'⟩ := deriv_err H hc (abs_le.mpr h') ha'
      rw [hd.deriv]
      exact hp' he
  constructor
  · intro x hx
    by_cases h0 : 0 ≤ x
    · exact hr x h0
    have hz : z (4*x/3+1) = x := by unfold z; ring
    exact hz ▸ (along (4*x/3+1) ⟨by linarith, by linarith⟩).1
  have e := bound (t := -1) (by norm_num) (along (-1) ⟨le_rfl,by norm_num⟩).2
  rwa [show z (-1) = -3/2 by norm_num [z],m,w,val_neg_one,val_neg_one] at e

end Negative
end PadeTaylor.Validated.Tritronquee
