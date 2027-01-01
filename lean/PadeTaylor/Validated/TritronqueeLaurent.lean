module

public import PadeTaylor.Validated.TritronqueeNegative
import Mathlib.Tactic.FieldSimp

/-! # Two Laurent polynomials bounding the first pole

In the coordinate s = r t = z + 3/2 + r each barrier takes the form
1/s² + s² P(t)/D. Use the same polynomial for the approximation and
its derivatives. Clearing negative powers leaves a polynomial residual
whose constant term moves with the proposed pole position.
-/

@[expose] public section
open Set Polynomial
noncomputable section

namespace PadeTaylor.Validated.Tritronquee
open Packed

structure Laurent where
  n : ℤ
  p : List ℤ
  q : List ℤ

namespace Laurent
open RealRow
abbrev J : ℤ := 238416876956881663929914585244876719041040881473785
abbrev B : ℕ := 2^2060

variable (c : Laurent)
def r : ℝ := c.n / (10:ℝ)^30
def z (t : ℝ) := c.r*t - (3/2+c.r)
def Y (t : ℝ) := 1/(c.r*t)^2 + (c.r*t)^2*val (poly c.p) t / D
def V (t : ℝ) := -2/(c.r*t)^3 + c.r*t*(2*val (poly c.p) t + t*val (poly c.q) t)/D
def defect (t : ℝ) :=
  (t^2*val (derivative (poly c.q)) t + 4*t*val (poly c.q) t - 10*val (poly c.p) t)/D -
    6*(c.r*t)^4*(val (poly c.p) t/D)^2 + c.z t

def check : Bool :=
  let p := Pack.jet (B := B) c.p
  let q := Pack.jet (B := B) c.q
  (p.2-q.1).check 0 && decide (2*p.1.weight ≤ D) &&
    ((Pack.X^2*q.2 + Pack.C 4*Pack.X*q.1 - Pack.C 10*p.1)*Pack.C (10^206)
      - Pack.C (6*c.n^4)*Pack.X^4*p.1^2 + Pack.X*Pack.C (c.n*10^262)
      - Pack.C (J*10^242)).check (10^252)

variable {c} {t : ℝ}

set_option exponentiation.threshold 500 in
theorem correct (hc : c.check = true) (ht : |t| ≤ 1) :
    val (derivative (poly c.p)) t = val (poly c.q) t ∧
    2*|val (poly c.p) t| ≤ (D:ℝ) ∧
    |c.defect t + (3/2+c.r) - J/(10:ℝ)^50| ≤ 1/10^40 := by
  have p := Represents.jet (B := B) c.p
  have q := Represents.jet (B := B) c.q
  have x := Represents.X (B := B)
  have f := ((((x.pow 2).mul q.2).add (((Represents.C 4).mul x).mul q.1)).sub
    ((Represents.C 10).mul p.1)).mul (Represents.C (10^206))
  have g := ((f.sub (((Represents.C (6*c.n^4)).mul (x.pow 4)).mul (p.1.pow 2))).add
    (x.mul (Represents.C (c.n*10^262)))).sub (Represents.C (J*10^242))
  simp only [check, Bool.and_eq_true, decide_eq_true_eq] at hc
  have h := val_zero (p.2.sub q.1) hc.1.1 ht
  have l := (val_bound _ ht).trans (Nat.cast_le.mpr (g.mass_le hc.2))
  refine ⟨?_,?_,?_⟩
  · simpa [val,sub_eq_zero] using h
  · have u := (val_bound _ ht).trans (Nat.cast_le.mpr p.1.weight)
    have h' : 2*((Pack.jet (B := B) c.p).1.weight:ℝ) ≤ D := by exact_mod_cast hc.1.2
    exact (mul_le_mul_of_nonneg_left u (by norm_num)).trans h'
  · rw [abs_le] at l ⊢
    norm_num [val,eval₂_pow,defect,z,r,D] at l ⊢
    have ie : eval₂ (Int.castRingHom ℝ) t (c.n:ℤ[X]) = (c.n:ℝ) := by
      rw [← map_intCast (C : ℤ →+* ℤ[X]),eval₂_C]
      rfl
    rw [ie] at l
    ring_nf at l ⊢
    constructor <;> linarith

theorem dY (hc : c.check = true) (hr : 0 < c.r) (ht : t ∈ Ioc (0:ℝ) 1) :
    HasDerivAt c.Y (c.r*c.V t) t := by
  have e := (correct hc (abs_le.mpr ⟨by linarith [ht.1],ht.2⟩)).1
  have d := (hasDerivAt_id' t).const_mul c.r
  have hp := ht.1
  unfold Y V
  convert (((hasDerivAt_const t (1:ℝ)).div (d.pow 2) (by change (c.r*t)^2 ≠ 0; positivity)).add
    (((d.pow 2).mul (val_deriv (poly c.p) t)).div_const (D:ℝ))) using 1
  dsimp
  rw [e]
  field_simp
  ring

theorem dV (hc : c.check = true) (hr : 0 < c.r) (ht : t ∈ Ioc (0:ℝ) 1) :
    HasDerivAt c.V (c.r*(6*c.Y t^2-c.z t+c.defect t)) t := by
  have e := (correct hc (abs_le.mpr ⟨by linarith [ht.1],ht.2⟩)).1
  have d := (hasDerivAt_id' t).const_mul c.r
  have hp := ht.1
  unfold V Y defect
  convert (((hasDerivAt_const t (-2:ℝ)).div (d.pow 3) (by change (c.r*t)^3 ≠ 0; positivity)).add
    ((d.mul (((val_deriv (poly c.p) t).const_mul 2).add
      ((hasDerivAt_id' t).mul (val_deriv (poly c.q) t)))).div_const (D:ℝ))) using 1
  dsimp
  rw [e]
  field_simp
  ring

end Laurent
end PadeTaylor.Validated.Tritronquee
