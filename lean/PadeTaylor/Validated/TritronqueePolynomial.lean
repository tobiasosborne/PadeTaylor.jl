module

public import PadeTaylor.Validated.TritronqueeTail
public import PadeTaylor.Validated.Packed
import Mathlib.Tactic.FieldSimp

/-! # Exact inverse-power residuals for the tritronquée at infinity -/

@[expose] public section
open Set Polynomial
noncomputable section

namespace PadeTaylor.Validated.Tritronquee
open Packed

def val (P : ℤ[X]) (s : ℝ) : ℝ := P.eval₂ (Int.castRingHom ℝ) s

theorem val_bound (P : ℤ[X]) {s : ℝ} (hs : |s| ≤ 1) : |val P s| ≤ (mass P : ℝ) := by
  rw [val, eval₂_eq_sum, Polynomial.sum_def, mass, Polynomial.sum_def, Nat.cast_sum]
  refine (Finset.abs_sum_le_sum_abs _ _).trans (Finset.sum_le_sum fun i _ ↦ ?_)
  rw [abs_mul, abs_pow]
  refine (mul_le_of_le_one_right (abs_nonneg _) (pow_le_one₀ (abs_nonneg s) hs)).trans_eq ?_
  change |((P.coeff i : ℤ) : ℝ)| = _
  rw [← Int.cast_abs, ← Int.natCast_natAbs, Int.cast_natCast]

theorem val_zero {b : ℕ} {p : Pack b} {P : ℤ[X]} (hp : Represents p P)
    (hc : p.check 0 = true) {s : ℝ} (hs : |s| ≤ 1) : val P s = 0 := by
  have h := (val_bound P hs).trans (Nat.cast_le.mpr (hp.mass_le hc))
  simpa using h

theorem val_one (cs : List ℤ) : val (poly cs) 1 = (cs.sum : ℝ) := by
  induction cs with
  | nil => simp [poly,val]
  | cons c cs ih => simp [poly,val] at ih ⊢; exact ih

theorem val_deriv (P : ℤ[X]) (s : ℝ) : HasDerivAt (val P) (val (derivative P) s) s :=
  P.hasDerivAt_aeval s

structure Expansion where
  n : ℕ
  D : ℕ
  p : List ℤ
  q : List ℤ
  h : List ℤ

namespace Expansion
variable (c : Expansion)

abbrev P := poly ((c.D:ℤ)::c.p)
abbrev Q := poly ((c.D:ℤ)::c.q)

def check (b : ℕ) : Bool :=
  let u := Pack.jet (B := b) ((c.D:ℤ)::c.p)
  let v := Pack.jet (B := b) ((c.D:ℤ)::c.q)
  let d : Pack b := .C c.D
  let s : Pack b := .X
  (u.1 - Pack.C 5*s*u.2 - v.1).check 0 &&
    (s*d*(v.1+Pack.C 5*s*v.2) - Pack.C 84375*(u.1^2-d^2) -
      s^(c.n+1)*Pack.ofList c.h).check 0

def small (b : ℕ) : Prop :=
  0 < c.D ∧ 2*(Pack.ofList (B := b) c.p).weight ≤ c.D ∧
  2*(Pack.ofList (B := b) c.q).weight ≤ c.D ∧
  10^54*(Pack.ofList (B := b) c.h).weight ≤ c.D^2

instance (b : ℕ) : Decidable (c.small b) := by unfold small; infer_instance

variable {b : ℕ} {s : ℝ}

theorem correct (hc : c.check b = true) (hs : |s| ≤ 1) :
    val c.P s - 5*s*val (derivative c.P) s = val c.Q s ∧
    s*c.D*(val c.Q s + 5*s*val (derivative c.Q) s) -
      84375*(val c.P s ^ 2 - (c.D:ℝ)^2) = s^(c.n+1)*val (poly c.h) s := by
  have f := Represents.jet (B := b) ((c.D:ℤ)::c.p)
  have g := Represents.jet (B := b) ((c.D:ℤ)::c.q)
  have d := Represents.C (B := b) c.D
  have x := Represents.X (B := b)
  have k := (Represents.C 5).mul x
  simp only [check, Bool.and_eq_true] at hc
  have h := val_zero ((f.1.sub (k.mul f.2)).sub g.1) hc.1 hs
  have h' := val_zero ((((x.mul d).mul (g.1.add (k.mul g.2))).sub
    ((Represents.C 84375).mul ((f.1.pow 2).sub (d.pow 2)))).sub
    ((x.pow (c.n+1)).mul (Represents.ofList c.h))) hc.2 hs
  constructor
  · simpa [val,P,Q,sub_eq_zero] using h
  · simpa [val,P,Q,sub_eq_zero,eval₂_pow] using h'

theorem deviation {p : List ℤ} (h : 2*(Pack.ofList (B := b) p).weight ≤ c.D)
    (hs : s ∈ Icc (0:ℝ) 1) :
    |val (poly ((c.D:ℤ)::p)) s - c.D| ≤ s*c.D/2 := by
  have he := (val_bound (poly p) (show |s| ≤ 1 by rw [abs_of_nonneg hs.1]; exact hs.2)).trans
    (Nat.cast_le.mpr (Represents.ofList (B := b) p).weight)
  have hu : 2*((Pack.ofList (B := b) p).weight:ℝ) ≤ c.D := by exact_mod_cast h
  have h' : |val (poly p) s| ≤ (c.D:ℝ)/2 := by linarith
  have eq : val (poly ((c.D:ℤ)::p)) s - c.D = s * val (poly p) s := by simp [val,poly]
  rw [eq,abs_mul,abs_of_nonneg hs.1,mul_div_assoc]
  exact mul_le_mul_of_nonneg_left h' hs.1

theorem residual (h : c.small b) (hs : s ∈ Icc (0:ℝ) 1) :
    (10:ℝ)^54 * |val (poly c.h) s| ≤ (c.D:ℝ)^2 := by
  have he := (val_bound (poly c.h) (show |s| ≤ 1 by rw [abs_of_nonneg hs.1]; exact hs.2)).trans
    (Nat.cast_le.mpr (Represents.ofList (B := b) c.h).weight)
  exact (mul_le_mul_of_nonneg_left he (by positivity : 0 ≤ (10:ℝ)^54)).trans (by exact_mod_cast h.2.2.2)

end Expansion
end PadeTaylor.Validated.Tritronquee
