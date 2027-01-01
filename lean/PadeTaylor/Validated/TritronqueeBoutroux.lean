module

public import PadeTaylor.Validated.TritronqueeModes
public import Mathlib.Analysis.SpecialFunctions.Complex.LogDeriv
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.LinearCombination

/-! # Boutroux coordinates for u″ = 6u² − z

Take t in the slit plane, U = √t, R = a t^(2/5), z = 6 R²,
where a⁵ = 25/6912. Subtract the first algebraic correction before
splitting into oscillatory modes. This leaves an explicit forcing of
order |t|^(-7/2) on both sides of the imaginary axis. -/

@[expose] public section
open Complex
noncomputable section

namespace PadeTaylor.Validated.Tritronquee.Boutroux

structure Scale where
  a : ℝ
  pos : 0 < a
  fifth : a^5 = 25/6912

def U (t : ℂ) := exp (log t/2)
def R (b : Scale) (t : ℂ) := b.a * exp (2*log t/5)
def Z (b : Scale) (t : ℂ) := 6*R b t^2
def H (b : Scale) (u : ℂ → ℂ) (t : ℂ) := -U t * (1 + u (Z b t)/R b t)
def K (b : Scale) (u : ℂ → ℂ) (t : ℂ) := 12*R b t*deriv u (Z b t)+1
def D (b : Scale) (u : ℂ → ℂ) (t : ℂ) := H b u t - 4/(25*U t^3)
def J (b : Scale) (u : ℂ → ℂ) (t : ℂ) :=
  H b u t/(10*U t^2) - 2*K b u t/(5*U t) + 6/(25*U t^5)
def force (t d : ℂ) := d/(4*U t^4) + d^2/(2*U t) + 392/(625*U t^7)
def reg (b : Scale) (u : ℂ → ℂ) (t : ℂ) := AnalyticAt ℂ u (Z b t)

variable {b : Scale} {u : ℂ → ℂ} {t : ℂ}

theorem Une (t : ℂ) : U t ≠ 0 := exp_ne_zero _
theorem Rne (b : Scale) (t : ℂ) : R b t ≠ 0 :=
  mul_ne_zero (Complex.ofReal_ne_zero.mpr b.pos.ne') (exp_ne_zero _)

theorem Usq (ht : t ∈ slitPlane) : U t^2 = t := by
  rw [U,sq,← exp_add,add_halves,exp_log (slitPlane_ne_zero ht)]

theorem Rfive (b : Scale) (t : ℂ) : R b t^5 = 25*U t^4/6912 := by
  rw [R,U,mul_pow,← exp_natCast_mul,← exp_natCast_mul,← Complex.ofReal_pow,b.fifth]
  push_cast
  ring_nf

theorem dU (ht : t ∈ slitPlane) : HasDerivAt U (1/(2*U t)) t := by
  convert ((hasDerivAt_log ht).div_const 2).cexp using 1
  · rfl
  · change _ = U t * (t⁻¹/2)
    conv_rhs => rhs; lhs; arg 1; rw [← Usq ht]
    have := Une t
    field_simp

theorem dR (b : Scale) (ht : t ∈ slitPlane) :
    HasDerivAt (R b) (2*R b t/(5*U t^2)) t := by
  convert ((((hasDerivAt_log ht).const_mul 2).div_const 5).cexp.const_mul (b.a:ℂ)) using 1
  · rfl
  · rw [Usq ht]
    have := slitPlane_ne_zero ht
    unfold R
    field_simp

theorem dZ (b : Scale) (ht : t ∈ slitPlane) :
    HasDerivAt (Z b) (24*R b t^2/(5*U t^2)) t := by
  convert ((dR b ht).pow 2).const_mul 6 using 1
  · rfl
  · norm_num
    ring

theorem dH (ht : t ∈ slitPlane) (hr : reg b u t) :
    HasDerivAt (H b u) (H b u t/(10*U t^2)-2*K b u t/(5*U t)) t := by
  have du := hr.differentiableAt.hasDerivAt.comp t (dZ b ht)
  convert (dU ht).neg.mul (((du.div (dR b ht) (Rne b t))).const_add 1) using 1
  · rfl
  · unfold H K
    simp only [Function.comp_apply, Pi.neg_apply, Pi.div_apply]
    have := Une t
    have := Rne b t
    field_simp
    ring

theorem dK (h : Tritronquee u) (ht : t ∈ slitPlane) (hr : reg b u t) :
    HasDerivAt (K b u)
      (2*(K b u t-1)/(5*U t^2)+5/2*U t*H b u t+5/4*H b u t^2) t := by
  have dv := hr.deriv.differentiableAt.hasDerivAt.comp t (dZ b ht)
  rw [h.equation _ hr] at dv
  convert (((dR b ht).const_mul 12).mul dv).add_const 1 using 1
  · rfl
  · unfold K H
    simp only [Function.comp_apply]
    change 2*(12*R b t*deriv u (Z b t)+1-1)/(5*U t^2)+_+_ =
      _ + 12*R b t*((6*u (Z b t)^2-6*R b t^2)*(24*R b t^2/(5*U t^2)))
    have hu := Une t
    have hr' := Rne b t
    field_simp
    have h5 : 6912*R b t^5 = 25*U t^4 := by rw [Rfive]; ring
    linear_combination (2 * R b t^2 - 2 * u (Z b t)^2) * h5

theorem dD (ht : t ∈ slitPlane) (hr : reg b u t) :
    HasDerivAt (D b u) (J b u t) t := by
  have hu := Une t
  convert (dH ht hr).sub ((hasDerivAt_const t (4:ℂ)).div
    (((dU ht).pow 3).const_mul 25) (by dsimp; exact mul_ne_zero (by norm_num) (pow_ne_zero _ hu))) using 1
  · rfl
  · unfold J
    simp only [Pi.pow_apply]
    norm_num
    field_simp
    ring

theorem dJ (h : Tritronquee u) (ht : t ∈ slitPlane) (hr : reg b u t) :
    HasDerivAt (J b u) (-D b u t - force t (D b u t)) t := by
  have hu := Une t
  have a := (dH ht hr).div (((dU ht).pow 2).const_mul 10)
    (by dsimp; exact mul_ne_zero (by norm_num) (pow_ne_zero _ hu))
  have b' := ((dK h ht hr).const_mul 2).div ((dU ht).const_mul 5)
    (by dsimp; exact mul_ne_zero (by norm_num) hu)
  have c := (hasDerivAt_const t (6:ℂ)).div (((dU ht).pow 5).const_mul 25)
    (by dsimp; exact mul_ne_zero (by norm_num) (pow_ne_zero _ hu))
  convert (a.sub b').add c using 1
  · rfl
  · unfold D force
    simp only [Pi.pow_apply]
    norm_num
    field_simp
    ring

end PadeTaylor.Validated.Tritronquee.Boutroux
