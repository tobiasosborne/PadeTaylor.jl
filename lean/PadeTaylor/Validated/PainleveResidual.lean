module

public import PadeTaylor.Validated.PainleveBox
public import PadeTaylor.Validated.Packed
import Mathlib.Tactic.NormNum

/-!
# Integer residuals for the PI certificate

Use t=(k+2x)/16 in the scaled equation u″=6u²+10⁻⁵t.
The polynomials for q and p have a common positive denominator S.
Clear the field denominators and evaluate the residual as a pair of
packed integer polynomials. The conversion to the vector norm is proved
once, independently of the size and number of the coefficients.
-/

@[expose] public section

namespace PadeTaylor.Validated.PIBox
open Packed Polynomial

structure Row where
  k : ℕ
  q : List ℤ
  p : List ℤ

namespace Row

def residual (r : Row) (B S : ℕ) : Pack B × Pack B :=
  let q := Pack.ofList (B := B) r.q
  let p := Pack.ofList (B := B) r.p
  let t := Pack.C (S:ℤ)^3 * (Pack.C (r.k:ℤ) + Pack.C 2 * Pack.X)
  let u := Pack.C (16*(S:ℤ)^2) * q
  let v := Pack.C 6400000 * q^2 * p
  let b := t + u + v
  let d := t + Pack.C 2 * u + Pack.C 3 * v
  let m := Pack.C (327680000000000 * (S:ℤ)^6)
  (m * Pack.derivList r.q - Pack.C (40960000000000 * (S:ℤ)^7) -
      Pack.C 6400000 * q^4 * b, m * Pack.derivList r.p + q*d*b)

def checkResidual (r : Row) (B S D : ℕ) : Bool :=
  let f := r.residual B S
  f.1.check D && f.2.check D

noncomputable section

def eval (cs : List ℤ) (z : ℂ) := (poly cs).eval₂ (Int.castRingHom ℂ) z

def approx (r : Row) (S : ℕ) (z : ℂ) : ℂ × ℂ :=
  (eval r.q z / S, eval r.p z / S)

def rhs (r : Row) (z : ℂ) (w : ℂ × ℂ) : ℂ × ℂ :=
  (1/8:ℂ) • poleField (1/100000) ((r.k:ℂ)/16 + 1/8*z) w

theorem approx_deriv (r : Row) (S : ℕ) (z : ℂ) :
    HasDerivAt (r.approx S)
      (((derivative (poly r.q)).eval₂ (Int.castRingHom ℂ) z) / S,
       ((derivative (poly r.p)).eval₂ (Int.castRingHom ℂ) z) / S) z :=
  ((hasDerivAt_eval (poly r.q) z).div_const _).prodMk
    ((hasDerivAt_eval (poly r.p) z).div_const _)

set_option maxHeartbeats 1500000 in
theorem residual_bound {r : Row} {B S D : ℕ} (hS : 0 < S)
    (hc : r.checkResidual B S D = true) {z : ℂ} (hz : ‖z‖ ≤ 1) :
    ‖deriv (r.approx S) z - r.rhs z (r.approx S z)‖ ≤
      (D:ℝ) / (327680000000000 * (S:ℝ)^7) := by
  let q := Represents.ofList (B := B) r.q
  let p := Represents.ofList (B := B) r.p
  let c := fun j : ℤ ↦ Represents.C (B := B) j
  let t := ((c S).pow 3).mul ((c r.k).add ((c 2).mul Represents.X))
  let u := (c (16*(S:ℤ)^2)).mul q
  let v := ((c 6400000).mul (q.pow 2)).mul p
  let b := (t.add u).add v
  let d := (t.add ((c 2).mul u)).add ((c 3).mul v)
  let m := c (327680000000000 * (S:ℤ)^6)
  have he := ((m.mul (Represents.derivList r.q)).sub
    (c (40960000000000 * (S:ℤ)^7))).sub (((c 6400000).mul (q.pow 4)).mul b)
  have hf := (m.mul (Represents.derivList r.p)).add ((q.mul d).mul b)
  obtain ⟨ce,cf⟩ := Bool.and_eq_true_iff.mp hc
  have E := he.bound ce hz
  have F := hf.bound cf hz
  simp only [eval₂_add, eval₂_mul, eval₂_pow, eval₂_sub, eval₂_C, eval₂_X,
    Int.coe_castRingHom] at E F
  push_cast at E F
  have hh : ‖(327680000000000:ℂ) * (S:ℂ)^7‖ = 327680000000000 * (S:ℝ)^7 := by
    rw [norm_mul, norm_pow, Complex.norm_natCast]
    norm_num
  rw [le_div_iff₀ (by positivity), ← hh, mul_comm, ← norm_smul,
    (r.approx_deriv S z).deriv, Prod.norm_def, max_le_iff]
  have hs : (S:ℂ) ≠ 0 := by positivity
  simp only [approx, eval, rhs, poleField, Prod.smul_fst, Prod.smul_snd, Prod.fst_sub,
    Prod.snd_sub, smul_eq_mul]
  constructor
  · convert E using 2
    field_simp
    ring
  · convert F using 2
    field_simp
    ring

end
end Row
end PadeTaylor.Validated.PIBox
