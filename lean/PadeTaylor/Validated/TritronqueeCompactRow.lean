module

public import PadeTaylor.Validated.TritronqueeCompact
public import PadeTaylor.Validated.Packed
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.LinearCombination

/-! # Exact Gaussian integer polynomial tests for a quarter-unit disc -/

@[expose] public section
open Polynomial Complex
noncomputable section

namespace PadeTaylor.Validated.Tritronquee.Compact
open Packed

structure Row where
  i : ℤ
  j : ℤ
  x : List ℤ
  y : List ℤ
  v : List ℤ
  w : List ℤ

namespace Row

abbrev D : ℕ := 10^60
abbrev B : ℕ := 2^900
abbrev T : ℕ := 10^80

def check (r : Row) : Bool :=
  let x := Pack.jet (B := B) r.x
  let y := Pack.jet (B := B) r.y
  let v := Pack.jet (B := B) r.v
  let w := Pack.jet (B := B) r.w
  let c : ℤ → Pack B := Pack.C
  decide (x.1.weight + y.1.weight ≤ 3*D) &&
    (c 4*x.2-v.1).check 0 &&
    (c 4*y.2-w.1).check 0 &&
    (c (16*D)*v.2-c 24*(x.1^2-y.1^2)+c D^2*(c r.i+Pack.X)).check T &&
    (c (16*D)*w.2-c 48*x.1*y.1+c D^2*c r.j).check T

def pt (i j : ℤ) := ((i:ℂ)+I*j)/4
def val (p : List ℤ) (z : ℂ) := (poly p).eval₂ (Int.castRingHom ℂ) z
def dv (p : List ℤ) (z : ℂ) := (derivative (poly p)).eval₂ (Int.castRingHom ℂ) z
def P (r : Row) (z : ℂ) := (val r.x z+I*val r.y z)/D
def Q (r : Row) (z : ℂ) := (val r.v z+I*val r.w z)/D
def W (r : Row) (z : ℂ) := (4*dv r.v z+I*(4*dv r.w z))/D

private theorem ident {p q : List ℤ}
    (h : (Pack.C 4 * Pack.derivList (B := B) p - Pack.ofList q).check 0 = true)
    (z : ℂ) : 4*dv p z = val q z := by
  have hh := ((Represents.C (B := B) 4).mul (Represents.derivList p)).sub (Represents.ofList q)
  have he := hh.mass_le h
  have hz : (4:ℤ[X]) * derivative (poly p) - poly q = 0 := by
    have hm : mass (Polynomial.C 4 * derivative (poly p) - poly q) = 0 := Nat.eq_zero_of_le_zero he
    ext n
    have := (mass_coeff _ n).trans hm.le
    simpa using this
  simpa [dv,val,sub_eq_zero] using congrArg (fun P => eval₂ (Int.castRingHom ℂ) z P) hz

private theorem pair_norm (x y : ℂ) : ‖x+I*y‖ ≤ ‖x‖+‖y‖ := by
  simpa [norm_mul] using norm_add_le x (I*y)

set_option maxHeartbeats 1500000 in
theorem sound (r : Row) (h : r.check = true) : Trial (pt r.i r.j) r.P r.Q r.W := by
  simp only [check,Bool.and_eq_true,decide_eq_true_eq] at h
  obtain ⟨⟨⟨⟨hm,hx⟩,hy⟩,he⟩,hf⟩ := h
  have hd (p : List ℤ) (z : ℂ) : HasDerivAt (val p) (dv p z) z := hasDerivAt_eval (poly p) z
  constructor
  · intro z
    convert ((hd r.x z).add ((hd r.y z).const_mul I)).div_const (D:ℂ) using 1
    · rfl
    · unfold Q
      rw [← ident hx z, ← ident hy z]
      ring
  · intro z
    convert ((hd r.v z).add ((hd r.w z).const_mul I)).div_const (D:ℂ) using 1
    · rfl
    · unfold W
      ring
  · intro z hz
    rw [P,norm_div,Complex.norm_natCast,div_le_iff₀ (by norm_num [D])]
    refine (pair_norm _ _).trans ((add_le_add
      ((Represents.ofList (B := B) r.x).weight_bound hz)
      ((Represents.ofList (B := B) r.y).weight_bound hz)).trans ?_)
    exact_mod_cast hm
  · intro z hz
    let x := Represents.ofList (B := B) r.x
    let y := Represents.ofList (B := B) r.y
    let c := fun j : ℤ ↦ Represents.C (B := B) j
    have re := ((((c (16*D)).mul (Represents.derivList r.v)).sub
        ((c 24).mul ((x.pow 2).sub (y.pow 2)))).add
        (((c D).pow 2).mul ((c r.i).add Represents.X))).bound he hz
    have im := ((((c (16*D)).mul (Represents.derivList r.w)).sub
        (((c 48).mul x).mul y)).add (((c D).pow 2).mul (c r.j))).bound hf hz
    simp only [eval₂_add,eval₂_mul,eval₂_sub,eval₂_pow,eval₂_C,eval₂_X,Int.coe_castRingHom] at re im
    push_cast at re im
    let a := 16*(D:ℂ)*dv r.v z-24*(val r.x z^2-val r.y z^2)+(D:ℂ)^2*(r.i+z)
    let b := 16*(D:ℂ)*dv r.w z-48*val r.x z*val r.y z+(D:ℂ)^2*r.j
    have eq : r.W z-6*r.P z^2+(pt r.i r.j+z/4) = (a+I*b)/(4*(D:ℂ)^2) := by
      unfold W P pt a b
      have hd' : (D:ℂ) ≠ 0 := by norm_num [D]
      field_simp
      ring_nf
      simp only [Complex.I_sq]
      ring
    rw [eq,norm_div,norm_mul,norm_pow,Complex.norm_natCast,show ‖(4:ℂ)‖ = 4 by norm_num]
    refine (div_le_div_of_nonneg_right ((pair_norm a b).trans
      (add_le_add (show ‖a‖ ≤ (T:ℝ) by norm_num [a,D,T,dv,val] at re ⊢; exact re)
        (show ‖b‖ ≤ (T:ℝ) by norm_num [b,D,T,dv,val] at im ⊢; exact im))) (by positivity)).trans ?_
    norm_num [T,D,tol]

end Row
end PadeTaylor.Validated.Tritronquee.Compact
