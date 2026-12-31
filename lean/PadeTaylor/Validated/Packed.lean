module

public import PadeTaylor.Validated.PackedAlgebra
public import Mathlib.Algebra.BigOperators.NatAntidiagonal
public import Mathlib.Analysis.Calculus.Deriv.Polynomial
public import Mathlib.Analysis.Complex.Basic
public import Mathlib.Tactic.Linarith
public import Mathlib.Tactic.Positivity
public import Mathlib.Tactic.Ring

/-!
# A kernel-checked bound on a polynomial over the closed unit disc

For the polynomial `P` of degree at most `n`, the coefficient of degree `n` in
`P * P.reflect n` is exactly the sum of squares of the coefficients. To recover
this number, one integer product suffices. Terms above degree `n` are divisible
by `B^(n+1)`. The terms strictly below `n` have sum of absolute values less than
`B^n/2` at `B` by the checked weight inequality. Thus rounding and taking a
remainder recovers the coefficient even when either evaluation is negative.

The bound at any complex point of the closed unit disc follows from
Cauchy–Schwarz and the triangle inequality. All numerical premises to
`Represents.bound` reduce inside the kernel by integer arithmetic.
-/

public section

namespace PadeTaylor.Validated.Packed

open Polynomial Finset

/-- Value of the terms strictly below degree `n`. -/
private noncomputable def low (P : ℤ[X]) (b : ℤ) (n : ℕ) :=
  ∑ i ∈ range n, P.coeff i * b ^ i

private lemma split_eval (P : ℤ[X]) (b : ℤ) (n : ℕ) :
    ∃ k : ℤ, P.eval b = low P b n + (P.coeff n + k * b) * b ^ n := by
  refine ⟨∑ i ∈ range P.natDegree, P.coeff (n + 1 + i) * b ^ i, ?_⟩
  rw [eval_eq_sum_range' (show P.natDegree < n + 1 + P.natDegree by omega) b,
    sum_range_add, sum_range_succ, low, add_mul, add_assoc, Finset.sum_mul,
    Finset.sum_mul]
  congr 2
  refine sum_congr rfl fun i _ ↦ ?_
  rw [pow_add, pow_succ]
  ring

private lemma low_small (P : ℤ[X]) {b : ℤ} (hb : 2 * (mass P : ℤ) < b) (n : ℕ) :
    2 * |low P b n| < b ^ n := by
  cases n with
  | zero => simp [low]
  | succ n =>
    have hb' : (1 : ℤ) ≤ b := by omega
    have hc : ∑ i ∈ range (n+1), (P.coeff i).natAbs ≤ mass P := by
      rw [mass_range P (show P.natDegree < n + 1 + P.natDegree by omega)]
      exact sum_le_sum_of_subset (range_mono (Nat.le_add_right _ _))
    have ht : |low P b (n+1)| ≤ (mass P : ℤ) * b ^ n := by
      refine (abs_sum_le_sum_abs _ _).trans ?_
      refine le_trans ?_ (mul_le_mul_of_nonneg_right (Int.ofNat_le.mpr hc) (by positivity))
      rw [Nat.cast_sum, Finset.sum_mul]
      refine sum_le_sum fun i hi ↦ ?_
      rw [abs_mul, abs_pow, abs_of_nonneg (by omega : 0 ≤ b), Int.natCast_natAbs]
      exact mul_le_mul_of_nonneg_left (pow_le_pow_right₀ hb'
        (Nat.le_of_lt_succ (mem_range.mp hi))) (abs_nonneg _)
    calc
      _ ≤ 2 * ((mass P : ℤ) * b ^ n) := mul_le_mul_of_nonneg_left ht (by decide)
      _ = 2 * (mass P : ℤ) * b ^ n := by rw [mul_assoc]
      _ < b * b ^ n := mul_lt_mul_of_pos_right hb (by positivity)
      _ = b ^ (n + 1) := (pow_succ' _ _).symm

private lemma middle_digit (P : ℤ[X]) (n : ℕ) {b : ℤ} (hb : 2 * (mass P : ℤ) < b)
    (hn : 0 ≤ P.coeff n) :
    ((2 * P.eval b + b ^ n) / (2 * b ^ n)) % b = P.coeff n := by
  have hc : P.coeff n < b := by
    have h := Int.ofNat_le.mpr (mass_coeff P n)
    rw [Int.natCast_natAbs, abs_of_nonneg hn] at h
    omega
  have hb' : 0 < b := by omega
  have hd : 0 < 2 * b ^ n := by positivity
  obtain ⟨k, hk⟩ := split_eval P b n
  have hl := low_small P hb n
  have h₀ : 0 ≤ 2 * low P b n + b ^ n := by linarith [neg_le_abs (low P b n)]
  have h₁ : 2 * low P b n + b ^ n < 2 * b ^ n := by linarith [le_abs_self (low P b n)]
  have e : 2 * P.eval b + b ^ n =
      2 * low P b n + b ^ n + (P.coeff n + k * b) * (2 * b ^ n) := by
    rw [hk]
    ring
  rw [e, Int.add_mul_ediv_right _ _ hd.ne', Int.ediv_eq_zero_of_lt h₀ h₁,
    zero_add, Int.add_mul_emod_self_right, Int.emod_eq_of_lt hn hc]

lemma coeff_mul_reflect (P : ℤ[X]) (n : ℕ) :
    (P * P.reflect n).coeff n = ↑(∑ i ∈ range (n + 1), (P.coeff i).natAbs ^ 2) := by
  rw [coeff_mul, Finset.Nat.sum_antidiagonal_eq_sum_range_succ
    (fun i j ↦ P.coeff i * (P.reflect n).coeff j), Nat.cast_sum]
  refine sum_congr rfl fun i hi ↦ ?_
  rw [coeff_reflect, revAt_le (Nat.sub_le n i),
    Nat.sub_sub_self (Nat.le_of_lt_succ (mem_range.mp hi)), sq, Int.natAbs_mul_self]

lemma eval_le_mass (P : ℤ[X]) {z : ℂ} (hz : ‖z‖ ≤ 1) :
    ‖P.eval₂ (Int.castRingHom ℂ) z‖ ≤ (mass P : ℝ) := by
  rw [eval₂_eq_sum, Polynomial.sum_def, mass, Polynomial.sum_def, Nat.cast_sum]
  refine (norm_sum_le _ _).trans (sum_le_sum fun i _ ↦ ?_)
  rw [norm_mul, norm_pow]
  refine (mul_le_of_le_one_right (norm_nonneg _) (pow_le_one₀ (norm_nonneg z) hz)).trans_eq ?_
  change ‖((P.coeff i : ℤ) : ℂ)‖ = _
  rw [Complex.norm_intCast, ← Int.cast_abs, ← Int.natCast_natAbs, Int.cast_natCast]

/-- Analytic meaning of the formal derivative used in the packed checker. -/
theorem hasDerivAt_eval (P : ℤ[X]) (z : ℂ) :
    HasDerivAt (fun x : ℂ ↦ P.eval₂ (Int.castRingHom ℂ) x)
      ((derivative P).eval₂ (Int.castRingHom ℂ) z) z :=
  P.hasDerivAt_aeval z

@[simp] theorem eval_zero_poly (cs : List ℤ) :
    (poly cs).eval₂ (Int.castRingHom ℂ) 0 = (cs.headD 0 : ℂ) := by
  cases cs <;> simp [poly, List.headD]

namespace Represents

variable {B D : ℕ} {p : Pack B} {P : ℤ[X]}

/-- In particular, base two gives the exact value at the half step. This use
of the reversed evaluation does not need the no-carry test. -/
theorem eval_inv (h : Represents p P) (hb : B ≠ 0) :
    P.eval₂ (Int.castRingHom ℂ) (B : ℂ)⁻¹ * (B : ℂ) ^ p.degree = (p.reverse : ℂ) := by
  letI : Invertible (B : ℂ) := invertibleOfNonzero (by exact_mod_cast hb)
  have he := eval₂_reflect_mul_pow (Int.castRingHom ℂ) (B : ℂ) p.degree
    (P.reflect p.degree) (natDegree_reflect_le.trans (max_le le_rfl h.degree))
  rw [reflect_reflect, invOf_eq_inv] at he
  rw [he, h.reverse]
  simpa using eval₂_hom (p := P.reflect p.degree) (Int.castRingHom ℂ) (B : ℤ)

theorem squares (h : Represents p P) (hb : 2 * p.weight ^ 2 < B) :
    p.squares = ∑ i ∈ range (p.degree + 1), (P.coeff i).natAbs ^ 2 := by
  have hm : mass (P * P.reflect p.degree) ≤ p.weight ^ 2 := by
    refine (mass_mul _ _).trans ?_
    rw [mass_reflect, sq]
    exact Nat.mul_le_mul h.weight h.weight
  have hbase : 2 * (mass (P * P.reflect p.degree) : ℤ) < (B : ℤ) := by
    exact_mod_cast (show 2 * mass (P * P.reflect p.degree) < B by omega)
  have hc : 0 ≤ (P * P.reflect p.degree).coeff p.degree := by
    rw [coeff_mul_reflect]
    exact Int.ofNat_nonneg _
  unfold Pack.squares
  dsimp only
  rw [h.forward, h.reverse, ← eval_mul, middle_digit _ _ hbase hc, coeff_mul_reflect,
    Int.toNat_natCast]

/-- Cauchy–Schwarz converts the middle digit into an upper bound on the
sum of the absolute values of the coefficients. -/
theorem mass_le (h : Represents p P) (hc : p.check D = true) : mass P ≤ D := by
  simp only [Pack.check, Bool.and_eq_true, decide_eq_true_eq] at hc
  have hsq : mass P ^ 2 ≤ D ^ 2 := by
    refine le_trans ?_ hc.2
    rw [h.squares hc.1, mass_range P (Nat.lt_succ.mpr h.degree)]
    simpa using sum_mul_sq_le_sq_mul_sq (range (p.degree+1)) (fun _ ↦ (1 : ℕ))
      (fun i ↦ (P.coeff i).natAbs)
  exact le_of_pow_le_pow_left₀ (by decide : (2 : ℕ) ≠ 0) (Nat.zero_le D) hsq

theorem weight_bound (h : Represents p P) {z : ℂ} (hz : ‖z‖ ≤ 1) :
    ‖P.eval₂ (Int.castRingHom ℂ) z‖ ≤ (p.weight : ℝ) :=
  (eval_le_mass P hz).trans (Nat.cast_le.mpr h.weight)

theorem bound (h : Represents p P) (hc : p.check D = true) {z : ℂ} (hz : ‖z‖ ≤ 1) :
    ‖P.eval₂ (Int.castRingHom ℂ) z‖ ≤ (D : ℝ) :=
  (eval_le_mass P hz).trans (Nat.cast_le.mpr (h.mass_le hc))

end Represents

/-- A bound retaining the constant coefficient. This often excludes a zero
on the whole step without checking any points of the boundary. -/
theorem deviation (B : ℕ) (cs : List ℤ) {z : ℂ} (hz : ‖z‖ ≤ 1) :
    ‖(poly cs).eval₂ (Int.castRingHom ℂ) z - (cs.headD 0 : ℂ)‖ ≤
      ‖z‖ * ((Pack.ofList (B := B) cs.tail).weight : ℝ) := by
  cases cs with
  | nil => simp [poly, List.headD, Pack.ofList, Pack.jet, Pack.C]
  | cons c cs =>
    rw [poly, eval₂_add, eval₂_C, eval₂_mul, eval₂_X]
    change ‖(c : ℂ) + z * _ - (c : ℂ)‖ ≤ _
    rw [add_sub_cancel_left, norm_mul]
    exact mul_le_mul_of_nonneg_left ((Represents.ofList (B := B) cs).weight_bound hz)
      (norm_nonneg _)

-- A signed example whose product of the two evaluations is negative.
-- An odd base just above the no-carry threshold succeeds.
example : (Pack.ofList (B := 243) [1, -3, 5, -2]).squares = 39 := by decide +kernel
example : (Pack.ofList (B := 242) [1, -3, 5, -2]).check 100 = false := by decide +kernel

example {z : ℂ} (hz : ‖z‖ ≤ 1) :
    ‖(derivative (poly [1, -3, 5, -2])).eval₂ (Int.castRingHom ℂ) z‖ ≤ 27 := by
  simpa using (Represents.derivList (B := 1024) [1, -3, 5, -2]).bound
    (D := 27) (by decide +kernel) hz

end PadeTaylor.Validated.Packed
