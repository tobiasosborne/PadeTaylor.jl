module

public import Mathlib.RingTheory.PowerSeries.Derivative
public import Mathlib.Algebra.Polynomial.Eval.Coeff
import Mathlib.Tactic

/-!
# Affine reparametrisation and operation counts

`shiftList` is the loop of `affine!`: `n` downward passes of `a_j += β a_{j+1}`,
pass `i` leaving `a_0, …, a_{i-1}` alone. It is proved to compute the
coefficients of `p(x + β)`. The closed operation counts asserted by the Julia
suite are the finite sums at the end.
-/

@[expose] public section

open Finset

namespace PadeTaylor.Series

section Shift
open Polynomial
variable {R : Type*} [CommRing R]

/-- The polynomial with the given coefficients, constant term first. -/
noncomputable def ofList : List R → R[X]
  | [] => 0
  | a :: l => C a + X * ofList l

/-- One downward pass `a_j ← a_j + β a_{j+1}`, where `a_{j+1}` is already updated. -/
def shiftPass (β : R) : List R → List R
  | [] => []
  | a :: l => (a + β * (shiftPass β l).headD 0) :: shiftPass β l

@[simp] theorem length_shiftPass (β : R) (l : List R) : (shiftPass β l).length = l.length := by
  induction l with
  | nil => rfl
  | cons a l ih => simp [shiftPass, ih]

/-- All passes: each fixes one more leading coefficient. -/
def shiftList (β : R) (l : List R) : List R :=
  match _h : shiftPass β l with
  | [] => []
  | r :: rs => r :: shiftList β rs
termination_by l.length
decreasing_by
  have := length_shiftPass β l; rw [_h] at this; simp at this; omega

/-- One pass is synthetic division by `x - β`. -/
theorem ofList_shiftPass (β : R) (l : List R) :
    ofList l = C ((shiftPass β l).headD 0) + (X - C β) * ofList (shiftPass β l).tail := by
  induction l with
  | nil => simp [ofList, shiftPass]
  | cons a l ih =>
    simp only [shiftPass, List.headD_cons, List.tail_cons, ofList]
    have h2 : ofList (shiftPass β l)
        = C ((shiftPass β l).headD 0) + X * ofList (shiftPass β l).tail := by
      cases shiftPass β l <;> simp [ofList]
    rw [h2, C_add, C_mul]
    linear_combination X * ih

/-- `affine!` with `α = 1`: the passes compute the coefficients of `p(x + β)`. -/
theorem ofList_shiftList (β : R) (l : List R) :
    ofList (shiftList β l) = (ofList l).comp (X + C β) := by
  induction hn : l.length generalizing l with
  | zero =>
    rw [List.length_eq_zero_iff] at hn; subst hn
    unfold shiftList; simp [ofList, shiftPass]
  | succ n ih =>
    unfold shiftList
    have hl := length_shiftPass β l
    have hp := ofList_shiftPass β l
    split
    · next h => rw [h] at hl; simp at hl; omega
    · next r rs h =>
      rw [h] at hp hl
      rw [ofList, ih rs (by simp at hl; omega), hp]
      simp

end Shift

section Rescale
open PowerSeries
variable {R : Type*} [CommRing R]

/-- `rescale!`: `t ↦ λ t` multiplies `a_k` by `λ^k`, and is composition with
`λ t`, so it commutes with every ring operation (`rescale` is a ring map). -/
theorem coeff_rescale' (a : R⟦X⟧) (l : R) (k : ℕ) :
    coeff k (rescale l a) = l ^ k * coeff k a := coeff_rescale a l k

/-- The derivative of a rescaled series. -/
theorem derivative_rescale (a : R⟦X⟧) (l : R) :
    d⁄dX (rescale l a) = C l * rescale l (d⁄dX a) := by
  ext k
  rw [coeff_derivative, coeff_C_mul, coeff_rescale, coeff_rescale, coeff_derivative]; ring

end Rescale

section Counts

/-- Product (and quotient, plus `n+1` divisions): one multiplication per pair `i + j ≤ n`. -/
theorem count_mul (n : ℕ) : ∑ k ∈ range (n + 1), (k + 1) = (n + 1) * (n + 2) / 2 := by
  have h : 2 * ∑ k ∈ range (n + 1), (k + 1) = (n + 1) * (n + 2) := by
    induction n with
    | zero => rfl
    | succ n ih => rw [sum_range_succ, mul_add, ih]; ring
  omega

/-- Kernels that skip `j = 0` (`div`, `exp`, `sin`, Miller): `k` multiplications at order `k`. -/
theorem count_skip (n : ℕ) : ∑ k ∈ range (n + 1), k = n * (n + 1) / 2 := by
  rw [sum_range_id, Nat.add_sub_cancel, mul_comm]

/-- Squaring: `⌊k/2⌋ + 1` at order `k`, `⌊(n+2)²/4⌋` in total. -/
theorem count_sq (n : ℕ) :
    ∑ k ∈ range (n + 1), ((k + 1) / 2 + if Even k then 1 else 0) = (n + 2) ^ 2 / 4 := by
  induction n with
  | zero => rfl
  | succ n ih =>
    rw [sum_range_succ, ih]
    rcases Nat.even_or_odd' n with ⟨m, rfl | rfl⟩
    · rw [ite_eq_right (by simp), show (2 * m + 2) ^ 2 = 4 * (m + 1) ^ 2 by ring,
        show (2 * m + 1 + 2) ^ 2 = 4 * ((m + 1) ^ 2 + (m + 1)) + 1 by ring]
      omega
    · rw [ite_eq_left (by simp [Nat.even_add_one]),
        show (2 * m + 1 + 2) ^ 2 = 4 * ((m + 1) ^ 2 + (m + 1)) + 1 by ring,
        show (2 * m + 1 + 1 + 2) ^ 2 = 4 * ((m + 1) ^ 2 + (m + 1) + (m + 2)) by ring]
      omega

/-- Square root: `⌊k/2⌋` at order `k ≥ 1`, `⌊n²/4⌋` in total. -/
theorem count_sqrt (n : ℕ) :
    ∑ k ∈ range (n + 1), (if k = 0 then 0 else (k - 1) / 2 + if Even k then 1 else 0)
      = n ^ 2 / 4 := by
  induction n with
  | zero => rfl
  | succ n ih =>
    rw [sum_range_succ, ih, ite_eq_right (Nat.succ_ne_zero n)]
    rcases Nat.even_or_odd' n with ⟨m, rfl | rfl⟩
    · rw [ite_eq_right (by simp), show (2 * m) ^ 2 = 4 * m ^ 2 by ring,
        show (2 * m + 1) ^ 2 = 4 * (m ^ 2 + m) + 1 by ring]
      omega
    · rw [ite_eq_left (by simp [Nat.even_add_one]),
        show (2 * m + 1) ^ 2 = 4 * (m ^ 2 + m) + 1 by ring,
        show (2 * m + 1 + 1) ^ 2 = 4 * (m ^ 2 + m + (m + 1)) by ring]
      omega

end Counts

end PadeTaylor.Series
