module

public import Mathlib.RingTheory.PowerSeries.Derivative
public import Mathlib.RingTheory.PowerSeries.Inverse
public import Mathlib.Algebra.BigOperators.NatAntidiagonal
import Mathlib.Tactic

/-!
# Coefficient recurrences of truncated power series

Each theorem states that a coefficient sequence satisfies a recurrence exactly
when the corresponding power series satisfies its defining equation. The
right-hand sides are the sums the Julia kernels in `src/series/kernels.jl` run:
same index ranges, same order of the factors, same divisor.

`j` in a Julia loop `for j in 1:k` is `j + 1` with `j ∈ range k` here.
-/

@[expose] public section

open Finset PowerSeries

namespace PadeTaylor.Series

section Ring
variable {R : Type*} [CommRing R]

/-- Cauchy product: `mulcoeff`. -/
theorem coeff_mul_range (a b : R⟦X⟧) (k : ℕ) :
    coeff k (a * b) = ∑ j ∈ range (k + 1), coeff j a * coeff (k - j) b := by
  rw [coeff_mul, Finset.Nat.sum_antidiagonal_eq_sum_range_succ
    (fun i j => coeff i a * coeff j b)]

/-- The sum of a symmetric product folds in half. `lo` is the first index kept,
so `lo = 0` is squaring and `lo = 1` is the square-root recurrence. -/
theorem sum_symm_fold (f : ℕ → R) (k : ℕ) :
    ∑ j ∈ range (k + 1), f j * f (k - j)
      = 2 * ∑ j ∈ range ((k + 1) / 2), f j * f (k - j)
        + if Even k then f (k / 2) * f (k / 2) else 0 := by
  rcases Nat.even_or_odd' k with ⟨m, rfl | rfl⟩
  · have h1 : (2 * m + 1) / 2 = m := by omega
    have h2 : 2 * m / 2 = m := by omega
    rw [h1, h2, ite_eq_left (even_two_mul m), show 2 * m + 1 = m + (m + 1) by ring,
      sum_range_add, sum_range_succ']
    have h3 : ∑ j ∈ range m, f (m + (j + 1)) * f (2 * m - (m + (j + 1)))
        = ∑ j ∈ range m, f j * f (2 * m - j) := by
      rw [← sum_range_reflect]
      refine sum_congr rfl fun j hj => ?_
      have hj := mem_range.1 hj
      rw [show m + (m - 1 - j + 1) = 2 * m - j by omega,
        show 2 * m - (2 * m - j) = j by omega, mul_comm]
    rw [h3, show 2 * m - (m + 0) = m by omega, Nat.add_zero]
    ring
  · have h1 : (2 * m + 1 + 1) / 2 = m + 1 := by omega
    rw [h1, ite_eq_right (by simp), show 2 * m + 1 + 1 = (m + 1) + (m + 1) by ring,
      sum_range_add]
    have h3 : ∑ j ∈ range (m + 1), f (m + 1 + j) * f (2 * m + 1 - (m + 1 + j))
        = ∑ j ∈ range (m + 1), f j * f (2 * m + 1 - j) := by
      rw [← sum_range_reflect]
      refine sum_congr rfl fun j hj => ?_
      have hj := mem_range.1 hj
      rw [show m + 1 + (m + 1 - 1 - j) = 2 * m + 1 - j by omega,
        show 2 * m + 1 - (2 * m + 1 - j) = j by omega, mul_comm]
    rw [h3]; ring

/-- Squaring with the symmetric half sum: `sqrcoeff`. -/
theorem coeff_sq_range (a : R⟦X⟧) (k : ℕ) :
    coeff k (a * a)
      = 2 * ∑ j ∈ range ((k + 1) / 2), coeff j a * coeff (k - j) a
        + if Even k then coeff (k / 2) a * coeff (k / 2) a else 0 := by
  rw [coeff_mul_range, sum_symm_fold (fun j => coeff j a)]

/-- `coeff k (X a') = k a_k`: the logarithmic derivative row `thetacoeff`. -/
theorem coeff_theta (a : R⟦X⟧) (k : ℕ) :
    coeff k (X * d⁄dX a) = k * coeff k a := by
  cases k with
  | zero => simp
  | succ k => rw [coeff_succ_X_mul, coeff_derivative]; push_cast; ring

/-- Peeling the `j = 0` term of a Cauchy product. -/
theorem coeff_mul_peel (a b : R⟦X⟧) (k : ℕ) :
    coeff k (a * b) = coeff 0 a * coeff k b
      + ∑ j ∈ range k, coeff (j + 1) a * coeff (k - 1 - j) b := by
  rw [coeff_mul_range, sum_range_succ', add_comm]
  congr 1
  refine sum_congr rfl fun j _ => ?_
  rw [show k - (j + 1) = k - 1 - j by omega]

/-- A product with `X a'` on the left has no `j = 0` term. -/
theorem coeff_theta_mul (a b : R⟦X⟧) (k : ℕ) :
    coeff k (X * d⁄dX a * b)
      = ∑ j ∈ range k, ((j : R) + 1) * coeff (j + 1) a * coeff (k - 1 - j) b := by
  rw [coeff_mul_peel, coeff_theta]
  simp only [Nat.cast_zero, zero_mul, zero_add]
  refine sum_congr rfl fun j _ => ?_
  rw [coeff_theta]; push_cast; ring

end Ring

section Field
variable {K : Type*} [Field K]

/-- Quotient: `divcoeff`. Needs only `b₀ ≠ 0`; true in every characteristic. -/
theorem div_iff {a b q : K⟦X⟧} (hb : coeff 0 b ≠ 0) :
    q * b = a ↔ ∀ k, coeff k q
      = (coeff k a - ∑ j ∈ range k, coeff (j + 1) b * coeff (k - 1 - j) q) / coeff 0 b := by
  rw [mul_comm, PowerSeries.ext_iff]
  refine forall_congr' fun k => ?_
  rw [coeff_mul_peel, eq_div_iff hb, eq_sub_iff_add_eq, mul_comm (coeff k q)]

/-- The quotient recurrence computes `a * b⁻¹`. -/
theorem div_eq {a b q : K⟦X⟧} (hb : coeff 0 b ≠ 0)
    (h : ∀ k, coeff k q
      = (coeff k a - ∑ j ∈ range k, coeff (j + 1) b * coeff (k - 1 - j) q) / coeff 0 b) :
    q = a * b⁻¹ := by
  have hb' : constantCoeff b ≠ 0 := by simpa using hb
  rw [PowerSeries.eq_mul_inv_iff_mul_eq hb']
  exact (div_iff hb).2 h

/-- Reciprocal: `invcoeff`. -/
theorem inv_iff {b q : K⟦X⟧} (hb : coeff 0 b ≠ 0) :
    q * b = 1 ↔ ∀ k, coeff k q
      = if k = 0 then (coeff 0 b)⁻¹
        else -(∑ j ∈ range k, coeff (j + 1) b * coeff (k - 1 - j) q) / coeff 0 b := by
  rw [div_iff hb]
  refine forall_congr' fun k => ?_
  rcases Nat.eq_zero_or_pos k with rfl | hk
  · simp
  · rw [coeff_one, ite_eq_right hk.ne', ite_eq_right hk.ne', zero_sub]

section CharZero
variable [CharZero K]

/-- The chain rule `x' = σ y a'` as a recurrence: `chaincoeff`. `exp`, `sin`,
`cos`, `sinh`, `cosh`, `tan` and `tanh` are this kernel with different `y`.
The row `θ` holds `θ_j = j a_j`. Only `y_0, …, y_{k-1}` are read. -/
theorem chain_iff {x y a θ : K⟦X⟧} {σ x₀ : K} (hθ : θ = X * d⁄dX a) :
    (d⁄dX x = C σ * (y * d⁄dX a) ∧ coeff 0 x = x₀) ↔
      ∀ k, coeff k x = if k = 0 then x₀
        else σ * (∑ j ∈ range k, coeff (j + 1) θ * coeff (k - 1 - j) y) / k := by
  have key : ∀ k : ℕ, coeff (k + 1) x = σ * (∑ j ∈ range (k + 1),
      coeff (j + 1) θ * coeff (k + 1 - 1 - j) y) / ((k + 1 : ℕ) : K)
      ↔ coeff k (d⁄dX x) = coeff k (C σ * (y * d⁄dX a)) := by
    intro k
    have hk : ((k + 1 : ℕ) : K) ≠ 0 := by exact_mod_cast Nat.succ_ne_zero k
    have h1 : ∑ j ∈ range (k + 1), coeff (j + 1) θ * coeff (k + 1 - 1 - j) y
        = coeff k (y * d⁄dX a) := by
      rw [mul_comm y, coeff_mul_range, hθ]
      refine sum_congr rfl fun j _ => ?_
      rw [coeff_succ_X_mul]; simp
    rw [h1, coeff_C_mul, coeff_derivative, eq_div_iff hk]
    push_cast; rfl
  constructor
  · rintro ⟨h, h0⟩ k
    cases k with
    | zero => simpa using h0
    | succ k => rw [ite_eq_right (Nat.succ_ne_zero k)]; exact (key k).2 (by rw [h])
  · intro h
    refine ⟨PowerSeries.ext fun k => (key k).1 ?_, by simpa using h 0⟩
    simpa using h (k + 1)

/-- Integration of a logarithmic derivative, `X x' = σ d`: `x_k = σ d_k / k`.
`log!` ends with this step, and so do the integrals behind `atan` and `asin`. -/
theorem integ_iff {x d : K⟦X⟧} {σ x₀ : K} (hd : coeff 0 d = 0) :
    (X * d⁄dX x = C σ * d ∧ coeff 0 x = x₀) ↔
      ∀ k, coeff k x = if k = 0 then x₀ else σ * coeff k d / k := by
  constructor
  · rintro ⟨h, h0⟩ k
    rcases Nat.eq_zero_or_pos k with rfl | hk
    · simpa using h0
    · have hk' : (k : K) ≠ 0 := by exact_mod_cast hk.ne'
      rw [ite_eq_right hk.ne', eq_div_iff hk', ← coeff_C_mul, ← h, coeff_theta, mul_comm]
  · intro h
    refine ⟨PowerSeries.ext fun k => ?_, by simpa using h 0⟩
    rw [coeff_theta, coeff_C_mul]
    rcases Nat.eq_zero_or_pos k with rfl | hk
    · simp [hd]
    · have hk' : (k : K) ≠ 0 := by exact_mod_cast hk.ne'
      rw [h k, ite_eq_right hk.ne']; field_simp

/-- J.C.P. Miller's recurrence for `p = a ^ r` with an arbitrary exponent
`r : K`, as the linear equation `a p' = r a' p`: `powcoeff`. -/
theorem miller_iff {p a : K⟦X⟧} {r p₀ : K} (ha : coeff 0 a ≠ 0) :
    (a * d⁄dX p = C r * (d⁄dX a * p) ∧ coeff 0 p = p₀) ↔
      ∀ k, coeff k p = if k = 0 then p₀
        else (∑ j ∈ range k, ((r + 1) * ((j + 1 : ℕ) : K) - k)
          * coeff (j + 1) a * coeff (k - 1 - j) p) / (k * coeff 0 a) := by
  have key : ∀ k : ℕ, coeff (k + 1) p = (∑ j ∈ range (k + 1),
        ((r + 1) * ((j + 1 : ℕ) : K) - ((k + 1 : ℕ) : K))
          * coeff (j + 1) a * coeff (k + 1 - 1 - j) p) / (((k + 1 : ℕ) : K) * coeff 0 a)
      ↔ coeff k (a * d⁄dX p) = coeff k (C r * (d⁄dX a * p)) := by
    intro k
    have hk : ((k + 1 : ℕ) : K) ≠ 0 := by exact_mod_cast Nat.succ_ne_zero k
    rw [eq_div_iff (mul_ne_zero hk ha), coeff_C_mul, coeff_mul_range, coeff_mul_range,
      sum_range_succ' (fun j => coeff j a * coeff (k - j) (d⁄dX p)),
      Nat.sub_zero, coeff_derivative]
    -- the top term of the right-hand sum of `a p'` over `j + 1 ≤ k + 1` vanishes
    have h1 : ∑ j ∈ range k, coeff (j + 1) a * coeff (k - (j + 1)) (d⁄dX p)
        = ∑ j ∈ range (k + 1), coeff (j + 1) a * ((k - j : K) * coeff (k - j) p) := by
      rw [sum_range_succ, sub_self, zero_mul, mul_zero, add_zero]
      refine sum_congr rfl fun j hj => ?_
      have hj := mem_range.1 hj
      rw [coeff_derivative, show k - (j + 1) + 1 = k - j by omega]
      have : ((k - (j + 1) : ℕ) : K) + 1 = k - j := by
        rw [Nat.cast_sub (by omega)]; push_cast; ring
      rw [this]; ring
    rw [h1]
    have h2 : ∑ j ∈ range (k + 1), ((r + 1) * ((j + 1 : ℕ) : K) - ((k + 1 : ℕ) : K))
          * coeff (j + 1) a * coeff (k + 1 - 1 - j) p
        = r * ∑ j ∈ range (k + 1), coeff j (d⁄dX a) * coeff (k - j) p
          - ∑ j ∈ range (k + 1), coeff (j + 1) a * ((k - j : K) * coeff (k - j) p) := by
      rw [mul_sum, ← sum_sub_distrib]
      refine sum_congr rfl fun j _ => ?_
      rw [coeff_derivative, Nat.add_sub_cancel]; push_cast; ring
    rw [h2]
    push_cast
    constructor <;> intro h <;> linear_combination h
  constructor
  · rintro ⟨h, h0⟩ k
    cases k with
    | zero => simpa using h0
    | succ k => rw [ite_eq_right (Nat.succ_ne_zero k)]; exact (key k).2 (by rw [h])
  · intro h
    refine ⟨PowerSeries.ext fun k => (key k).1 ?_, by simpa using h 0⟩
    simpa using h (k + 1)

/-- Square root with the symmetric half sum, `x² = ω a`: `sqrtcoeff`. The
weight `ω` is `1` for a plain square root; the jets use `ω ∈ {1, 2}` to absorb
an odd binary exponent. -/
theorem sqrt_iff {x a : K⟦X⟧} {ω x₀ : K} (hx₀ : x₀ ≠ 0) (h₀ : x₀ * x₀ = ω * coeff 0 a) :
    (x * x = C ω * a ∧ coeff 0 x = x₀) ↔
      ∀ k, coeff k x = if k = 0 then x₀
        else (ω * coeff k a
          - (2 * ∑ j ∈ range ((k - 1) / 2), coeff (j + 1) x * coeff (k - 1 - j) x
             + if Even k then coeff (k / 2) x * coeff (k / 2) x else 0)) / (2 * coeff 0 x) := by
  have fold : ∀ k : ℕ, coeff (k + 1) (x * x) = 2 * coeff 0 x * coeff (k + 1) x
      + (2 * ∑ j ∈ range (k / 2), coeff (j + 1) x * coeff (k - j) x
          + if Even (k + 1) then coeff ((k + 1) / 2) x * coeff ((k + 1) / 2) x else 0) := by
    intro k
    rw [coeff_sq_range, show (k + 1 + 1) / 2 = k / 2 + 1 by omega, sum_range_succ']
    have : ∑ j ∈ range (k / 2), coeff (j + 1) x * coeff (k + 1 - (j + 1)) x
        = ∑ j ∈ range (k / 2), coeff (j + 1) x * coeff (k - j) x :=
      sum_congr rfl fun j _ => by rw [Nat.add_sub_add_right]
    rw [this, Nat.sub_zero]; ring
  constructor
  · rintro ⟨h, h0⟩ k
    cases k with
    | zero => simpa using h0
    | succ k =>
      have h2 : 2 * coeff 0 x ≠ 0 := by rw [h0]; exact mul_ne_zero two_ne_zero hx₀
      rw [ite_eq_right (Nat.succ_ne_zero k), eq_div_iff h2, Nat.add_sub_cancel]
      have := fold k
      rw [h, coeff_C_mul] at this
      linear_combination -this
  · intro h
    have h0 : coeff 0 x = x₀ := by simpa using h 0
    have h2 : 2 * coeff 0 x ≠ 0 := by rw [h0]; exact mul_ne_zero two_ne_zero hx₀
    refine ⟨PowerSeries.ext fun k => ?_, h0⟩
    cases k with
    | zero => rw [coeff_C_mul, coeff_mul_range]; simpa [h0] using h₀
    | succ k =>
      have := h (k + 1)
      rw [ite_eq_right (Nat.succ_ne_zero k), eq_div_iff h2, Nat.add_sub_cancel] at this
      rw [fold k, coeff_C_mul]
      linear_combination this

end CharZero
end Field

end PadeTaylor.Series
