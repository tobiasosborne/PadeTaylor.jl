module

public import Mathlib.RingTheory.PowerSeries.Derivative
public import Mathlib.RingTheory.PowerSeries.Inverse
public import Mathlib.Algebra.MvPolynomial.Eval
public import Mathlib.Tactic.FieldSimp
public import Mathlib.Tactic.Ring

/-! In the local variable write w = D log τ. The simple density gives w directly.
For a double density integrate once with w(0) = 0. Only fixed nonzero integers
are inverted in the recurrence. -/
noncomputable section
public section
namespace PadeTaylor.Approximants.Tau
open PowerSeries
variable {K : Type*} [Field K] [CharZero K]

def integrate (v : K⟦X⟧) : K⟦X⟧ :=
  mk fun | 0 => 0 | n + 1 => coeff n v / (n + 1)

def term (w : ℕ → K) : ℕ → K
  | 0 => 1
  | n + 1 => (∑ i ∈ Finset.range (n + 1), w i * term w (n - i)) / (n + 1)
termination_by n => n
decreasing_by omega

def tau (w : K⟦X⟧) : K⟦X⟧ := mk (term fun n => coeff n w)

theorem recurrence (w : K⟦X⟧) :
    constantCoeff (tau w) = 1 ∧ d⁄dX (tau w) = w * tau w := by
  constructor
  · rw [← coeff_zero_eq_constantCoeff_apply, tau, coeff_mk, term]
  ext n
  rw [coeff_derivative, tau, coeff_mk, term, div_mul_cancel₀ _ (by exact_mod_cast n.succ_ne_zero),
    coeff_mul]
  simp only [coeff_mk]
  exact (Finset.Nat.sum_antidiagonal_eq_sum_range_succ
    (fun i j => coeff i w * term (fun k => coeff k w) j) n).symm

omit [CharZero K] in
theorem polynomial (n : ℕ) : ∃ p : MvPolynomial ℕ K,
    ∀ w : ℕ → K, MvPolynomial.eval w p = term w n := by
  classical
  induction n using Nat.strong_induction_on with
  | ind n ih =>
    cases n with
    | zero => exact ⟨1, fun _ => by rw [map_one, term]⟩
    | succ n =>
      have h : ∀ i, ∃ p : MvPolynomial ℕ K,
          ∀ w : ℕ → K, MvPolynomial.eval w p = term w (n - i) :=
        fun i => ih (n - i) (by omega)
      choose p hp using h
      refine ⟨(∑ i ∈ Finset.range (n + 1), MvPolynomial.X i * p i) *
        MvPolynomial.C ((n + 1 : K)⁻¹), fun w => ?_⟩
      rw [term, div_eq_mul_inv]
      simp only [map_mul, map_sum, MvPolynomial.eval_X, MvPolynomial.eval_C, hp]

omit [CharZero K] in
private theorem input_polynomial (E : K⟦X⟧) (c : K) (j n : ℕ) :
    ∃ p : MvPolynomial ℕ K, ∀ u : ℕ → K,
      MvPolynomial.eval u p = coeff n (integrate^[j] (C c * (mk u - E))) := by
  induction j generalizing n with
  | zero =>
    refine ⟨MvPolynomial.C c * (MvPolynomial.X n - MvPolynomial.C (coeff n E)), ?_⟩
    intro u
    simp [coeff_C_mul]
  | succ j ih =>
    cases n with
    | zero =>
      refine ⟨0, fun u => ?_⟩
      rw [Function.iterate_succ_apply', integrate, coeff_mk, map_zero]
    | succ n =>
      obtain ⟨p,hp⟩ := ih n
      refine ⟨p * MvPolynomial.C ((n + 1 : K)⁻¹), fun u => ?_⟩
      rw [map_mul, hp, MvPolynomial.eval_C, Function.iterate_succ_apply', integrate,
        coeff_mk]
      exact (div_eq_mul_inv _ _).symm

omit [CharZero K] in
/-- Every τ coefficient is polynomial in the given jet for fixed entire part,
scale and weight. In particular no pivot depends on the input. -/
theorem jet_polynomial (E : K⟦X⟧) (c : K) (j n : ℕ) :
    ∃ p : MvPolynomial ℕ K, ∀ u : ℕ → K,
      MvPolynomial.eval u p = coeff n (tau (integrate^[j] (C c * (mk u - E)))) := by
  choose v hv using input_polynomial E c j
  obtain ⟨p,hp⟩ := polynomial (K := K) n
  refine ⟨MvPolynomial.aeval v p, fun u => ?_⟩
  have he : MvPolynomial.eval u (MvPolynomial.aeval v p) =
      MvPolynomial.eval (fun i => MvPolynomial.eval u (v i)) p :=
    MvPolynomial.comp_aeval_apply v (MvPolynomial.aeval u) p
  simp only [he, hv, hp, tau, coeff_mk]

theorem simple (u : K⟦X⟧) (R κ : K) (hk : κ ≠ 0) :
    let t := tau (C (R / κ) * u)
    C R * u * t = C κ * d⁄dX t := by
  dsimp only
  rw [(recurrence _).2, ← mul_assoc, ← mul_assoc, ← map_mul, mul_div_cancel₀ _ hk]

theorem double (u : K⟦X⟧) (R : K) :
    let t := tau (integrate (C (-(R ^ 2)) * u))
    constantCoeff (d⁄dX t) = 0 ∧
    C (R ^ 2) * u * t ^ 2 = (d⁄dX t) ^ 2 - t * d⁄dX (d⁄dX t) := by
  let v := C (-(R ^ 2)) * u
  let w := integrate v
  have hw : d⁄dX w = v := by
    ext n
    rw [coeff_derivative, show w = integrate v from rfl, integrate, coeff_mk]
    exact div_mul_cancel₀ _ (by exact_mod_cast n.succ_ne_zero)
  change constantCoeff (d⁄dX (tau w)) = 0 ∧ _
  constructor
  · rw [(recurrence w).2, map_mul, ← coeff_zero_eq_constantCoeff_apply w]
    simp [w, integrate]
  · change C (R ^ 2) * u * tau w ^ 2 =
      (d⁄dX (tau w)) ^ 2 - tau w * d⁄dX (d⁄dX (tau w))
    rw [(recurrence w).2, Derivation.leibniz, hw, (recurrence w).2]
    simp only [smul_eq_mul, v, map_neg]
    ring

theorem integrated (v : K⟦X⟧) (n : ℕ) :
    d⁄dX^[n] (integrate^[n] v) = v := by
  induction n with
  | zero => rfl
  | succ n ih =>
    have h (u : K⟦X⟧) : d⁄dX (integrate u) = u := by
      ext k
      rw [coeff_derivative, integrate, coeff_mk]
      exact div_mul_cancel₀ _ (by exact_mod_cast k.succ_ne_zero)
    rw [Function.iterate_succ_apply' integrate, Function.iterate_succ_apply, h, ih]

/-- Density of order n+1 with an arbitrary specified entire part E. -/
theorem density (u E : K⟦X⟧) (R κ : K) (hk : κ ≠ 0) (n : ℕ) :
    let w := integrate^[n] (C (R ^ (n + 1) / κ) * (u - E))
    let t := tau w
    C (R ^ (n + 1)) * (u - E) = C κ * d⁄dX^[n] (d⁄dX t * t⁻¹) := by
  intro w t
  have ht : d⁄dX t * t⁻¹ = w := by
    have hu : constantCoeff t ≠ 0 := (recurrence w).1 ▸ one_ne_zero
    rw [show d⁄dX t = w * t from (recurrence w).2, mul_assoc,
      PowerSeries.mul_inv_cancel _ hu, mul_one]
  rw [ht]
  unfold w
  rw [integrated, ← mul_assoc, ← map_mul, mul_div_cancel₀ _ hk]

end PadeTaylor.Approximants.Tau
