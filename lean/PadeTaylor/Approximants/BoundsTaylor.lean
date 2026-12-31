module

public import Mathlib.Analysis.Complex.TaylorSeries
public import Mathlib.Analysis.Complex.Liouville
public import Mathlib.Tactic.FieldSimp
public import Mathlib.Tactic.Ring

/-!
# Truncation certificates from Cauchy's estimate

`N` counts the retained coefficients, starting with the constant term. Work in the coordinate
in which the radius and derivatives are supplied. A bound on the derivative of order `d` (for
an ODE, its right hand side) saves the falling factorial `N! / (N - d)!`. No condition on the
shape of the last few coefficients is needed.
-/

@[expose] public section
noncomputable section

namespace PadeTaylor.Approximants.Bounds

open Metric

variable {f : ℂ → ℂ} {c z : ℂ} {R M : ℝ} {d N : ℕ}

/-- Remainder majorant for `N` Taylor coefficients and a bound `M` on derivative `d` on
radius `R`. The read depth is the absolute distance `r` from the centre. Use for `r < R`
and `d ≤ N`. -/
def remainder (d N : ℕ) (M R r : ℝ) : ℝ :=
  M * r ^ d / N.descFactorial d * (r / R) ^ (N - d) / (1 - r / R)

/-- Each omitted Taylor term is bounded by the geometric envelope coming from the Cauchy
estimate on the `d`-th derivative. -/
theorem term_le (hf : DiffContOnCl ℂ (iteratedDeriv d f) (ball c R))
    (hM : ∀ w ∈ sphere c R, ‖iteratedDeriv d f w‖ ≤ M) (hR : 0 < R)
    (hd : d ≤ N) (n : ℕ) (hn : N ≤ n) :
    ‖(n.factorial : ℂ)⁻¹ * iteratedDeriv n f c * (z - c) ^ n‖ ≤
      M * ‖z - c‖ ^ d / N.descFactorial d * (‖z - c‖ / R) ^ (n - d) := by
  have hdn := hd.trans hn
  have he : iteratedDeriv (n - d) (iteratedDeriv d f) = iteratedDeriv n f := by
    rw [iteratedDeriv_eq_iterate, iteratedDeriv_eq_iterate, ← Function.iterate_add_apply,
      Nat.sub_add_cancel hdn, iteratedDeriv_eq_iterate]
  have he' := Complex.norm_iteratedDeriv_le_of_forall_mem_sphere_norm_le (n - d) hR hf hM
  rw [he] at he'
  have hfac : (0 : ℝ) < (n - d).factorial := by exact_mod_cast Nat.factorial_pos _
  have hdesc : (0 : ℝ) < N.descFactorial d := by exact_mod_cast Nat.descFactorial_pos.mpr hd
  rw [norm_mul, norm_mul, norm_inv, Complex.norm_natCast, norm_pow,
    ← div_eq_inv_mul, ← Nat.factorial_mul_descFactorial hdn, Nat.cast_mul]
  calc
    _ ≤ ‖iteratedDeriv n f c‖ / ((n - d).factorial * (N.descFactorial d : ℝ)) * ‖z-c‖ ^ n :=
      mul_le_mul_of_nonneg_right (div_le_div_of_nonneg_left (norm_nonneg _)
        (mul_pos hfac hdesc) (mul_le_mul_of_nonneg_left
          (Nat.cast_le.mpr (Nat.descFactorial_le d hn)) hfac.le)) (by positivity)
    _ ≤ ((n - d).factorial * M / R ^ (n - d)) /
        ((n - d).factorial * (N.descFactorial d : ℝ)) * ‖z-c‖ ^ n :=
      mul_le_mul_of_nonneg_right (div_le_div_of_nonneg_right he' (mul_pos hfac hdesc).le)
        (by positivity)
    _ = _ := by
      rw [show ‖z-c‖ ^ n = ‖z-c‖ ^ (n-d) * ‖z-c‖ ^ d by rw [← pow_add, Nat.sub_add_cancel hdn],
        div_pow]
      field_simp

/-- With `N` retained coefficients, a circle bound on derivative `d` controls the entire
Taylor truncation error at every interior point, including the centre. -/
theorem taylor_of_deriv (hf : DifferentiableOn ℂ f (ball c R))
    (hg : DiffContOnCl ℂ (iteratedDeriv d f) (ball c R))
    (hM : ∀ w ∈ sphere c R, ‖iteratedDeriv d f w‖ ≤ M) (hz : ‖z-c‖ < R) (hd : d ≤ N) :
    ‖f z - ∑ n ∈ Finset.range N, (n.factorial : ℂ)⁻¹ * iteratedDeriv n f c * (z-c)^n‖ ≤
      remainder d N M R ‖z-c‖ := by
  have hR := lt_of_le_of_lt (norm_nonneg _) hz
  have hs : HasSum (fun n : ℕ ↦ (n.factorial : ℂ)⁻¹ * iteratedDeriv n f c * (z-c)^n)
      (f z) := by
    convert Complex.hasSum_taylorSeries_on_ball hf (mem_ball_iff_norm.mpr hz) using 1
    funext n
    simp only [smul_eq_mul]
    ring
  have geo := (hasSum_geometric_of_lt_one (div_nonneg (norm_nonneg _) hR.le)
    ((div_lt_one hR).mpr hz)).mul_left
      (M * ‖z-c‖ ^ d / N.descFactorial d * (‖z-c‖ / R) ^ (N-d))
  unfold remainder
  rw [div_eq_mul_inv _ (1 - _)]
  apply ((hasSum_nat_add_iff' N).mpr hs).norm_le_of_bounded geo
  intro i
  rw [mul_assoc _ ((‖z-c‖ / R) ^ (N-d)), ← pow_add, show N-d+i = i+N-d by omega]
  exact term_le hg hM hR hd _ (by omega)

/-- A bound on the function on the boundary of the disc gives a geometric Taylor error
bound at any interior point. The polynomial uses exactly the first `N` coefficients. -/
theorem taylor (hf : DiffContOnCl ℂ f (ball c R)) (hM : ∀ w ∈ sphere c R, ‖f w‖ ≤ M)
    (hz : ‖z-c‖ < R) (N : ℕ) :
    ‖f z - ∑ n ∈ Finset.range N, (n.factorial : ℂ)⁻¹ * iteratedDeriv n f c * (z-c)^n‖ ≤
      M * (‖z-c‖ / R)^N / (1 - ‖z-c‖ / R) := by
  simpa [remainder] using taylor_of_deriv hf.differentiableOn
    (d := 0) (by simpa using hf) (by simpa using hM) hz (Nat.zero_le N)

end PadeTaylor.Approximants.Bounds
