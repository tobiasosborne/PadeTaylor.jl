module

public import PadeTaylor.Approximants.Pade
public import Mathlib.Algebra.Polynomial.Taylor
public import Mathlib.Analysis.Analytic.Polynomial
public import Mathlib.Analysis.Complex.Basic
public import Mathlib.Analysis.Calculus.Deriv.Polynomial
public import Mathlib.Analysis.Calculus.IteratedDeriv.Lemmas
public import Mathlib.Analysis.Calculus.ContDiff.RCLike
public import Mathlib.Data.Nat.Choose.Cast
public import Mathlib.Tactic.FieldSimp

/-!
# Analytic contact of a Padé pair

For an analytic germ `f` at zero and a polynomial `D` of degree at most `n`, let
`g = D f` as germs. If `(p,q)` is any Frobenius pair in the `n`th row, then
`Dp` is *exactly* the Taylor polynomial of `qg` through degree `m+n`.
This identity holds before any cancellation, including at a defective entry.
-/

@[expose] public section
noncomputable section

open Filter Polynomial PowerSeries
open scoped Topology

namespace PadeTaylor.Approximants.Pade

variable {f g : ℂ → ℂ} {c : ℂ} {m n : ℕ} {p q D : ℂ[X]}

/-- The formal jet in the unscaled local coordinate `z - c`. -/
def jet (f : ℂ → ℂ) (c : ℂ) : ℂ⟦X⟧ :=
  PowerSeries.mk fun k ↦ (k.factorial : ℂ)⁻¹ * iteratedDeriv k f c

@[simp] theorem coeff_jet (f : ℂ → ℂ) (c : ℂ) (k : ℕ) :
    PowerSeries.coeff k (jet f c) = (k.factorial : ℂ)⁻¹ * iteratedDeriv k f c := by
  rw [jet, coeff_mk]

@[simp] theorem constantCoeff_jet (f : ℂ → ℂ) (c : ℂ) :
    PowerSeries.constantCoeff (jet f c) = f c := by
  rw [← coeff_zero_eq_constantCoeff_apply]
  simp

theorem jet_congr (h : f =ᶠ[𝓝 c] g) : jet f c = jet g c := by
  ext k
  rw [coeff_jet, coeff_jet, h.iteratedDeriv_eq k]

theorem jet_mul (hf : AnalyticAt ℂ f c) (hg : AnalyticAt ℂ g c) :
    jet (f * g) c = jet f c * jet g c := by
  ext k
  simp only [coeff_jet, iteratedDeriv_mul hf.contDiffAt hg.contDiffAt, Finset.mul_sum,
    PowerSeries.coeff_mul, Finset.Nat.sum_antidiagonal_eq_sum_range_succ_mk, Nat.succ_eq_add_one]
  refine Finset.sum_congr rfl fun i hi ↦ ?_
  rw [Nat.cast_choose _ (Nat.lt_succ_iff.mp (Finset.mem_range.mp hi))]
  field_simp [Nat.factorial_ne_zero]

theorem jet_sub (hf : AnalyticAt ℂ f c) (hg : AnalyticAt ℂ g c) :
    jet (f - g) c = jet f c - jet g c := by
  ext k
  rw [map_sub, coeff_jet, coeff_jet, coeff_jet, iteratedDeriv_sub hf.contDiffAt hg.contDiffAt,
    mul_sub]

theorem polynomial_analytic (p : ℂ[X]) (c : ℂ) : AnalyticAt ℂ p.eval c :=
  AnalyticOnNhd.eval_polynomial p c (Set.mem_univ c)

/-- The analytic jet of a polynomial is its algebraic Taylor expansion. -/
theorem jet_polynomial (p : ℂ[X]) (c : ℂ) :
    jet p.eval c = (p.taylor c : ℂ⟦X⟧) := by
  have hd (k : ℕ) : iteratedDeriv k p.eval = (derivative^[k] p).eval := by
    induction k with
    | zero => rw [iteratedDeriv_zero, Function.iterate_zero_apply]
    | succ k ih =>
      rw [iteratedDeriv_succ, ih, Function.iterate_succ_apply']
      funext x
      exact Polynomial.deriv _
  ext k
  rw [coeff_jet, hd, ← factorial_smul_hasseDeriv, LinearMap.smul_apply]
  simp only [eval_mul, eval_natCast,
    nsmul_eq_mul, Polynomial.coeff_coe, taylor_coeff]
  exact inv_mul_cancel_left₀ (show (k.factorial : ℂ) ≠ 0 by exact_mod_cast Nat.factorial_ne_zero k) _

@[simp] theorem jet_polynomial_zero (p : ℂ[X]) : jet p.eval 0 = (p : ℂ⟦X⟧) := by
  rw [jet_polynomial, taylor_zero]

theorem eval_trunc_jet (f : ℂ → ℂ) (c z : ℂ) (N : ℕ) :
    (trunc N (jet f c)).eval z =
      ∑ k ∈ Finset.range N, (k.factorial : ℂ)⁻¹ * iteratedDeriv k f c * z ^ k := by
  simpa only [coeff_jet, RingHom.id_apply, eval₂_id] using
    (eval₂_trunc_eq_sum_range z (RingHom.id ℂ) N (jet f c))

/-- Multiplying through by an exact denominator turns Padé contact into an
ordinary Taylor truncation. The denominator need only clear the germ. -/
theorem Pair.mul_trunc (h : Pair (jet f 0) m n p q) (hf : AnalyticAt ℂ f 0)
    (hD : D.natDegree ≤ n) (hg : g =ᶠ[𝓝 0] D.eval * f) :
    trunc (m + n + 1) (jet (q.eval * g) 0) = D * p := by
  have ha := ((polynomial_analytic D 0).mul hf).congr hg.symm
  have hd : (D * p).natDegree ≤ m + n :=
    natDegree_mul_le.trans ((Nat.add_le_add hD h.left).trans (add_comm n m).le)
  have hc : (PowerSeries.X : ℂ⟦X⟧) ^ (m + n + 1) ∣
      jet (q.eval * g) 0 - ((D * p : ℂ[X]) : ℂ⟦X⟧) := by
    rw [jet_mul (polynomial_analytic q 0) ha, jet_congr hg, jet_mul (polynomial_analytic D 0) hf,
      jet_polynomial_zero, jet_polynomial_zero, coe_mul, mul_left_comm, ← mul_sub]
    exact dvd_mul_of_dvd_right h.contact _
  ext k
  rw [coeff_trunc]
  split
  · next hk =>
    have e := PowerSeries.X_pow_dvd_iff.mp hc k hk
    rwa [map_sub, Polynomial.coeff_coe, sub_eq_zero] at e
  · exact (coeff_eq_zero_of_natDegree_lt (by omega)).symm

/-- The weighted error of a Padé pair is the Taylor remainder of its cleared numerator. -/
theorem Pair.cleared_error (h : Pair (jet f 0) m n p q) (hf : AnalyticAt ℂ f 0)
    (hD : D.natDegree ≤ n) (hg : g =ᶠ[𝓝 0] D.eval * f) (z : ℂ) :
    q.eval z * g z - D.eval z * p.eval z =
      (q.eval * g) z - ∑ k ∈ Finset.range (m + n + 1),
        (k.factorial : ℂ)⁻¹ * iteratedDeriv k (q.eval * g) 0 * z ^ k := by
  rw [← eval_trunc_jet, h.mul_trunc hf hD hg, eval_mul]
  rfl

end PadeTaylor.Approximants.Pade
