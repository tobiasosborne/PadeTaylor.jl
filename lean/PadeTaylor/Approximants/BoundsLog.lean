module

public import PadeTaylor.Approximants.BoundsDerivative
public import Mathlib.Analysis.Calculus.LogDeriv
public import Mathlib.Analysis.Calculus.ContDiff.RCLike

/-!
# Error propagation in logarithmic differentiation

Use raw derivatives at the read point. The triangular equations are Leibniz's rule for
`(logDeriv f) * f = deriv f`. One local denominator check suffices for all orders. The
candidate vector may be rounded, so each row charges its own residual.
-/

@[expose] public section
noncomputable section

namespace PadeTaylor.Approximants.Bounds

open Filter
open scoped Topology

/-- The right hand side after moving every previous unknown to the other side. -/
def logNumerator (q v : ℕ → ℂ) (n : ℕ) : ℂ :=
  q (n+1) - ∑ i ∈ Finset.range n, (n.choose i : ℂ) * v i * q (n-i)

/-- Componentwise propagation through the previous rows. Here `q` approximates the raw
τ derivatives, `v` the raw derivatives of `τ′/τ`, with respective errors `E` and `B`. -/
def logNumeratorError (q v : ℕ → ℂ) (E B : ℕ → ℝ) (n : ℕ) : ℝ :=
  E (n+1) + ∑ i ∈ Finset.range n, (n.choose i : ℝ) *
    (B i * (‖q (n-i)‖ + E (n-i)) + ‖v i‖ * E (n-i))

/-- Test one triangular row. Its last numerator term is the residual of the actual solve. -/
def logStep (q v : ℕ → ℂ) (E B : ℕ → ℝ) (n : ℕ) : ℝ :=
  (logNumeratorError q v E B n + ‖v n‖ * E 0 + ‖logNumerator q v n - v n * q 0‖) /
    (‖q 0‖ - E 0)

variable {f : ℂ → ℂ} {z : ℂ} {p q u v : ℕ → ℂ} {E B : ℕ → ℝ} {j n : ℕ}

/-- Raw derivatives of `τ′/τ` obey the triangular equations wherever τ is regular and
nonzero. No branch of the logarithm is needed. -/
theorem log_equation (hf : AnalyticAt ℂ f z) (hne : f z ≠ 0) (n : ℕ) :
    logNumerator (fun k ↦ iteratedDeriv k f z) (fun k ↦ iteratedDeriv k (logDeriv f) z) n =
      iteratedDeriv n (logDeriv f) z * f z := by
  have he : deriv f =ᶠ[𝓝 z] logDeriv f * f := by
    filter_upwards [hf.continuousAt.eventually_ne hne] with w hw
    rw [Pi.mul_apply, logDeriv_apply, div_mul_cancel₀ _ hw]
  have hl : AnalyticAt ℂ (logDeriv f) z := hf.deriv.div hf hne
  rw [logNumerator, iteratedDeriv_succ', he.iteratedDeriv_eq n,
    iteratedDeriv_mul hl.contDiffAt hf.contDiffAt, Finset.sum_range_succ]
  simp

private theorem product_error {a b c d : ℂ} {ε δ : ℝ} (ha : ‖a - c‖ ≤ ε) (hb : ‖b - d‖ ≤ δ) :
    ‖a*b - c*d‖ ≤ ε * (‖d‖ + δ) + ‖c‖ * δ := by
  have hn : ‖b‖ ≤ ‖d‖ + δ := by
    have h := (norm_sub_norm_le b d).trans hb
    linarith
  rw [show a*b - c*d = (a-c)*b + c*(b-d) by ring]
  refine (norm_add_le _ _).trans (add_le_add ?_ ?_)
  · rw [norm_mul]
    exact mul_le_mul ha hn (norm_nonneg _) ((norm_nonneg _).trans ha)
  · rw [norm_mul]
    exact mul_le_mul_of_nonneg_left hb (norm_nonneg _)

/-- All input errors through order `n+1` and all solved rows below `n` bound the next
numerator, including the products of uncertainties. -/
theorem logNumerator_error (hq : ∀ i ≤ n+1, ‖p i - q i‖ ≤ E i)
    (hv : ∀ i < n, ‖u i - v i‖ ≤ B i) :
    ‖logNumerator p u n - logNumerator q v n‖ ≤ logNumeratorError q v E B n := by
  unfold logNumerator logNumeratorError
  rw [sub_sub_sub_comm]
  refine (norm_sub_le _ _).trans (add_le_add (hq _ le_rfl) ?_)
  rw [← Finset.sum_sub_distrib]
  refine norm_sum_le_of_le _ (fun i hi ↦ ?_)
  rw [mul_assoc, mul_assoc (n.choose i : ℂ), ← mul_sub, norm_mul, Complex.norm_natCast]
  exact mul_le_mul_of_nonneg_left
    (product_error (hv _ (Finset.mem_range.mp hi)) (hq _ (by omega))) (by positivity)

/-- A finite certificate for an arbitrary logarithmic derivative. If the denominator gap
is positive and each of the `j+1` rows passes its check, the true τ is nonzero and the read
error at order `j` is at most the recorded radius. -/
theorem log_checked (hf : AnalyticAt ℂ f z)
    (hE : ∀ i ≤ j+1, ‖iteratedDeriv i f z - q i‖ ≤ E i) (hgap : E 0 < ‖q 0‖)
    (hB : ∀ n ≤ j, logStep q v E B n ≤ B n) :
    f z ≠ 0 ∧ ‖iteratedDeriv j (logDeriv f) z - v j‖ ≤ B j := by
  have h0 : ‖f z - q 0‖ ≤ E 0 := by simpa using hE 0 (Nat.zero_le _)
  have hne := (denominator h0 hgap).1
  refine ⟨hne, ?_⟩
  suffices hh : ∀ n ≤ j, ‖iteratedDeriv n (logDeriv f) z - v n‖ ≤ B n from hh j le_rfl
  intro n
  induction n using Nat.strong_induction_on with
  | ind n ih =>
    intro hn
    have ha := logNumerator_error (n := n) (p := fun i ↦ iteratedDeriv i f z)
      (u := fun i ↦ iteratedDeriv i (logDeriv f) z)
      (fun i hi ↦ hE i (by omega)) (fun i hi ↦ ih i hi (by omega))
    have he := quotient (v := v n) ha h0 hgap
    rw [log_equation hf hne, mul_div_cancel_right₀ _ hne] at he
    exact he.trans (hB n hn)

/-- The error vector obtained by solving the row checks at equality, from left to right.
As in the kernel, evaluate only after resolving the denominator. -/
def logError (q v : ℕ → ℂ) (E : ℕ → ℝ) (n : ℕ) : ℝ :=
  logStep q v E (fun i ↦ if _hi : i < n then logError q v E i else 0) n
termination_by n

theorem logError_eq (q v : ℕ → ℂ) (E : ℕ → ℝ) (n : ℕ) :
    logError q v E n = logStep q v E (logError q v E) n := by
  rw [logError]
  unfold logStep logNumeratorError
  congr 4
  apply Finset.sum_congr rfl
  intro i hi
  simp only [dite_eq_left (Finset.mem_range.mp hi)]

/-- The recursively computed bound works at every order, with no external choice of a
certificate vector. -/
theorem log_bound (hf : AnalyticAt ℂ f z)
    (hE : ∀ i ≤ j+1, ‖iteratedDeriv i f z - q i‖ ≤ E i) (hgap : E 0 < ‖q 0‖) (v : ℕ → ℂ) :
    f z ≠ 0 ∧ ‖iteratedDeriv j (logDeriv f) z - v j‖ ≤ logError q v E j :=
  log_checked hf hE hgap fun n _ ↦ (logError_eq q v E n).symm.le

end PadeTaylor.Approximants.Bounds
