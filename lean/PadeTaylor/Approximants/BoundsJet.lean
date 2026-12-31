module

public import PadeTaylor.Approximants.BoundsTaylor

/-!
# Inexact jet and rational evaluation certificates

The known jet contributes a finite sum of coefficient errors. A rational read can be checked
against the same data by evaluating its residual, even after rank loss or coefficient dropping.
The meromorphic version uses a known analytic numerator and denominator, which may have zeros
inside the disc.
-/

@[expose] public section
noncomputable section

namespace PadeTaylor.Approximants.Bounds

open Metric

/-- Read the first `N` local coefficients, centred at `t = 0`. -/
def readJet (a : ℕ → ℂ) (N : ℕ) (t : ℂ) : ℂ :=
  ∑ n ∈ Finset.range N, a n * t ^ n

/-- Absolute cost of componentwise uncertainties of the first `N` coefficients. -/
def allowance (e : ℕ → ℝ) (N : ℕ) (r : ℝ) : ℝ :=
  ∑ n ∈ Finset.range N, e n * r ^ n

/-- The supplied vector `a` contains the first `N` Taylor coefficients up to errors `e`. -/
def JetBound (f : ℂ → ℂ) (c : ℂ) (N : ℕ) (a : ℕ → ℂ) (e : ℕ → ℝ) : Prop :=
  ∀ n < N, ‖(n.factorial : ℂ)⁻¹ * iteratedDeriv n f c - a n‖ ≤ e n

variable {f : ℂ → ℂ} {a b : ℕ → ℂ} {e : ℕ → ℝ} {c z t : ℂ} {R M : ℝ} {d N : ℕ}

/-- Componentwise errors give an absolute read error with no relative-error assumption at
zero coefficients. -/
theorem readJet_sub_le (h : ∀ n < N, ‖a n - b n‖ ≤ e n) (t : ℂ) :
    ‖readJet a N t - readJet b N t‖ ≤ allowance e N ‖t‖ := by
  unfold readJet allowance
  rw [← Finset.sum_sub_distrib]
  refine norm_sum_le_of_le _ (fun n hn ↦ ?_)
  rw [← sub_mul, norm_mul, norm_pow]
  exact mul_le_mul_of_nonneg_right (h n (Finset.mem_range.mp hn)) (by positivity)

/-- Add the finite coefficient cost to the Cauchy tail. The circle bound is on the
`d`-th derivative, so the case `d = 0` needs only a bound on the function itself. -/
theorem taylor_inexact (hf : DifferentiableOn ℂ f (ball c R))
    (hg : DiffContOnCl ℂ (iteratedDeriv d f) (ball c R))
    (hM : ∀ w ∈ sphere c R, ‖iteratedDeriv d f w‖ ≤ M) (hz : ‖z-c‖ < R) (hd : d ≤ N)
    (ha : JetBound f c N a e) :
    ‖f z - readJet a N (z-c)‖ ≤ remainder d N M R ‖z-c‖ + allowance e N ‖z-c‖ :=
  (norm_sub_le_norm_sub_add_norm_sub _ _ _).trans
    (add_le_add (taylor_of_deriv hf hg hM hz hd) (readJet_sub_le ha (z-c)))

/-- A nonzero computed denominator and a known residual certify a rational read. The
residual is evaluated on the *computed* coefficients, so a dropped pivot or an inaccurate
solve cannot silently be treated as exact contact. -/
theorem residual {u v p q : ℂ} {E : ℝ} (h : ‖u - v‖ ≤ E) (hq : q ≠ 0) :
    ‖u - p / q‖ ≤ E + ‖q * v - p‖ / ‖q‖ := by
  refine (norm_sub_le_norm_sub_add_norm_sub _ v _).trans (add_le_add h (le_of_eq ?_))
  rw [← norm_div, sub_div, mul_div_cancel_left₀ _ hq]

/-- A finite-jet certificate for any Padé read on a regular disc. The extra residual
is available directly from the input jet and the read numerator and denominator. -/
theorem pade_inexact (hf : DifferentiableOn ℂ f (ball c R))
    (hg : DiffContOnCl ℂ (iteratedDeriv d f) (ball c R))
    (hM : ∀ w ∈ sphere c R, ‖iteratedDeriv d f w‖ ≤ M) (hz : ‖z-c‖ < R) (hd : d ≤ N)
    (ha : JetBound f c N a e) (p q : ℂ) (hq : q ≠ 0) :
    ‖f z - p / q‖ ≤ remainder d N M R ‖z-c‖ + allowance e N ‖z-c‖ +
      ‖q * readJet a N (z-c) - p‖ / ‖q‖ :=
  residual (taylor_inexact hf hg hM hz hd ha) hq

/-- Resolving the denominator is a strict acceptance check. Its lower bound proves
nonvanishing of the true denominator. -/
theorem denominator {b q : ℂ} {δ : ℝ} (hb : ‖b - q‖ ≤ δ) (hq : δ < ‖q‖) :
    b ≠ 0 ∧ ‖q‖ - δ ≤ ‖b‖ := by
  have h : ‖q‖ - δ ≤ ‖b‖ := by
    have h' := norm_sub_norm_le q b
    rw [norm_sub_rev] at h'
    exact sub_le_comm.mp (h'.trans hb)
  exact ⟨norm_pos_iff.mp ((sub_pos.mpr hq).trans_le h), h⟩

/-- A quotient enclosure using a numerator bound, a denominator bound, and an arbitrary
candidate read. The residual term can account for a rounded final division as well. -/
theorem quotient {a b p q v : ℂ} {ε δ : ℝ} (ha : ‖a - p‖ ≤ ε) (hb : ‖b - q‖ ≤ δ)
    (hq : δ < ‖q‖) :
    ‖a / b - v‖ ≤ (ε + ‖v‖ * δ + ‖p - v * q‖) / (‖q‖ - δ) := by
  obtain ⟨hne, hlo⟩ := denominator hb hq
  apply (le_div_iff₀ (sub_pos.mpr hq)).mpr
  refine (mul_le_mul_of_nonneg_left hlo (norm_nonneg _)).trans ?_
  rw [← norm_mul, sub_mul, div_mul_cancel₀ _ hne,
    show a - v * b = (a - p) - v * (b - q) + (p - v * q) by ring]
  refine (norm_add_le _ _).trans (add_le_add_left ?_ _)
  refine (norm_sub_le _ _).trans (add_le_add ha ?_)
  rw [norm_mul]
  exact mul_le_mul_of_nonneg_left hb (norm_nonneg _)

/-- The exact final division version of the quotient enclosure, as in `_ratio_error`.
The strict gap condition excludes unresolved poles. -/
theorem ratio {a b p q : ℂ} {ε δ : ℝ} (ha : ‖a - p‖ ≤ ε) (hb : ‖b - q‖ ≤ δ)
    (hq : δ < ‖q‖) :
    ‖a / b - p / q‖ ≤ (ε + ‖p / q‖ * δ) / (‖q‖ - δ) := by
  have hne := norm_pos_iff.mp ((norm_nonneg _).trans_lt (hb.trans_lt hq))
  simpa only [div_mul_cancel₀ _ hne, sub_self, norm_zero, add_zero] using
    quotient (v := p / q) ha hb hq

end PadeTaylor.Approximants.Bounds
