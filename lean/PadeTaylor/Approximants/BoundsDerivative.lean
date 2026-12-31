module

public import PadeTaylor.Approximants.BoundsJet
public import Mathlib.Analysis.Calculus.IteratedDeriv.Lemmas
public import Mathlib.Analysis.SpecificLimits.Normed
public import Mathlib.Tactic.Linarith

/-!
# Certificates for every derivative of a truncated jet

Each omitted term of derivative `j` costs a falling factorial. Relative to the first omitted
term this grows no faster than `choose (i+j) j` at offset `i`, so the sum of the majorant is
explicit even at the centre. The derivative being read and the derivative bounded on the
circle can be different.
-/

@[expose] public section
noncomputable section

namespace PadeTaylor.Approximants.Bounds

open Metric

variable {f : ℂ → ℂ} {a : ℕ → ℂ} {e : ℕ → ℝ} {c z : ℂ} {R M : ℝ} {d j N : ℕ}

/-- Coefficients of derivative `j`, expressed in the same local coordinate. -/
def rawJet (a : ℕ → ℂ) (j n : ℕ) : ℂ :=
  ((n+j).descFactorial j : ℂ) * a (n+j)

/-- Absolute coefficient radii after differentiation. -/
def rawError (e : ℕ → ℝ) (j n : ℕ) : ℝ :=
  (n+j).descFactorial j * e (n+j)

/-- The arithmetic of `rawJet` agrees with differentiating the actual finite read. -/
theorem iteratedDeriv_readJet (a : ℕ → ℂ) (hj : j ≤ N) (t : ℂ) :
    iteratedDeriv j (readJet a N) t = readJet (rawJet a j) (N-j) t := by
  change iteratedDeriv j (fun x ↦ ∑ i ∈ Finset.range N, a i * x ^ i) t = _
  rw [iteratedDeriv_fun_sum (f := fun i x ↦ a i * x ^ i) (by intros; fun_prop)]
  simp only [iteratedDeriv_const_mul_field, iteratedDeriv_pow]
  conv_lhs => rw [← Nat.add_sub_of_le hj, Finset.sum_range_add]
  rw [Finset.sum_eq_zero (s := Finset.range j) (by
    intro i hi
    simp [Nat.descFactorial_of_lt (Finset.mem_range.mp hi)]), zero_add]
  refine Finset.sum_congr rfl fun i _ ↦ ?_
  rw [Nat.add_comm j i, Nat.add_sub_cancel]
  unfold rawJet
  ring

private theorem coeff_deriv (f : ℂ → ℂ) (c : ℂ) (j n : ℕ) :
    (n.factorial : ℂ)⁻¹ * iteratedDeriv n (iteratedDeriv j f) c =
      rawJet (fun k ↦ (k.factorial : ℂ)⁻¹ * iteratedDeriv k f c) j n := by
  have he : iteratedDeriv n (iteratedDeriv j f) = iteratedDeriv (n+j) f := by
    simp only [iteratedDeriv_eq_iterate, Function.iterate_add_apply]
  have hd : ((n+j).descFactorial j : ℂ) ≠ 0 := by
    exact_mod_cast (Nat.descFactorial_pos.mpr (Nat.le_add_left _ _)).ne'
  rw [he, rawJet, ← Nat.factorial_mul_descFactorial (Nat.le_add_left j n), Nat.add_sub_cancel,
    Nat.cast_mul]
  field_simp [Nat.factorial_ne_zero]

/-- One coefficient enclosure covers every differentiated read of the same jet. -/
theorem JetBound.deriv (h : JetBound f c N a e) (j : ℕ) :
    JetBound (iteratedDeriv j f) c (N-j) (rawJet a j) (rawError e j) := by
  intro n hn
  rw [coeff_deriv, rawJet, rawJet, ← mul_sub, norm_mul, Complex.norm_natCast, rawError]
  exact mul_le_mul_of_nonneg_left (h _ (by omega)) (by positivity)

private theorem growth (k i j : ℕ) :
    (k+j+i).descFactorial j ≤ (k+j).descFactorial j * (i+j).choose j := by
  induction j with
  | zero => simp
  | succ j ih =>
    have h : (k+j+i+1) * (j+1) ≤ (k+j+1) * (i+j+1) := by nlinarith
    rw [show k + (j+1) + i = k+j+i+1 by omega, Nat.add_succ k j, Nat.add_succ i j,
      Nat.succ_descFactorial_succ, Nat.succ_descFactorial_succ]
    apply Nat.le_of_mul_le_mul_right _ (Nat.succ_pos j)
    calc
      _ ≤ ((k+j+i+1) * ((k+j).descFactorial j * (i+j).choose j)) * (j+1) :=
        Nat.mul_le_mul_right _ (Nat.mul_le_mul_left _ ih)
      _ = ((k+j+i+1) * (j+1)) * ((k+j).descFactorial j * (i+j).choose j) := by ring
      _ ≤ ((k+j+1) * (i+j+1)) * ((k+j).descFactorial j * (i+j).choose j) :=
        Nat.mul_le_mul_right _ h
      _ = _ := by
        rw [mul_assoc ((k+j+1) * (k+j).descFactorial j), ← Nat.add_one_mul_choose_eq]
        ring

/-- The first omitted term of the `j`-th derivative times the sum of a negative binomial
majorant. The supplied circle bound `M` is on derivative `d`. -/
def derivativeRemainder (d j N : ℕ) (M R r : ℝ) : ℝ :=
  M / N.descFactorial d * (1 / R) ^ (N-d) * N.descFactorial j * r ^ (N-j) /
    (1 - r / R) ^ (j+1)

private theorem derivative_term_le (hf : DiffContOnCl ℂ (iteratedDeriv d f) (ball c R))
    (hM : ∀ w ∈ sphere c R, ‖iteratedDeriv d f w‖ ≤ M) (hR : 0 < R)
    (hd : d ≤ N) (hj : j ≤ N) (i : ℕ) :
    ‖((i+(N-j)).factorial : ℂ)⁻¹ * iteratedDeriv (i+(N-j)) (iteratedDeriv j f) c *
      (z-c)^(i+(N-j))‖ ≤
      M / N.descFactorial d * (1/R)^(N-d) * N.descFactorial j * ‖z-c‖^(N-j) *
        ((i+j).choose j * (‖z-c‖ / R)^i) := by
  have h := term_le (z := c+1) hf hM hR hd (N+i) (by omega)
  simp only [add_sub_cancel_left, norm_one, one_pow, mul_one] at h
  have he : (N+i).descFactorial j ≤ N.descFactorial j * (i+j).choose j := by
    simpa only [Nat.sub_add_cancel hj] using growth (N-j) i j
  rw [coeff_deriv, rawJet, show i+(N-j)+j = N+i by omega, norm_mul, norm_mul,
    Complex.norm_natCast, norm_pow]
  refine (mul_le_mul_of_nonneg_right (mul_le_mul (Nat.cast_le.mpr he) h
    (norm_nonneg _) (by positivity)) (by positivity)).trans (le_of_eq ?_)
  rw [Nat.cast_mul, show N+i-d = N-d+i by omega, pow_add, pow_add, div_pow, one_pow, div_pow]
  ring

/-- Error on the `j`-th derivative of a Taylor polynomial. All bounds use the original
circle, even for reads near its boundary, with no division by the read distance. -/
theorem derivative_taylor (hf : DifferentiableOn ℂ f (ball c R))
    (hg : DiffContOnCl ℂ (iteratedDeriv d f) (ball c R))
    (hM : ∀ w ∈ sphere c R, ‖iteratedDeriv d f w‖ ≤ M) (hz : ‖z-c‖ < R)
    (hd : d ≤ N) (hj : j ≤ N) :
    ‖iteratedDeriv j f z - ∑ n ∈ Finset.range (N-j), (n.factorial : ℂ)⁻¹ *
      iteratedDeriv n (iteratedDeriv j f) c * (z-c)^n‖ ≤
      derivativeRemainder d j N M R ‖z-c‖ := by
  have hR := lt_of_le_of_lt (norm_nonneg _) hz
  have hfj : DifferentiableOn ℂ (iteratedDeriv j f) (ball c R) := by
    rw [iteratedDeriv_eq_iterate]
    exact ((hf.analyticOnNhd isOpen_ball).iterated_deriv _).differentiableOn
  have hs : HasSum (fun n : ℕ ↦ (n.factorial : ℂ)⁻¹ *
      iteratedDeriv n (iteratedDeriv j f) c * (z-c)^n) (iteratedDeriv j f z) := by
    convert Complex.hasSum_taylorSeries_on_ball hfj (mem_ball_iff_norm.mpr hz) using 1
    funext n
    simp only [smul_eq_mul]
    ring
  have hr : ‖‖z-c‖ / R‖ < 1 := by
    rw [Real.norm_of_nonneg (div_nonneg (norm_nonneg _) hR.le)]
    exact (div_lt_one hR).mpr hz
  have geo := (hasSum_choose_mul_geometric_of_norm_lt_one j hr).mul_left
    (M / N.descFactorial d * (1/R)^(N-d) * N.descFactorial j * ‖z-c‖^(N-j))
  simpa only [derivativeRemainder, mul_one_div] using
    ((hasSum_nat_add_iff' (N-j)).mpr hs).norm_le_of_bounded geo
      (derivative_term_le hg hM hR hd hj)

/-- Error for a derivative read by the actual finite polynomial with possibly inexact
coefficients. The same coefficient error vector can be used at every derivative order. -/
theorem derivative_inexact (hf : DifferentiableOn ℂ f (ball c R))
    (hg : DiffContOnCl ℂ (iteratedDeriv d f) (ball c R))
    (hM : ∀ w ∈ sphere c R, ‖iteratedDeriv d f w‖ ≤ M) (hz : ‖z-c‖ < R)
    (hd : d ≤ N) (hj : j ≤ N) (ha : JetBound f c N a e) :
    ‖iteratedDeriv j f z - iteratedDeriv j (readJet a N) (z-c)‖ ≤
      derivativeRemainder d j N M R ‖z-c‖ + allowance (rawError e j) (N-j) ‖z-c‖ := by
  rw [iteratedDeriv_readJet _ hj]
  exact (norm_sub_le_norm_sub_add_norm_sub _ _ _).trans
    (add_le_add (derivative_taylor hf hg hM hz hd hj) (readJet_sub_le (ha.deriv j) _))

end PadeTaylor.Approximants.Bounds
