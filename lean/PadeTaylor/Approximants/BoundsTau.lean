module

public import PadeTaylor.Approximants.BoundsLog
public import PadeTaylor.Charts.AnalyticMaps

/-!
# τ chart read certificates

The estimates are on τ itself on the disc. Zeros of τ elsewhere in the disc are allowed, even
on the line from the centre to the read. The strict denominator test is local to the read.
All derivatives below are in the chart coordinate. The physical density of height `j+1`
multiplies the result by `κ / scale^(j+1)` and adds its entire part.
-/

@[expose] public section
noncomputable section

namespace PadeTaylor.Approximants.Bounds

open Metric

variable {f : ℂ → ℂ} {a q v : ℕ → ℂ} {e B E : ℕ → ℝ} {c z : ℂ} {R M : ℝ} {d j N : ℕ}

/-- Error radius for raw derivative `i` of the τ polynomial. The sum includes both the
analytic tail and the errors of all the stored coefficients. -/
def tauRadius (d N : ℕ) (M R r : ℝ) (e : ℕ → ℝ) (i : ℕ) : ℝ :=
  derivativeRemainder d i N M R r + allowance (rawError e i) (N-i) r

/-- A certificate for a computed logarithmic derivative, allowing errors in the jet,
in every polynomial read, and in every row of the triangular solve. All inequalities
involving the read arrays `q`, `v`, `E`, `B` are finite checks. -/
theorem tau_checked (hf : DifferentiableOn ℂ f (ball c R))
    (hg : DiffContOnCl ℂ (iteratedDeriv d f) (ball c R))
    (hM : ∀ w ∈ sphere c R, ‖iteratedDeriv d f w‖ ≤ M) (hz : ‖z-c‖ < R)
    (hd : d ≤ N) (hj : j+1 ≤ N) (ha : JetBound f c N a e)
    (hE : ∀ i ≤ j+1, tauRadius d N M R ‖z-c‖ e i +
      ‖iteratedDeriv i (readJet a N) (z-c) - q i‖ ≤ E i)
    (hgap : E 0 < ‖q 0‖) (hB : ∀ n ≤ j, logStep q v E B n ≤ B n) :
    f z ≠ 0 ∧ ‖iteratedDeriv j (logDeriv f) z - v j‖ ≤ B j := by
  refine log_checked (hf.analyticOnNhd isOpen_ball _ (mem_ball_iff_norm.mpr hz)) ?_ hgap hB
  intro i hi
  exact (norm_sub_le_norm_sub_add_norm_sub _ _ _).trans
    ((add_le_add (derivative_inexact hf hg hM hz hd (hi.trans hj) ha) le_rfl).trans (hE i hi))

/-- Read error of the logarithmic derivative of order `j+1` in exact arithmetic from
an inexact finite jet. The right side needs only the supplied circle bound, jet errors and
polynomial reads at the evaluation point. -/
def tauError (a : ℕ → ℂ) (d N : ℕ) (M R : ℝ) (t : ℂ) (e : ℕ → ℝ) (j : ℕ) : ℝ :=
  logError (fun i ↦ iteratedDeriv i (readJet a N) t)
    (fun i ↦ iteratedDeriv i (logDeriv (readJet a N)) t) (tauRadius d N M R ‖t‖ e) j

/-- The order `j+1` log derivative of a truncated τ series encloses the true one if
the computed denominator dominates its error radius. Any number of intervening poles
of the density are allowed. -/
theorem tau_log (hf : DifferentiableOn ℂ f (ball c R))
    (hg : DiffContOnCl ℂ (iteratedDeriv d f) (ball c R))
    (hM : ∀ w ∈ sphere c R, ‖iteratedDeriv d f w‖ ≤ M) (hz : ‖z-c‖ < R)
    (hd : d ≤ N) (hj : j+1 ≤ N) (ha : JetBound f c N a e)
    (hgap : tauRadius d N M R ‖z-c‖ e 0 < ‖readJet a N (z-c)‖) :
    f z ≠ 0 ∧ readJet a N (z-c) ≠ 0 ∧
      ‖iteratedDeriv j (logDeriv f) z - iteratedDeriv j (logDeriv (readJet a N)) (z-c)‖ ≤
        tauError a d N M R (z-c) e j := by
  have hE (i : ℕ) (hi : i ≤ j+1) : ‖iteratedDeriv i f z - iteratedDeriv i (readJet a N) (z-c)‖ ≤
      tauRadius d N M R ‖z-c‖ e i := derivative_inexact hf hg hM hz hd (hi.trans hj) ha
  have h0 := (norm_nonneg _).trans (hE 0 (Nat.zero_le _))
  have h := log_bound (j := j) (hf.analyticOnNhd isOpen_ball _ (mem_ball_iff_norm.mpr hz))
    (q := fun i ↦ iteratedDeriv i (readJet a N) (z-c)) hE (by simpa using hgap)
    (fun i ↦ iteratedDeriv i (logDeriv (readJet a N)) (z-c))
  exact ⟨h.1, norm_pos_iff.mp (h0.trans_lt hgap), h.2⟩

/-- The scaled `LogDensity` chart with exact entire part. At height one and zero entire
part this is the `SimplePole` chart with residue `κ`. The hypothesis on `u` uses the same
scaling as `Approximants.Tau.density`. -/
theorem tau_density (hf : DifferentiableOn ℂ f (ball c R))
    (hg : DiffContOnCl ℂ (iteratedDeriv d f) (ball c R))
    (hM : ∀ w ∈ sphere c R, ‖iteratedDeriv d f w‖ ≤ M) (hz : ‖z-c‖ < R)
    (hd : d ≤ N) (hj : j+1 ≤ N) (ha : JetBound f c N a e)
    (hgap : tauRadius d N M R ‖z-c‖ e 0 < ‖readJet a N (z-c)‖)
    {κ scale entire u : ℂ} (hs : scale ≠ 0)
    (hu : scale^(j+1) * (u - entire) = κ * iteratedDeriv j (logDeriv f) z) :
    ‖u - (entire + κ / scale^(j+1) * iteratedDeriv j (logDeriv (readJet a N)) (z-c))‖ ≤
      ‖κ‖ / ‖scale‖^(j+1) * tauError a d N M R (z-c) e j := by
  have he : u - entire = κ / scale^(j+1) * iteratedDeriv j (logDeriv f) z := by
    rw [div_mul_eq_mul_div, ← hu, mul_div_cancel_left₀ _ (pow_ne_zero _ hs)]
  rw [← sub_sub, he, ← mul_sub, norm_mul, norm_div, norm_pow]
  exact mul_le_mul_of_nonneg_left (tau_log hf hg hM hz hd hj ha hgap).2.2 (by positivity)

/-- Error of `DoublePole` in the local coordinate, stated with the very same map
`τ ↦ −(log τ)″` as the chart sheaf. -/
theorem tau_double (hf : DifferentiableOn ℂ f (ball c R))
    (hg : DiffContOnCl ℂ (iteratedDeriv d f) (ball c R))
    (hM : ∀ w ∈ sphere c R, ‖iteratedDeriv d f w‖ ≤ M) (hz : ‖z-c‖ < R)
    (hd : d ≤ N) (hj : 2 ≤ N) (ha : JetBound f c N a e)
    (hgap : tauRadius d N M R ‖z-c‖ e 0 < ‖readJet a N (z-c)‖) :
    f z ≠ 0 ∧ readJet a N (z-c) ≠ 0 ∧
      ‖PadeTaylor.tau f z - PadeTaylor.tau (readJet a N) (z-c)‖ ≤
        tauError a d N M R (z-c) e 1 := by
  obtain ⟨hn, hp, he⟩ := tau_log (j := 1) hf hg hM hz hd hj ha hgap
  refine ⟨hn, hp, ?_⟩
  rw [PadeTaylor.tau, PadeTaylor.tau, Pi.neg_apply, Pi.neg_apply, neg_sub_neg, norm_sub_rev]
  simpa only [iteratedDeriv_one, logDeriv] using he

end PadeTaylor.Approximants.Bounds
