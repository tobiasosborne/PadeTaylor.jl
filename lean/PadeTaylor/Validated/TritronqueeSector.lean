module

public import PadeTaylor.Validated.Tritronquee
public import Mathlib.Analysis.SpecialFunctions.Complex.Arg

/-! # The whole tritronquée sector

The hypothesis is the same one-ray condition as in the digit certificate.
The goal includes zero, since Lean takes arg 0 = 0. No condition is
imposed on the two bounding rays. -/

@[expose] public section
open Filter
open scoped Topology
noncomputable section

namespace PadeTaylor.Validated

/-- Dubrovin's open pole-free sector |arg z| < 4π/5 about the positive
real axis, including zero, for u″ = 6 u² − z and u ~ −√(z/6) at +∞. -/
def TritronqueeSector : Prop :=
  ∀ u : ℂ → ℂ, Tritronquee u →
    ∀ z : ℂ, |z.arg| < 4 * Real.pi / 5 → AnalyticAt ℂ u z

namespace Tritronquee

/-- On the exterior, an estimate just at regular points suffices. In
particular, assigning finite values to a pole cannot fool this check. -/
theorem exterior {u : ℂ → ℂ} (H : Tritronquee u) {R : ℝ} (hR : 0 < R)
    {C : ℝ} (hC : 0 ≤ C)
    (bound : ∀ w : ℂ, R < ‖w‖ → |w.arg| < 4 * Real.pi / 5 →
      AnalyticAt ℂ u w → ‖u w‖ ≤ C * (1 + ‖w‖))
    {z : ℂ} (hz : R < ‖z‖) (harg : |z.arg| < 4 * Real.pi / 5) :
    AnalyticAt ℂ u z := by
  rcases H.regular z with ha | hp
  · exact ha
  have hs : z ∈ Complex.slitPlane := by
    refine Complex.mem_slitPlane_iff_arg.mpr ⟨?_, norm_pos_iff.mp (hR.trans hz)⟩
    exact ne_of_lt (lt_of_le_of_lt (le_abs_self z.arg)
      (harg.trans (by linarith [Real.pi_pos])))
  have low : ∀ᶠ w in 𝓝 z, R < ‖w‖ := (continuous_norm.continuousAt (x := z)).eventually (lt_mem_nhds hz)
  have high : ∀ᶠ w in 𝓝 z, ‖w‖ < ‖z‖ + 1 :=
    (continuous_norm.continuousAt (x := z)).eventually (gt_mem_nhds (by linarith))
  have interior : ∀ᶠ w in 𝓝 z, |Complex.arg w| < 4 * Real.pi / 5 :=
    (Complex.continuousAt_arg hs).abs.eventually (gt_mem_nhds harg)
  have near := (low.and (high.and interior)).filter_mono (nhdsWithin_le_nhds (s := {z}ᶜ))
  have regular := (H.mero z (Set.mem_univ _)).eventually_analyticAt
  have diverge := (tendsto_norm_cobounded_atTop.comp
    (tendsto_cobounded_of_meromorphicOrderAt_neg hp)).eventually
      (eventually_gt_atTop (C * (1 + (‖z‖ + 1))))
  obtain ⟨w, ⟨lo, hi, arg⟩, hw, large⟩ := (near.and (regular.and diverge)).exists
  exact False.elim (large.not_ge ((bound w lo arg hw).trans
    (mul_le_mul_of_nonneg_left (by gcongr) hC)))

/-- The compact cover and the exterior estimate may meet at an arbitrary
positive radius. Only the compact part has to include the seam. -/
theorem sector_of_bounds {R C : ℝ} (hR : 0 < R) (hC : 0 ≤ C)
    (compact : ∀ u : ℂ → ℂ, Tritronquee u → ∀ z : ℂ, ‖z‖ ≤ R →
      |z.arg| < 4 * Real.pi / 5 → AnalyticAt ℂ u z)
    (bound : ∀ u : ℂ → ℂ, Tritronquee u → ∀ z : ℂ, R < ‖z‖ →
      |z.arg| < 4 * Real.pi / 5 → AnalyticAt ℂ u z → ‖u z‖ ≤ C * (1 + ‖z‖)) :
    TritronqueeSector := by
  intro u H z hz
  rcases le_or_gt ‖z‖ R with h | h
  · exact compact u H z h hz
  · exact exterior H hR hC (bound u H) h hz

end Tritronquee
end PadeTaylor.Validated
