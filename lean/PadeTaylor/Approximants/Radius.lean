module

public import Mathlib.Analysis.Analytic.OfScalars
public import Mathlib.Analysis.Analytic.RadiusLiminf
public import Mathlib.RingTheory.PowerSeries.Basic

/-! The limiting statements behind the finite-jet diagnostics. No finite prefix
determines the limsup. -/
public section
namespace PadeTaylor.Approximants
open Filter FormalMultilinearSeries PowerSeries
open scoped ENNReal NNReal Topology
variable {K : Type*} [NontriviallyNormedField K]

theorem root_test (f : K⟦X⟧) :
    (ofScalars K (fun n => coeff n f)).radius⁻¹ =
      limsup (fun n => ((‖coeff n f‖₊ ^ (1 / (n : ℝ)) : ℝ≥0) : ℝ≥0∞)) atTop := by
  rw [radius_inv_eq_limsup]
  have h (n : ℕ) : ‖ofScalars K (fun i => coeff i f) n‖₊ = ‖coeff n f‖₊ :=
    NNReal.eq (ofScalars_norm _ _ _)
  simp_rw [h]

theorem ratio_test (f : K⟦X⟧) {r : ℝ≥0} (hr : r ≠ 0)
    (h : Tendsto (fun n => ‖coeff (n+1) f‖ / ‖coeff n f‖) atTop (𝓝 (r : ℝ))) :
    (ofScalars K (fun n => coeff n f)).radius = (↑r⁻¹ : ℝ≥0∞) := by
  simpa using ofScalars_radius_eq_inv_of_tendsto K (fun n => coeff n f) hr h

end PadeTaylor.Approximants
