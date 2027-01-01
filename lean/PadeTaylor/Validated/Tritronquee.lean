module

public import PadeTaylor.Validated.PainleveBox

/-!
# A target at infinity for Painlevé I

Use the sign convention u″ = 6 u² − z of the tritronquée oracle.
The statement quantifies over real meromorphic solutions. Only
the leading behaviour and decay orders on the positive ray enter
the hypothesis. In particular no value at a finite point and no
radius of validity at infinity are inputs.
-/

@[expose] public section

open Filter
open scoped Topology
noncomputable section

namespace PadeTaylor.Validated

/-- A real meromorphic solution with the negative algebraic branch
on the positive ray. Values assigned at poles have no significance. -/
structure Tritronquee (u : ℂ → ℂ) : Prop where
  mero : MeromorphicOn u Set.univ
  regular : ∀ z, AnalyticAt ℂ u z ∨ meromorphicOrderAt u z < 0
  equation : ∀ z, AnalyticAt ℂ u z → deriv (deriv u) z = 6 * u z ^ 2 - z
  real : ∀ x : ℝ, AnalyticAt ℂ u x → (u x).im = 0
  infinity : ∃ C : ℝ, ∀ᶠ r : ℝ in atTop,
    AnalyticAt ℂ u (6 * (r:ℂ)^2) ∧
    ‖u (6 * (r:ℂ)^2) + r‖ * r^4 ≤ C ∧
    ‖deriv u (6 * (r:ℂ)^2) * (12*r) + 1‖ * r^5 ≤ C

/-- The first real pole moving left from positive infinity, and
a closed half-disc inside the pole-free sector. -/
def TritronqueeDigits : Prop :=
  ∀ u : ℂ → ℂ, Tritronquee u →
    (∀ z : ℂ, 0 ≤ z.re → ‖z‖ ≤ 1/8 → AnalyticAt ℂ u z) ∧
    ∃ p : ℝ, meromorphicOrderAt u p < 0 ∧
      |p + 2384168769568816639299145852449 / (10:ℝ)^30| ≤ 1/(10:ℝ)^30 ∧
      ∀ x : ℝ, p < x → AnalyticAt ℂ u x

end PadeTaylor.Validated
