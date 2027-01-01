module

public import PadeTaylor.Validated.PoleCoordScale

/-!
# A numerical statement about Painlevé I

The certificate target fixes the equation, the initial data and the box
independently of all approximation and continuation choices. A positive
answer gives a single meromorphic solution around the whole box, three
poles counted without multiplicity, and the value past the third pole.
-/

@[expose] public section

open TopologicalSpace
noncomputable section

namespace PadeTaylor.Validated

def painleveBox : Set ℂ :=
  {z | 0 ≤ z.re ∧ z.re ≤ 7/10 ∧ |z.im| ≤ 1/10000}

/-- The output integer denotes the centre of an absolute error interval
of radius 10⁻⁸. The equation is u″ = 6 u² + z. -/
def PainleveDigits (answer : ℤ) : Prop :=
  ∃ (U : Opens Plane) (s : Sec (PainleveRule 1) U),
    painleveBox ⊆ (U : Set ℂ) ∧
    AnalyticAt ℂ (rep s.val) 0 ∧ rep s.val 0 = 100 ∧ deriv (rep s.val) 0 = -1/200 ∧
    {z ∈ painleveBox | meromorphicOrderAt (rep s.val) z < 0}.ncard = 3 ∧
    AnalyticAt ℂ (rep s.val) (7/10) ∧
    ‖rep s.val (7/10) - answer / (10:ℂ)^8‖ ≤ 1/(10:ℝ)^8

end PadeTaylor.Validated
