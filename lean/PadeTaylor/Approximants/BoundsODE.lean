module

public import PadeTaylor.Approximants.BoundsJet
public import PadeTaylor.Charts.Thickening

/-!
# Error checks on a regular solution chart

The radius must refer to a regular disc of the solution. A singularity estimate by itself
cannot certify this. The only required size bound is on the ODE right hand side on the circle.
-/

@[expose] public section
noncomputable section

namespace PadeTaylor.Approximants.Bounds

open Metric TopologicalSpace

variable {d N : ℕ} {F : ℂ × (Fin d → ℂ) → ℂ} {U V : Opens Plane}
  {a : ℕ → ℂ} {e : ℕ → ℝ} {c z : ℂ} {R M : ℝ}

/-- A Taylor read from a possibly inexact jet on a regular solution disc. The analytic
assumption and derivative identification come from the solution sheaf. `M` bounds the
right hand side of the equation on the boundary, and `N` is the first missing order. -/
theorem ode_taylor (s : Sec (solution (ode d F)) U) (hR : closedBall c R ⊆ (U : Set ℂ))
    (hM : ∀ w ∈ sphere c R, ‖F (w, state d (rep s.val) w)‖ ≤ M)
    (hz : ‖z-c‖ < R) (hd : d ≤ N) (ha : JetBound (rep s.val) c N a e) :
    ‖rep s.val z - readJet a N (z-c)‖ ≤ remainder d N M R ‖z-c‖ + allowance e N ‖z-c‖ := by
  have hf := solution_analytic s
  refine taylor_inexact (hf.differentiableOn.mono (ball_subset_closedBall.trans hR)) ?_ ?_ hz hd ha
  · rw [iteratedDeriv_eq_iterate]
    exact (hf.iterated_deriv d).differentiableOn.diffContOnCl_ball hR
  · intro w hw
    rw [show iteratedDeriv d (rep s.val) w = F (w, state d (rep s.val) w) from
      s.property.2 ⟨w, hR (sphere_subset_closedBall hw)⟩]
    exact hM w hw

/-- For a Padé chart on a regular ODE disc, test the actual numerator and denominator
against the jet. This bound also applies after a loss of contact or degree reduction. -/
theorem ode_pade (s : Sec (solution (ode d F)) U) (hR : closedBall c R ⊆ (U : Set ℂ))
    (hM : ∀ w ∈ sphere c R, ‖F (w, state d (rep s.val) w)‖ ≤ M)
    (hz : ‖z-c‖ < R) (hd : d ≤ N) (ha : JetBound (rep s.val) c N a e)
    (p q : ℂ) (hq : q ≠ 0) :
    ‖rep s.val z - p / q‖ ≤ remainder d N M R ‖z-c‖ + allowance e N ‖z-c‖ +
      ‖q * readJet a N (z-c) - p‖ / ‖q‖ :=
  residual (ode_taylor s hR hM hz hd ha) hq

/-- A pointwise check for the package's numerical chart relation. An arbitrary evaluator
may be used if the profile covers its measured discrepancy from the supplied jet plus
coefficient uncertainty and the analytic tail. -/
theorem ode_thickens (s : Sec (solution (ode d F)) U) (hR : closedBall c R ⊆ (U : Set ℂ))
    (hM : ∀ w ∈ sphere c R, ‖F (w, state d (rep s.val) w)‖ ≤ M)
    (hd : d ≤ N) (ha : JetBound (rep s.val) c N a e) (u : Numerical ℂ V)
    (hV : (V : Set ℂ) ⊆ ball c R)
    (hcheck : ∀ z : V, remainder d N M R ‖z.val-c‖ + allowance e N ‖z.val-c‖ +
      ‖readJet a N (z.val-c) - u.approx z‖ ≤ u.err z) :
    Thickens u (restrict (U := U) (V := V) (hV.trans (ball_subset_closedBall.trans hR)) s) := by
  intro z
  have hz := hV z.property
  have h := ode_taylor s hR hM (mem_ball_iff_norm.mp hz) hd ha
  rw [rep_eq _ (hR (ball_subset_closedBall hz))] at h
  rw [norm_sub_rev]
  change ‖s.val ⟨z.val, hR (ball_subset_closedBall hz)⟩ - u.approx z‖ ≤ _
  exact (norm_sub_le_norm_sub_add_norm_sub _ _ _).trans
    ((add_le_add h le_rfl).trans (hcheck z))

end PadeTaylor.Approximants.Bounds
