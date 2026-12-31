module

public import PadeTaylor.Charts.AnalyticMaps
public import PadeTaylor.Charts.ODE

/-!
# An equation of order `d` as a first-order system

`jetMap` sends a chart to the chart of its state `(u, u′, …, u⁽ᵈ⁻¹⁾)`. It is a morphism of
sheaves, so Julia's `map(jet, chart)` commutes with restriction and gluing. `odeExp` uses it to
open a logarithmic branch point for an equation of any order: the pulled-back unknown is the
vector of the old derivatives with respect to `z`, not the derivatives with respect to `ζ`.
-/

@[expose] public section

open CategoryTheory TopologicalSpace TopCat Opposite Filter
open scoped Topology
noncomputable section

namespace PadeTaylor

variable {E : Type} [NormedAddCommGroup E] [NormedSpace ℂ E] [CompleteSpace E]
  {d : ℕ} {F : ℂ × (Fin d → E) → E} {U : Opens Plane}

theorem state_analytic (s : Sec (solution (ode d F)) U) :
    AnalyticOnNhd ℂ (state d (rep s.val)) (U : Set ℂ) := fun z hz ↦ by
  refine analyticAt_pi_iff.mpr fun i ↦ ?_
  change AnalyticAt ℂ (iteratedDeriv i.val (rep s.val)) z
  rw [iteratedDeriv_eq_iterate]
  exact (solution_analytic s z hz).iterated_deriv i.val

/-- The section of states of a solution of an equation of order `d`. -/
def jetMap (d : ℕ) (F : ℂ × (Fin d → E) → E) :
    sections (solution (ode d F)) ⟶ sections (solution (system (companion F))) where
  app U := ↾fun s ↦ ⟨fun z ↦ state d (rep s.val) z,
    (ofAnalytic (D := U.unop) _ (state_analytic s)).property, fun z ↦ by
      have e := rep_of (U := U.unop) (state d (rep s.val)) z.property
      exact e.deriv_eq.trans ((state_deriv s z.property).deriv.trans
        (congrArg (fun y ↦ companion F (z.val, y)) e.eq_of_nhds.symm))⟩
  naturality _ _ i := by
    refine ConcreteCategory.hom_ext _ _ fun s ↦ Subtype.ext (funext fun x ↦ funext fun k ↦ ?_)
    exact (rep_res i.unop s.val x).iteratedDeriv_eq k.val

/-- The first component of the state is the solution, so `jetMap` loses nothing. -/
theorem jetMap_zero (hd : 0 < d) (s : Sec (solution (ode d F)) U) (z : U) :
    (mapSec (jetMap d F) s).val z ⟨0, hd⟩ = s.val z :=
  (congrFun (iteratedDeriv_zero (f := rep s.val)) z.val).trans (rep_eq s.val z.property)

/-- Pull an equation of any order back along `z = exp ζ`. -/
def odeExp (s : Sec (solution (ode d F)) U) :
    Sec (solution (system fun p ↦ Complex.exp p.1 • companion F (Complex.exp p.1, p.2)))
      ((Opens.map exponential).obj U) :=
  pullback (exp_pullback (companion F)) (mapSec (jetMap d F) s)

end PadeTaylor
