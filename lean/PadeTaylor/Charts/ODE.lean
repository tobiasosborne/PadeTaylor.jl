module

public import PadeTaylor.Charts.Rigidity
public import Mathlib.Analysis.Calculus.Deriv.Prod
public import Mathlib.Analysis.ODE.ExistUnique
public import Mathlib.Analysis.Complex.RealDeriv
public import Mathlib.Analysis.Calculus.ContDiff.RCLike

/-!
# ODE states determine germs

For continuation and `glue!`, test `system_rigidity` on vector values and `ode_rigidity`
on all derivatives below the order. The right hand side need only be analytic at the
common initial data. Inexact initial data require `child_error`, not exact matching.
-/

@[expose] public section

open Filter TopologicalSpace Set
open scoped Topology
noncomputable section

namespace PadeTaylor

variable {E : Type} [NormedAddCommGroup E] [NormedSpace ℂ E] [CompleteSpace E]
variable {z : ℂ}

/-- Restrict to a horizontal real segment, use local ODE uniqueness there, then
return a set of coincidence points accumulating at the initial point. -/
theorem frequently_eq_of_system {F : ℂ × E → E} {u v : ℂ → E}
    (hF : AnalyticAt ℂ F (z, u z))
    (hu : ∀ᶠ w in 𝓝 z, HasDerivAt u (F (w, u w)) w)
    (hv : ∀ᶠ w in 𝓝 z, HasDerivAt v (F (w, v w)) w)
    (h : u z = v z) : ∃ᶠ w in 𝓝[≠] z, u w = v w := by
  let := NormedSpace.restrictScalars ℝ ℂ E
  obtain ⟨K, T, hT, hL⟩ := (hF.contDiffAt (n := 1)).exists_lipschitzOnWith
  let γ : ℝ → ℂ := fun t ↦ z + t
  have dγ (t : ℝ) : HasDerivAt γ 1 t := by
    simpa [γ] using (Complex.ofRealCLM.hasDerivAt (x := t)).const_add z
  have hγ : Tendsto γ (𝓝 0) (𝓝 z) := by
    simpa [γ] using (dγ 0).continuousAt.tendsto
  let S := fun t ↦ {y | (γ t, y) ∈ T}
  let G := fun t y ↦ F (γ t, y)
  have lips (t : ℝ) : LipschitzOnWith K (G t) (S t) := by
    intro x hx y hy
    simpa [G, Prod.edist_eq] using hL (show (γ t, x) ∈ T from hx) (show (γ t, y) ∈ T from hy)
  have along (f : ℂ → E) (hf : ∀ᶠ w in 𝓝 z, HasDerivAt f (F (w, f w)) w)
      (ht : T ∈ 𝓝 (z, f z)) :
      ∀ᶠ t in 𝓝 (0 : ℝ), HasDerivAt (f ∘ γ) (G t (f (γ t))) t ∧ f (γ t) ∈ S t := by
    have hc := (continuousAt_id.prodMk_nhds hf.self_of_nhds.continuousAt)
    filter_upwards [hγ.eventually hf, hγ.eventually (hc.eventually ht)] with t hd hm
    exact ⟨by simpa only [one_smul] using hd.scomp t (dγ t), hm⟩
  have he : u ∘ γ =ᶠ[𝓝 (0 : ℝ)] v ∘ γ :=
    ODE_solution_unique_of_eventually (Eventually.of_forall lips) (along u hu hT)
      (along v hv (h ▸ hT)) (by simp [γ, h])
  have ht : Tendsto γ (𝓝[≠] 0) (𝓝[≠] z) := by
    refine tendsto_nhdsWithin_of_tendsto_nhds_of_eventually_within _
      (hγ.mono_left nhdsWithin_le_nhds) ?_
    filter_upwards [self_mem_nhdsWithin] with t ht
    simpa [γ] using ht
  exact ht.frequently (he.filter_mono nhdsWithin_le_nhds).frequently

variable {U V : Opens Plane}

theorem system_rigidity {F : ℂ × E → E} (s : Sec (solution (system F)) U)
    (t : Sec (solution (system F)) V) (hc : IsPreconnected (↑U ∩ ↑V : Set ℂ))
    (hu : z ∈ U) (hv : z ∈ V) (hF : AnalyticAt ℂ F (z, s.val ⟨z, hu⟩))
    (h : s.val ⟨z, hu⟩ = t.val ⟨z, hv⟩) : Matches s t := by
  apply (matches_iff_rep s t).mpr
  refine ((solution_analytic s).mono Set.inter_subset_left).eqOn_of_preconnected_of_frequently_eq
    ((solution_analytic t).mono Set.inter_subset_right) hc ⟨hu, hv⟩ ?_
  refine frequently_eq_of_system (F := F) (by rwa [rep_eq _ hu]) ?_ ?_ (by
    rwa [rep_eq _ hu, rep_eq _ hv])
  · filter_upwards [U.isOpen.mem_nhds hu] with w hw
    exact (solution_analytic s w hw).differentiableAt.hasDerivAt.congr_deriv
      (s.property.2 ⟨w, hw⟩)
  · filter_upwards [V.isOpen.mem_nhds hv] with w hw
    exact (solution_analytic t w hw).differentiableAt.hasDerivAt.congr_deriv
      (t.property.2 ⟨w, hw⟩)

variable {d : ℕ} {F : ℂ × (Fin d → E) → E}

/-- The companion system for arbitrary positive order. -/
def companion (F : ℂ × (Fin d → E) → E) (p : ℂ × (Fin d → E)) (i : Fin d) : E :=
  if hi : i.val + 1 < d then p.2 ⟨i.val + 1, hi⟩ else F p

omit [CompleteSpace E] in
theorem companion_analytic {p : ℂ × (Fin d → E)} (hF : AnalyticAt ℂ F p) :
    AnalyticAt ℂ (companion F) p := by
  apply analyticAt_pi_iff.mpr
  intro i
  by_cases hi : i.val + 1 < d
  · simp only [companion, dite_eq_left hi]
    exact ((ContinuousLinearMap.proj (R := ℂ) (φ := fun _ : Fin d ↦ E)
      ⟨i.val + 1, hi⟩).analyticAt p.2).comp analyticAt_snd
  · simpa only [companion, dite_eq_right hi] using hF

theorem state_deriv (s : Sec (solution (ode d F)) U) (hz : z ∈ U) :
    HasDerivAt (state d (rep s.val)) (companion F (z, state d (rep s.val) z)) z := by
  apply hasDerivAt_pi.mpr
  intro i
  have ha : AnalyticAt ℂ (iteratedDeriv i.val (rep s.val)) z := by
    rw [iteratedDeriv_eq_iterate]
    exact (solution_analytic s z hz).iterated_deriv i.val
  refine ha.differentiableAt.hasDerivAt.congr_deriv ?_
  rw [← iteratedDeriv_succ]
  unfold companion
  split
  · rfl
  · have e : i.val + 1 = d := by omega
    rw [e]
    exact s.property.2 ⟨z, hz⟩

theorem ode_rigidity (hd : 0 < d) (s : Sec (solution (ode d F)) U)
    (t : Sec (solution (ode d F)) V) (hc : IsPreconnected (↑U ∩ ↑V : Set ℂ))
    (hu : z ∈ U) (hv : z ∈ V) (hF : AnalyticAt ℂ F (z, state d (rep s.val) z))
    (h : state d (rep s.val) z = state d (rep t.val) z) : Matches s t := by
  have he := frequently_eq_of_system (u := state d (rep s.val)) (v := state d (rep t.val))
    (companion_analytic hF) ((U.isOpen.eventually_mem hu).mono fun _ ↦ state_deriv s)
    ((V.isOpen.eventually_mem hv).mono fun _ ↦ state_deriv t) h
  apply (matches_iff_rep s t).mpr
  refine ((solution_analytic s).mono Set.inter_subset_left).eqOn_of_preconnected_of_frequently_eq
    ((solution_analytic t).mono Set.inter_subset_right) hc ⟨hu, hv⟩ (he.mono fun w hw ↦ ?_)
  simpa [state] using congrFun hw ⟨0, hd⟩

end PadeTaylor
