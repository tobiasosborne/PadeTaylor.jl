module

public import PadeTaylor.Charts.Meromorphic
public import PadeTaylor.Validated.PoleCoordBasic
public import Mathlib.Analysis.Calculus.Deriv.Inverse
public import Mathlib.Analysis.Calculus.Deriv.Pow
import Mathlib.Tactic.FinCases

/-!
# From holomorphic pole coordinates to the meromorphic ODE sheaf

A single analytic solution of the polynomial system determines an exact section on
the entire open set. Its only poles are the zeros of the first component and these
poles all have order two. A normalized unit-disc step gives such a section after
affine transport. Switching signs at a regular point preserves the full ODE state
and therefore permits gluing, even if the overlap also contains poles.
-/

@[expose] public section

open TopologicalSpace Filter
open scoped Topology
noncomputable section

namespace PadeTaylor.Validated

abbrev PainleveRule (a : ℂ) := meroSolution (meroODE 2 (painleveRHS a))

/-- The holomorphic certificate output, in physical time. -/
structure PoleCoord (a : ℂ) (U : Opens Plane) (w : ℂ → ℂ × ℂ) : Prop where
  analytic : AnalyticOnNhd ℂ w (U : Set ℂ)
  solves : ∀ t ∈ U, HasDerivAt w (poleField a t (w t)) t

namespace PoleCoord

variable {a t c h : ℂ} {U V : Opens Plane} {w v : ℂ → ℂ × ℂ}

/-- Convert a normalized Taylor step (coordinate `z`, physical time `c + h z`)
to the polynomial system on an ordinary disc. -/
theorem of_step {y : ℂ → ℂ × ℂ} (hh : h ≠ 0)
    (hy : ∀ z, ‖z‖ < 1 → AnalyticAt ℂ y z)
    (hd : ∀ z, ‖z‖ < 1 → HasDerivAt y (h • poleField a (c + h * z) (y z)) z) :
    PoleCoord a (disc c ‖h‖) (fun t ↦ y ((t - c) / h)) := by
  have inside (t : ℂ) (ht : t ∈ disc c ‖h‖) : ‖(t - c) / h‖ < 1 := by
    rw [norm_div, div_lt_one (norm_pos_iff.mpr hh), ← dist_eq_norm]
    exact ht
  constructor
  · intro t ht
    exact AnalyticAt.comp (g := y) (f := fun s ↦ (s - c) / h) (x := t) (hy _ (inside t ht))
      ((analyticAt_id.sub analyticAt_const).div_const)
  · intro t ht
    have d := (hd _ (inside t ht)).scomp t (((hasDerivAt_id' t).sub_const c).div_const h)
    rw [one_div, inv_smul_smul₀ hh, mul_div_cancel₀ _ hh, add_comm c, sub_add_cancel] at d
    exact d

variable (H : PoleCoord a U w)
include H

theorem q_analytic (ht : t ∈ U) : AnalyticAt ℂ (fun z ↦ (w z).1) t :=
  analyticAt_fst.comp (H.analytic t ht)

theorem q_deriv (ht : t ∈ U) :
    HasDerivAt (fun z ↦ (w z).1) (poleField a t (w t)).1 t :=
  (ContinuousLinearMap.fst ℂ ℂ ℂ).hasFDerivAt.comp_hasDerivAt t (H.solves t ht)

theorem p_deriv (ht : t ∈ U) :
    HasDerivAt (fun z ↦ (w z).2) (poleField a t (w t)).2 t :=
  (ContinuousLinearMap.snd ℂ ℂ ℂ).hasFDerivAt.comp_hasDerivAt t (H.solves t ht)

/-- Every zero is simple and has the same orientation. -/
theorem simple (ht : t ∈ U) (hq : (w t).1 = 0) :
    HasDerivAt (fun z ↦ (w z).1) 1 t := by
  simpa [poleField, hq] using H.q_deriv ht

theorem eventually_regular (ht : t ∈ U) : ∀ᶠ z in 𝓝[≠] t, (w z).1 ≠ 0 := by
  by_cases hq : (w t).1 = 0
  · exact (H.simple ht hq).eventually_ne one_ne_zero
  · exact ((H.q_analytic ht).continuousAt.eventually_ne hq).filter_mono nhdsWithin_le_nhds

theorem value_deriv (ht : t ∈ U) (hq : (w t).1 ≠ 0) :
    HasDerivAt (fun z ↦ poleValue (w z)) (poleSlope a t (w t)) t := by
  refine ((hasDerivAt_const t (1 : ℂ)).div ((H.q_deriv ht).pow 2)
    (pow_ne_zero _ hq)).congr_deriv ?_
  simp only [poleField, poleSlope, Pi.pow_apply]
  field_simp
  ring

theorem slope_deriv (ht : t ∈ U) (hq : (w t).1 ≠ 0) :
    HasDerivAt (fun z ↦ poleSlope a z (w z)) (6 * poleValue (w t) ^ 2 + a * t) t := by
  have dq := H.q_deriv ht
  have dp := H.p_deriv ht
  have dB := ((hasDerivAt_const_mul (x := t) a).add (dq.const_mul a)).add
    (((dq.pow 2).const_mul 4).mul dp)
  have dinv := (hasDerivAt_const t (-2 : ℂ)).div (dq.pow 3) (pow_ne_zero _ hq)
  refine (dinv.sub ((dq.mul dB).div_const 2)).congr_deriv ?_
  simp only [poleField, poleValue, Pi.pow_apply, Pi.add_apply, Pi.mul_apply]
  field_simp
  ring

theorem ode_eq (ht : t ∈ U) (hq : (w t).1 ≠ 0) :
    iteratedDeriv 2 (fun z ↦ poleValue (w z)) t = 6 * poleValue (w t) ^ 2 + a * t := by
  have hd : deriv (fun z ↦ poleValue (w z)) =ᶠ[𝓝 t] fun z ↦ poleSlope a z (w z) := by
    filter_upwards [U.isOpen.mem_nhds ht, (H.q_analytic ht).continuousAt.eventually_ne hq]
      with z hz hqz using (H.value_deriv hz hqz).deriv
  rw [iteratedDeriv_succ, iteratedDeriv_one, hd.deriv_eq, (H.slope_deriv ht hq).deriv]

/-- The exact meromorphic solution on the whole open set. -/
def meroSec : Sec (PainleveRule a) U :=
  ⟨fun z ↦ poleValue (w z), fun z ↦ by
    apply (meromorphicNFAt_congr (rep_of (fun t ↦ poleValue (w t)) z.property)).mpr
    simp only [poleValue, one_div]
    exact ((H.q_analytic z.property).pow 2).meromorphicNFAt.inv, fun z ↦ by
    filter_upwards [H.eventually_regular z.property,
      mem_nhdsWithin_of_mem_nhds (U.isOpen.mem_nhds z.property)] with t hq ht
    have he := rep_of (fun z ↦ poleValue (w z)) ht
    refine (he.iteratedDeriv_eq 2).trans ((H.ode_eq ht hq).trans ?_)
    simp only [painleveRHS, state, Fin.val_zero, iteratedDeriv_zero, he.eq_of_nhds]⟩

theorem rep_eq_near (ht : t ∈ U) :
    rep H.meroSec.val =ᶠ[𝓝 t] fun z : ℂ ↦ poleValue (w z) :=
  rep_of (fun z : ℂ ↦ poleValue (w z)) ht

theorem value (ht : t ∈ U) : rep H.meroSec.val t = poleValue (w t) :=
  (H.rep_eq_near ht).eq_of_nhds

theorem regular (ht : t ∈ U) (hq : (w t).1 ≠ 0) : AnalyticAt ℂ (rep H.meroSec.val) t := by
  exact (analyticAt_const.div ((H.q_analytic ht).pow 2) (pow_ne_zero _ hq)).congr
    (H.rep_eq_near ht).symm

theorem order (ht : t ∈ U) (hq : (w t).1 = 0) :
    meromorphicOrderAt (rep H.meroSec.val) t = -2 := by
  have ha := H.q_analytic ht
  have h₁ := ha.analyticOrderAt_eq_one_of_zero_deriv_ne_zero hq
    (by rw [(H.simple ht hq).deriv]; exact one_ne_zero)
  rw [meromorphicOrderAt_congr ((H.rep_eq_near ht).filter_mono nhdsWithin_le_nhds)]
  simp only [poleValue, one_div]
  change meromorphicOrderAt (((fun z ↦ (w z).1) ^ 2)⁻¹) t = -2
  rw [meromorphicOrderAt_inv, meromorphicOrderAt_pow ha.meromorphicAt,
    ha.meromorphicOrderAt_eq, h₁]
  simp

theorem pole_iff (ht : t ∈ U) :
    meromorphicOrderAt (rep H.meroSec.val) t < 0 ↔ (w t).1 = 0 := by
  constructor
  · intro hp
    by_contra hq
    exact hp.not_ge (H.regular ht hq).meromorphicOrderAt_nonneg
  · intro hq
    rw [H.order ht hq]
    decide

theorem regular_iff (ht : t ∈ U) : AnalyticAt ℂ (rep H.meroSec.val) t ↔ (w t).1 ≠ 0 := by
  rw [← (IsMero.meromorphicOn H.meroSec ht).meromorphicOrderAt_nonneg_iff_analyticAt,
    ← not_lt, H.pole_iff ht]

theorem state_zero (ht : t ∈ U) : state 2 (rep H.meroSec.val) t 0 = poleValue (w t) := by
  simpa [state] using H.value ht

theorem state_one (ht : t ∈ U) (hq : (w t).1 ≠ 0) :
    state 2 (rep H.meroSec.val) t 1 = poleSlope a t (w t) := by
  simpa [state] using (H.rep_eq_near ht).deriv_eq.trans (H.value_deriv ht hq).deriv

theorem state_eq (G : PoleCoord a V v) (ht : t ∈ U) (ht' : t ∈ V) (hq : (w t).1 ≠ 0)
    (he : v t = w t ∨ v t = poleSwitch a t (w t)) :
    state 2 (rep H.meroSec.val) t = state 2 (rep G.meroSec.val) t := by
  have hq' : (v t).1 ≠ 0 := by rcases he with he | he <;> simp [he, hq]
  funext i
  fin_cases i
  · change state 2 _ t 0 = state 2 _ t 0
    rw [H.state_zero ht, G.state_zero ht']
    rcases he with he | he <;> simp [he]
  · change state 2 _ t 1 = state 2 _ t 1
    rw [H.state_one ht hq, G.state_one ht' hq']
    rcases he with he | he <;> simp [he, poleSlope_switch a t hq]

theorem matches_step (G : PoleCoord a V v) (hc : IsPreconnected (↑U ∩ ↑V : Set ℂ))
    (ht : t ∈ U) (ht' : t ∈ V) (hq : (w t).1 ≠ 0)
    (he : v t = w t ∨ v t = poleSwitch a t (w t)) : Matches H.meroSec G.meroSec := by
  have hq' : (v t).1 ≠ 0 := by rcases he with he | he <;> simp [he, hq]
  exact meroODE_rigidity two_pos H.meroSec G.meroSec hc ht ht' (H.regular ht hq)
    (G.regular ht' hq') (painleveRHS_analytic a _) (H.state_eq G ht ht' hq he)

end PoleCoord
end PadeTaylor.Validated
