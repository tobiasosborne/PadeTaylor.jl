module

public import PadeTaylor.Validated.PoleCoord
public import Mathlib.Analysis.Calculus.MeanValue
public import Mathlib.Topology.MetricSpace.Contracting
public import Mathlib.Data.Set.Card

/-!
# Counting and locating the poles of one chart

The polynomial system gives a bound for `‖q' - 1‖` without any numerical differentiation.
When this bound is less than one on a convex chart, `z ↦ z - q(z)` is a contraction.
A small residual at a candidate pole then gives both an enclosure for that pole
and a proof that no second pole occurs anywhere in the chart.
-/

@[expose] public section

open TopologicalSpace Metric
open scoped NNReal
noncomputable section

namespace PadeTaylor.Validated

variable {a t c : ℂ} {Q P T K r : ℝ} {w : ℂ → ℂ × ℂ} {U : Opens Plane}

/-- Sup bounds on the polynomial state imply a bound on the derivative of the
fixed point map. -/
theorem poleField_bound {v : ℂ × ℂ} (ht : ‖t‖ ≤ T) (hq : ‖v.1‖ ≤ Q) (hp : ‖v.2‖ ≤ P) :
    ‖(poleField a t v).1 - 1‖ ≤ Q ^ 4 * (‖a‖ * T + ‖a‖ * Q + 4 * Q ^ 2 * P) / 4 := by
  have hn := (norm_nonneg _).trans hq
  have hP := (norm_nonneg _).trans hp
  have hT := (norm_nonneg _).trans ht
  simp only [poleField, add_sub_cancel_left, norm_div, norm_mul, norm_pow]
  rw [show ‖(4 : ℂ)‖ = 4 by norm_num]
  gcongr
  refine (norm_add_le _ _).trans (add_le_add ?_ ?_)
  · refine (norm_add_le _ _).trans ?_
    simp only [norm_mul]
    gcongr
  · rw [norm_mul, norm_mul, norm_pow, show ‖(4 : ℂ)‖ = 4 by norm_num]
    gcongr

namespace PoleCoord

variable (H : PoleCoord a U w)
include H

/-- A derivative test enclosing one simple zero in a closed subdisc and
excluding all other zeros on the convex open set. -/
theorem unique_zero (hU : Convex ℝ (U : Set ℂ)) (hK : 0 ≤ K) (hK' : K < 1)
    (bound : ∀ t ∈ U, ‖(poleField a t (w t)).1 - 1‖ ≤ K)
    (hr : 0 ≤ r) (sub : closedBall c r ⊆ (U : Set ℂ)) (residual : K * r + ‖(w c).1‖ ≤ r) :
    ∃ z ∈ closedBall c r, (w z).1 = 0 ∧ ∀ t ∈ U, (w t).1 = 0 → t = z := by
  let f : ℂ → ℂ := fun z ↦ z - (w z).1
  let L : ℝ≥0 := ⟨K, hK⟩
  have hL : LipschitzOnWith L f (U : Set ℂ) := by
    refine hU.lipschitzOnWith_of_nnNorm_hasDerivWithin_le
      (f' := fun t ↦ 1 - (poleField a t (w t)).1)
      (fun t ht ↦ ((hasDerivAt_id' t).sub (H.q_deriv ht)).hasDerivWithinAt) ?_
    intro t ht
    change ‖1 - (poleField a t (w t)).1‖ ≤ K
    rw [norm_sub_rev]
    exact bound t ht
  have hc : c ∈ closedBall c r := mem_closedBall_self hr
  have maps : Set.MapsTo f (closedBall c r) (closedBall c r) := by
    intro x hx
    refine (dist_triangle (f x) (f c) c).trans ((add_le_add ?_ ?_).trans residual)
    · exact (hL.dist_le_mul x (sub hx) c (sub hc)).trans (mul_le_mul_of_nonneg_left hx hK)
    · simp [f, dist_eq_norm]
  have hf : ContractingWith L (maps.restrict f _ _) :=
    ⟨hK', (maps.lipschitzOnWith_iff_restrict).mp (hL.mono sub)⟩
  obtain ⟨z, hz, he, _⟩ := hf.exists_fixedPoint' isClosed_closedBall.isComplete maps hc
    (edist_ne_top _ _)
  have hz0 : (w z).1 = 0 := by simpa [f] using he.eq
  refine ⟨z, hz, hz0, ?_⟩
  intro t ht ht0
  by_contra htne
  have hdist : dist t z ≤ K * dist t z := by
    have h' := hL.dist_le_mul t ht z (sub hz)
    change dist (f t) (f z) ≤ K * dist t z at h'
    simpa [f, ht0, hz0] using h'
  exact (lt_irrefl _ (hdist.trans_lt (mul_lt_of_lt_one_left (dist_pos.mpr htne) hK')))

/-- Any intermediate region, for instance a box within the chart, has exactly
one pole if it contains the enclosing disc. -/
theorem single_pole {S : Set ℂ} (hU : Convex ℝ (U : Set ℂ)) (hK : 0 ≤ K) (hK' : K < 1)
    (bound : ∀ t ∈ U, ‖(poleField a t (w t)).1 - 1‖ ≤ K)
    (hr : 0 ≤ r) (hball : closedBall c r ⊆ S) (hS : S ⊆ (U : Set ℂ))
    (residual : K * r + ‖(w c).1‖ ≤ r) :
    {z ∈ S | meromorphicOrderAt (rep H.meroSec.val) z < 0}.ncard = 1 := by
  obtain ⟨z, hz, hq, hu⟩ := H.unique_zero hU hK hK' bound hr (hball.trans hS) residual
  refine Set.ncard_eq_one.mpr ⟨z, ?_⟩
  ext t
  constructor
  · rintro ⟨ht, hp⟩
    exact hu t (hS ht) ((H.pole_iff (hS ht)).mp hp)
  · rintro (rfl : t = z)
    exact ⟨hball hz, (H.pole_iff (hS (hball hz))).mpr hq⟩

end PoleCoord
end PadeTaylor.Validated
