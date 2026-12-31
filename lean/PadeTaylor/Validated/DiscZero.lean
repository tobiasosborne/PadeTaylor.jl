module

public import Mathlib.Analysis.Calculus.MeanValue
public import Mathlib.Analysis.Complex.Basic
import Mathlib.Topology.MetricSpace.Contracting

/-!
# Certifying one zero on a disc

If the derivative of `q` is uniformly close to 1, the map `z ↦ z - q z` contracts.
An estimate at the centre ensures it maps a smaller closed disc strictly into
itself. The zero lies in this inner open disc and is unique throughout the outer
disc. The two radii let a certificate enclose a pole in a box and rule out any
other pole in the corners of that box.
-/

open Metric
open scoped NNReal
noncomputable section

namespace PadeTaylor.Validated

variable {q : ℂ → ℂ} {c : ℂ} {R S b : ℝ}

private theorem disc_step_bound
    (hq : ∀ z : ℂ, ‖z - c‖ < S → DifferentiableAt ℂ q z ∧ ‖deriv q z - 1‖ ≤ b)
    {x y : ℂ} (hx : x ∈ ball c S) (hy : y ∈ ball c S) :
    dist (x - q x) (y - q y) ≤ b * dist x y := by
  have hd (z : ℂ) (hz : z ∈ ball c S) := hq z (by simpa [dist_eq_norm] using hz)
  rw [dist_eq_norm, dist_eq_norm]
  exact (convex_ball c S).norm_image_sub_le_of_norm_hasDerivWithin_le
    (f := fun z ↦ z - q z) (f' := fun z ↦ 1 - deriv q z)
    (fun z hz ↦ ((hasDerivAt_id z).sub (hd z hz).1.hasDerivAt).hasDerivWithinAt)
    (fun z hz ↦ by rw [norm_sub_rev]; exact (hd z hz).2) hy hx

/-- A perturbation of the identity with derivative error less than 1 is univalent
on the entire disc. -/
public theorem disc_injective
    (hq : ∀ z : ℂ, ‖z - c‖ < S → DifferentiableAt ℂ q z ∧ ‖deriv q z - 1‖ ≤ b)
    (hb : b < 1) : Set.InjOn q (ball c S) := by
  intro x hx y hy he
  have h := disc_step_bound hq hx hy
  rw [he, dist_sub_right] at h
  by_contra hne
  exact (mul_lt_of_lt_one_left (dist_pos.mpr hne) hb).not_ge h

/-- A certified zero in an inner disc with uniqueness on an outer disc. -/
public theorem disc_zero (hR : 0 < R) (hS : R < S)
    (hq : ∀ z : ℂ, ‖z - c‖ < S → DifferentiableAt ℂ q z ∧ ‖deriv q z - 1‖ ≤ b)
    (hb : b < 1) (hc : ‖q c‖ < (1 - b) * R) :
    ∃ w : ℂ, ‖w - c‖ < R ∧ q w = 0 ∧ ∀ z : ℂ, ‖z - c‖ < S → q z = 0 → z = w := by
  let g (z : ℂ) := z - q z
  have hS0 := hR.trans hS
  have hb0 : 0 ≤ b := (norm_nonneg _).trans (hq c (by simpa using hS0)).2
  have hsub : closedBall c R ⊆ ball c S := closedBall_subset_ball hS
  have hcent : dist (g c) c = ‖q c‖ := by rw [dist_comm, dist_eq_norm]; simp [g]
  have hinner (x : ℂ) (hx : x ∈ closedBall c R) : dist (g x) c < R := by
    calc
      dist (g x) c ≤ dist (g x) (g c) + dist (g c) c := dist_triangle _ _ _
      _ < b * R + (1 - b) * R := add_lt_add_of_le_of_lt
        ((disc_step_bound hq (hsub hx) (mem_ball_self hS0)).trans
          (mul_le_mul_of_nonneg_left (mem_closedBall.mp hx) hb0)) (hcent.trans_lt hc)
      _ = R := by rw [← add_mul, add_comm b, sub_add_cancel, one_mul]
  have hm : Set.MapsTo g (closedBall c R) (closedBall c R) :=
    fun x hx ↦ mem_closedBall.mpr (hinner x hx).le
  have hcontract : ContractingWith (⟨b, hb0⟩ : ℝ≥0)
      (hm.restrict g (closedBall c R) (closedBall c R)) :=
    ⟨hb, LipschitzWith.of_dist_le_mul fun x y ↦
      disc_step_bound hq (hsub x.property) (hsub y.property)⟩
  obtain ⟨w, hw, hfix, -⟩ := hcontract.exists_fixedPoint' isClosed_closedBall.isComplete hm
    (mem_closedBall_self hR.le) (edist_ne_top _ _)
  have hwq : q w = 0 := by
    simpa [g] using congrArg (fun x ↦ w - x) hfix.eq
  refine ⟨w, ?_, hwq, fun z hz hqz ↦ ?_⟩
  · have h := hinner w hw
    rwa [hfix.eq, dist_eq_norm] at h
  · exact disc_injective hq hb (by simpa [dist_eq_norm] using hz) (hsub hw) (hqz.trans hwq.symm)


/-- The derivative criterion is invariant under dividing by the approximate
slope. This form is useful when the independent variable has been rescaled. -/
public theorem disc_zero_scaled {a : ℂ} (hR : 0 < R) (hS : R < S)
    (hq : ∀ z : ℂ, ‖z - c‖ < S → DifferentiableAt ℂ q z ∧ ‖deriv q z - a‖ ≤ b)
    (hb : b < ‖a‖) (hc : ‖q c‖ < (‖a‖ - b) * R) :
    ∃ w : ℂ, ‖w - c‖ < R ∧ q w = 0 ∧ ∀ z : ℂ, ‖z - c‖ < S → q z = 0 → z = w := by
  have ha0 : 0 < ‖a‖ := lt_of_le_of_lt ((norm_nonneg _).trans
    (hq c (by simpa using hR.trans hS)).2) hb
  have ha := norm_pos_iff.mp ha0
  let g (z : ℂ) := q z / a
  have hg (z : ℂ) (hz : ‖z - c‖ < S) :
      DifferentiableAt ℂ g z ∧ ‖deriv g z - 1‖ ≤ b / ‖a‖ := by
    obtain ⟨hd, h⟩ := hq z hz
    have hgd : HasDerivAt g (deriv q z / a) z := hd.hasDerivAt.div_const a
    refine ⟨hgd.differentiableAt, ?_⟩
    rw [hgd.deriv, ← div_self ha, ← sub_div, norm_div]
    exact div_le_div_of_nonneg_right h ha0.le
  have hgc : ‖g c‖ < (1 - b / ‖a‖) * R := by
    dsimp [g]
    rw [norm_div, ← div_self ha0.ne', ← sub_div, div_mul_eq_mul_div]
    exact div_lt_div_of_pos_right hc ha0
  obtain ⟨w, hw, hwq, hu⟩ := disc_zero hR hS hg ((div_lt_one ha0).mpr hb) hgc
  refine ⟨w, hw, ?_, fun z hz h ↦ hu z hz (by simp [g, h])⟩
  simpa [g, ha] using hwq

/-- Exclude zeros in a disc from an upper bound on the derivative. -/
public theorem disc_zero_free
    (hq : ∀ z : ℂ, ‖z - c‖ < S → DifferentiableAt ℂ q z ∧ ‖deriv q z‖ ≤ b)
    (hc : b * S < ‖q c‖) {z : ℂ} (hz : ‖z - c‖ < S) : q z ≠ 0 := by
  have hd (w : ℂ) (hw : w ∈ ball c S) := hq w (by simpa [dist_eq_norm] using hw)
  have hz' : z ∈ ball c S := by simpa [dist_eq_norm] using hz
  have h := (convex_ball c S).norm_image_sub_le_of_norm_deriv_le
    (fun w hw ↦ (hd w hw).1) (fun w hw ↦ (hd w hw).2)
    (mem_ball_self (pos_of_mem_ball hz')) hz'
  have hb : 0 ≤ b := (norm_nonneg _).trans (hd z hz').2
  intro he
  rw [he, zero_sub, norm_neg] at h
  exact hc.not_ge (h.trans (mul_le_mul_of_nonneg_left hz.le hb))

end PadeTaylor.Validated
