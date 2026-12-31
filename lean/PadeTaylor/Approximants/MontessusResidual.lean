module

public import PadeTaylor.Approximants.MontessusHermite
public import PadeTaylor.Approximants.BoundsTaylor

/-!
# Geometric decay after clearing a meromorphic function's poles

The numerator `g` of `f = g / D` is analytic on the entire disc. Cauchy's
estimate applied to the exact Taylor remainder `qg - Dp` controls first the
error on each smaller disc and then the data for Hermite interpolation at
every pole. The estimates are homogeneous in the Frobenius pair.
-/

@[expose] public section
noncomputable section

open Polynomial PowerSeries Filter Metric
open scoped Topology

namespace PadeTaylor.Approximants.Pade.Montessus

variable {f g : ℂ → ℂ} {m n : ℕ} {p q D : ℂ[X]} {r s R : ℝ}

/-- An analytic numerator and the monic pole polynomial of a meromorphic
function on the disc about the expansion point, in local coordinates. -/
structure Cleared (f g : ℂ → ℂ) (D : ℂ[X]) (n : ℕ) (R : ℝ) : Prop where
  pos : 0 < R
  analytic : AnalyticOnNhd ℂ g (ball 0 R)
  monic : D.Monic
  degree : D.natDegree = n
  poles : ∀ a ∈ D.roots, ‖a‖ < R
  uncancelled : ∀ a ∈ D.roots, g a ≠ 0
  regular : D.eval 0 ≠ 0
  eq : ∀ z ∈ ball (0 : ℂ) R, D.eval z ≠ 0 → g z = D.eval z * f z

namespace Cleared

theorem germ (h : Cleared f g D n R) : g =ᶠ[𝓝 0] D.eval * f := by
  filter_upwards [ball_mem_nhds (0 : ℂ) h.pos,
    (polynomial_analytic D 0).continuousAt.eventually_ne h.regular] with z hz hn
  exact h.eq z hz hn

theorem analytic_zero (h : Cleared f g D n R) : AnalyticAt ℂ f 0 := by
  apply ((h.analytic _ (mem_ball_self h.pos)).div (polynomial_analytic D 0) h.regular).congr
  filter_upwards [h.germ, (polynomial_analytic D 0).continuousAt.eventually_ne h.regular]
    with z he hn
  rw [Pi.div_apply, he, Pi.mul_apply, mul_div_cancel_left₀ _ hn]

/-- On any closed subdisc of radius `r`, the residual of every pair in the row
is bounded by `C (r/s)^m` times the denominator coefficient norm, for each
larger radius `s` still in the disc. -/
theorem residual_bound (h : Cleared f g D n R) (hr : 0 ≤ r) (hrs : r < s) (hs : s < R) :
    ∃ C : ℝ, 0 ≤ C ∧ ∀ {m : ℕ} {p q : ℂ[X]}, Pair (jet f 0) m n p q →
      ∀ z : ℂ, ‖z‖ ≤ r →
        ‖(q.eval * g - D.eval * p.eval) z‖ ≤ C * (r / s) ^ m * ‖coeffs n q‖ := by
  have hs0 := hr.trans_lt hrs
  have hθ : r / s < 1 := (div_lt_one hs0).mpr hrs
  obtain ⟨B, hB⟩ := (isCompact_sphere (0 : ℂ) s).exists_bound_of_continuousOn
    (h.analytic.continuousOn.mono (sphere_subset_closedBall.trans (closedBall_subset_ball hs)))
  let L := ∑ i ∈ Finset.range (n + 1), s ^ i
  have hL : 0 ≤ L := Finset.sum_nonneg fun _ _ ↦ by positivity
  let M := L * max B 0
  have hM : 0 ≤ M := mul_nonneg hL (le_max_right _ _)
  refine ⟨M / (1 - r / s), div_nonneg hM (sub_nonneg.mpr hθ.le), ?_⟩
  intro m p q hp z hz
  have ha : DiffContOnCl ℂ (q.eval * g) (ball 0 s) :=
    (q.differentiable.differentiableOn.mul h.analytic.differentiableOn).diffContOnCl_ball
      (closedBall_subset_ball hs)
  have hc : ∀ w ∈ sphere (0 : ℂ) s, ‖(q.eval * g) w‖ ≤ ‖coeffs n q‖ * M := by
    intro w hw
    have hw' : ‖w‖ ≤ s := (show ‖w‖ = s by simpa [mem_sphere] using hw).le
    rw [Pi.mul_apply, norm_mul, show M = L * max B 0 from rfl, ← mul_assoc]
    exact mul_le_mul (eval_le hp.right hw') ((hB w hw).trans (le_max_left _ _))
      (norm_nonneg _) (mul_nonneg (norm_nonneg _) hL)
  have ht := Bounds.taylor ha hc (z := z) (by rw [sub_zero]; exact hz.trans_lt hrs)
    (m + n + 1)
  simp only [sub_zero] at ht
  rw [Pi.sub_apply, Pi.mul_apply, Pi.mul_apply, hp.cleared_error h.analytic_zero h.degree.le h.germ]
  have hz' : ‖z‖ / s ≤ r / s := div_le_div_of_nonneg_right hz hs0.le
  have hpow : (‖z‖ / s) ^ (m + n + 1) ≤ (r / s) ^ m :=
    (pow_le_pow_left₀ (by positivity) hz' _).trans
      (pow_le_pow_of_le_one (by positivity) hθ.le (by omega))
  refine ht.trans ?_
  calc
    _ ≤ ‖coeffs n q‖ * M * (r / s) ^ m / (1 - r / s) := by
      exact div_le_div₀ (by positivity) (mul_le_mul_of_nonneg_left hpow (by positivity))
        (sub_pos.mpr hθ) (sub_le_sub_left hz' _)
    _ = _ := by ring

/-- At each root of `D`, the first jets of the residual are exactly the
Hermite data of the denominator, even when the root is multiple. -/
theorem residual_jet (h : Cleared f g D n R) (p q : ℂ[X]) (a : D.roots.toFinset)
    (i : Fin (rootMultiplicity a.val D)) :
    PowerSeries.coeff i.val (jet (q.eval * g - D.eval * p.eval) a.val) = poleJets D g q a i := by
  have ha := h.analytic a.val (by
    simpa [mem_ball] using h.poles a.val (Multiset.mem_toFinset.mp a.property))
  rw [jet_sub ((polynomial_analytic _ _).mul ha)
    ((polynomial_analytic _ _).mul (polynomial_analytic _ _)), map_sub, poleJets_apply q a i ha,
    ← poleJets_apply D a i (polynomial_analytic p _), poleJets_self]
  exact sub_zero _

/-- Cauchy's estimate around each pole converts a sup bound on the residual
into a simultaneous bound on all weighted jets at the poles. -/
theorem poleJets_bound (h : Cleared f g D n R) (hr : r < R)
    (ha : ∀ a ∈ D.roots, ‖a‖ < r) :
    ∃ B : ℝ, 0 ≤ B ∧ ∀ {p q : ℂ[X]} {M : ℝ}, 0 ≤ M →
      (∀ z : ℂ, ‖z‖ ≤ r → ‖(q.eval * g - D.eval * p.eval) z‖ ≤ M) →
      ‖poleJets D g q‖ ≤ B * M := by
  let bound := fun j : Σ a : D.roots.toFinset, Fin (rootMultiplicity a.val D) ↦
    ((r - ‖j.1.val‖) ^ j.2.val)⁻¹
  obtain ⟨B, hB⟩ := (Set.finite_range bound).bddAbove
  have hB0 : 0 ≤ max B 0 := le_max_right _ _
  refine ⟨max B 0, hB0, ?_⟩
  intro p q M hM hres
  refine (pi_norm_le_iff_of_nonneg (mul_nonneg hB0 hM)).mpr fun a ↦
    (pi_norm_le_iff_of_nonneg (mul_nonneg hB0 hM)).mpr fun i ↦ ?_
  have hδ := sub_pos.mpr (ha a.val (Multiset.mem_toFinset.mp a.property))
  have sub : closedBall a.val (r - ‖a.val‖) ⊆ closedBall (0 : ℂ) r :=
    closedBall_subset_closedBall' (by simp)
  have hc : DiffContOnCl ℂ (q.eval * g - D.eval * p.eval) (ball a.val (r - ‖a.val‖)) :=
    ((q.differentiable.differentiableOn.mul h.analytic.differentiableOn).sub
      (D.differentiable.differentiableOn.mul p.differentiable.differentiableOn)).diffContOnCl_ball
        (sub.trans (closedBall_subset_ball hr))
  have hd := Complex.norm_iteratedDeriv_le_of_forall_mem_sphere_norm_le i.val hδ hc
    (fun z hz ↦ hres z (by simpa [mem_closedBall] using sub (sphere_subset_closedBall hz)))
  have hi : ((r - ‖a.val‖) ^ i.val)⁻¹ ≤ max B 0 :=
    (show bound ⟨a, i⟩ ≤ B from hB (Set.mem_range_self _)).trans (le_max_left _ _)
  rw [← h.residual_jet p q a i, coeff_jet, norm_mul, norm_inv, Complex.norm_natCast]
  have hfac : (0 : ℝ) < i.val.factorial := by exact_mod_cast Nat.factorial_pos _
  calc
    _ ≤ (i.val.factorial : ℝ)⁻¹ *
        (i.val.factorial * M / (r - ‖a.val‖) ^ i.val) :=
      mul_le_mul_of_nonneg_left hd (by positivity)
    _ = ((r - ‖a.val‖) ^ i.val)⁻¹ * M := by field_simp
    _ ≤ _ := mul_le_mul_of_nonneg_right hi hM

/-- The non-leading part of a denominator, after subtracting its top coefficient
times the pole polynomial, is exponentially small relative to its coefficient norm. -/
theorem relative_bound (h : Cleared f g D n R) (hr : 0 ≤ r)
    (ha : ∀ a ∈ D.roots, ‖a‖ < r) (hrs : r < s) (hs : s < R) :
    ∃ C : ℝ, 0 ≤ C ∧ ∀ {m : ℕ} {p q : ℂ[X]}, Pair (jet f 0) m n p q →
      ‖coeffs n (q - q.coeff n • D)‖ ≤ C * (r / s) ^ m * ‖coeffs n q‖ := by
  obtain ⟨A, hA, H⟩ := hermite_bound h.monic h.degree h.uncancelled
  obtain ⟨B, hB, J⟩ := h.poleJets_bound (hrs.trans hs) ha
  obtain ⟨C, hC, E⟩ := h.residual_bound hr hrs hs
  have hs0 := hr.trans_lt hrs
  refine ⟨A * B * C, by positivity, ?_⟩
  intro m p q hp
  calc
    _ ≤ A * ‖poleJets D g q‖ := H q hp.right
    _ ≤ A * (B * (C * (r / s) ^ m * ‖coeffs n q‖)) :=
      mul_le_mul_of_nonneg_left (J (by positivity) (E hp)) hA.le
    _ = _ := by ring

end Cleared
end PadeTaylor.Approximants.Pade.Montessus
