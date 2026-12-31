module

public import PadeTaylor.Validated.PoleCoord
public import Mathlib.Data.Set.Card

/-!
# Rescaling the meromorphic solution and its poles

If `u''(t) = 6 u(t)² + a t`, then `C² u(C z)` solves the equation with coefficient
`C⁵ a`. This lets a certificate with small forcing prove a theorem for Painlevé I
in the original variable. The map on poles is a bijection preserving orders.
-/

@[expose] public section

open TopologicalSpace Filter
open scoped Topology
noncomputable section

namespace PadeTaylor.Validated

variable {a b C z : ℂ} {U : Opens Plane}

/-- Domain in the original coordinate, when `t = C z`. -/
def scaleOpen (C : ℂ) (U : Opens Plane) : Opens Plane :=
  ⟨{z : ℂ | C * z ∈ U}, U.isOpen.preimage (continuous_const.mul continuous_id)⟩

@[simp] theorem mem_scaleOpen : z ∈ scaleOpen C U ↔ C * z ∈ U := Iff.rfl

def dilate (C : ℂ) (u : ℂ → ℂ) : ℂ → ℂ := fun z ↦ C ^ 2 * u (C * z)

private theorem dilate_deriv (C : ℂ) (u : ℂ → ℂ) (n : ℕ) (z : ℂ) :
    iteratedDeriv n (dilate C u) z = C ^ (n + 2) * iteratedDeriv n u (C * z) := by
  have he : (fun x ↦ u (C * x)) = u ∘ affine C 0 := by
    funext x
    change u (C * x) = u (C * x + 0)
    rw [add_zero]
  change iteratedDeriv n (fun x ↦ C ^ 2 * (fun t ↦ u (C * t)) x) z = _
  rw [iteratedDeriv_const_mul_field (C ^ 2) (fun t ↦ u (C * t)), he, affine_deriv]
  change C ^ 2 * (C ^ n * iteratedDeriv n u (C * z + 0)) = _
  simp only [add_zero, pow_add]
  ring

/-- Covariance of the meromorphic equation, including the scale of the dependent variable. -/
def scaleSec (hC : C ≠ 0) (hab : C ^ 5 * a = b) (s : Sec (PainleveRule a) U) :
    Sec (PainleveRule b) (scaleOpen C U) :=
  ⟨fun z ↦ dilate C (rep s.val) z, fun z ↦ by
    apply (meromorphicNFAt_congr (rep_of (dilate C (rep s.val)) z.property)).mpr
    change MeromorphicNFAt (C ^ 2 • (rep s.val ∘ fun x ↦ C * x)) z.val
    apply (meromorphicNFAt_const_smul_iff_meromorphicNFAt (pow_ne_zero _ hC)).mpr
    exact (IsMero.meromorphicOn s z.property).comp_analyticAt (analyticAt_const.mul analyticAt_id),
    fun z ↦ by
      have hp := (hasDerivAt_const_mul (x := z.val) C).tendsto_nhdsNE hC
      filter_upwards [hp.eventually (s.property.2 ⟨C * z.val, z.property⟩),
        mem_nhdsWithin_of_mem_nhds ((scaleOpen C U).isOpen.mem_nhds z.property)] with x he hx
      have hr := rep_of (dilate C (rep s.val)) hx
      change iteratedDeriv 2 (rep s.val) (C * x) = painleveRHS a _ at he
      simp only [painleveRHS, state, Fin.val_zero, iteratedDeriv_zero] at he ⊢
      rw [hr.iteratedDeriv_eq, dilate_deriv, he, hr.eq_of_nhds, ← hab]
      unfold dilate
      ring⟩

section
variable (hC : C ≠ 0) (hab : C ^ 5 * a = b) (s : Sec (PainleveRule a) U)

theorem scaleSec_value (hz : C * z ∈ U) :
    rep (scaleSec hC hab s).val z = C ^ 2 * rep s.val (C * z) :=
  (rep_of (U := scaleOpen C U) (x := z) (dilate C (rep s.val)) hz).eq_of_nhds

theorem scaleSec_iteratedDeriv (hz : C * z ∈ U) (n : ℕ) :
    iteratedDeriv n (rep (scaleSec hC hab s).val) z =
      C ^ (n + 2) * iteratedDeriv n (rep s.val) (C * z) :=
  ((rep_of (U := scaleOpen C U) (x := z) (dilate C (rep s.val)) hz).iteratedDeriv_eq n).trans
    (dilate_deriv C _ n z)

theorem scaleSec_state (hz : C * z ∈ U) (i : Fin 2) :
    state 2 (rep (scaleSec hC hab s).val) z i =
      C ^ (i.val + 2) * state 2 (rep s.val) (C * z) i :=
  scaleSec_iteratedDeriv hC hab s hz i.val

theorem scaleSec_order (hz : C * z ∈ U) :
    meromorphicOrderAt (rep (scaleSec hC hab s).val) z = meromorphicOrderAt (rep s.val) (C * z) := by
  have he : rep (scaleSec hC hab s).val =ᶠ[𝓝 z] dilate C (rep s.val) :=
    rep_of (U := scaleOpen C U) (x := z) (dilate C (rep s.val)) hz
  rw [meromorphicOrderAt_congr (he.filter_mono nhdsWithin_le_nhds)]
  change meromorphicOrderAt (C ^ 2 • (rep s.val ∘ fun x ↦ C * x)) z = _
  rw [meromorphicOrderAt_const_smul_eq_meromorphicOrderAt (pow_ne_zero _ hC)]
  exact meromorphicOrderAt_comp_of_deriv_ne_zero (analyticAt_const.mul analyticAt_id)
    (by rw [(hasDerivAt_const_mul (x := z) C).deriv]; exact hC)

theorem scaleSec_regular_iff (hz : C * z ∈ U) :
    AnalyticAt ℂ (rep (scaleSec hC hab s).val) z ↔ AnalyticAt ℂ (rep s.val) (C * z) := by
  have hz' : z ∈ scaleOpen C U := hz
  rw [← (IsMero.meromorphicOn (scaleSec hC hab s) hz').meromorphicOrderAt_nonneg_iff_analyticAt,
    ← (IsMero.meromorphicOn s hz).meromorphicOrderAt_nonneg_iff_analyticAt,
    scaleSec_order hC hab s hz]

/-- Count distinct poles in any region by transporting the region under `z ↦ C z`. -/
theorem scaleSec_pole_count {S : Set ℂ} (hS : ∀ z ∈ S, C * z ∈ U) :
    {z ∈ S | meromorphicOrderAt (rep (scaleSec hC hab s).val) z < 0}.ncard =
      {t ∈ (fun z ↦ C * z) '' S | meromorphicOrderAt (rep s.val) t < 0}.ncard := by
  have hi : Function.Injective (fun z ↦ C * z) := fun _ _ h ↦ mul_left_cancel₀ hC h
  rw [← Set.ncard_image_of_injective _ hi]
  congr 1
  ext t
  constructor
  · rintro ⟨z, ⟨hz, hp⟩, rfl⟩
    exact ⟨⟨z, hz, rfl⟩, by rwa [← scaleSec_order hC hab s (hS z hz)]⟩
  · rintro ⟨⟨z, hz, rfl⟩, hp⟩
    exact ⟨z, ⟨hz, by rwa [scaleSec_order hC hab s (hS z hz)]⟩, rfl⟩

end
end PadeTaylor.Validated
