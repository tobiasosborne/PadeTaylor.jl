module

public import PadeTaylor.Validated.TritronqueeOrigin
import Mathlib.Analysis.Calculus.MeanValue

/-! # A regular complex disc from the tritronquée germ at zero -/

@[expose] public section
open Set Filter
open scoped Topology
noncomputable section

namespace PadeTaylor.Validated.Tritronquee
variable {u : ℂ → ℂ}

/-- Direct radial continuation with simultaneous bounds for the state.
The closedness argument excludes a pole even on the outer circle. -/
theorem disc (H : Tritronquee u) (ha : AnalyticAt ℂ u 0) (hy : ‖u 0‖ ≤ 1/5)
    (hv : ‖deriv u 0‖ ≤ 1/3) (z : ℂ) (hz : ‖z‖ ≤ 1/4) : AnalyticAt ℂ u z := by
  by_cases h0 : z = 0
  · exact h0.symm ▸ ha
  let f (t : ℝ) : ℂ := t*z
  have df (t : ℝ) : HasDerivAt f z t := by
    simpa [f] using (hasDerivAt_id' t).ofReal_comp.mul_const z
  let S := {t | AnalyticAt ℂ u (f t) ∧ ‖u (f t)‖ ≤ 1/2 ∧ ‖deriv u (f t)‖ ≤ 1}
  have closed : IsClosed S := by
    rw [isClosed_iff_frequently]
    intro x h
    have hr : AnalyticAt ℂ u (f x) := by
      rcases H.regular (f x) with h' | h'
      · exact h'
      by_contra hn
      have ht : Tendsto f (𝓝[≠] x) (𝓝[≠] (f x)) :=
        tendsto_nhdsWithin_iff.mpr ⟨(df x).continuousAt.continuousWithinAt,(df x).eventually_ne h0⟩
      have hb := (tendsto_norm_cobounded_atTop.comp
        ((tendsto_cobounded_of_meromorphicOrderAt_neg h').comp ht)).eventually
          (eventually_gt_atTop (1/2:ℝ))
      rw [eventually_nhdsWithin_iff] at hb
      obtain ⟨t, ⟨ha',hy',_⟩, hgt⟩ := (h.and_eventually hb).exists
      have ne : t ≠ x := by intro e; exact hn (e ▸ ha')
      exact hy'.not_gt (hgt ne)
    exact ⟨hr, isClosed_Iic.mem_of_frequently_of_tendsto
        (h.mono fun _ ht ↦ ht.2.1) (hr.continuousAt.comp (df x).continuousAt).norm,
      isClosed_Iic.mem_of_frequently_of_tendsto
        (h.mono fun _ ht ↦ ht.2.2) (hr.deriv.continuousAt.comp (df x).continuousAt).norm⟩
  have start : (0:ℝ) ∈ S := by
    simp only [S,mem_ofPred,f,Complex.ofReal_zero,zero_mul]
    exact ⟨ha,by linarith,by linarith⟩
  have all : Icc (0:ℝ) 1 ⊆ S := by
    apply IsClosed.Icc_subset_of_forall_mem_nhdsGT_of_Icc_subset (closed.inter isClosed_Icc) start
    intro t ht hs
    have ht' : t ∈ Icc 0 t := ⟨ht.1,le_rfl⟩
    have hr := (hs ht').1
    have du (x) (hx : x ∈ Icc 0 t) :
        HasDerivWithinAt (u ∘ f) (z • deriv u (f x)) (Icc 0 t) x :=
      (((hs hx).1.differentiableAt.hasDerivAt).scomp x (df x)).hasDerivWithinAt
    have dv' (x) (hx : x ∈ Icc 0 t) :
        HasDerivWithinAt (deriv u ∘ f) (z • (6*u (f x)^2-f x)) (Icc 0 t) x := by
      rw [← H.equation (f x) (hs hx).1]
      exact (((hs hx).1.deriv.differentiableAt.hasDerivAt).scomp x (df x)).hasDerivWithinAt
    have by' (x) (hx : x ∈ Ico 0 t) : ‖z • deriv u (f x)‖ ≤ 1/4 := by
      rw [norm_smul]
      exact (mul_le_of_le_one_right (norm_nonneg _) (hs (Ico_subset_Icc_self hx)).2.2).trans hz
    have bv (x) (hx : x ∈ Ico 0 t) : ‖z • (6*u (f x)^2-f x)‖ ≤ 1/2 := by
      have h := (hs (Ico_subset_Icc_self hx)).2.1
      have hf : ‖f x‖ ≤ 1/4 := by
        unfold f
        rw [norm_mul,Complex.norm_real,Real.norm_eq_abs,abs_of_nonneg hx.1]
        exact (mul_le_of_le_one_left (norm_nonneg _) (hx.2.trans ht.2).le).trans hz
      have he : ‖6*u (f x)^2-f x‖ ≤ 2 := by
        refine (norm_sub_le _ _).trans ?_
        rw [norm_mul,norm_pow,show ‖(6:ℂ)‖ = 6 by norm_num]
        linarith [pow_le_pow_left₀ (norm_nonneg _) h 2]
      rw [norm_smul]
      exact (mul_le_mul hz he (norm_nonneg _) (by norm_num)).trans (by norm_num)
    have h₁ := norm_image_sub_le_of_norm_deriv_le_segment' du by' t ht'
    have h₂ := norm_image_sub_le_of_norm_deriv_le_segment' dv' bv t ht'
    have hf : f 0 = 0 := by simp [f]
    rw [Function.comp_apply,Function.comp_apply,hf] at h₁ h₂
    have yy : ‖u (f t)‖ < 1/2 := by linarith [norm_sub_norm_le (u (f t)) (u 0),ht.2]
    have vv : ‖deriv u (f t)‖ < 1 := by linarith [norm_sub_norm_le (deriv u (f t)) (deriv u 0),ht.2]
    apply mem_nhdsWithin_of_mem_nhds
    filter_upwards [(df t).continuousAt.eventually hr.eventually_analyticAt,
      (hr.continuousAt.comp (df t).continuousAt).norm.eventually (gt_mem_nhds yy),
      (hr.deriv.continuousAt.comp (df t).continuousAt).norm.eventually (gt_mem_nhds vv)]
      with r a b c
    exact ⟨a,b.le,c.le⟩
  simpa [f] using (all (right_mem_Icc.mpr zero_le_one)).1

private theorem coarse {w : ℂ} {m : ℤ} {k : ℕ} (hk : k ≠ 0)
    (hm : k*(m.natAbs+1) ≤ 10^50) (he : ‖w-m/(10:ℂ)^50‖ ≤ 1/(10:ℝ)^50) :
    ‖w‖ ≤ 1/(k:ℝ) := by
  have hn := norm_sub_norm_le w (m/(10:ℂ)^50)
  rw [norm_div,norm_pow,Complex.norm_intCast, show ‖(10:ℂ)‖ = 10 by norm_num] at hn
  rw [← Int.cast_abs, ← Int.natCast_natAbs, Int.cast_natCast] at hn
  have h : (k:ℝ)*(m.natAbs+1) ≤ 10^50 := by exact_mod_cast hm
  have hp : (0:ℝ) < k := by exact_mod_cast Nat.pos_of_ne_zero hk
  apply le_trans (b := ((m.natAbs:ℝ)+1)/10^50)
  · linarith
  · field_simp
    linarith

theorem regular_disc {Y V : ℤ} (h : TritronqueeOrigin Y V)
    (hy : 5*(Y.natAbs+1) ≤ 10^50) (hv : 3*(V.natAbs+1) ≤ 10^50)
    (u : ℂ → ℂ) (H : Tritronquee u) :
    ∀ z : ℂ, ‖z‖ ≤ 1/4 → AnalyticAt ℂ u z := by
  obtain ⟨hr,ey,ev⟩ := h u H
  have ha := hr 0 le_rfl
  rw [Complex.ofReal_zero] at ha
  exact H.disc ha (by simpa using coarse (by decide : (5:ℕ) ≠ 0) hy ey)
    (by simpa using coarse (by decide : (3:ℕ) ≠ 0) hv ev)

end PadeTaylor.Validated.Tritronquee
