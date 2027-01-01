module

public import PadeTaylor.Validated.Tritronquee
import Mathlib.Analysis.ODE.Gronwall
import Mathlib.Analysis.Complex.ExponentialBounds
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! # The quarter-unit discs of the compact tritronquée certificate -/

@[expose] public section
open Set Filter
open scoped Topology
noncomputable section

namespace PadeTaylor.Validated.Tritronquee.Compact

def tol : ℝ := 1/10^39

/-- Error measured with velocity scaled by 1/8. -/
def err (u : ℂ → ℂ) (z p q : ℂ) : ℂ × ℂ := (u z-p, (deriv u z-q)/8)

structure Trial (c : ℂ) (P Q W : ℂ → ℂ) : Prop where
  dp : ∀ w, HasDerivAt P (Q w/4) w
  dq : ∀ w, HasDerivAt Q (W w/4) w
  small : ∀ w, ‖w‖ ≤ 1 → ‖P w‖ ≤ 3
  residual : ∀ w, ‖w‖ ≤ 1 → ‖W w - 6*P w^2 + (c+w/4)‖ ≤ tol

variable {u P Q W : ℂ → ℂ} {c : ℂ}

private theorem speed {z p q a w : ℂ}
    (hw : ‖w‖ ≤ 1) (hp : ‖p‖ ≤ 3) (ha : ‖a-6*p^2+z‖ ≤ tol)
    (h : ‖err u z p q‖ ≤ 1) :
    ‖(w/4 * (deriv u z-q), w/32 * (6*u z^2-z-a))‖ ≤ 2*‖err u z p q‖ + tol := by
  let E := ‖err u z p q‖
  have ep : ‖u z-p‖ ≤ E := le_max_left _ _
  have eq : ‖(deriv u z-q)/8‖ ≤ E := le_max_right _ _
  have he : 0 ≤ E := norm_nonneg _
  have et : 0 ≤ tol := by unfold tol; norm_num
  have e : E ≤ 1 := h
  have b : ‖u z+p‖ ≤ 7 := by
    linarith [norm_add_le (u z) p, norm_sub_norm_le (u z) p]
  have r : ‖6*u z^2-z-a‖ ≤ 42*E + tol := by
    rw [show 6*u z^2-z-a = 6*(u z-p)*(u z+p)-(a-6*p^2+z) by ring]
    refine (norm_sub_le _ _).trans (add_le_add ?_ ha)
    rw [norm_mul,norm_mul,show ‖(6:ℂ)‖ = 6 by norm_num]
    refine (mul_le_mul (mul_le_mul_of_nonneg_left ep (by norm_num : (0:ℝ) ≤ 6))
      b (norm_nonneg _) (by positivity)).trans_eq (by ring)
  refine max_le ?_ ?_
  · change ‖w/4 * (deriv u z-q)‖ ≤ 2*E + tol
    rw [norm_mul,norm_div,show ‖(4:ℂ)‖ = 4 by norm_num]
    rw [norm_div,show ‖(8:ℂ)‖ = 8 by norm_num] at eq
    linarith [mul_le_of_le_one_left (norm_nonneg (deriv u z-q)) hw]
  · change ‖w/32 * (6*u z^2-z-a)‖ ≤ 2*E + tol
    rw [norm_mul,norm_div,show ‖(32:ℂ)‖ = 32 by norm_num]
    linarith [mul_le_of_le_one_left (norm_nonneg (6*u z^2-z-a)) hw]

private theorem budget {d t : ℝ} (hd : 0 ≤ d) (ht : t ≤ 1) :
    gronwallBound d 2 tol (t-0) ≤ 8*(d+tol) := by
  rw [gronwallBound_of_K_ne_0 (by norm_num : (2:ℝ) ≠ 0),sub_zero]
  have ht' : Real.exp (2*t) ≤ 8 := by
    refine (Real.exp_le_exp.mpr (show 2*t ≤ 1+1 by linarith)).trans ?_
    rw [Real.exp_add]
    nlinarith [Real.exp_one_lt_d9, Real.exp_pos 1]
  have he : 0 ≤ tol := by unfold tol; norm_num
  nlinarith [mul_le_mul_of_nonneg_left ht' hd, mul_le_mul_of_nonneg_left ht' he]

theorem step (H : Tritronquee u) (h : Trial c P Q W) {d : ℝ}
    (ha : AnalyticAt ℂ u c) (h0 : ‖err u c (P 0) (Q 0)‖ ≤ d)
    (hd : 8*(d+tol) < 1) {w : ℂ} (hw : ‖w‖ ≤ 1) :
    AnalyticAt ℂ u (c+w/4) ∧ ‖err u (c+w/4) (P w) (Q w)‖ ≤ 8*(d+tol) := by
  have ht : 0 < tol := by unfold tol; norm_num
  have de := (norm_nonneg _).trans h0
  by_cases hw0 : w = 0
  · subst w
    simp only [zero_div,add_zero]
    exact ⟨ha, by linarith⟩
  let x (t : ℝ) : ℂ := t*w
  let z (t : ℝ) : ℂ := c+x t/4
  let E (t : ℝ) := err u (z t) (P (x t)) (Q (x t))
  let D (t : ℝ) := (w/4*(deriv u (z t)-Q (x t)), w/32*(6*u (z t)^2-z t-W (x t)))
  have dx (t : ℝ) : HasDerivAt x w t := by
    simpa [x] using (hasDerivAt_id' t).ofReal_comp.mul_const w
  have dz (t : ℝ) : HasDerivAt z (w/4) t := ((dx t).div_const 4).const_add c
  have derivE (t : ℝ) (hr : AnalyticAt ℂ u (z t)) : HasDerivAt E (D t) t := by
    have a := (hr.differentiableAt.hasDerivAt.scomp t (dz t)).sub
      ((h.dp (x t)).scomp t (dx t))
    have b := (hr.deriv.differentiableAt.hasDerivAt.scomp t (dz t)).sub
      ((h.dq (x t)).scomp t (dx t))
    rw [H.equation (z t) hr] at b
    convert a.prodMk (b.div_const 8) using 1
    · rfl
    · dsimp [D]
      simp only [Prod.mk.injEq]
      constructor <;> ring
  let S := {t | AnalyticAt ℂ u (z t) ∧ ‖E t‖ ≤ 1}
  have closed : IsClosed S := by
    rw [isClosed_iff_frequently]
    intro t hfreq
    have hr : AnalyticAt ℂ u (z t) := by
      rcases H.regular (z t) with a | pole
      · exact a
      by_contra hn
      have hz : Tendsto z (𝓝[≠] t) (𝓝[≠] (z t)) :=
        tendsto_nhdsWithin_iff.mpr ⟨(dz t).continuousAt.continuousWithinAt,
          (dz t).eventually_ne (div_ne_zero hw0 (by norm_num))⟩
      have high := (tendsto_norm_cobounded_atTop.comp
        ((tendsto_cobounded_of_meromorphicOrderAt_neg pole).comp hz)).eventually
          (eventually_gt_atTop (‖P (x t)‖+2))
      rw [eventually_nhdsWithin_iff] at high
      have low := ((h.dp (x t)).continuousAt.comp (dx t).continuousAt).norm.eventually
        (gt_mem_nhds (show ‖P (x t)‖ < ‖P (x t)‖+1 by linarith))
      obtain ⟨s, ⟨hs,he⟩, hbig,hsmall⟩ := (hfreq.and_eventually (high.and low)).exists
      have ne : s ≠ t := by intro e; exact hn (e ▸ hs)
      have bound : ‖u (z s)-P (x s)‖ ≤ 1 := (le_max_left _ _).trans he
      change ‖P (x s)‖ < _ at hsmall
      have hgt : ‖P (x t)‖+2 < ‖u (z s)‖ := hbig ne
      linarith [norm_sub_norm_le (u (z s)) (P (x s))]
    exact ⟨hr,isClosed_Iic.mem_of_frequently_of_tendsto
      (hfreq.mono fun _ e ↦ e.2) (derivE t hr).continuousAt.norm⟩
  have e0 : ‖E 0‖ ≤ d := by simpa [E,x,z] using h0
  have init : (0:ℝ) ∈ S := ⟨by simpa [z,x] using ha, by linarith⟩
  have along (t : ℝ) (ht : t ≤ 1) (hs : Icc 0 t ⊆ S) (ht0 : 0 ≤ t) :
      ‖E t‖ ≤ 8*(d+tol) := by
    have gd (s) (a : s ∈ Icc 0 t) := derivE s (hs a).1
    refine (norm_le_gronwallBound_of_norm_deriv_right_le
      (fun s a ↦ (gd s a).continuousAt.continuousWithinAt)
      (fun s a ↦ (gd s (Ico_subset_Icc_self a)).hasDerivWithinAt)
      e0 ?_ t (right_mem_Icc.mpr ht0)).trans (budget de ht)
    intro s a
    have hx : ‖x s‖ ≤ 1 := by
      rw [show x s = (s:ℂ)*w from rfl,norm_mul,Complex.norm_real,Real.norm_eq_abs,abs_of_nonneg a.1]
      exact (mul_le_of_le_one_left (norm_nonneg _) (a.2.le.trans ht)).trans hw
    exact speed hw (h.small _ hx) (h.residual _ hx) (hs (Ico_subset_Icc_self a)).2
  have all : Icc (0:ℝ) 1 ⊆ S := by
    apply IsClosed.Icc_subset_of_forall_mem_nhdsGT_of_Icc_subset (closed.inter isClosed_Icc) init
    intro t ht hs
    have hr := (hs (right_mem_Icc.mpr ht.1)).1
    have lt := (along t ht.2.le hs ht.1).trans_lt hd
    apply mem_nhdsWithin_of_mem_nhds
    filter_upwards [(dz t).continuousAt.eventually hr.eventually_analyticAt,
      (derivE t hr).continuousAt.norm.eventually (gt_mem_nhds lt)] with s h1 h2
    exact ⟨h1,h2.le⟩
  simpa [E,z,x] using And.intro (all (right_mem_Icc.mpr zero_le_one)).1
    (along 1 le_rfl all zero_le_one)

end PadeTaylor.Validated.Tritronquee.Compact
