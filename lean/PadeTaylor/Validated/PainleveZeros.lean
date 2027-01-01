module

public import PadeTaylor.Validated.PainleveStrip
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity

/-! # Excluding all unlisted poles, including off the real axis -/

@[expose] public section

open Metric Filter
open scoped NNReal Topology
noncomputable section

namespace PadeTaylor.Validated.PIBox.Certificate

variable (C : Certificate) (i : Index)
abbrev w := (C.atIndex i).val
abbrev q (t : ℂ) := (C.w i t).1
abbrev centre := (C.row i).centre
abbrev U := C.atlas.cover
abbrev solution := rep C.atlas.glue.val

theorem mem (t : ℂ) (h : t ∈ C.openDisc i) : t ∈ C.U :=
  le_support C.part i h

theorem near {t : ℂ} (ht : t ∈ C.openDisc i) :
    C.solution =ᶠ[𝓝 t] rep (C.atIndex i).property.1.meroSec.val := by
  filter_upwards [(C.openDisc i).isOpen.mem_nhds ht] with z hz
  unfold solution
  rw [rep_eq _ (C.mem i z hz),rep_eq _ hz]
  exact C.atlas.glue_apply i z hz

theorem pole {t : ℂ} (ht : t ∈ C.openDisc i) :
    meromorphicOrderAt C.solution t < 0 ↔ C.q i t = 0 := by
  rw [meromorphicOrderAt_congr ((C.near i ht).filter_mono nhdsWithin_le_nhds)]
  exact (C.atIndex i).property.1.pole_iff ht

theorem cold (hn : ¬hot i) {t : ℂ} (ht : dist t (C.centre i) ≤ 13/400) :
    C.q i t ≠ 0 := by
  have hh := (C.good i).2.2.2
  rw [ite_eq_right_iff.mpr (fun h ↦ (hn h).elim)] at hh
  have hh' : 26 * (Row.mass (C.row i).q.tail:ℝ) + 100*(C.bud i).radius <
      100*((C.row i).q.headD 0).natAbs := by exact_mod_cast hh
  let z := (t-C.centre i)/(1/8:ℂ)
  have hz : ‖z‖ ≤ 26/100 := by
    unfold z
    rw [norm_div, ← dist_eq_norm]
    norm_num
    linarith
  have ha := Packed.deviation radix (C.row i).q (show ‖z‖ ≤ 1 by linarith)
  have hb : ‖Row.eval (C.row i).q z - ((C.row i).q.headD 0:ℂ)‖ ≤
      26/100 * (Row.mass (C.row i).q.tail:ℝ) :=
    ha.trans (mul_le_mul_of_nonneg_right hz (Nat.cast_nonneg _))
  have hd : t ∈ C.openDisc i := show dist t (C.centre i) < 1/8 by linarith
  have he : ‖C.q i t - Row.eval (C.row i).q z / scale‖ ≤ ((C.bud i).radius:ℝ)/scale :=
    (norm_fst_le _).trans ((C.atIndex i).property.2 t hd)
  intro h
  rw [h, zero_sub, norm_neg, norm_div, Complex.norm_natCast,
      div_le_div_iff_of_pos_right (show (0:ℝ)<scale by unfold scale; positivity)] at he
  rw [norm_sub_rev] at hb
  have hj := (norm_le_norm_sub_add _ _).trans (add_le_add hb he)
  rw [Complex.norm_intCast] at hj
  rw [Nat.cast_natAbs, Int.cast_abs] at hh'
  linarith

theorem centre_close :
    ‖C.w i (C.centre i) - point (start (C.row i))‖ ≤ ((C.bud i).radius:ℝ)/scale := by
  have he := (C.atIndex i).property.2 (C.centre i) (Metric.mem_ball_self (by norm_num))
  simpa only [centre, Row.approxAt, sub_self, zero_div, approx_start] using he

theorem controls {t : ℂ} (ht : t ∈ C.openDisc i) :
    ‖t‖ ≤ 8 ∧ ‖(C.w i t).1‖ ≤ ((C.bud i).Q:ℝ)/1000 ∧
    ‖(C.w i t).2‖ ≤ ((C.bud i).P:ℝ)/1000 := by
  let z := (t-C.centre i)/(1/8:ℂ)
  have hz : ‖z‖ ≤ 1 := by
    rw [show z = _ from rfl, norm_div, div_le_one (by norm_num), ← dist_eq_norm]
    norm_num
    exact le_of_lt ht
  obtain ⟨hk,hq,hp,_⟩ := (C.good i).2.1
  have h := (C.atIndex i).property.2 t ht
  refine ⟨?_, Row.component_bound _ hq hz ((norm_fst_le _).trans h),
    Row.component_bound _ hp hz ((norm_snd_le _).trans h)⟩
  have h0 := Row.time_le hk hz
  simpa only [z,centre,mul_div_cancel₀ _ (by norm_num : (1/8:ℂ) ≠ 0), add_sub_cancel] using h0

set_option maxHeartbeats 600000 in
theorem isolate (hi : hot i) :
    ∃ z, dist z (C.centre i) ≤ 3/100 ∧ |z.im| ≤ 1/1000 ∧ C.q i z = 0 ∧
    ∀ t ∈ C.openDisc i, C.q i t = 0 → t = z := by
  have h := (C.good i).2.2.2
  rw [ite_eq_left_iff.mpr (fun h ↦ (h hi).elim)] at h
  obtain ⟨hQ,hP,hq,hr⟩ := h
  have hq' : ‖(point (start (C.row i))).1‖ ≤ 27/1000 := by
    rw [qnorm]; simpa using (Rat.cast_le (K := ℝ)).mpr hq
  have hr' : ((C.bud i).radius:ℝ)/scale ≤ 1/1000000 := by
    rw [div_le_div_iff₀ (by unfold scale; positivity) (by norm_num),one_mul]
    exact_mod_cast hr
  have bound : ∀ t ∈ C.openDisc i,
      ‖(poleField (1/100000) t (C.w i t)).1 - 1‖ ≤ 1/1000 := by
    intro t ht
    obtain ⟨h1,h2,h3⟩ := C.controls i ht
    have hu : ‖(C.w i t).1‖ ≤ 190/1000 := h2.trans (by gcongr; exact_mod_cast hQ)
    have hv : ‖(C.w i t).2‖ ≤ 650/1000 := h3.trans (by gcongr; exact_mod_cast hP)
    exact (poleField_bound h1 hu hv).trans (by norm_num)
  let a := C.centre i - (point (start (C.row i))).1
  have ha : dist a (C.centre i) ≤ 27/1000 := by simpa [a,dist_eq_norm] using hq'
  have sub : closedBall a (1/2000) ⊆ (C.openDisc i : Set ℂ) := by
    intro z hz
    change dist z a ≤ 1/2000 at hz
    change dist z (C.centre i) < 1/8
    linarith [dist_triangle z a (C.centre i)]
  have convex : Convex ℝ (C.openDisc i : Set ℂ) := convex_ball _ _
  let f := fun t ↦ t - C.q i t
  have hL : LipschitzOnWith (⟨1/1000,by norm_num⟩ : ℝ≥0) f (C.openDisc i : Set ℂ) := by
    refine convex.lipschitzOnWith_of_nnNorm_hasDerivWithin_le
      (f' := fun t ↦ 1 - (poleField (1/100000) t (C.w i t)).1)
      (fun t ht ↦ ((hasDerivAt_id' t).sub ((C.atIndex i).property.1.q_deriv ht)).hasDerivWithinAt) ?_
    intro t ht
    change ‖1 - (poleField (1/100000) t (C.w i t)).1‖ ≤ 1/1000
    rw [norm_sub_rev]
    exact bound t ht
  have h1 : dist (f a) (f (C.centre i)) ≤ 1/1000 * dist a (C.centre i) :=
    hL.dist_le_mul _ (sub (mem_closedBall_self (by norm_num))) _ (mem_ball_self (by norm_num))
  have h2 : dist (f (C.centre i)) a ≤ 1/1000000 := by
    rw [dist_eq_norm]
    simp only [f,a,sub_sub_sub_cancel_left,norm_sub_rev (point _).1]
    exact (norm_fst_le _).trans ((C.centre_close i).trans hr')
  have h3 := dist_triangle (f a) (f (C.centre i)) a
  rw [show dist (f a) a = ‖C.q i a‖ by simp [dist_eq_norm,f]] at h3
  obtain ⟨z,hz,h0,hu⟩ := (C.atIndex i).property.1.unique_zero convex
    (by norm_num) (by norm_num) bound (by norm_num) sub (by change _ + ‖C.q i a‖ ≤ _; linarith)
  change dist z a ≤ 1/2000 at hz
  refine ⟨z,by linarith [dist_triangle z a (C.centre i)],?_,h0,hu⟩
  have hi0 : a.im = 0 := by simp [a,centre,Row.centre,point]
  have hb := Complex.abs_im_le_norm (z-a)
  rw [Complex.sub_im,hi0,sub_zero,← dist_eq_norm] at hb
  linarith

end PadeTaylor.Validated.PIBox.Certificate
