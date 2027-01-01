module

public import PadeTaylor.Validated.TritronqueeLeft
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring

/-! # Transport from the right along a fixed horizontal line -/

@[expose] public section
open Complex Filter Set
open scoped Topology
noncomputable section
namespace PadeTaylor.Validated.Tritronquee.Boutroux

variable {b : Scale} {u : ℂ → ℂ} {t : ℂ}

variable {s : Direction} {A y c w : ℝ}

/-- The weak tail need only hold eventually on each fixed line, with a
constant that may depend on the solution and the height. -/
def weak (s : Direction) (b : Scale) (u : ℂ → ℂ) (y : ℝ) :=
  ∃ A : ℝ, 0 ≤ A ∧ ∀ᶠ w in atBot, safe b u (across s y w) (A/q (across s y w)^3)

def cost (A : ℝ) := 0.315 + A/8 + A^2/4

theorem N_right (ha : 0 ≤ A) (he : ‖E b u t‖ ≤ A/q t^3) :
    ‖N b u t‖/2 ≤ cost A / q t^7 := by
  have hp := q_pos t
  have hn := N_le (show ‖D b u t‖ ≤ A/q t^3 from (le_max_left _ _).trans he)
  refine (div_le_div_of_nonneg_right hn (by norm_num : (0:ℝ) ≤ 2)).trans ?_
  unfold cost
  field_simp
  linarith

theorem radius_right (hy : 0 ≤ y) (hc : c ≤ 0) (hn : 4 ≤ r y c) (hw : w ≤ c) :
    across s y w ∈ slitPlane ∧ 4 ≤ r y w := by
  have h : 0 < -w ∨ 0 < y := by
    by_contra! h
    nlinarith [r_sq y c,show c = 0 by linarith [h.1],show y = 0 by linarith [h.2]]
  refine ⟨line_slit _ h,?_⟩
  have he : c^2 ≤ w^2 := by nlinarith
  nlinarith [r_sq y w,r_sq y c,show 0 ≤ r y w from Real.sqrt_nonneg _]

theorem q_far (s : Direction) (y : ℝ) :
    Tendsto (fun w ↦ q (across s y w)) atBot atTop := by
  refine tendsto_atTop.2 fun A ↦ ?_
  filter_upwards [eventually_le_atBot (-A^2-1)] with w hw
  have hw' : 0 < -w := by nlinarith
  have hs : across s y w ∈ slitPlane := line_slit _ (.inl hw')
  have he := q_sq hs
  rw [norm_across] at he
  nlinarith [r_abs y w,neg_le_abs w,q_pos (across s y w)]

theorem sharpen (h : Tritronquee u) (hy : 0 ≤ y) (hc : c ≤ 0) (hn : 4 ≤ r y c)
    (ha : 0 ≤ A) (ht : ∀ w ≤ c, safe b u (across s y w) (A/q (across s y w)^3)) :
    ‖p s b u (across s y c)‖ ≤ cost A/q (across s y c)^5 ∧
    ‖m s b u (across s y c)‖ ≤ cost A/q (across s y c)^5 := by
  have hs (w) (hw : w ≤ c) := radius_right (s := s) hy hc hn hw
  have hr (w) (hw : w ≤ c) : 0 < r y w := lt_of_lt_of_le (by norm_num) (hs w hw).2
  have hk : 0 ≤ cost A := by unfold cost; positivity
  have hd (w) (hw : w ≤ c) := east_deriv (A := cost A) (hr w hw) (hw.trans hc)
  have he (w) (hw : w ≤ c) := east_bounds (hr w hw) (hw.trans hc) hk
  have hg (w) (hw : w ≤ c) :
      ‖s.i*N b u (across s y w)/2‖ ≤ deast (cost A) y w := by
    rw [norm_div,norm_mul,s.unit,one_mul,Complex.norm_ofNat]
    refine (N_right ha (ht w hw).2).trans ?_
    rw [q_across (hs w hw).1]
    exact (he w hw).2.2
  have low (w) (hw : w ≤ c) := (he w hw).1
  have last : east (cost A) y c ≤ cost A/q (across s y c)^5 := by
    rw [q_across (hs c le_rfl).1]
    exact (he c le_rfl).2.1
  have lim : Tendsto (fun w ↦ A/q (across s y w)^3) atBot (𝓝 0) :=
    tendsto_const_nhds.div_atTop ((tendsto_pow_atTop (by decide : 3 ≠ 0)).comp (q_far s y))
  have small (f : ℂ → ℂ) (hf : ∀ t, ‖f t‖ ≤ ‖E b u t‖) :
      Tendsto (fun w ↦ ‖f (across s y w)‖) atBot (𝓝 0) := by
    apply tendsto_of_tendsto_of_tendsto_of_le_of_le' tendsto_const_nhds lim
      (Eventually.of_forall fun _ ↦ norm_nonneg _)
    filter_upwards [eventually_le_atBot c] with w hw
    exact (hf _).trans (ht w hw).2
  constructor
  · exact (horizontal_limit (G := fun t ↦ s.i*N b u t/2) s.re (fun w hw ↦ dp s h (hs w hw).1 (ht w hw).1)
      hd hg low (small _ fun _ ↦ (pm_le s).1)).trans last
  · refine (horizontal_limit (k := -s.i) (G := fun t ↦ -(s.i*N b u t/2))
      (by simp [s.re]) ?_ hd ?_ low (small (m s b u) fun _ ↦ (pm_le s).2)).trans last
    · intro w hw
      rw [← sub_eq_add_neg]
      exact dm s h (hs w hw).1 (ht w hw).1
    · intro w hw
      rw [norm_neg]
      exact hg w hw

private theorem seed (h : Tritronquee u) (hy : 0 ≤ y) (hw : weak s b u y) :
    ∀ᶠ w in atBot, safe b u (across s y w) (0.2/q (across s y w)^3) := by
  obtain ⟨A,ha,hA⟩ := hw
  obtain ⟨d,hd⟩ := eventually_atBot.1 hA
  filter_upwards [eventually_le_atBot d,eventually_le_atBot (-4),
    eventually_le_atBot (-10*cost A)] with w h1 h2 h3
  have hr : 4 ≤ r y w := by linarith [r_abs y w,neg_le_abs w]
  have hw0 : w ≤ 0 := by linarith
  obtain ⟨hp,hm⟩ := sharpen (s := s) h hy hw0 hr ha (fun _ hz ↦ hd _ (hz.trans h1))
  refine ⟨(hd w h1).1,(E_le s).trans ((add_le_add hp hm).trans ?_)⟩
  have hq := q_pos (across s y w)
  have he := q_sq (radius_right (s := s) hy hw0 hr le_rfl).1
  rw [norm_across] at he
  field_simp
  linarith [r_abs y w,neg_le_abs w]

theorem right_of_weak (h : Tritronquee u) (tails : ∀ s y, 0 ≤ y → weak s b u y) :
    Right b u := by
  intro s x y hx hy hn
  let c := -x
  have hc : c ≤ 0 := neg_nonpos.mpr hx
  have h4 : 4 ≤ r y c := by rw [← norm_across s]; simpa [across,c] using hn
  have hs (w) (hw : w ≤ c) := radius_right (s := s) hy hc h4 hw
  obtain ⟨d,hd⟩ := eventually_atBot.1 (seed h hy (tails s y hy))
  let a := min d c
  have ha : a ≤ c := min_le_right _ _
  let B := fun w ↦ 0.2/q (across s y w)^3
  have early (w) (hw : w ≤ a) : safe b u (across s y w) (B w) :=
    hd w (hw.trans (min_le_left _ _))
  have glue (z : ℝ)
      (mid : ∀ w ∈ Icc a z, safe b u (across s y w) (B w)) :
      ∀ w ≤ z, safe b u (across s y w) (B w) := by
    intro w hw
    rcases le_total w a with hw' | hw'
    · exact early w hw'
    · exact mid w ⟨hw',hw⟩
  have hb (w) (hw : w ∈ Icc a c) : ContinuousAt B w :=
    continuousAt_const.div
      ((((dU (hs w hw.2).1).continuousAt.comp (dacross s y w).continuousAt).norm).pow 3)
      (pow_ne_zero _ (q_pos _).ne')
  have path := advance h (fun w _ ↦ (dacross s y w).continuousAt) hb
    (fun w hw ↦ (hs w hw.2).1) (early a le_rfl) (by
      intro w hw mid
      have hh := hs w hw.2.le
      obtain ⟨hp,hm⟩ := sharpen h hy (hw.2.le.trans hc) hh.2 (by norm_num : (0:ℝ) ≤ 0.2)
        (glue w mid)
      refine (E_le s).trans_lt ((add_le_add hp hm).trans_lt ?_)
      have hq := q_pos (across s y w)
      have he := q_sq hh.1
      rw [norm_across] at he
      unfold B cost
      field_simp
      linarith [hh.2])
  have all := glue c path
  have out := sharpen h hy hc h4 (by norm_num : (0:ℝ) ≤ 0.2) all
  rw [show cost 0.2 = 0.35 by norm_num [cost]] at out
  simpa [across,c] using And.intro (all c le_rfl).1 out

end PadeTaylor.Validated.Tritronquee.Boutroux
