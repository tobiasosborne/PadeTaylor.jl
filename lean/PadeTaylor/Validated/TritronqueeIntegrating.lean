module

public import PadeTaylor.Validated.TritronqueeDirections
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring

/-! # Oscillatory and decaying comparison on finite segments and half-lines -/

@[expose] public section
open Complex Filter Set
open scoped Topology
noncomputable section
namespace PadeTaylor.Validated.Tritronquee.Boutroux

variable {b : Scale} {u : ℂ → ℂ} {t : ℂ}

variable {f G : ℂ → ℂ} {a c y x : ℝ} {k v : ℂ} {s : Direction}
    {B dB : ℝ → ℝ} {γ : ℝ → ℂ}

private def rotated (k v : ℂ) (γ : ℝ → ℂ) (f : ℂ → ℂ) (w : ℝ) :=
  exp (-k*v*w) * f (γ w)

private theorem variation (hv : ‖v‖ = 1) (hac : a ≤ c)
    (hγ : ∀ w ∈ Icc a c, HasDerivAt γ v w)
    (hf : ∀ w ∈ Icc a c, HasDerivAt f (k*f (γ w)+G (γ w)) (γ w))
    (hB : ∀ w ∈ Icc a c, HasDerivAt B (dB w) w)
    (hG : ∀ w ∈ Icc a c, Real.exp ((-k*v).re*w)*‖G (γ w)‖ ≤ dB w) :
    Real.exp ((-k*v).re*c)*‖f (γ c)‖ ≤
      Real.exp ((-k*v).re*a)*‖f (γ a)‖ + B c - B a := by
  have hn (w : ℝ) : ‖exp (-k*v*w)‖ = Real.exp ((-k*v).re*w) := by
    simp [norm_exp]
    ring
  have hr (w : ℝ) : ‖rotated k v γ f w‖ = Real.exp ((-k*v).re*w)*‖f (γ w)‖ := by
    rw [rotated,norm_mul,hn]
  have dr (w : ℝ) (hw : w ∈ Icc a c) :
      HasDerivAt (rotated k v γ f) (exp (-k*v*w)*v*G (γ w)) w := by
    convert (((hasDerivAt_id' w).ofReal_comp.const_mul (-k*v)).cexp.mul
      ((hf w hw).scomp w (hγ w hw))) using 1
    · rfl
    · simp only [ofReal_one,smul_eq_mul,Function.comp_apply]
      ring
  let L := fun w ↦ ‖rotated k v γ f a‖ + B w - B a
  have dl (w : ℝ) (hw : w ∈ Icc a c) : HasDerivAt L (dB w) w :=
    ((hB w hw).const_add _).sub_const _
  rw [← hr,← hr]
  refine image_norm_le_of_norm_deriv_right_le_deriv_boundary'
    (fun w hw ↦ (dr w hw).continuousAt.continuousWithinAt)
    (fun w hw ↦ (dr w (Ico_subset_Icc_self hw)).hasDerivWithinAt)
    (show ‖rotated k v γ f a‖ ≤ L a by simp [L])
    (fun w hw ↦ (dl w hw).continuousAt.continuousWithinAt)
    (fun w hw ↦ (dl w (Ico_subset_Icc_self hw)).hasDerivWithinAt)
    ?_ (right_mem_Icc.mpr hac)
  intro w hw
  rw [norm_mul,norm_mul,hn,hv,mul_one]
  exact hG w (Ico_subset_Icc_self hw)

def across (s : Direction) (y w : ℝ) := line s (-w) y

theorem dacross (s : Direction) (y w : ℝ) : HasDerivAt (across s y) (-1) w := by
  unfold across
  simpa [Function.comp_def] using (line_x s (-w) y).scomp w (hasDerivAt_id' w).neg

theorem horizontal (hk : k.re = 0) (hac : a ≤ c)
    (hf : ∀ w ∈ Icc a c, HasDerivAt f (k*f (across s y w)+G (across s y w))
      (across s y w))
    (hB : ∀ w ∈ Icc a c, HasDerivAt B (dB w) w)
    (hG : ∀ w ∈ Icc a c, ‖G (across s y w)‖ ≤ dB w) :
    ‖f (across s y c)‖ ≤ ‖f (across s y a)‖ + B c - B a := by
  simpa [hk] using variation (by simp : ‖(-1:ℂ)‖ = 1) hac
    (fun w _ ↦ dacross s y w) hf hB (fun w hw ↦ by simpa [hk] using hG w hw)

/-- A bounded incoming mode, read down from infinity, is bounded by the
supremum of its forcing on the remaining vertical ray. -/
theorem incoming_bound {A M : ℝ}
    (hf : ∀ z ≥ y, HasDerivAt f (-s.i*f (line s x z)+G (line s x z)) (line s x z))
    (hm : ∀ z ≥ y, ‖f (line s x z)‖ ≤ M)
    (hg : ∀ z ≥ y, ‖G (line s x z)‖ ≤ A) : ‖f (line s x y)‖ ≤ A := by
  let γ := fun w : ℝ ↦ line s x (-w)
  have dγ (w : ℝ) : HasDerivAt γ (-s.i) w := by
    simpa [γ,Function.comp_def] using (line_y s x (-w)).scomp w (hasDerivAt_id' w).neg
  have eq : - -s.i * -s.i = 1 := by rw [neg_neg,mul_neg,← sq,s.sq,neg_neg]
  have le (a : ℝ) (ha : a ≤ -y) :
      Real.exp (-y)*‖f (line s x y)‖ ≤ Real.exp a*M + Real.exp (-y)*A - Real.exp a*A := by
    have d (w : ℝ) (_ : w ∈ Icc a (-y)) :
        HasDerivAt (fun z ↦ Real.exp z*A) (Real.exp w*A) w :=
      (Real.hasDerivAt_exp w).mul_const _
    have hv := variation (k := -s.i) (G := G) (by simp [s.unit] : ‖-s.i‖ = 1) ha
      (fun w _ ↦ dγ w) (fun w hw ↦ hf (-w) (by linarith [hw.2])) d
      (fun w hw ↦ by
        rw [eq,one_re,one_mul]
        exact mul_le_mul_of_nonneg_left (hg (-w) (by linarith [hw.2])) (Real.exp_pos w).le)
    rw [eq] at hv
    simp only [one_re,one_mul,γ,neg_neg] at hv
    exact hv.trans (by gcongr; exact hm (-a) (by linarith))
  have lim := ((Real.tendsto_exp_atBot.const_mul M).add_const (Real.exp (-y)*A)).sub
    (Real.tendsto_exp_atBot.const_mul A)
  have h := ge_of_tendsto lim (by
    filter_upwards [eventually_le_atBot (-y)] with a ha
    simpa only [mul_comm M,mul_comm A] using le a ha)
  simp only [mul_zero,zero_add,sub_zero] at h
  exact le_of_mul_le_mul_left h (Real.exp_pos _)

theorem horizontal_limit (hk : k.re = 0)
    (hf : ∀ w ≤ c, HasDerivAt f (k*f (across s y w)+G (across s y w))
      (across s y w))
    (hB : ∀ w ≤ c, HasDerivAt B (dB w) w)
    (hG : ∀ w ≤ c, ‖G (across s y w)‖ ≤ dB w)
    (h0 : ∀ w ≤ c, 0 ≤ B w)
    (lim : Tendsto (fun w ↦ ‖f (across s y w)‖) atBot (𝓝 0)) :
    ‖f (across s y c)‖ ≤ B c := by
  have h : ‖f (across s y c)‖ ≤ 0+B c := ge_of_tendsto (lim.add_const (B c)) (by
    filter_upwards [eventually_le_atBot c] with a ha
    exact (horizontal hk ha (fun w hw ↦ hf w hw.2) (fun w hw ↦ hB w hw.2)
      (fun w hw ↦ hG w hw.2)).trans (sub_le_self _ (h0 a ha)))
  simpa using h

end PadeTaylor.Validated.Tritronquee.Boutroux
