module

public import PadeTaylor.Validated.Tritronquee
import Mathlib.LinearAlgebra.AffineSpace.Ordered
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-!
# Backward energy estimates for the real tritronquée

A real polynomial approximant m with m < 0 and m′ ≤ 0 gives
the error energy (u′ − m′)² − 12 m (u − m)². The cross terms
cancel. The variation of the frequency has a good sign in
backward propagation, so there is no exponentially growing
majorant between infinity and zero.
-/

@[expose] public section
open Filter Set
open scoped Topology
noncomputable section

namespace PadeTaylor.Validated.Tritronquee

variable {u : ℂ → ℂ}

def y (u : ℂ → ℂ) (x : ℝ) : ℝ := (u x).re
def v (u : ℂ → ℂ) (x : ℝ) : ℝ := (deriv u x).re
def reg (u : ℂ → ℂ) (x : ℝ) : Prop := AnalyticAt ℂ u x

theorem dy {x : ℝ} (h : reg u x) : HasDerivAt (y u) (v u x) x :=
  h.differentiableAt.hasDerivAt.real_of_complex

theorem dv (H : Tritronquee u) {x : ℝ} (h : reg u x) :
    HasDerivAt (v u) (6 * y u x ^ 2 - x) x := by
  have d := h.deriv.differentiableAt.hasDerivAt.real_of_complex
  rw [H.equation _ h] at d
  unfold v
  simpa [pow_two, Complex.mul_re, H.real x h, y, v] using d

theorem norm_y (H : Tritronquee u) {x : ℝ} (h : reg u x) : ‖u x‖ = |y u x| := by
  have he : u x = (y u x : ℂ) := by
    apply Complex.ext <;> simp [y, H.real x h]
  rw [he, Complex.norm_real, Real.norm_eq_abs]

/-- At the first putative pole, a locally bounded regular arc
contradicts divergence in the punctured neighbourhood. -/
theorem regular_limit (H : Tritronquee u) {x : ℝ} {z M : ℝ → ℝ} {d : ℝ}
    (hz : HasDerivAt z d x) (hd : d ≠ 0) (hm : ContinuousAt M x)
    (hf : ∃ᶠ t in 𝓝 x, reg u (z t) ∧ |y u (z t)| ≤ M t) :
    reg u (z x) := by
  rcases H.regular (z x) with h | h
  · exact h
  by_contra bad
  have ht : Tendsto (fun s : ℝ ↦ (z s : ℂ)) (𝓝[≠] x) (𝓝[≠] (z x : ℂ)) := by
    refine tendsto_nhdsWithin_iff.mpr ⟨(Complex.continuous_ofReal.continuousAt.comp
      hz.continuousAt).continuousWithinAt, ?_⟩
    filter_upwards [hz.eventually_ne hd] with t ht
    simpa using ht
  have hb := (tendsto_norm_cobounded_atTop.comp
    ((tendsto_cobounded_of_meromorphicOrderAt_neg h).comp ht)).eventually
      (eventually_gt_atTop (M x + 1))
  rw [eventually_nhdsWithin_iff] at hb
  obtain ⟨t, ⟨ht,hle⟩, hgt, hm'⟩ :=
    (hf.and_eventually (hb.and (hm.eventually (gt_mem_nhds (show M x < M x + 1 by linarith))))).exists
  have ne : t ≠ x := by intro e; exact bad (e ▸ ht)
  have gt : M x + 1 < ‖u (z t)‖ := hgt ne
  rw [H.norm_y ht] at gt
  exact (not_lt_of_ge hle) (hm'.trans gt)

/-- Backward continuous induction. E denotes energy minus the
square of its permitted radius. No regularity inside the
interval is assumed. -/
theorem barrier (H : Tritronquee u) {a b : ℝ} {z E M : ℝ → ℝ}
    (hz : ∀ t ∈ Icc a b, ∃ d ≠ 0, HasDerivAt z d t)
    (hm : ∀ t ∈ Icc a b, ContinuousAt M t)
    (bound : ∀ t ∈ Icc a b, reg u (z t) → E t ≤ 0 → |y u (z t)| ≤ M t)
    (cont : ∀ t ∈ Icc a b, reg u (z t) → ContinuousAt E t)
    (edge : ∀ t ∈ Icc a b, reg u (z t) → E t = 0 → 0 < deriv E t)
    (start : reg u (z b) ∧ E b ≤ 0) :
    ∀ t ∈ Icc a b, reg u (z t) ∧ E t ≤ 0 := by
  let S := {t | reg u (z t) ∧ E t ≤ 0}
  have closed : IsClosed (S ∩ Icc a b) := by
    rw [isClosed_iff_frequently]
    intro x h
    have hx : x ∈ Icc a b := isClosed_iff_frequently.mp isClosed_Icc x (h.mono fun _ hy ↦ hy.2)
    obtain ⟨d,hd,hz'⟩ := hz x hx
    have hreg := H.regular_limit hz' hd (hm x hx)
      (h.mono fun t ht ↦ ⟨ht.1.1, bound t ht.2 ht.1.1 ht.1.2⟩)
    refine ⟨⟨hreg, ?_⟩,hx⟩
    exact isClosed_Iic.mem_of_frequently_of_tendsto
      (h.mono fun _ ht ↦ ht.1.2) (cont x hx hreg)
  have hc : IsClosed (S ∩ @Icc ℝᵒᵈ _ b a) := by
    convert closed using 1
    ext x
    exact and_congr_right fun _ ↦ and_comm
  suffices hh : @Icc ℝᵒᵈ _ b a ⊆ S from fun _ hx ↦ hh ⟨hx.2,hx.1⟩
  refine IsClosed.Icc_subset_of_forall_mem_nhdsWithin (α := ℝᵒᵈ) (s := S) hc start ?_
  rintro x ⟨⟨hr,he⟩,hx⟩
  change ℝ at x
  have hx' : (x : ℝ) ∈ Icc a b := ⟨hx.2.le,hx.1⟩
  obtain ⟨d,_,hz'⟩ := hz x hx'
  have ha : ∀ᶠ t in 𝓝[<] (x : ℝ), reg u (z t) :=
    ((Complex.continuous_ofReal.continuousAt.comp hz'.continuousAt).eventually
      hr.eventually_analyticAt).filter_mono nhdsWithin_le_nhds
  have hn : ∀ᶠ t in 𝓝[<] (x : ℝ), E t ≤ 0 := by
    rcases he.lt_or_eq with hlt | heq
    · exact ((cont x hx' hr).eventually (ge_mem_nhds hlt)).filter_mono nhdsWithin_le_nhds
    have hpos := edge x hx' hr heq
    have hs := hasDerivAt_iff_tendsto_slope.mp
      (differentiableAt_of_deriv_ne_zero hpos.ne').hasDerivAt
    filter_upwards [(hs.eventually (eventually_gt_nhds hpos)).filter_mono
      (nhdsLT_le_nhdsNE (x : ℝ)), self_mem_nhdsWithin] with t ht hy
    exact (neg_of_slope_pos hy ht heq).le
  exact ha.and hn

def energy (u : ℂ → ℂ) (z m w R : ℝ → ℝ) (t : ℝ) :=
  (v u (z t) - w t)^2 - 12*m t*(y u (z t) - m t)^2 - R t^2

/-- Scalar sufficient test at the boundary of the energy ellipse.
The speed d allows a change of independent variable. -/
structure TubeAt (z m w R : ℝ → ℝ) (t : ℝ) : Prop where
  good : 1 ≤ -12*m t ∧ w t ≤ 0 ∧ 0 < R t
  slope : ∃ d D B K : ℝ, 0 < d ∧ 0 ≤ K ∧ 6*d ≤ -12*m t*K ∧
    HasDerivAt z d t ∧ HasDerivAt m (d*w t) t ∧
    HasDerivAt w (d*(6*m t^2-z t)+D) t ∧ HasDerivAt R B t ∧
    K*R t^2+|D| < -B

theorem ellipse {a b m R : ℝ} (hm : 1 ≤ -12*m) (hr : 0 ≤ R)
    (he : b^2 - 12*m*a^2 - R^2 ≤ 0) : |a| ≤ R ∧ |b| ≤ R := by
  have ha := mul_le_mul_of_nonneg_right hm (sq_nonneg a)
  constructor
  · rw [← sq_le_sq₀ (abs_nonneg _) hr, sq_abs]
    nlinarith only [ha, he, sq_nonneg b]
  · rw [← sq_le_sq₀ (abs_nonneg _) hr, sq_abs]
    nlinarith only [ha, he, sq_nonneg a]

private theorem inward {a b m w R d D B K : ℝ}
    (hm : 1 ≤ -12*m) (hw : w ≤ 0) (hr : 0 < R)
    (hd : 0 < d) (hk : 0 ≤ K) (hkm : 6*d ≤ -12*m*K)
    (hB : K*R^2+|D| < -B) (he : b^2 - 12*m*a^2 - R^2 = 0) :
    0 < 2*b*(6*d*a^2-D)-12*d*w*a^2-2*R*B := by
  have ht : -12*m*a^2 ≤ R^2 := by linarith [sq_nonneg b]
  have ha : 6*d*a^2 ≤ K*R^2 := by
    calc
      _ ≤ -12*m*K*a^2 := mul_le_mul_of_nonneg_right hkm (sq_nonneg a)
      _ = K*(-12*m*a^2) := by ring
      _ ≤ _ := mul_le_mul_of_nonneg_left ht hk
  have hD : |6*d*a^2-D| < -B := by
    refine lt_of_le_of_lt (abs_sub _ _) ?_
    rw [abs_of_nonneg (by positivity : 0 ≤ 6*d*a^2)]
    linarith
  have h := (ellipse hm hr.le he.le).2
  have hb : |b*(6*d*a^2-D)| < R*(-B) := by
    rw [abs_mul]
    exact mul_lt_mul_of_le_of_lt_of_nonneg_of_pos h hD (abs_nonneg _) hr
  have hw' : 12*d*w*a^2 ≤ 0 :=
    mul_nonpos_of_nonpos_of_nonneg (mul_nonpos_of_nonneg_of_nonpos (by positivity) hw) (sq_nonneg _)
  linarith [(abs_lt.mp hb).1]

variable {z m w R : ℝ → ℝ} {t : ℝ}

theorem TubeAt.derivative (h : TubeAt z m w R t) (H : Tritronquee u) (hr : reg u (z t)) :
    ∃ B, HasDerivAt (energy u z m w R) B t ∧
      (energy u z m w R t = 0 → 0 < B) := by
  obtain ⟨d,D,B,K,hd,hk,hkm,hz,hm,hw,hR,hB⟩ := h.slope
  let a := y u (z t) - m t
  let b := v u (z t) - w t
  refine ⟨2*b*(6*d*a^2-D)-12*d*w t*a^2-2*R t*B, ?_, ?_⟩
  · have dy' := ((dy hr).comp t hz).sub hm
    have dv' := ((H.dv hr).comp t hz).sub hw
    have e := (((dv'.pow 2).sub ((hm.const_mul 12).mul (dy'.pow 2))).sub (hR.pow 2))
    unfold energy
    convert e using 1
    all_goals try rfl
    dsimp [a,b]
    ring
  · exact inward h.good.1 h.good.2.1 h.good.2.2 hd hk hkm hB

theorem propagate (H : Tritronquee u) {a b : ℝ}
    (tube : ∀ t ∈ Icc a b, TubeAt z m w R t)
    (start : reg u (z b) ∧ energy u z m w R b ≤ 0) :
    ∀ t ∈ Icc a b, reg u (z t) ∧ energy u z m w R t ≤ 0 := by
  apply H.barrier (M := fun x ↦ R x + |m x|) _ _ _ _ _ start
  · intro x hx
    obtain ⟨d,_,_,_,hd,_,_,hz,_⟩ := (tube x hx).slope
    exact ⟨d,hd.ne',hz⟩
  · intro x hx
    obtain ⟨_,_,_,_,_,_,_,_,hm,_,hr,_⟩ := (tube x hx).slope
    exact hr.continuousAt.add hm.continuousAt.abs
  · intro x hx _ he
    have h := (tube x hx).good
    have hy := (ellipse h.1 h.2.2.le he).1
    calc
      _ = |y u (z x) - m x + m x| := by rw [sub_add_cancel]
      _ ≤ _ := le_trans (abs_add_le _ _) (add_le_add_left hy _)
  · intro x hx hr
    obtain ⟨_,hd,_⟩ := (tube x hx).derivative H hr
    exact hd.continuousAt
  · intro x hx hr he
    obtain ⟨_,hd,h⟩ := (tube x hx).derivative H hr
    rw [hd.deriv]
    exact h he

end PadeTaylor.Validated.Tritronquee
