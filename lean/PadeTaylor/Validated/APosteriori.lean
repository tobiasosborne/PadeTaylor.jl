module

public import Mathlib.Analysis.Complex.HasPrimitives
public import Mathlib.Analysis.Calculus.UniformLimitsDeriv
public import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Analysis.Calculus.FDeriv.Prod
import Mathlib.Analysis.Complex.RealDeriv
import Mathlib.Analysis.SpecificLimits.Basic
import Mathlib.Tactic.Ring

/-!
# A posteriori existence on a complex disc

A certificate supplies a holomorphic approximation `p`, an initial error `e`, a residual
bound `d`, and a Lipschitz bound `L` on a tube of radius `r` around `p`. The time variable
is already scaled to the unit disc. The Picard iterates stay in the tube whenever
`(e + d) * exp L ≤ r`. In an exponentially weighted norm their differences decay by
a factor of two, even when `L ≥ 1`. The limit solves the exact initial value problem.

`picard_exp` gives the error at each depth. `picard_pow` replaces the exponential budget
test by one using only rational arithmetic. `picard` is the case of one power, the
familiar `e + d + L * r ≤ r` criterion.
-/

open Filter Metric Set
open scoped Topology
noncomputable section

namespace PadeTaylor.Validated

variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℂ E]

/-- Integrate a real majorant along each radius of the complex disc. -/
private theorem radial_bound {f g : ℂ → E} {B B' : ℝ → ℝ}
    (h0 : ‖f 0‖ ≤ B 0)
    (hf : ∀ z : ℂ, ‖z‖ < 1 → HasDerivAt f (g z) z)
    (hB : ∀ t, HasDerivAt B (B' t) t)
    (hg : ∀ z : ℂ, ‖z‖ < 1 → ‖g z‖ ≤ B' ‖z‖) {z : ℂ} (hz : ‖z‖ < 1) :
    ‖f z‖ ≤ B ‖z‖ := by
  letI := NormedSpace.restrictScalars ℝ ℂ E
  let γ (t : ℝ) : ℂ := t * z
  have hn (t : ℝ) (ht : 0 ≤ t) : ‖γ t‖ = t * ‖z‖ := by
    simp [γ, norm_mul, abs_of_nonneg ht]
  have hi (t : ℝ) (ht : t ∈ Icc (0 : ℝ) 1) : ‖γ t‖ < 1 := by
    rw [hn t ht.1]
    exact (mul_le_of_le_one_left (norm_nonneg z) ht.2).trans_lt hz
  have hd (t : ℝ) (ht : t ∈ Icc (0 : ℝ) 1) :
      HasDerivAt (f ∘ γ) (z • g (γ t)) t := by
    have dγ : HasDerivAt γ z t := by
      simpa [γ] using (Complex.ofRealCLM.hasDerivAt (x := t)).mul_const z
    exact (hf _ (hi t ht)).scomp t dγ
  have h := image_norm_le_of_norm_deriv_right_le_deriv_boundary
    (f := f ∘ γ) (f' := fun t ↦ z • g (γ t)) (a := 0) (b := 1)
    (B := fun t ↦ B (t * ‖z‖)) (B' := fun t ↦ B' (t * ‖z‖) * ‖z‖)
    (fun t ht ↦ (hd t ht).continuousAt.continuousWithinAt)
    (fun t ht ↦ (hd t (Ico_subset_Icc_self ht)).hasDerivWithinAt)
    (by simpa [γ] using h0)
    (fun t ↦ (hB (t * ‖z‖)).comp t (hasDerivAt_mul_const (x := t) ‖z‖))
    (fun t ht ↦ by
      rw [norm_smul, mul_comm, ← hn t ht.1]
      exact mul_le_mul_of_nonneg_right (hg _ (hi t (Ico_subset_Icc_self ht))) (norm_nonneg z))
    (right_mem_Icc.mpr zero_le_one)
  simpa [γ] using h

/-- A majorant for the error at the next Picard iterate. -/
private theorem exp_bound {f g : ℂ → E} {e d L : ℝ}
    (h0 : ‖f 0‖ ≤ e) (hd : 0 ≤ d) (hL : 0 ≤ L)
    (hf : ∀ z : ℂ, ‖z‖ < 1 → HasDerivAt f (g z) z)
    (hg : ∀ z : ℂ, ‖z‖ < 1 →
      ‖g z‖ ≤ d + L * ((e + d * ‖z‖) * Real.exp (L * ‖z‖)))
    {z : ℂ} (hz : ‖z‖ < 1) :
    ‖f z‖ ≤ (e + d * ‖z‖) * Real.exp (L * ‖z‖) := by
  refine radial_bound (B := fun t ↦ (e + d * t) * Real.exp (L * t))
    (B' := fun t ↦ d * Real.exp (L * t) + (e + d * t) * (Real.exp (L * t) * L))
    (by simpa using h0) hf (fun t ↦ ?_) (fun w hw ↦ ?_) hz
  · exact ((hasDerivAt_const_mul (x := t) d).const_add e).mul (hasDerivAt_const_mul (x := t) L).exp
  · refine (hg w hw).trans (add_le_add ?_ ?_)
    · exact le_mul_of_one_le_right hd (Real.one_le_exp (mul_nonneg hL (norm_nonneg w)))
    · exact le_of_eq (by ring)

variable [CompleteSpace E]

private def picardStep (F : ℂ → E → E) (Y : E) (u : ℂ → E) (z : ℂ) : E :=
  Y + Complex.wedgeIntegral 0 z (fun w ↦ F w (u w))

private theorem picardStep_deriv {F : ℂ → E → E} {u : ℂ → E} {Y : E}
    (hu : ∀ z : ℂ, ‖z‖ < 1 → DifferentiableAt ℂ u z)
    (hF : ∀ z : ℂ, ‖z‖ < 1 → DifferentiableAt ℂ (Function.uncurry F) (z, u z))
    {z : ℂ} (hz : ‖z‖ < 1) : HasDerivAt (picardStep F Y u) (F z (u z)) z := by
  have hd : DifferentiableOn ℂ (fun w ↦ F w (u w)) (ball 0 1) := by
    intro w hw
    have hw' : ‖w‖ < 1 := by simpa using hw
    have hp : DifferentiableAt ℂ (fun t ↦ (t, u t)) w :=
      differentiableAt_id.prodMk (hu w hw')
    exact ((hF w hw').comp w hp).differentiableWithinAt
  have hz' : z ∈ ball (0 : ℂ) 1 := by simpa using hz
  exact (hd.isConservativeOn.hasDerivAt_wedgeIntegral hd.continuousOn hz').const_add Y

private theorem picard_limit {F : ℂ → E → E} {p : ℂ → E} {Y : E} {L r C : ℝ} {B : ℂ → ℝ}
    {u : ℕ → ℂ → E} (hu : ∀ n z, ‖z‖ < 1 → ‖u n z - p z‖ ≤ B z)
    (hr : ∀ z : ℂ, ‖z‖ < 1 → B z ≤ r)
    (hi : ∀ n, u (n + 1) 0 = Y)
    (hd : ∀ n z, ‖z‖ < 1 → HasDerivAt (u (n + 1)) (F z (u n z)) z)
    (hgeo : ∀ z : ℂ, ‖z‖ < 1 → ∀ n, dist (u n z) (u (n + 1) z) ≤ C * (1 / 2 : ℝ) ^ n)
    (hlip : ∀ z : ℂ, ‖z‖ < 1 → ∀ a b : E, ‖a - p z‖ ≤ r → ‖b - p z‖ ≤ r →
      ‖F z a - F z b‖ ≤ L * ‖a - b‖)
    (hL : 0 ≤ L) :
    ∃ y : ℂ → E, y 0 = Y ∧ ∀ z : ℂ, ‖z‖ < 1 →
      AnalyticAt ℂ y z ∧ HasDerivAt y (F z (y z)) z ∧ ‖y z - p z‖ ≤ B z := by
  let y (z : ℂ) := limUnder atTop (fun n ↦ u n z)
  have ht (z : ℂ) (hz : ‖z‖ < 1) : Tendsto (fun n ↦ u n z) atTop (𝓝 (y z)) :=
    (cauchySeq_of_le_geometric (1 / 2) C one_half_lt_one (hgeo z hz)).tendsto_limUnder
  have hsucc (z : ℂ) (hz : ‖z‖ < 1) : Tendsto (fun n ↦ u (n + 1) z) atTop (𝓝 (y z)) :=
    (ht z hz).comp (tendsto_add_atTop_nat 1)
  have hy (z : ℂ) (hz : ‖z‖ < 1) : ‖y z - p z‖ ≤ B z :=
    le_of_tendsto ((ht z hz).sub_const (p z)).norm (Eventually.of_forall fun n ↦ hu n z hz)
  -- A uniform error estimate for the derivatives of the iterates.
  have hdlim : TendstoUniformlyOn (fun n z ↦ F z (u n z)) (fun z ↦ F z (y z))
      atTop (ball 0 1) := by
    have ht0 : Tendsto (fun n : ℕ ↦ L * (C * (1 / 2 : ℝ) ^ n / (1 - 1 / 2))) atTop (𝓝 0) := by
      have hpow := tendsto_pow_atTop_nhds_zero_of_lt_one
        (show (0 : ℝ) ≤ 1 / 2 from one_half_pos.le) one_half_lt_one
      simpa using (((hpow.const_mul C).div_const (1 - 1 / 2)).const_mul L)
    refine Metric.tendstoUniformlyOn_iff.mpr fun ε hε ↦ ?_
    filter_upwards [ht0.eventually (gt_mem_nhds hε)] with n hn z hz
    have hz' : ‖z‖ < 1 := by simpa using hz
    rw [dist_comm, dist_eq_norm]
    have hdist := dist_le_of_le_geometric_of_tendsto (1 / 2) C one_half_lt_one
      (hgeo z hz') (ht z hz') n
    rw [dist_eq_norm] at hdist
    exact ((hlip z hz' _ _ ((hu n z hz').trans (hr z hz'))
      ((hy z hz').trans (hr z hz'))).trans
      (mul_le_mul_of_nonneg_left hdist hL)).trans_lt hn
  have dy (z : ℂ) (hz : z ∈ ball (0 : ℂ) 1) : HasDerivAt y (F z (y z)) z :=
    hasDerivAt_of_tendstoUniformlyOn (f := fun n ↦ u (n + 1)) isOpen_ball hdlim
      (Eventually.of_forall fun n w hw ↦ hd n w (by simpa using hw))
      (fun w hw ↦ hsucc w (by simpa using hw)) hz
  have ha : AnalyticOnNhd ℂ y (ball 0 1) :=
    DifferentiableOn.analyticOnNhd (fun w hw ↦ (dy w hw).differentiableAt.differentiableWithinAt)
      isOpen_ball
  refine ⟨y, ?_, fun z hz ↦ ?_⟩
  · have h := hsucc 0 (by simp)
    simp only [hi] at h
    exact tendsto_nhds_unique h tendsto_const_nhds
  · have hz' : z ∈ ball (0 : ℂ) 1 := by simpa using hz
    exact ⟨ha z hz', dy z hz', hy z hz⟩

/-- Pointwise enclosure, with no smallness requirement on the Lipschitz bound.
For every exact initial state within the input ball there is an analytic solution
through that state on the entire open unit disc. -/
public theorem picard_exp {F : ℂ → E → E} {p : ℂ → E} {Y : E} {e d L r : ℝ}
    (hF : ∀ z : ℂ, ‖z‖ < 1 → ∀ u : E, ‖u - p z‖ ≤ r →
      DifferentiableAt ℂ (Function.uncurry F) (z, u))
    (hp : ∀ z : ℂ, ‖z‖ < 1 → DifferentiableAt ℂ p z)
    (h0 : ‖p 0 - Y‖ ≤ e)
    (hres : ∀ z : ℂ, ‖z‖ < 1 → ‖deriv p z - F z (p z)‖ ≤ d)
    (hlip : ∀ z : ℂ, ‖z‖ < 1 → ∀ u v : E, ‖u - p z‖ ≤ r → ‖v - p z‖ ≤ r →
      ‖F z u - F z v‖ ≤ L * ‖u - v‖)
    (hr : 0 ≤ r) (hL : 0 ≤ L) (hfit : (e + d) * Real.exp L ≤ r) :
    ∃ y : ℂ → E, y 0 = Y ∧ ∀ z : ℂ, ‖z‖ < 1 →
      AnalyticAt ℂ y z ∧ HasDerivAt y (F z (y z)) z ∧
        ‖y z - p z‖ ≤ (e + d * ‖z‖) * Real.exp (L * ‖z‖) := by
  have he : 0 ≤ e := (norm_nonneg _).trans h0
  have hd0 : 0 ≤ d := (norm_nonneg _).trans (hres 0 (by simp))
  let B (z : ℂ) := (e + d * ‖z‖) * Real.exp (L * ‖z‖)
  have hB (z : ℂ) (hz : ‖z‖ < 1) : B z ≤ r := by
    refine le_trans ?_ hfit
    exact mul_le_mul (add_le_add le_rfl (mul_le_of_le_one_right hd0 hz.le))
      (Real.exp_le_exp.mpr (mul_le_of_le_one_right hL hz.le))
      (Real.exp_pos _).le (add_nonneg he hd0)
  let u (n : ℕ) := (picardStep F Y)^[n] p
  have step (n : ℕ) : u (n + 1) = picardStep F Y (u n) :=
    Function.iterate_succ_apply' _ _ _
  have hi (n : ℕ) : u (n + 1) 0 = Y := by
    rw [step]
    simp [picardStep, Complex.wedgeIntegral]
  have next_deriv (n : ℕ)
      (ih : ∀ z : ℂ, ‖z‖ < 1 → DifferentiableAt ℂ (u n) z ∧ ‖u n z - p z‖ ≤ B z)
      (z : ℂ) (hz : ‖z‖ < 1) :
      HasDerivAt (u (n + 1)) (F z (u n z)) z := by
    rw [step]
    exact picardStep_deriv (fun w hw ↦ (ih w hw).1)
      (fun w hw ↦ hF w hw _ ((ih w hw).2.trans (hB w hw))) hz
  -- Every iterate satisfies the same pointwise error estimate.
  have hu (n : ℕ) : ∀ z : ℂ, ‖z‖ < 1 →
      DifferentiableAt ℂ (u n) z ∧ ‖u n z - p z‖ ≤ B z := by
    induction n with
    | zero =>
      intro z hz
      refine ⟨hp z hz, ?_⟩
      change ‖p z - p z‖ ≤ B z
      rw [sub_self, norm_zero]
      exact mul_nonneg (add_nonneg he (mul_nonneg hd0 (norm_nonneg _))) (Real.exp_pos _).le
    | succ n ih =>
      intro z hz
      refine ⟨(next_deriv n ih z hz).differentiableAt, ?_⟩
      rw [norm_sub_rev]
      refine exp_bound (f := fun w ↦ p w - u (n + 1) w)
        (g := fun w ↦ deriv p w - F w (u n w)) (e := e)
        (by simpa only [hi] using h0) hd0 hL
        (fun w hw ↦ (hp w hw).hasDerivAt.sub (next_deriv n ih w hw)) ?_ hz
      intro w hw
      have hdist : ‖p w - u n w‖ ≤ B w := by
        rw [norm_sub_rev]
        exact (ih w hw).2
      have hl := hlip w hw (p w) (u n w) (by simpa using hr)
        ((ih w hw).2.trans (hB w hw))
      exact (norm_sub_le_norm_sub_add_norm_sub _ (F w (p w)) _).trans
        (add_le_add (hres w hw) (hl.trans (mul_le_mul_of_nonneg_left hdist hL)))
  have hd := fun n ↦ next_deriv n (hu n)
  have hub (n : ℕ) (z : ℂ) (hz : ‖z‖ < 1) := (hu n z hz).2.trans (hB z hz)
  have h2L := mul_nonneg (show (0 : ℝ) ≤ 2 from zero_le_two) hL
  -- In the norm weighted by exp(-2L|z|), successive differences contract by 1/2.
  have hdist (n : ℕ) : ∀ z : ℂ, ‖z‖ < 1 →
      ‖u n z - u (n + 1) z‖ ≤ r * (1 / 2) ^ n * Real.exp (2 * L * ‖z‖) := by
    induction n with
    | zero =>
      intro z hz
      rw [pow_zero, mul_one, norm_sub_rev]
      exact (hub 1 z hz).trans (le_mul_of_one_le_right hr
        (Real.one_le_exp (mul_nonneg h2L (norm_nonneg _))))
    | succ n ih =>
      intro z hz
      let C := r * (1 / 2 : ℝ) ^ (n + 1)
      have hC : 0 ≤ C := mul_nonneg hr (pow_nonneg one_half_pos.le _)
      have h := exp_bound (f := fun w ↦ u (n + 1) w - u (n + 1 + 1) w)
        (g := fun w ↦ F w (u n w) - F w (u (n + 1) w)) (e := C) (d := 0)
        (by simpa [hi] using hC) le_rfl h2L
        (fun w hw ↦ (hd n w hw).sub (hd (n + 1) w hw))
        (fun w hw ↦ by
          refine (hlip w hw _ _ (hub n w hw) (hub (n + 1) w hw)).trans
            ((mul_le_mul_of_nonneg_left (ih w hw) hL).trans ?_)
          exact le_of_eq (by dsimp [C]; rw [pow_succ]; ring)) hz
      simpa only [zero_mul, add_zero] using h
  refine picard_limit (C := r * Real.exp (2 * L)) (fun n z hz ↦ (hu n z hz).2)
    hB hi hd ?_ hlip hL
  intro z hz n
  rw [dist_eq_norm, mul_right_comm r (Real.exp (2 * L))]
  exact (hdist n z hz).trans (mul_le_mul_of_nonneg_left
    (Real.exp_le_exp.mpr (mul_le_of_le_one_right h2L hz.le))
    (mul_nonneg hr (pow_nonneg one_half_pos.le _)))

/-- Enclose an exponential amplification factor by elementary arithmetic. At a transfer
point of depth `t`, use `a = e + d * t` and `x = L * t`. -/
public theorem picard_budget (n : ℕ) {a x r : ℝ} (hr : 0 ≤ r) (hn : x ≤ n)
    (hfit : a ≤ r * (1 - x / n) ^ n) : a * Real.exp x ≤ r := by
  have h := hfit.trans (mul_le_mul_of_nonneg_left (Real.one_sub_div_pow_le_exp_neg hn) hr)
  rwa [Real.exp_neg, ← div_eq_mul_inv, le_div_iff₀ (Real.exp_pos _)] at h

/-- A rational test for the exponential budget. Taking a larger `n` reduces the
overestimate and permits Lipschitz bounds greater than one. -/
public theorem picard_pow (n : ℕ) {F : ℂ → E → E} {p : ℂ → E} {Y : E} {e d L r : ℝ}
    (hF : ∀ z : ℂ, ‖z‖ < 1 → ∀ u : E, ‖u - p z‖ ≤ r →
      DifferentiableAt ℂ (Function.uncurry F) (z, u))
    (hp : ∀ z : ℂ, ‖z‖ < 1 → DifferentiableAt ℂ p z)
    (h0 : ‖p 0 - Y‖ ≤ e)
    (hres : ∀ z : ℂ, ‖z‖ < 1 → ‖deriv p z - F z (p z)‖ ≤ d)
    (hlip : ∀ z : ℂ, ‖z‖ < 1 → ∀ u v : E, ‖u - p z‖ ≤ r → ‖v - p z‖ ≤ r →
      ‖F z u - F z v‖ ≤ L * ‖u - v‖)
    (hr : 0 ≤ r) (hL : 0 ≤ L) (hn : L ≤ n) (hfit : e + d ≤ r * (1 - L / n) ^ n) :
    ∃ y : ℂ → E, y 0 = Y ∧ ∀ z : ℂ, ‖z‖ < 1 →
      AnalyticAt ℂ y z ∧ HasDerivAt y (F z (y z)) z ∧ ‖y z - p z‖ ≤ r := by
  have hbudget := picard_budget n hr hn hfit
  obtain ⟨y, hy, hv⟩ := picard_exp hF hp h0 hres hlip hr hL hbudget
  refine ⟨y, hy, fun z hz ↦ ?_⟩
  obtain ⟨ha, heq, h⟩ := hv z hz
  have hd : 0 ≤ d := (norm_nonneg _).trans (hres 0 (by simp))
  have he : 0 ≤ e := (norm_nonneg _).trans h0
  exact ⟨ha, heq, h.trans ((mul_le_mul (add_le_add le_rfl (mul_le_of_le_one_right hd hz.le))
    (Real.exp_le_exp.mpr (mul_le_of_le_one_right hL hz.le))
    (Real.exp_pos _).le (add_nonneg he hd)).trans hbudget)⟩

/-- A validated disc for an analytic differential equation. Only the residual of `p`
and the initial mismatch enter the error budget. The solution follows the exact
initial state `Y`, even when `p 0` is an approximation to that state. -/
public theorem picard {F : ℂ → E → E} {p : ℂ → E} {Y : E} {e d L r : ℝ}
    (hF : ∀ z : ℂ, ‖z‖ < 1 → ∀ u : E, ‖u - p z‖ ≤ r →
      DifferentiableAt ℂ (Function.uncurry F) (z, u))
    (hp : ∀ z : ℂ, ‖z‖ < 1 → DifferentiableAt ℂ p z)
    (h0 : ‖p 0 - Y‖ ≤ e)
    (hres : ∀ z : ℂ, ‖z‖ < 1 → ‖deriv p z - F z (p z)‖ ≤ d)
    (hlip : ∀ z : ℂ, ‖z‖ < 1 → ∀ u v : E, ‖u - p z‖ ≤ r → ‖v - p z‖ ≤ r →
      ‖F z u - F z v‖ ≤ L * ‖u - v‖)
    (hr : 0 ≤ r) (hL : 0 ≤ L) (hlt : L < 1) (hfit : e + d + L * r ≤ r) :
    ∃ y : ℂ → E, y 0 = Y ∧ ∀ z : ℂ, ‖z‖ < 1 →
      AnalyticAt ℂ y z ∧ HasDerivAt y (F z (y z)) z ∧ ‖y z - p z‖ ≤ r := by
  refine picard_pow 1 hF hp h0 hres hlip hr hL (by simpa using hlt.le) ?_
  rw [Nat.cast_one, div_one, pow_one, mul_sub, mul_one, mul_comm r L]
  exact le_sub_iff_add_le.mpr hfit

end PadeTaylor.Validated
