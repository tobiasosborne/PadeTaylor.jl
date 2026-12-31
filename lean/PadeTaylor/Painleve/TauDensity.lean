module

public import Mathlib.Analysis.Complex.HasPrimitives
public import Mathlib.Analysis.Calculus.LogDeriv
public import Mathlib.Analysis.Calculus.IteratedDeriv.Lemmas
public import Mathlib.Analysis.SpecialFunctions.ExpDeriv
public import Mathlib.Analysis.Analytic.Order
public import Mathlib.Analysis.Meromorphic.Basic

/-!
# Logarithmic densities

The density of height `n+1` uses `n` derivatives of the logarithmic derivative. This avoids
choosing a branch of a logarithm. A zero of order `m` contributes exactly one polar term,
with coefficient `m (-1)^n n!`. Prescribing the value of τ and the first `n` logarithmic
derivatives at one regular point removes the freedom to multiply τ by an exponential.
-/

@[expose] public section
noncomputable section
open Filter Metric Set
open scoped Topology

namespace PadeTaylor.Painleve

/-- The principal part of the logarithmic density at an order-`m` zero of τ. -/
def logPolarPart (n m : ℕ) (a z : ℂ) : ℂ :=
  m * ((-1 : ℂ) ^ n * n.factorial) / (z - a) ^ (n + 1)

/-- All the negative Laurent coefficients of `u` are prescribed. This includes the vanishing
of *every* lower polar term, for example of the residue in the double-pole case. -/
def HasLogPole (u : ℂ → ℂ) (n m : ℕ) (a : ℂ) : Prop :=
  ∃ g : ℂ → ℂ, AnalyticAt ℂ g a ∧
    u =ᶠ[𝓝[≠] a] fun z ↦ logPolarPart n m a z + g z

variable {f g u : ℂ → ℂ} {a b z : ℂ} {n m : ℕ} {r : ℝ}

theorem logPolarPart_analytic (n m : ℕ) (h : z ≠ a) :
    AnalyticAt ℂ (logPolarPart n m a) z :=
  analyticAt_const.div ((analyticAt_id.sub analyticAt_const).pow _)
    (pow_ne_zero _ (sub_ne_zero.mpr h))

theorem logPolarPart_eq_iteratedDeriv (n m : ℕ) (a z : ℂ) :
    logPolarPart n m a z = iteratedDeriv n (fun w : ℂ ↦ m / (w - a)) z := by
  simp only [logPolarPart, div_eq_mul_inv, iteratedDeriv_const_mul_field,
    iteratedDeriv_comp_sub_const n (Inv.inv : ℂ → ℂ), iteratedDeriv_eq_iterate, iter_deriv_inv,
    show -1 - (n : ℤ) = -((n + 1 : ℕ) : ℤ) by omega, zpow_neg, zpow_natCast, mul_assoc]

theorem logPolarPart_eq_logDeriv (n m : ℕ) (a z : ℂ) :
    logPolarPart n m a z = iteratedDeriv n (logDeriv fun w : ℂ ↦ (w - a) ^ m) z := by
  have h : (logDeriv fun w : ℂ ↦ (w - a) ^ m) = (fun w : ℂ ↦ m / (w - a)) := by
    funext w
    rw [logDeriv_fun_pow ((hasDerivAt_id' w).sub_const a).differentiableAt]
    simp [logDeriv_apply, div_eq_mul_inv]
  rw [h, logPolarPart_eq_iteratedDeriv]

theorem logDeriv_analytic (hf : AnalyticAt ℂ f z) (hne : f z ≠ 0) :
    AnalyticAt ℂ (logDeriv f) z :=
  hf.deriv.div hf hne

theorem iterated_logDeriv_mul (n : ℕ) (hf : AnalyticAt ℂ f z) (hg : AnalyticAt ℂ g z)
    (hf₀ : f z ≠ 0) (hg₀ : g z ≠ 0) :
    iteratedDeriv n (logDeriv (f * g)) z =
      iteratedDeriv n (logDeriv f) z + iteratedDeriv n (logDeriv g) z := by
  have e : logDeriv (f * g) =ᶠ[𝓝 z] logDeriv f + logDeriv g := by
    filter_upwards [hf.eventually_analyticAt, hg.eventually_analyticAt,
      hf.continuousAt.eventually_ne hf₀, hg.continuousAt.eventually_ne hg₀] with w h₁ h₂ h₃ h₄
    exact logDeriv_mul w h₃ h₄ h₁.differentiableAt h₂.differentiableAt
  rw [e.iteratedDeriv_eq, iteratedDeriv_add (logDeriv_analytic hf hf₀).contDiffAt
    (logDeriv_analytic hg hg₀).contDiffAt]

/-- An analytic τ with a zero of exact order `m` gives the required full principal part
of its logarithmic density of any height `n+1`. -/
theorem hasLogPole_of_factor (n : ℕ) (h : f =ᶠ[𝓝 a] fun w ↦ (w - a) ^ m * g w)
    (hg : AnalyticAt ℂ g a) (hg₀ : g a ≠ 0) :
    HasLogPole (iteratedDeriv n (logDeriv f)) n m a := by
  refine ⟨iteratedDeriv n (logDeriv g), ?_, ?_⟩
  · rw [iteratedDeriv_eq_iterate]
    exact (logDeriv_analytic hg hg₀).iterated_deriv n
  · filter_upwards [nhdsWithin_le_nhds ((logDeriv_congr_nhds h).iteratedDeriv n),
      nhdsWithin_le_nhds hg.eventually_analyticAt,
      nhdsWithin_le_nhds (hg.continuousAt.eventually_ne hg₀), self_mem_nhdsWithin]
      with w he ha hn hne
    rw [he, logPolarPart_eq_logDeriv]
    exact iterated_logDeriv_mul n ((analyticAt_id.sub analyticAt_const).pow m) ha
      (pow_ne_zero _ (sub_ne_zero.mpr hne)) hn

private theorem eq_of_iteratedDeriv {U : Set ℂ} (hop : IsOpen U) (hc : IsPreconnected U)
    (hb : b ∈ U) (hf : AnalyticOnNhd ℂ f U) (hg : AnalyticOnNhd ℂ g U)
    (h : EqOn (iteratedDeriv n f) (iteratedDeriv n g) U)
    (hi : ∀ j < n, iteratedDeriv j f b = iteratedDeriv j g b) :
    EqOn f g U := by
  induction n generalizing f g with
  | zero => simpa using h
  | succ n ih =>
    have he : EqOn (deriv f) (deriv g) U := by
      apply ih hf.deriv hg.deriv
      · rwa [iteratedDeriv_succ', iteratedDeriv_succ'] at h
      · intro j hj
        simpa only [iteratedDeriv_succ'] using hi (j + 1) (by omega)
    exact hop.eqOn_of_deriv_eq hc hf.differentiableOn hg.differentiableOn he hb
      (by simpa using hi 0 (Nat.zero_lt_succ _))

/-- Two analytic τ functions on a connected set agree everywhere if they have equal
nonzero values, equal lower logarithmic jets at one point and equal density germs there.
Zeros elsewhere in the set are allowed. -/
theorem tau_eqOn_of_density {U : Set ℂ} (hc : IsPreconnected U) (hb : b ∈ U)
    (hf : AnalyticOnNhd ℂ f U) (hg : AnalyticOnNhd ℂ g U)
    (hf₀ : f b ≠ 0) (h₀ : f b = g b)
    (hi : ∀ j < n, iteratedDeriv j (logDeriv f) b = iteratedDeriv j (logDeriv g) b)
    (h : iteratedDeriv n (logDeriv f) =ᶠ[𝓝 b] iteratedDeriv n (logDeriv g)) :
    EqOn f g U := by
  refine hf.eqOn_of_preconnected_of_eventuallyEq hg hc hb ?_
  have hg₀ : g b ≠ 0 := h₀ ▸ hf₀
  obtain ⟨s, hs, hball⟩ := Metric.mem_nhds_iff.mp
    (h.and (((hf b hb).eventually_analyticAt.and (hg b hb).eventually_analyticAt).and
      (((hf b hb).continuousAt.eventually_ne hf₀).and ((hg b hb).continuousAt.eventually_ne hg₀))))
  have hb' : b ∈ ball b s := mem_ball_self hs
  have hconn := (convex_ball b s).isPreconnected
  have hf' : AnalyticOnNhd ℂ f (ball b s) := fun _ hz ↦ (hball hz).2.1.1
  have hg' : AnalyticOnNhd ℂ g (ball b s) := fun _ hz ↦ (hball hz).2.1.2
  have hd : EqOn (logDeriv f) (logDeriv g) (ball b s) :=
    eq_of_iteratedDeriv isOpen_ball hconn hb'
      (fun z hz ↦ logDeriv_analytic (hf' z hz) (hball hz).2.2.1)
      (fun z hz ↦ logDeriv_analytic (hg' z hz) (hball hz).2.2.2)
      (fun _ hz ↦ (hball hz).1) hi
  obtain ⟨c, _, he⟩ := (logDeriv_eqOn_iff hf'.differentiableOn hg'.differentiableOn
    isOpen_ball hconn (fun _ hz ↦ (hball hz).2.2.2) (fun _ hz ↦ (hball hz).2.2.1)).mp hd
  have hc' : c = 1 := mul_right_cancel₀ hg₀ (by
    rw [one_mul]
    exact (he hb').symm.trans h₀)
  rw [hc', one_smul] at he
  filter_upwards [isOpen_ball.mem_nhds hb'] with z hz using he hz

private theorem exists_iterated_primitive (n : ℕ) (init : ℕ → ℂ)
    (hr : 0 < r) (hu : AnalyticOnNhd ℂ u (ball b r)) :
    ∃ w : ℂ → ℂ, AnalyticOnNhd ℂ w (ball b r) ∧ EqOn (iteratedDeriv n w) u (ball b r) ∧
      ∀ j < n, iteratedDeriv j w b = init j := by
  induction n generalizing init with
  | zero => exact ⟨u, hu, fun _ _ ↦ by rw [iteratedDeriv_zero], fun _ hj ↦ by omega⟩
  | succ n ih =>
    obtain ⟨v, hv, he, hi⟩ := ih (fun j ↦ init (j + 1))
    obtain ⟨w, hw₀, hw⟩ := hv.differentiableOn.isExactOn_ball.with_val_at b (init 0)
    have hd : DifferentiableOn ℂ w (ball b r) :=
      fun z hz ↦ (hw z hz).differentiableAt.differentiableWithinAt
    have he' : EqOn (deriv w) v (ball b r) := fun z hz ↦ (hw z hz).deriv
    refine ⟨w, hd.analyticOnNhd isOpen_ball, ?_, ?_⟩
    · rw [iteratedDeriv_succ']
      exact (he'.iteratedDeriv_of_isOpen isOpen_ball n).trans he
    · rintro (_ | j) hj
      · simpa using hw₀
      · rw [iteratedDeriv_succ', he'.iteratedDeriv_of_isOpen isOpen_ball j (mem_ball_self hr)]
        exact hi j (by omega)

/-- On a disc with holomorphic density and arbitrarily prescribed lower logarithmic jet,
integration and exponentiation give a nonvanishing analytic τ with τ(b) = 1. -/
theorem exists_tau_of_analyticOnNhd (n : ℕ) (init : ℕ → ℂ) (hr : 0 < r)
    (hu : AnalyticOnNhd ℂ u (ball b r)) :
    ∃ f : ℂ → ℂ, AnalyticOnNhd ℂ f (ball b r) ∧ f b = 1 ∧ (∀ z, f z ≠ 0) ∧
      EqOn (iteratedDeriv n (logDeriv f)) u (ball b r) ∧
      ∀ j < n, iteratedDeriv j (logDeriv f) b = init j := by
  obtain ⟨w, hw, he, hi⟩ := exists_iterated_primitive n init hr hu
  obtain ⟨v, hv₀, hv⟩ := hw.differentiableOn.isExactOn_ball.with_val_at b 0
  have hd : DifferentiableOn ℂ v (ball b r) :=
    fun z hz ↦ (hv z hz).differentiableAt.differentiableWithinAt
  have hl : EqOn (logDeriv (Complex.exp ∘ v)) w (ball b r) := by
    intro z hz
    change deriv (fun w ↦ Complex.exp (v w)) z / Complex.exp (v z) = _
    rw [(hv z hz).cexp.deriv, mul_div_cancel_left₀ _ (Complex.exp_ne_zero _)]
  exact ⟨Complex.exp ∘ v, fun z hz ↦ (hd.analyticOnNhd isOpen_ball z hz).cexp,
    by simp [hv₀], fun _ ↦ Complex.exp_ne_zero _,
    (hl.iteratedDeriv_of_isOpen isOpen_ball n).trans he, fun j hj ↦
      (hl.iteratedDeriv_of_isOpen isOpen_ball j (mem_ball_self hr)).trans (hi j hj)⟩

end PadeTaylor.Painleve
