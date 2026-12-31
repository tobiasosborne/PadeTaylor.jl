module

public import Mathlib.Analysis.SpecialFunctions.Elliptic.Weierstrass
public import Mathlib.Analysis.Calculus.Deriv.Pow
public import Mathlib.Analysis.Complex.Liouville
public import Mathlib.Analysis.Meromorphic.NormalForm
public import Mathlib.Tactic.LinearCombination

/-!
# The Weierstrass differential equation and uniformization

The first integral alone cannot be divided by ℘′ at a turning point. The zero set of ℘′
is discrete because it has a triple pole at the origin. This gives the second derivative
even at a turning point. For surjectivity, a value missed off the lattice would yield a
bounded entire reciprocal after filling in zeros at the lattice.
-/

@[expose] public section
noncomputable section
open Filter Set
open scoped PeriodPair Topology

namespace PadeTaylor.Painleve.Weierstrass

variable (L : PeriodPair) {z : ℂ}

theorem eventually_off_lattice (z : ℂ) : ∀ᶠ w in 𝓝[≠] z, w ∉ L.lattice := by
  filter_upwards [self_mem_nhdsWithin,
    nhdsWithin_le_nhds (L.compl_lattice_sdiff_singleton_mem_nhds z)] with w hw h
  exact fun e ↦ h ⟨e, hw⟩

theorem analyticAt_iff (z : ℂ) : AnalyticAt ℂ ℘[L] z ↔ z ∉ L.lattice :=
  ⟨fun h hz ↦ L.not_continuousAt_weierstrassP z hz h.continuousAt,
    fun hz ↦ L.analyticOnNhd_weierstrassP z hz⟩

theorem meromorphicNF (z : ℂ) : MeromorphicNFAt ℘[L] z := by
  by_cases hz : z ∈ L.lattice
  · exact meromorphicNFAt_iff_analyticAt_or.mpr (.inr
      ⟨L.meromorphic_weierstrassP z, by rw [L.order_weierstrassP z hz]; decide,
        L.weierstrassP_coe ⟨z, hz⟩⟩)
  · exact (L.analyticOnNhd_weierstrassP z hz).meromorphicNFAt

/-- At every lattice point the principal part of ℘ is exactly the unit reciprocal square. -/
theorem principal_part (hz : z ∈ L.lattice) :
    ∃ g : ℂ → ℂ, AnalyticAt ℂ g z ∧ ℘[L] =ᶠ[𝓝[≠] z] fun w ↦ 1 / (w - z) ^ 2 + g w := by
  refine ⟨fun w ↦ ℘[L - z] w - 1 / z ^ 2,
    (L.analyticAt_weierstrassPExcept z).sub analyticAt_const, Eventually.of_forall fun w ↦ ?_⟩
  rw [← L.weierstrassPExcept_add ⟨z, hz⟩]
  dsimp
  ring

/-- Every critical point is isolated, including zeros of ℘′ away from the pole lattice. -/
theorem eventually_deriv_ne_zero (z : ℂ) : ∀ᶠ w in 𝓝[≠] z, ℘'[L] w ≠ 0 := by
  have hp : meromorphicOrderAt ℘[L] 0 = ↑(-2 : ℤ) := by
    simpa using L.order_weierstrassP 0 (zero_mem _)
  have hd := meromorphicOrderAt_deriv_eq_sub_one (by norm_num : ((-2 : ℤ) : ℂ) ≠ 0) hp
  rw [L.deriv_weierstrassP] at hd
  apply (meromorphicOrderAt_ne_top_iff_eventually_ne_zero (L.meromorphic_derivWeierstrassP z)).mp
  exact (meromorphicOn_univ.mpr L.meromorphic_derivWeierstrassP).meromorphicOrderAt_ne_top_of_isPreconnected
    isPreconnected_univ (mem_univ 0) (mem_univ z) (by rw [hd]; simp)

private theorem deriv_noncritical (hz : z ∉ L.lattice) (hn : ℘'[L] z ≠ 0) :
    deriv ℘'[L] z = 6 * ℘[L] z ^ 2 - L.g₂ / 2 := by
  have e : (fun w ↦ ℘'[L] w ^ 2) =ᶠ[𝓝 z]
      fun w ↦ 4 * ℘[L] w ^ 3 - L.g₂ * ℘[L] w - L.g₃ :=
    (L.isClosed_lattice.isOpen_compl.eventually_mem hz).mono fun w hw ↦ L.derivWeierstrassP_sq w hw
  have hp := (L.analyticOnNhd_weierstrassP z hz).differentiableAt.hasDerivAt
  rw [L.deriv_weierstrassP] at hp
  have hd := (L.analyticOnNhd_derivWeierstrassP z hz).differentiableAt.hasDerivAt
  have h := ((HasDerivAt.pow hd 2).congr_of_eventuallyEq e.symm).unique
    ((((HasDerivAt.pow hp 3).const_mul 4).sub (hp.const_mul L.g₂)).sub_const L.g₃)
  apply mul_left_cancel₀ (show 2 * ℘'[L] z ≠ 0 from mul_ne_zero (by norm_num) hn)
  norm_num at h
  linear_combination h

/-- The second-order Weierstrass equation holds at every regular point, including
the half-periods where ℘′ vanishes. -/
theorem second_derivative (hz : z ∉ L.lattice) :
    deriv ℘'[L] z = 6 * ℘[L] z ^ 2 - L.g₂ / 2 := by
  have h₁ := (L.analyticOnNhd_derivWeierstrassP z hz).deriv.continuousAt
  have h₂ : ContinuousAt (fun w ↦ 6 * ℘[L] w ^ 2 - L.g₂ / 2) z :=
    (continuousAt_const.mul ((L.analyticOnNhd_weierstrassP z hz).continuousAt.pow 2)).sub
      continuousAt_const
  refine ((h₁.eventuallyEq_nhds_iff_eventuallyEq_nhdsNE h₂).mp ?_).eq_of_nhds
  filter_upwards [eventually_off_lattice L z, eventually_deriv_ne_zero L z] with w hw hn
  exact deriv_noncritical L hw hn

theorem order_sub_const (hz : z ∈ L.lattice) (y : ℂ) :
    meromorphicOrderAt (℘[L] - fun _ ↦ y) z = -2 := by
  have ha : AnalyticAt ℂ (-(fun _ : ℂ ↦ y)) z := analyticAt_const.neg
  rw [sub_eq_add_neg, meromorphicOrderAt_add_eq_left_of_lt ha.meromorphicAt,
    L.order_weierstrassP z hz]
  rw [L.order_weierstrassP z hz]
  exact lt_of_lt_of_le (by decide) ha.meromorphicOrderAt_nonneg

/-- Every complex value is attained by ℘ at a regular point. In particular zero is
attained away from the values set by convention at lattice points. -/
theorem onto (y : ℂ) : ∃ z, z ∉ L.lattice ∧ ℘[L] z = y := by
  classical
  by_contra! h
  let f (z : ℂ) := if z ∈ L.lattice then 0 else (℘[L] z - y)⁻¹
  have hd : Differentiable ℂ f := by
    intro z
    apply AnalyticAt.differentiableAt
    by_cases hz : z ∈ L.lattice
    · have he : f =ᶠ[𝓝[≠] z] (℘[L] - fun _ ↦ y)⁻¹ :=
        (eventually_off_lattice L z).mono fun _ hw ↦ ite_eq_right hw
      refine AnalyticAt.of_meromorphicOrderAt_pos (f := f) ?_ (ite_eq_left hz)
      rw [meromorphicOrderAt_congr he, meromorphicOrderAt_inv, order_sub_const L hz y]
      norm_num
    · refine (((L.analyticOnNhd_weierstrassP z hz).sub analyticAt_const).inv
        (sub_ne_zero.mpr (h z hz))).congr ?_
      filter_upwards [L.isClosed_lattice.isOpen_compl.mem_nhds hz] with w hw
      exact (ite_eq_right hw).symm
  have hp (z w : ℂ) (hw : w ∈ L.lattice) : f (z + w) = f z := by
    have hm : z + w ∈ L.lattice ↔ z ∈ L.lattice :=
      L.lattice.toAddSubgroup.add_mem_cancel_right hw
    simp only [f, hm, L.weierstrassP_add_coe z ⟨w, hw⟩]
  have hc := Differentiable.apply_eq_apply_of_bounded hd
    (IsZLattice.isCompact_range_of_periodic L.lattice f hd.continuous hp).isBounded
    (L.ω₁ / 2) 0
  exact h _ L.ω₁_div_two_notMem_lattice (by
    simpa [f, L.ω₁_div_two_notMem_lattice, sub_eq_zero] using hc)

/-- Every affine point on the Weierstrass cubic is represented by (℘, ℘′).
Reflection of the argument chooses the required sign of the velocity. -/
theorem uniformization {y d : ℂ} (h : d ^ 2 = 4 * y ^ 3 - L.g₂ * y - L.g₃) :
    ∃ z, z ∉ L.lattice ∧ ℘[L] z = y ∧ ℘'[L] z = d := by
  obtain ⟨z, hz, he⟩ := onto L y
  have hs := L.derivWeierstrassP_sq z hz
  rw [he, ← h, sq_eq_sq_iff_eq_or_eq_neg] at hs
  rcases hs with hs | hs
  · exact ⟨z, hz, he, hs⟩
  · exact ⟨-z, by simpa using hz, by simpa using he, by simp [hs]⟩

end PadeTaylor.Painleve.Weierstrass
