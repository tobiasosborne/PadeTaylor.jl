module

public import PadeTaylor.Atlas.Examples
public import PadeTaylor.Atlas.Scale
public import PadeTaylor.Charts.Companion
public import PadeTaylor.Charts.Meromorphic
public import Mathlib.Analysis.Complex.ExponentialBounds

/-!
# Fixtures with a pole, a Taylor polynomial and a rescaled equation

Examples usable as fixtures for property tests of the Julia code. `1/(1 − z)` solves `u′ = u²`
and is read from two discs, one of which contains the pole. `no_holomorphic_chart` shows why such
a disc needs `mero`. The quadratic Taylor polynomial of `exp` is a numerical chart with an
explicit profile. Painlevé I is rescaled and checked for rigidity.
-/

@[expose] public section

open CategoryTheory TopCat TopologicalSpace Complex Metric Filter
open scoped NNReal Topology
noncomputable section

namespace PadeTaylor.PoleExamples

/-! ### The equation `u′ = u²` across its pole -/

def square (p : ℂ × (Fin 1 → ℂ)) : ℂ := p.2 0 ^ 2
def geo (z : ℂ) : ℂ := (1 - z)⁻¹

abbrev Poles := meroSolution (meroODE 1 square)

theorem square_analytic (p : ℂ × (Fin 1 → ℂ)) : AnalyticAt ℂ square p :=
  (((ContinuousLinearMap.proj (R := ℂ) (φ := fun _ : Fin 1 ↦ ℂ) 0).analyticAt _).comp
    analyticAt_snd).pow 2

theorem geo_analytic {z : ℂ} (h : z ≠ 1) : AnalyticAt ℂ geo z :=
  (analyticAt_const.sub analyticAt_id).inv (sub_ne_zero.mpr h.symm)

theorem geo_ode {z : ℂ} (h : z ≠ 1) : iteratedDeriv 1 geo z = square (z, state 1 geo z) := by
  have hd : HasDerivAt geo (geo z ^ 2) z := by
    have := ((hasDerivAt_id z).const_sub 1).inv (sub_ne_zero.mpr h.symm)
    refine this.congr_deriv ?_
    simp [geo, div_eq_mul_inv]
  rw [iteratedDeriv_one, hd.deriv]
  simp [square, state]

/-- One section over any open, the pole at 1 allowed. -/
def geoSec (U : Opens Plane) : Sec Poles U :=
  ⟨fun z ↦ geo z,
    fun z ↦ (meromorphicNFAt_congr (rep_of geo z.property)).mpr
      (meromorphicNFAt_inv.mpr (analyticAt_const.sub analyticAt_id).meromorphicNFAt),
    fun z ↦ by
      have ne : ∀ᶠ w in 𝓝[≠] z.val, w ≠ 1 := by
        by_cases h : z.val = 1
        · rw [h]
          exact self_mem_nhdsWithin
        · exact mem_nhdsWithin_of_mem_nhds (isOpen_ne.mem_nhds h)
      filter_upwards [ne, mem_nhdsWithin_of_mem_nhds (U.isOpen.mem_nhds z.property)] with w h hw
      have e := rep_of geo hw
      refine (e.iteratedDeriv_eq 1).trans ((geo_ode h).trans ?_)
      exact congrArg (fun p ↦ square (w, p)) (funext fun i ↦ (e.iteratedDeriv_eq i.val).symm)⟩

def near := disc 0 1
/-- This disc contains the pole. -/
def across := disc 1 (3 / 2)

theorem zero_near : (0 : ℂ) ∈ near := by
  change dist (0 : ℂ) 0 < 1
  simp

theorem zero_across : (0 : ℂ) ∈ across := by
  change dist (0 : ℂ) 1 < 3 / 2
  norm_num

theorem pole_across : (1 : ℂ) ∈ across := by
  change dist (1 : ℂ) 1 < 3 / 2
  norm_num

/-- Equality of one state at a regular point, through the theorem and not by reflexivity. -/
theorem same_solution : Matches (geoSec near) (geoSec across) := by
  have e (U : Opens Plane) (h : (0 : ℂ) ∈ U) : rep (geoSec U).val =ᶠ[𝓝 0] geo := rep_of geo h
  have a (U : Opens Plane) (h : (0 : ℂ) ∈ U) : AnalyticAt ℂ (rep (geoSec U).val) 0 :=
    (geo_analytic zero_ne_one).congr (e U h).symm
  refine meroODE_disc_rigidity one_pos (geoSec near) (geoSec across) zero_near zero_across
    (a _ zero_near) (a _ zero_across) (square_analytic _) ?_
  exact funext fun i ↦ ((e _ zero_near).iteratedDeriv_eq i.val).trans
    ((e _ zero_across).iteratedDeriv_eq i.val).symm

/-- `extendChecked` accepts the chart across the pole, given a germ on each component. -/
def acrossPole : Atlas Poles (Option Unit) :=
  (Atlas.single (piece (geoSec near))).extendChecked (piece (geoSec across)) fun _ ↦
    matches_iff_components.mp same_solution

example : acrossPole.glue = geoSec acrossPole.cover :=
  (acrossPole.glue_unique _ (by rintro (_ | _) <;> rfl)).symm

example : (nerve acrossPole.pieces).Adj none (some ()) :=
  ⟨by decide, ⟨0, zero_across, zero_near⟩, same_solution.symm⟩

/-- No holomorphic section on that disc has the state of `1/(1 − z)` at zero. A calculus with
holomorphic sections only cannot represent the natural disc of a Padé chart. -/
theorem no_holomorphic_chart :
    ¬ ∃ s : Sec (solution (ode 1 square)) across, s.val ⟨0, zero_across⟩ = 1 := by
  rintro ⟨s, hs⟩
  have ha := solution_analytic s
  have hm : Matches (mapSec (meroInclusion 1 square) s) (geoSec across) := by
    refine meroODE_disc_rigidity one_pos _ _ zero_across zero_across (ha 0 zero_across)
      ((geo_analytic zero_ne_one).congr (rep_of geo zero_across).symm) (square_analytic _) ?_
    funext i
    have hi : i.val = 0 := by omega
    change iteratedDeriv i.val (rep s.val) 0 = iteratedDeriv i.val (rep (geoSec across).val) 0
    rw [hi, iteratedDeriv_zero, iteratedDeriv_zero, rep_eq _ zero_across, rep_eq _ zero_across, hs]
    change (1 : ℂ) = (1 - 0)⁻¹
    simp
  have hc : ContinuousAt (fun z ↦ (1 - z) * rep s.val z) 1 :=
    (continuousAt_const.sub continuousAt_id).mul (ha 1 pole_across).continuousAt
  have he : (fun z ↦ (1 - z) * rep s.val z) =ᶠ[𝓝[≠] 1] fun _ ↦ 1 := by
    filter_upwards [self_mem_nhdsWithin,
      mem_nhdsWithin_of_mem_nhds (across.isOpen.mem_nhds pole_across)] with z hz hd
    rw [rep_eq _ hd, show s.val ⟨z, hd⟩ = geo z from hm z hd hd]
    exact mul_inv_cancel₀ (sub_ne_zero.mpr (Ne.symm hz))
  have h := ((hc.eventuallyEq_nhds_iff_eventuallyEq_nhdsNE continuousAt_const).mp he).eq_of_nhds
  simp at h

/-! ### Two discs that avoid the pole, and a rescaling by 2 -/

theorem left_regular {z : ℂ} (h : z ∈ disc (-1) 2) : z ≠ 1 := by
  rintro rfl
  change dist (1 : ℂ) (-1) < 2 at h
  norm_num [dist_eq_norm] at h

def holGeo (U : Opens Plane) (h : ∀ z ∈ U, z ≠ 1) : Sec (solution (ode 1 square)) U :=
  ⟨fun z ↦ geo z, (ofAnalytic (D := U) geo fun z hz ↦ geo_analytic (h z hz)).property, fun z ↦ by
    have e := rep_of geo z.property
    refine (e.iteratedDeriv_eq 1).trans ((geo_ode (h z z.property)).trans ?_)
    exact congrArg (fun p ↦ square (z.val, p)) (funext fun i ↦ (e.iteratedDeriv_eq i.val).symm)⟩

theorem near_regular {z : ℂ} (h : z ∈ near) : z ≠ 1 := by
  rintro rfl
  change dist (1 : ℂ) 0 < 1 at h
  norm_num at h

theorem zero_left : (0 : ℂ) ∈ disc (-1) 2 := by
  change dist (0 : ℂ) (-1) < 2
  norm_num [dist_eq_norm]

example : Matches (holGeo near fun _ ↦ near_regular) (holGeo (disc (-1) 2) fun _ ↦ left_regular) :=
  ode_rigidity one_pos _ _ ((convex_ball _ _).inter (convex_ball _ _)).isPreconnected
    zero_near zero_left (square_analytic _) (funext fun i ↦
      (Filter.EventuallyEq.iteratedDeriv_eq i.val (rep_of (U := near) geo zero_near)).trans
        (Filter.EventuallyEq.iteratedDeriv_eq i.val
          (rep_of (U := disc (-1) 2) geo zero_left)).symm)

/-- `v(z) = 1/(1 − 2z)` solves `v′ = 2v²`, with the factor `λᵈ` written out. -/
def doubled : Sec (solution (ode 1 (scaled 2 0 square))) ((Opens.map (affine 2 0)).obj near) :=
  pullback (scale_covariance square two_ne_zero 0) (holGeo near fun _ ↦ near_regular)

example (p : ℂ × (Fin 1 → ℂ)) : scaled 2 0 square p = 2 * p.2 0 ^ 2 := by
  simp [scaled, square]

example (z : (Opens.map (affine 2 0)).obj near) : doubled.val z = (1 - (2 * z.val + 0))⁻¹ := rfl

/-- With the factor `λᵈ⁺¹` in place of `λᵈ` the covariance statement is false. -/
theorem wrong_power :
    ¬ Transports (affine 2 0) (solution (ode 1 square))
      (solution (ode 1 fun p ↦ (2 : ℂ) ^ 2 * p.2 0 ^ 2)) := by
  intro h
  have hz : (0 : ℂ) ∈ (Opens.map (affine 2 0)).obj near := by
    change dist ((2 : ℂ) * 0 + 0) 0 < 1
    simp
  have right := doubled.property.2 ⟨0, hz⟩
  have wrong := (h near (holGeo near fun _ ↦ near_regular)).2 ⟨0, hz⟩
  have e := right.symm.trans wrong
  have v : rep doubled.val (0 : ℂ) = 1 := by
    rw [rep_eq _ hz]
    change (1 - ((2 : ℂ) * 0 + 0))⁻¹ = 1
    norm_num
  change (2 : ℂ) ^ 1 * _ ^ 2 = 2 ^ 2 * (iteratedDeriv 0 (rep doubled.val) 0) ^ 2 at e
  simp only [state, iteratedDeriv_zero] at e
  simp only [Fin.val_zero, pow_zero, inv_one, one_smul, iteratedDeriv_zero, v] at e
  norm_num at e

/-- The domain of the rescaled chart is the disc of radius one half. -/
example : (Opens.map (affine 2 0)).obj near = disc 0 (1 / 2) := by
  rw [near, affine_disc two_ne_zero]
  norm_num

/-! ### Painlevé I -/

def painleve (p : ℂ × (Fin 2 → ℂ)) : ℂ := 6 * p.2 0 ^ 2 + p.1

theorem painleve_analytic (p : ℂ × (Fin 2 → ℂ)) : AnalyticAt ℂ painleve p :=
  (analyticAt_const.mul ((((ContinuousLinearMap.proj (R := ℂ) (φ := fun _ : Fin 2 ↦ ℂ)
    0).analyticAt _).comp analyticAt_snd).pow 2)).add analyticAt_fst

/-- Rescaling multiplies the right-hand side by `λ²` and shifts its argument. -/
example (a b : ℂ) (p : ℂ × (Fin 2 → ℂ)) :
    scaled a b painleve p = a ^ 2 * (6 * p.2 0 ^ 2 + (a * p.1 + b)) := by
  simp [scaled, painleve]

/-- A Painlevé I chart rescales with its poles. -/
example {U : Opens Plane} {a : ℂ} (ha : a ≠ 0) (b : ℂ)
    (s : Sec (meroSolution (meroODE 2 painleve)) U) :
    Sec (meroSolution (meroODE 2 (scaled a b painleve))) ((Opens.map (affine a b)).obj U) :=
  pullback (mero_scale_covariance painleve ha b) s

/-- Every analyticity hypothesis on the equation is met at every state: two charts of Painlevé I
on discs that may contain poles match as soon as `(u, u′)` agrees at one regular point. -/
theorem painleve_match {a b z : ℂ} {r q : ℝ}
    (s : Sec (meroSolution (meroODE 2 painleve)) (disc a r))
    (t : Sec (meroSolution (meroODE 2 painleve)) (disc b q)) (hu : z ∈ disc a r)
    (hv : z ∈ disc b q) (hs : AnalyticAt ℂ (rep s.val) z) (ht : AnalyticAt ℂ (rep t.val) z)
    (h₀ : rep s.val z = rep t.val z) (h₁ : deriv (rep s.val) z = deriv (rep t.val) z) :
    Matches s t := by
  refine meroODE_disc_rigidity two_pos s t hu hv hs ht (painleve_analytic _) (funext fun i ↦ ?_)
  fin_cases i
  · simpa [state] using h₀
  · simpa [state] using h₁

/-! ### A truncated Taylor series as a numerical chart -/

/-- `1 + z + z²/2` on the unit disc with the profile `(2/9)|z|³`. -/
def taylor : Numerical ℂ near where
  approx z := ∑ m ∈ Finset.range 3, z.val ^ m / m.factorial
  err z := ‖z.val‖ ^ 3 * (2 / 9)
  nonneg _ := by positivity

theorem taylor_thickens : Thickens taylor (Examples.expSec near) := by
  intro z
  have hz : ‖z.val‖ ≤ 1 := (mem_ball_zero_iff.mp z.property).le
  have h := exp_bound hz (n := 3) (by norm_num)
  rw [norm_sub_rev]
  refine h.trans (le_of_eq ?_)
  change _ = ‖z.val‖ ^ 3 * (2 / 9)
  norm_num [Nat.factorial]

theorem taylor_uniform (z : near) : taylor.err z ≤ 2 / 9 := by
  have hz : ‖z.val‖ ≤ 1 := (mem_ball_zero_iff.mp z.property).le
  change ‖z.val‖ ^ 3 * (2 / 9) ≤ 2 / 9
  nlinarith [pow_le_one₀ (n := 3) (norm_nonneg z.val) hz]

/-- Its derivative on the disc of half the radius is within 4/9 of `exp′`. -/
example : Thickens (taylor.differentiate (show (1 / 2 : ℝ) < 1 by norm_num)
      (show (0 : ℝ) ≤ 2 / 9 by norm_num))
    (restrict (U := disc 0 1) (V := disc 0 (1 / 2)) (ball_subset_ball (by norm_num))
      (mapSec differentiate (mapSec (inclusion (system Examples.growth))
        (Examples.expSec near)))) :=
  Thickens.differentiate (a := taylor) taylor_thickens _ _ taylor_uniform (by
    have hp : Differentiable ℂ fun z : ℂ ↦ ∑ m ∈ Finset.range 3, z ^ m / m.factorial := by
      fun_prop
    exact hp.differentiableOn.congr fun z hz ↦ rep_eq _ hz)

theorem exp_le_three (z : near) : exp z.val ∈ closedBall (0 : ℂ) 3 := by
  have hz : ‖z.val‖ ≤ 1 := (mem_ball_zero_iff.mp z.property).le
  exact mem_closedBall_zero_iff.mpr ((norm_exp_le_exp_norm _).trans
    ((Real.exp_le_exp.mpr hz).trans (Real.exp_one_lt_d9.le.trans (by norm_num))))

theorem taylor_le_three (z : near) : taylor.approx z ∈ closedBall (0 : ℂ) 3 := by
  have hz : ‖z.val‖ ≤ 1 := (mem_ball_zero_iff.mp z.property).le
  refine mem_closedBall_zero_iff.mpr ?_
  change ‖∑ m ∈ Finset.range 3, z.val ^ m / m.factorial‖ ≤ 3
  refine (norm_sum_le _ _).trans ?_
  simp only [Finset.sum_range_succ, Finset.sum_range_zero, norm_div, norm_pow]
  norm_num
  nlinarith [norm_nonneg z.val]

/-- `Thickens.map` for squaring, with Lipschitz constant 6 on the ball of radius 3. The section
`exp²` lives in `hol`, and the set contains both the approximation and the solution. -/
example : Thickens (taylor.map (fun _ y ↦ y ^ 2) fun _ ↦ 6)
    (ofAnalytic (D := near) (fun z ↦ exp z ^ 2) fun _ _ ↦ analyticAt_cexp.pow 2) := by
  refine Thickens.map taylor_thickens _ _ (fun _ ↦ closedBall 0 3) (fun _ ↦ rfl) (fun _ ↦ ?_)
    taylor_le_three exp_le_three
  refine LipschitzOnWith.of_dist_le_mul fun x hx y hy ↦ ?_
  rw [mem_closedBall_zero_iff] at hx hy
  rw [dist_eq_norm, dist_eq_norm, sq_sub_sq, norm_mul]
  exact mul_le_mul_of_nonneg_right ((norm_add_le _ _).trans (by norm_num; linarith))
    (norm_nonneg _)

/-! ### Continuation functor for a linear equation -/

/-- Every germ of `u′ = u` extends to the plane, so the hypotheses of `Rigid.transport` hold. -/
theorem growth_extends (y : ℂ) (hy : y ∈ (⊤ : Opens Plane)) :
    Function.Surjective ((sections Examples.Growth).germ ⊤ y hy) := by
  intro g
  obtain ⟨U, hU, s, rfl⟩ := (sections Examples.Growth).exists_germ_eq g
  change Sec Examples.Growth U at s
  let c := s.val ⟨y, hU⟩ * exp (-y)
  have hd (z : ℂ) : HasDerivAt (fun w ↦ c * exp w) (c * exp z) z := (hasDerivAt_exp z).const_mul c
  have ha : AnalyticOnNhd ℂ (fun w ↦ c * exp w) Set.univ :=
    fun _ _ ↦ analyticAt_const.mul analyticAt_cexp
  let t : Sec Examples.Growth ⊤ :=
    ⟨fun z ↦ c * exp z, (ofAnalytic (D := ⊤) _ ha).property, fun z ↦ by
      have e := rep_of (U := ⊤) (fun w : ℂ ↦ c * exp w) z.property
      exact e.deriv_eq.trans ((hd z).deriv.trans e.eq_of_nhds.symm)⟩
  obtain ⟨r, hr, hb⟩ := Metric.isOpen_iff.mp U.isOpen y hU
  have hv : disc y r ≤ U := hb
  have yv : y ∈ disc y r := mem_ball_self hr
  have hm : Matches (restrict hv s) t := by
    refine system_rigidity (restrict hv s) t
      ((convex_ball y r).inter convex_univ).isPreconnected yv hy analyticAt_snd ?_
    change s.val ⟨y, hU⟩ = s.val ⟨y, hU⟩ * exp (-y) * exp y
    rw [mul_assoc, ← exp_add, neg_add_cancel, exp_zero, mul_one]
  exact ⟨t, (hm.germ_eq yv hy).symm.trans
    ((sections Examples.Growth).germ_res_apply (homOfLE hv) y yv s)⟩

example : FundamentalGroupoid Plane ⥤ Type :=
  (rigid_analytic Examples.Growth).transport fun _ ↦
    ⟨⊤, True.intro, isConnected_univ, growth_extends⟩

/-! ### A lineage of states -/

/-- Three-digit rounding of `gₙ₊₁ = gₙ/2`: the budget contracts although every step errs. -/
example (g : ℕ → ℝ) (h₀ : ‖g 0 - 1‖ ≤ 1 / 100)
    (h : ∀ n, ‖g (n + 1) - g n / 2‖ ≤ ((1 / 1000 : ℝ≥0) : ℝ)) (budget : ℕ → ℝ)
    (hb : budget 0 = 1 / 100)
    (hs : ∀ n, budget (n + 1) = ((1 / 2 : ℝ≥0) : ℝ) * budget n + ((1 / 1000 : ℝ≥0) : ℝ)) (n : ℕ) :
    ‖g n - (1 / 2) ^ n‖ ≤ budget n := by
  refine lineage_error (flow := fun _ x ↦ x / 2) (T := fun _ ↦ Set.univ)
    (L := fun _ ↦ 1 / 2) (e := fun _ ↦ 1 / 1000) (fun _ ↦ ?_) (fun _ ↦ trivial) (fun _ ↦ trivial)
    (by simpa [hb] using h₀) (fun n ↦ by ring) h hs n
  refine (LipschitzWith.of_dist_le_mul fun x y ↦ ?_).lipschitzOnWith
  rw [Real.dist_eq, Real.dist_eq, ← sub_div, abs_div]
  norm_num
  linarith

end PadeTaylor.PoleExamples
