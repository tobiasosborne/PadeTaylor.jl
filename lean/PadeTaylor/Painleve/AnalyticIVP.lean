module

public import Mathlib.Analysis.Complex.HasPrimitives
public import Mathlib.Analysis.Complex.LocallyUniformLimit
public import Mathlib.Analysis.Complex.Schwarz
public import Mathlib.Analysis.Calculus.MeanValue
public import Mathlib.Tactic.Linarith
public import Mathlib.Tactic.FieldSimp

/-!
# Holomorphic initial value problems on a specified disc

The bound on the right hand side is on a product of balls, so it can be checked
before the solution is known. Schwarz's lemma in the state variable supplies
a Lipschitz bound. The Picard iterates then converge geometrically on the whole
open disc, and the limit has the required complex derivative.
-/

@[expose] public section
noncomputable section

open Filter Metric Set
open scoped Topology

namespace PadeTaylor.Painleve

variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℂ E]
  {c : ℂ} {a : E} {r b M : ℝ} {F : ℂ × E → E}

/-- A uniform derivative bound controls the increment from the centre of a complex disc. -/
theorem disc_increment {f g : ℂ → E} {z : ℂ}
    (hd : ∀ w ∈ ball c r, HasDerivAt f (g w) w)
    (hM : ∀ w ∈ ball c r, ‖g w‖ ≤ M) (hz : z ∈ ball c r) :
    ‖f z - f c‖ ≤ M * ‖z - c‖ :=
  (convex_ball c r).norm_image_sub_le_of_norm_hasDerivWithin_le
    (fun w hw ↦ (hd w hw).hasDerivWithinAt) hM (mem_ball_self (pos_of_mem_ball hz)) hz

private theorem schwarz_lipschitz {f : E → E} (hb : 0 < b)
    (hf : DifferentiableOn ℂ f (ball a (5*b))) (h : ∀ x ∈ ball a (5*b), ‖f x‖ ≤ M)
    {x y : E} (hx : dist x a ≤ b) (hy : dist y a ≤ b) :
    dist (f x) (f y) ≤ 2*M/(4*b) * dist x y := by
  have sub : ball y (4*b) ⊆ ball a (5*b) := by
    intro w hw
    rw [mem_ball] at hw ⊢
    linarith [dist_triangle w y a]
  have hxy : x ∈ ball y (4*b) := by
    rw [mem_ball]
    linarith [dist_triangle_right x y a]
  refine Complex.dist_le_div_mul_dist_of_mapsTo_ball (hf.mono sub) ?_ hxy
  intro w hw
  rw [mem_closedBall, dist_eq_norm]
  exact (norm_sub_le _ _).trans ((add_le_add (h w (sub hw))
    (h y (sub (mem_ball_self (by positivity))))).trans_eq (two_mul _).symm)

variable [CompleteSpace E]

omit [NormedSpace ℂ E] in
private theorem uniform_limit_of_geometric {U : Set ℂ} {u : ℕ → ℂ → E}
    (h : ∀ n z, z ∈ U → dist (u n z) (u (n+1) z) ≤ b * (1/2)^n) :
    ∃ f, TendstoUniformlyOn u f atTop U := by
  let f (z : ℂ) := limUnder atTop (fun n ↦ u n z)
  have ht (z) (hz : z ∈ U) : Tendsto (fun n ↦ u n z) atTop (𝓝 (f z)) :=
    tendsto_nhds_limUnder (cauchySeq_tendsto_of_complete
      (cauchySeq_of_le_geometric (r := 1/2) (C := b) (by norm_num) (fun n ↦ h n z hz)))
  have he : Tendsto (fun n : ℕ ↦ b * (1/2 : ℝ)^n / (1 - 1/2)) atTop (𝓝 0) := by
    simpa using ((tendsto_pow_atTop_nhds_zero_of_lt_one
      (by norm_num : (0 : ℝ) ≤ 1/2) (by norm_num)).const_mul b).div_const (1 - 1/2)
  refine ⟨f, Metric.tendstoUniformlyOn_iff.mpr fun ε hε ↦ ?_⟩
  filter_upwards [he.eventually (gt_mem_nhds hε)] with n hn z hz
  rw [dist_comm]
  exact (dist_le_of_le_geometric_of_tendsto (1/2) b (by norm_num)
    (fun i ↦ h i z hz) (ht z hz) n).trans_lt hn

/-- A complex ODE with holomorphic right hand side bounded by `M` on the product of the
time disc of radius `r` with the state ball of radius `5*b` has a holomorphic solution on
that disc if `M*r ≤ b`. It stays within `M*‖z-c‖` of the initial state. -/
theorem exists_holomorphic_ivp (hr : 0 < r) (hb : 0 < b)
    (hF : DifferentiableOn ℂ F (ball c r ×ˢ ball a (5*b)))
    (hM : ∀ z ∈ ball c r, ∀ x ∈ ball a (5*b), ‖F (z, x)‖ ≤ M) (hMr : M*r ≤ b) :
    ∃ f : ℂ → E, f c = a ∧ ∀ z ∈ ball c r,
      HasDerivAt f (F (z, f z)) z ∧ ‖f z - a‖ ≤ M * ‖z - c‖ := by
  have hM0 : 0 ≤ M := (norm_nonneg _).trans
    (hM c (mem_ball_self hr) a (mem_ball_self (by positivity)))
  let S := {u : ℂ → E | u c = a ∧ DifferentiableOn ℂ u (ball c r) ∧
    ∀ z ∈ ball c r, dist (u z) a ≤ b}
  have inner {x} (hx : dist x a ≤ b) : x ∈ ball a (5*b) := mem_ball.mpr (by linarith)
  have picard (u : S) : ∃ v : S, ∀ z ∈ ball c r, HasDerivAt v.val (F (z, u.val z)) z := by
    have hg : DifferentiableOn ℂ (fun z ↦ F (z, u.val z)) (ball c r) :=
      hF.comp (differentiableOn_id.prodMk u.property.2.1)
        (fun z hz ↦ ⟨hz, inner (u.property.2.2 z hz)⟩)
    obtain ⟨v, hvc, hd⟩ := hg.isExactOn_ball.with_val_at c a
    refine ⟨⟨v, hvc, fun z hz ↦ (hd z hz).differentiableAt.differentiableWithinAt, ?_⟩, hd⟩
    intro z hz
    rw [dist_eq_norm, ← hvc]
    exact (disc_increment hd (fun w hw ↦ hM w hw _ (inner (u.property.2.2 w hw))) hz).trans
      ((mul_le_mul_of_nonneg_left (mem_ball_iff_norm.mp hz).le hM0).trans hMr)
  choose step hstep using picard
  let seed : S := ⟨fun _ ↦ a, rfl, differentiableOn_const _, fun _ _ ↦ by simpa using hb.le⟩
  let v (n : ℕ) := step^[n] seed
  let u (n : ℕ) := (v n).val
  have init (n) : u n c = a := (v n).property.1
  have appr (n z) (hz : z ∈ ball c r) : dist (u n z) a ≤ b := (v n).property.2.2 z hz
  have diff (n z) (hz : z ∈ ball c r) :
      HasDerivAt (u (n+1)) (F (z, u n z)) z := by
    unfold u v
    rw [Function.iterate_succ_apply']
    exact hstep _ z hz
  have geo (n : ℕ) (z) (hz : z ∈ ball c r) :
      dist (u n z) (u (n+1) z) ≤ b * (1/2)^n := by
    induction n generalizing z with
    | zero =>
      rw [pow_zero, mul_one, dist_comm]
      exact appr 1 z hz
    | succ n ih =>
      have hd (w) (hw : w ∈ ball c r) := (diff n w hw).fun_sub (diff (n+1) w hw)
      have hdM (w) (hw : w ∈ ball c r) :
          ‖F (w, u n w) - F (w, u (n+1) w)‖ ≤ (2*M/(4*b)) * (b*(1/2)^n) := by
        have hf : DifferentiableOn ℂ (fun x ↦ F (w, x)) (ball a (5*b)) :=
          hF.comp ((differentiableOn_const _).prodMk differentiableOn_id)
            (fun _ hx ↦ ⟨hw, hx⟩)
        rw [← dist_eq_norm]
        exact (schwarz_lipschitz hb hf (hM w hw) (appr n w hw) (appr (n+1) w hw)).trans
          (mul_le_mul_of_nonneg_left (ih w hw) (by positivity))
      have h := disc_increment hd hdM hz
      simp only [init, sub_self, sub_zero, ← dist_eq_norm] at h
      refine h.trans ((mul_le_mul_of_nonneg_left (mem_ball.mp hz).le (by positivity)).trans ?_)
      rw [pow_succ]
      calc
        _ = M*r * (1/2)^n * (1/2) := by field_simp; ring
        _ ≤ b * (1/2)^n * (1/2) := by gcongr
        _ = _ := by ring
  obtain ⟨f, hu⟩ := uniform_limit_of_geometric geo
  have ha : f c = a := tendsto_nhds_unique_of_eventuallyEq
    (hu.tendsto_at (mem_ball_self hr)) tendsto_const_nhds (Eventually.of_forall init)
  have bd (z) (hz : z ∈ ball c r) : f z ∈ ball a (5*b) :=
    inner (isClosed_closedBall.mem_of_tendsto (hu.tendsto_at hz)
      (Eventually.of_forall (fun n ↦ appr n z hz)))
  have diffs : ∀ᶠ n in atTop, DifferentiableOn ℂ (u n) (ball c r) :=
    Eventually.of_forall fun n ↦ (v n).property.2.1
  have hd (z) (hz : z ∈ ball c r) : HasDerivAt f (F (z, f z)) z := by
    have hfu := hu.tendstoLocallyUniformlyOn
    have h1 := ((hfu.deriv diffs isOpen_ball).tendsto_at hz).comp (tendsto_add_atTop_nat 1)
    have h2 := (hF.continuousOn.continuousAt ((isOpen_ball.prod isOpen_ball).mem_nhds
      (show (z, f z) ∈ ball c r ×ˢ ball a (5*b) from ⟨hz, bd z hz⟩))).tendsto.comp
      (tendsto_const_nhds.prodMk_nhds (hu.tendsto_at hz))
    exact ((hfu.differentiableOn diffs isOpen_ball).differentiableAt
      (isOpen_ball.mem_nhds hz)).hasDerivAt.congr_deriv
        (tendsto_nhds_unique_of_eventuallyEq h1 h2
          (Eventually.of_forall fun n ↦ (diff n z hz).deriv))
  refine ⟨f, ha, fun z hz ↦ ⟨hd z hz, ?_⟩⟩
  rw [← ha]
  exact disc_increment hd (fun w hw ↦ hM w hw _ (bd w hw)) hz

end PadeTaylor.Painleve
