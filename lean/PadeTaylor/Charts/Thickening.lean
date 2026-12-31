module

public import PadeTaylor.Charts.AnalyticMaps
public import Mathlib.Analysis.Complex.Liouville

/-!
# Error profiles

`Thickens` is the pointwise error relation. Its consequences are `overlap_bound`, `violation`,
`Thickens.restrict`, `Thickens.pullback` and `Thickens.map`.
`cauchy_error` differentiates on a smaller disc using a uniform error on a larger disc.
`child_error` charges both the propagated error of the input state and the local error.
-/

@[expose] public section

open CategoryTheory TopologicalSpace TopCat Metric
open scoped NNReal
noncomputable section

namespace PadeTaylor

variable {X Y : TopCat.{0}} {E B : Type} {P : Rule X E} {U V W : Opens X}

structure Numerical (E : Type) (U : Opens X) where
  approx : U → E
  err : U → ℝ
  nonneg : ∀ x, 0 ≤ err x

def Thickens [NormedAddCommGroup E] (a : Numerical E U) (s : Sec P U) : Prop :=
  ∀ x, ‖a.approx x - s.val x‖ ≤ a.err x

namespace Numerical

def restrict (a : Numerical E U) (h : V ≤ U) : Numerical E V where
  approx x := a.approx ⟨x, h x.property⟩
  err x := a.err ⟨x, h x.property⟩
  nonneg _ := a.nonneg _

theorem restrict_err (a : Numerical E U) (h : V ≤ U) (x : V) :
    (a.restrict h).err x = a.err ⟨x, h x.property⟩ := rfl

def pullback (a : Numerical E U) (φ : Y ⟶ X) : Numerical E ((Opens.map φ).obj U) where
  approx x := a.approx ⟨φ x, x.property⟩
  err x := a.err ⟨φ x, x.property⟩
  nonneg _ := a.nonneg _

theorem pullback_err (a : Numerical E U) (φ : Y ⟶ X) (x : (Opens.map φ).obj U) :
    (a.pullback φ).err x = a.err ⟨φ x, x.property⟩ := rfl

def map (a : Numerical E U) (f : U → E → B) (L : U → ℝ≥0) : Numerical B U where
  approx x := f x (a.approx x)
  err x := L x * a.err x
  nonneg x := mul_nonneg (L x).coe_nonneg (a.nonneg x)

end Numerical

variable [NormedAddCommGroup E] {a : Numerical E U} {b : Numerical E V}
  {s : Sec P U} {t : Sec P V}

theorem Thickens.restrict (ha : Thickens a s) (h : V ≤ U) :
    Thickens (a.restrict h) (restrict h s) := fun _ ↦ ha _

theorem Thickens.pullback (ha : Thickens a s) {φ : Y ⟶ X} {Q : Rule Y E}
    (h : Transports φ P Q) : Thickens (a.pullback φ) (pullback h s) := fun _ ↦ ha _

theorem overlap_bound (ha : Thickens a s) (hb : Thickens b t) (hm : Matches s t)
    (x : X) (hu : x ∈ U) (hv : x ∈ V) :
    ‖a.approx ⟨x, hu⟩ - b.approx ⟨x, hv⟩‖ ≤ a.err ⟨x, hu⟩ + b.err ⟨x, hv⟩ := by
  rw [← dist_eq_norm]
  refine (dist_triangle _ (s.val ⟨x, hu⟩) _).trans (add_le_add ?_ ?_)
  · rw [dist_eq_norm]
    exact ha _
  · rw [hm x hu hv, dist_comm, dist_eq_norm]
    exact hb _

theorem common_bound {u : Sec P W} {i : U ≤ W} {j : V ≤ W}
    (ha : Thickens a (restrict i u)) (hb : Thickens b (restrict j u))
    (x : X) (hu : x ∈ U) (hv : x ∈ V) :
    ‖a.approx ⟨x, hu⟩ - b.approx ⟨x, hv⟩‖ ≤ a.err ⟨x, hu⟩ + b.err ⟨x, hv⟩ :=
  overlap_bound ha hb (fun _ _ _ ↦ rfl) x hu hv

theorem violation (s : Sec P U) (t : Sec P V) (x : X) (hu : x ∈ U) (hv : x ∈ V)
    (h : a.err ⟨x, hu⟩ + b.err ⟨x, hv⟩ < ‖a.approx ⟨x, hu⟩ - b.approx ⟨x, hv⟩‖) :
    ¬ Thickens a s ∨ ¬ Thickens b t ∨ ¬ Matches s t := by
  by_cases ha : Thickens a s
  · by_cases hb : Thickens b t
    · exact .inr (.inr fun hm ↦ h.not_ge (overlap_bound ha hb hm x hu hv))
    · exact .inr (.inl hb)
  · exact .inl ha

section Lipschitz
variable [NormedAddCommGroup B]

theorem Thickens.map (ha : Thickens a s) {Q : Rule X B} {u : Sec Q U}
    (f : U → E → B) (L : U → ℝ≥0) (T : U → Set E)
    (he : ∀ x, u.val x = f x (s.val x))
    (hl : ∀ x, LipschitzOnWith (L x) (f x) (T x))
    (haT : ∀ x, a.approx x ∈ T x) (hsT : ∀ x, s.val x ∈ T x) :
    Thickens (a.map f L) u := by
  intro x
  rw [he, ← dist_eq_norm]
  refine ((hl x).dist_le_mul _ (haT x) _ (hsT x)).trans ?_
  rw [dist_eq_norm]
  exact mul_le_mul_of_nonneg_left (ha x) (L x).coe_nonneg

theorem child_error {flow : E → B} {T : Set E} {L : ℝ≥0} {g g₀ : E}
    {δ e : ℝ} {y : B} (hl : LipschitzOnWith L flow T) (hg : g ∈ T) (hg₀ : g₀ ∈ T)
    (hin : ‖g - g₀‖ ≤ δ) (hloc : ‖y - flow g‖ ≤ e) :
    ‖y - flow g₀‖ ≤ L * δ + e := by
  rw [← dist_eq_norm, add_comm]
  refine (dist_triangle _ (flow g) _).trans (add_le_add ?_ ?_)
  · rwa [dist_eq_norm]
  · refine (hl.dist_le_mul _ hg _ hg₀).trans ?_
    rw [dist_eq_norm]
    exact mul_le_mul_of_nonneg_left hin L.coe_nonneg

end Lipschitz

/-- At every point of the smaller open ball the closed ball of radius `R - r` fits. -/
theorem cauchy_error [NormedSpace ℂ E] {f g : ℂ → E} {c : ℂ} {R r M : ℝ}
    (hr : r < R) (hf : DifferentiableOn ℂ f (ball c R)) (hg : DifferentiableOn ℂ g (ball c R))
    (h : ∀ w ∈ ball c R, ‖f w - g w‖ ≤ M) {z : ℂ} (hz : z ∈ ball c r) :
    ‖deriv f z - deriv g z‖ ≤ M / (R - r) := by
  have sub : closedBall z (R - r) ⊆ ball c R :=
    closedBall_subset_ball' (by linarith [mem_ball.mp hz])
  have hz' := ball_subset_ball hr.le hz
  rw [← deriv_sub (hf.differentiableAt (isOpen_ball.mem_nhds hz'))
    (hg.differentiableAt (isOpen_ball.mem_nhds hz'))]
  exact Complex.norm_deriv_le_of_forall_mem_sphere_norm_le (sub_pos.mpr hr)
    ((hf.sub hg).diffContOnCl_ball sub) fun w hw ↦ h w (sub (sphere_subset_closedBall hw))

section Differentiation
variable [NormedSpace ℂ E] [CompleteSpace E] {c : ℂ} {R r M : ℝ}

/-- Differentiate the representative only on the strictly smaller disc. -/
def Numerical.differentiate (a : Numerical E (disc c R)) (hr : r < R) (hM : 0 ≤ M) :
    Numerical E (disc c r) where
  approx z := deriv (rep a.approx) z.val
  err _ := M / (R - r)
  nonneg _ := div_nonneg hM (sub_nonneg.mpr hr.le)

theorem Thickens.differentiate {a : Numerical E (disc c R)} {s : Sec (hol E) (disc c R)}
    (ha : Thickens a s) (hr : r < R) (hM : 0 ≤ M)
    (bound : ∀ z, a.err z ≤ M)
    (hd : DifferentiableOn ℂ (rep a.approx) (ball c R)) :
    Thickens (a.differentiate hr hM)
      (PadeTaylor.restrict (U := disc c R) (V := disc c r) (ball_subset_ball hr.le)
        (mapSec PadeTaylor.differentiate s)) := by
  intro z
  refine cauchy_error hr hd (analytic s).differentiableOn ?_ z.property
  intro w hw
  change w ∈ disc c R at hw
  rw [rep_eq _ hw, rep_eq _ hw]
  exact (ha _).trans (bound _)

end Differentiation
end PadeTaylor
