module

public import PadeTaylor.Validated.TritronqueeIntegrating
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring
import Mathlib.Analysis.SpecialFunctions.Sqrt

/-! # Horizontal majorants with explicit primitives -/

@[expose] public section
open Complex Filter Set
open scoped Topology
noncomputable section
namespace PadeTaylor.Validated.Tritronquee.Boutroux

variable {b : Scale} {u : ℂ → ℂ} {t : ℂ}

def r (y w : ℝ) := Real.sqrt (w^2+y^2)
def Q (y w : ℝ) := Real.sqrt (r y w)

variable {s : Direction} {A y w : ℝ}

theorem r_sq (y w : ℝ) : r y w ^ 2 = w^2+y^2 :=
  Real.sq_sqrt (by positivity)

theorem Q_sq (y w : ℝ) : Q y w ^ 2 = r y w :=
  Real.sq_sqrt (Real.sqrt_nonneg _)

theorem r_abs (y w : ℝ) : |w| ≤ r y w := by
  nlinarith [r_sq y w, sq_abs w, sq_nonneg y,
    show 0 ≤ r y w from Real.sqrt_nonneg _,abs_nonneg w]

theorem norm_across (s : Direction) (y w : ℝ) : ‖across s y w‖ = r y w := by
  have h := line_sq s (-w) y
  rw [neg_sq] at h
  exact (Real.sqrt_sq (norm_nonneg _)).symm.trans (congrArg Real.sqrt h)

theorem q_across (ht : across s y w ∈ slitPlane) : q (across s y w) = Q y w := by
  rw [Q,← norm_across s,← q_sq ht,Real.sqrt_sq (q_pos _).le]

theorem dr (h : 0 < r y w) : HasDerivAt (r y) (w/r y w) w := by
  have hx : w^2+y^2 ≠ 0 := (r_sq y w) ▸ (pow_ne_zero 2 h.ne')
  convert (((hasDerivAt_id' w).pow 2).add_const (y^2)).sqrt hx using 1
  · rfl
  · unfold r
    norm_num
    ring

theorem dQ (h : 0 < r y w) : HasDerivAt (Q y) (w/(2*Q y w^3)) w := by
  convert (dr h).sqrt h.ne' using 1
  · rfl
  · change _ = w/r y w / (2*Q y w)
    rw [← Q_sq y w]
    ring

def east (A y w : ℝ) := A / ((r y w-w)*Q y w^3)
def deast (A y w : ℝ) := A*(2*r y w-3*w)/(2*(r y w-w)*Q y w^7)

theorem east_deriv (h : 0 < r y w) (hw : w ≤ 0) :
    HasDerivAt (east A y) (deast A y w) w := by
  have hq : 0 < Q y w := Real.sqrt_pos.mpr h
  have hs : 0 < r y w-w := by linarith
  convert (hasDerivAt_const w A).div (((dr h).sub (hasDerivAt_id' w)).mul ((dQ h).pow 3))
    (mul_ne_zero hs.ne' (pow_ne_zero _ hq.ne')) using 1
  · rfl
  · unfold deast
    simp only [Pi.pow_apply]
    norm_num
    field_simp
    rw [← Q_sq y w]
    ring

theorem east_bounds (h : 0 < r y w) (hw : w ≤ 0) (ha : 0 ≤ A) :
    0 ≤ east A y w ∧ east A y w ≤ A/Q y w^5 ∧ A/Q y w^7 ≤ deast A y w := by
  have hq : 0 < Q y w := Real.sqrt_pos.mpr h
  have hs : 0 < r y w-w := by linarith
  unfold east deast
  refine ⟨by positivity,div_le_div_of_nonneg_left ha (by positivity) ?_,?_⟩
  · rw [show Q y w ^ 5 = r y w * Q y w ^ 3 by rw [← Q_sq]; ring]
    exact mul_le_mul_of_nonneg_right (by linarith) (by positivity)
  · field_simp
    nlinarith

def west (y w : ℝ) := -0.085 / Real.sqrt (r y w+w)
def dwest (y w : ℝ) := 0.085/(2*r y w*Real.sqrt (r y w+w))

theorem west_deriv (h : 0 < r y w) (hw : 0 ≤ w) :
    HasDerivAt (west y) (dwest y w) w := by
  have hs : 0 < r y w+w := by linarith
  have hp := Real.sqrt_pos.mpr hs
  convert (hasDerivAt_const w (-0.085:ℝ)).div
    (((dr h).add (hasDerivAt_id' w)).sqrt hs.ne') hp.ne' using 1
  · rfl
  · unfold dwest
    simp only [Pi.add_apply]
    field_simp
    rw [Real.sq_sqrt hs.le]
    ring

theorem west_bound (h : 0 < r y w) (hw : 0 ≤ w) : 0.029/Q y w^3 ≤ dwest y w := by
  have hq : 0 < Q y w := Real.sqrt_pos.mpr h
  have hs : 0 < r y w+w := by linarith
  have hp := Real.sqrt_pos.mpr hs
  have le : 0.058 * Real.sqrt (r y w+w) ≤ 0.085 * Q y w := by
    apply le_of_sq_le_sq _ (by positivity)
    rw [mul_pow,mul_pow,Real.sq_sqrt hs.le,Q_sq]
    linarith [r_abs y w,le_abs_self w]
  unfold dwest
  rw [show Q y w^3 = r y w * Q y w by rw [← Q_sq]; ring]
  field_simp
  linarith

end PadeTaylor.Validated.Tritronquee.Boutroux
