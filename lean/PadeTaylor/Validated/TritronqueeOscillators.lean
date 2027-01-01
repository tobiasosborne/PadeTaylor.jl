module

public import PadeTaylor.Validated.TritronqueeBoutroux
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring

/-! # The oscillators on the two banks of the cut

Choose s = i or -i. On a vertical line t = x + s y the p mode
decays with increasing y, while the m mode decays on descent. -/

@[expose] public section
open Complex
noncomputable section
namespace PadeTaylor.Validated.Tritronquee.Boutroux

structure Direction where
  i : ℂ
  sq : i^2 = -1
  unit : ‖i‖ = 1
  re : i.re = 0

def p (s : Direction) (b : Scale) (u : ℂ → ℂ) (t : ℂ) :=
  (D b u t-s.i*J b u t)/2
def m (s : Direction) (b : Scale) (u : ℂ → ℂ) (t : ℂ) :=
  (D b u t+s.i*J b u t)/2
def g (t : ℂ) := 1/(2*U t)
def dg (t : ℂ) := -1/(4*U t^3)
def V (t d : ℂ) := d/(4*U t^4) + 392/(625*U t^7)
def N (b : Scale) (u : ℂ → ℂ) (t : ℂ) := force t (D b u t)
def E (b : Scale) (u : ℂ → ℂ) (t : ℂ) := (D b u t, J b u t)
def F (b : Scale) (u : ℂ → ℂ) (t : ℂ) := (J b u t, -D b u t - N b u t)

variable {b : Scale} {u : ℂ → ℂ} {t : ℂ}

theorem p_add_m (s : Direction) : p s b u t + m s b u t = D b u t := by
  unfold p m
  ring

theorem E_le (s : Direction) : ‖E b u t‖ ≤ ‖p s b u t‖ + ‖m s b u t‖ := by
  apply max_le
  · change ‖D b u t‖ ≤ _
    rw [← p_add_m s]
    exact norm_add_le _ _
  · have eq : p s b u t - m s b u t = -s.i * J b u t := by unfold p m; ring
    have := norm_sub_le (p s b u t) (m s b u t)
    rwa [eq,norm_mul,norm_neg,s.unit,one_mul] at this

theorem pm_le (s : Direction) : ‖p s b u t‖ ≤ ‖E b u t‖ ∧ ‖m s b u t‖ ≤ ‖E b u t‖ := by
  have a : ‖D b u t‖ ≤ ‖E b u t‖ := le_max_left _ _
  have j : ‖s.i*J b u t‖ ≤ ‖E b u t‖ := by
    rw [norm_mul,s.unit,one_mul]
    exact le_max_right _ _
  unfold p m
  rw [norm_div,norm_div]
  norm_num
  constructor
  · linarith [norm_sub_le (D b u t) (s.i*J b u t)]
  · linarith [norm_add_le (D b u t) (s.i*J b u t)]

theorem F_le : ‖F b u t‖ ≤ ‖E b u t‖ + ‖N b u t‖ := by
  apply max_le
  · exact le_add_of_le_of_nonneg (le_max_right _ _) (norm_nonneg _)
  · refine (norm_sub_le _ _).trans (add_le_add_left ?_ _)
    rw [norm_neg]
    exact le_max_left _ _

theorem dE (h : Tritronquee u) (ht : t ∈ slitPlane) (hr : reg b u t) :
    HasDerivAt (E b u) (F b u t) t :=
  (dD ht hr).prodMk (dJ h ht hr)

theorem dp (s : Direction) (h : Tritronquee u) (ht : t ∈ slitPlane) (hr : reg b u t) :
    HasDerivAt (p s b u) (s.i*p s b u t+s.i*N b u t/2) t := by
  convert ((dD ht hr).sub ((dJ h ht hr).const_mul s.i)).div_const 2 using 1
  · rfl
  · unfold p N
    ring_nf
    rw [s.sq]
    ring

theorem dm (s : Direction) (h : Tritronquee u) (ht : t ∈ slitPlane) (hr : reg b u t) :
    HasDerivAt (m s b u) (-s.i*m s b u t-s.i*N b u t/2) t := by
  convert ((dD ht hr).add ((dJ h ht hr).const_mul s.i)).div_const 2 using 1
  · rfl
  · unfold m N
    ring_nf
    rw [s.sq]
    ring

theorem g_deriv (ht : t ∈ slitPlane) : HasDerivAt g (dg t) t := by
  have hu := Une t
  convert (hasDerivAt_const t (1:ℂ)).div ((dU ht).const_mul 2)
    (by dsimp; exact mul_ne_zero (by norm_num) hu) using 1
  · rfl
  · unfold dg
    field_simp
    ring

theorem N_eq (s : Direction) :
    N b u t = V t (D b u t) + g t * (p s b u t + m s b u t)^2 := by
  rw [p_add_m]
  unfold N force V g
  ring

end PadeTaylor.Validated.Tritronquee.Boutroux
