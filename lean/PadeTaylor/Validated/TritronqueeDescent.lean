module

public import PadeTaylor.Validated.TritronqueeAdvance
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring
import Mathlib.Analysis.Complex.ExponentialBounds

/-! # Riccati descent along a vertical segment of length four -/

@[expose] public section
open Complex Filter Set
open scoped Topology
noncomputable section
namespace PadeTaylor.Validated.Tritronquee.Boutroux

variable {b : Scale} {u : ℂ → ℂ} {t : ℂ}

def q (t : ℂ) := ‖U t‖

theorem q_pos (t : ℂ) : 0 < q t := norm_pos_iff.mpr (Une t)

theorem q_sq (ht : t ∈ slitPlane) : q t ^ 2 = ‖t‖ := by
  rw [q,← norm_pow,Usq ht]

theorem N_le {M : ℝ} (hd : ‖D b u t‖ ≤ M) :
    ‖N b u t‖ ≤ M/(4*q t^4) + M^2/(2*q t) + 392/(625*q t^7) := by
  unfold N force
  refine (norm_add_le _ _).trans ((add_le_add_left (norm_add_le _ _) _).trans ?_)
  simp only [norm_div,norm_mul,norm_pow,Complex.norm_ofNat]
  unfold q
  gcongr

private def limit (w : ℝ) :=
  0.064 * Real.exp (1.01*w) / (1.012 - 0.012 * Real.exp (1.01*w)) - 0.001

private def speed (w : ℝ) :=
  1.01 * (limit w + 0.001) * (1 + 3/16 * (limit w + 0.001))

private theorem exp_le {w : ℝ} (hw : w ≤ 4) : Real.exp (1.01*w) ≤ 60 := by
  calc
    _ ≤ Real.exp (4*1 + 0.04) := Real.exp_le_exp.mpr (by linarith)
    _ = Real.exp 1 ^ 4 * Real.exp 0.04 := by
      rw [Real.exp_add,← Real.exp_natCast_mul]
      norm_num
    _ ≤ 2.72^4 * (1/(1-0.04)) := by
      gcongr
      · linarith [Real.exp_one_lt_d9]
      · exact Real.exp_bound_div_one_sub_of_interval (by norm_num) (by norm_num)
    _ ≤ 60 := by norm_num

private theorem cap {w : ℝ} (hw : w ≤ 4) : limit w < 14 := by
  have he := exp_le hw
  unfold limit
  rw [sub_lt_iff_lt_add, div_lt_iff₀ (by linarith : 0 < 1.012 - 0.012 * Real.exp (1.01*w))]
  linarith

private theorem dlimit {w : ℝ} (hw : w ≤ 4) : HasDerivAt limit (speed w) w := by
  have he := exp_le hw
  have hp : 0 < 1.012 - 0.012 * Real.exp (1.01*w) := by linarith
  have d := ((hasDerivAt_id' w).const_mul 1.01).exp
  convert (((d.const_mul 0.064).div ((d.const_mul 0.012).const_sub 1.012)
    hp.ne').sub_const 0.001) using 1
  · rfl
  · unfold speed limit
    generalize hy : 1.012 - 0.012 * Real.exp (1.01*w) = y at hp ⊢
    field_simp
    rw [← hy]
    ring

private theorem strict {w : ℝ} (hq : 2.8 ≤ q t) (he : ‖E b u t‖ = limit w) :
    ‖F b u t‖ < speed w := by
  have hd : ‖D b u t‖ ≤ limit w := (le_max_left _ _).trans he.le
  have h0 := (norm_nonneg _).trans hd
  refine F_le.trans_lt ?_
  rw [he]
  refine (add_le_add_right ((N_le hd).trans
    (show _ ≤ limit w / (4*2.8^4) + limit w^2/(2*2.8) + 392/(625*2.8^7)
      by gcongr)) _).trans_lt ?_
  unfold speed
  norm_num
  nlinarith [sq_nonneg (limit w)]

/-- The state bound on the line |Im t| = 4 reaches arbitrarily close
to the cut. In the max norm its quadratic coefficient is at most 1/5.6. -/
theorem descent (h : Tritronquee u) {γ : ℝ → ℂ} {v : ℂ} {c : ℝ}
    (hv : ‖v‖ ≤ 1) (hc : c ∈ Icc (0:ℝ) 4)
    (hγ : ∀ w ∈ Icc 0 c, HasDerivAt γ v w)
    (ht : ∀ w ∈ Icc 0 c, γ w ∈ slitPlane)
    (hq : ∀ w ∈ Icc 0 c, 8 ≤ ‖γ w‖)
    (start : safe b u (γ 0) 0.063) :
    safe b u (γ c) 14 := by
  have h0 : limit 0 = 0.063 := by norm_num [limit]
  rw [← h0] at start
  have endpt := fence h hv hc.1 hγ (fun w hw ↦ dlimit (hw.2.trans hc.2)) ht
    (fun w hw ↦ cap (hw.2.trans hc.2)) start (fun w hw ↦ strict (by
      have hh := hq w hw
      rw [← q_sq (ht w hw)] at hh
      nlinarith [q_pos (γ w)]))
  exact ⟨endpt.1,endpt.2.trans (cap hc.2).le⟩

end PadeTaylor.Validated.Tritronquee.Boutroux
