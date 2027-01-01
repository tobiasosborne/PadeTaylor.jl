module

public import PadeTaylor.Validated.TritronqueeLift
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring

/-! # From the one-ray tritronquée hypothesis to the entire exterior -/

@[expose] public section
open Complex Filter Set
open scoped Topology
noncomputable section
namespace PadeTaylor.Validated.Tritronquee.Boutroux

variable {b : Scale} {u : ℂ → ℂ} {t : ℂ}

private theorem initial {C : ℝ} (hc : 0 ≤ C) (hq : 1 ≤ q t)
    (hy : ‖u (Z b t) + R b t‖ * ‖R b t‖^4 ≤ C)
    (hv : ‖K b u t‖ * ‖R b t‖^5 ≤ C) :
    ‖E b u t‖ ≤ (6912/25*C+1)/q t^3 := by
  have hp := q_pos t
  have hr := norm_pos_iff.mpr (Rne b t)
  have he : ‖R b t‖^5 = 25*q t^4/6912 := by
    rw [← norm_pow,Rfive,norm_div,norm_mul,norm_pow,Complex.norm_ofNat,Complex.norm_ofNat,q]
  let M := 6912/25*C
  have hm : 0 ≤ M := by unfold M; positivity
  have hh : ‖H b u t‖ ≤ M/q t^3 := by
    have e : 1 + u (Z b t)/R b t = (u (Z b t)+R b t)/R b t := by
      have := Rne b t
      field_simp
      ring
    rw [H,e,norm_mul,norm_neg,norm_div]
    change q t * (‖u (Z b t)+R b t‖/‖R b t‖) ≤ _
    calc
      _ = q t * (‖u (Z b t)+R b t‖ * ‖R b t‖^4 / ‖R b t‖^5) := by field_simp
      _ ≤ q t * (C/‖R b t‖^5) := by gcongr
      _ = M/q t^3 := by rw [he]; unfold M; field_simp
  have hk : ‖K b u t‖ ≤ M/q t^4 := by
    rw [he] at hv
    unfold M
    field_simp
    linarith
  apply max_le
  · change ‖D b u t‖ ≤ (M+1)/q t^3
    unfold D
    refine (norm_sub_le _ _).trans ?_
    simp only [norm_div,norm_mul,Complex.norm_ofNat,norm_pow,show ‖U t‖ = q t from rfl]
    refine (add_le_add_left hh _).trans ?_
    field_simp
    linarith
  · change ‖J b u t‖ ≤ (M+1)/q t^3
    unfold J
    refine (norm_add_le _ _).trans ((add_le_add_left (norm_sub_le _ _) _).trans ?_)
    simp only [norm_div,norm_mul,Complex.norm_ofNat,norm_pow,show ‖U t‖ = q t from rfl]
    calc
      _ ≤ M/q t^3/(10*q t^2) + 2*(M/q t^4)/(5*q t) + 6/(25*q t^5) := by gcongr
      _ ≤ (M+1)/q t^5 := by field_simp; linarith
      _ ≤ (M+1)/q t^3 := by
        exact div_le_div_of_nonneg_left (by positivity) (by positivity)
          (pow_le_pow_right₀ hq (by decide))

private def rho (b : Scale) (x : ℝ) := b.a * Real.exp (2*Real.log x/5)

private theorem rho_far (b : Scale) : Tendsto (rho b) atTop atTop :=
  (Real.tendsto_exp_atTop.comp
    ((Real.tendsto_log_atTop.const_mul_atTop (by norm_num : (0:ℝ) < 2)).atTop_div_const
      (by norm_num : (0:ℝ) < 5))).const_mul_atTop b.pos

theorem axis_weak (s : Direction) (b : Scale) (h : Tritronquee u) : weak s b u 0 := by
  obtain ⟨C,hC⟩ := h.infinity
  refine ⟨6912/25*|C|+1,by positivity,?_⟩
  have hfar : Tendsto (fun w : ℝ ↦ rho b (-w)) atBot atTop :=
    (rho_far b).comp tendsto_neg_atBot_atTop
  filter_upwards [hfar.eventually hC,(q_far s 0).eventually (eventually_ge_atTop 1),
    eventually_lt_atBot (0:ℝ)] with w hw hq h0
  let t := across s 0 w
  have hp : 0 < rho b (-w) := mul_pos b.pos (Real.exp_pos _)
  have er : R b t = rho b (-w) := by
    simp only [t,across,line,ofReal_zero,mul_zero,add_zero,R,rho,ofReal_mul,ofReal_exp,
      ofReal_div,Complex.ofReal_ofNat,ofReal_log (neg_nonneg.mpr h0.le)]
  have en : ‖R b t‖ = rho b (-w) := by
    rw [er,Complex.norm_real,Real.norm_eq_abs,abs_of_pos hp]
  obtain ⟨hr,hy,hv⟩ := hw
  change AnalyticAt ℂ u (6*(rho b (-w):ℂ)^2) at hr
  refine ⟨?_,initial (b := b) (t := t) (u := u) (abs_nonneg C) hq ?_ ?_⟩
  · change AnalyticAt ℂ u (Z b t)
    rwa [Z,er]
  · rw [en,Z,er]
    exact hy.trans (le_abs_self _)
  · rw [en,K,Z,er,mul_comm (12*(rho b (-w):ℂ))]
    exact hv.trans (le_abs_self _)

theorem right (b : Scale) (h : Tritronquee u) : Right b u :=
  right_of_weak h fun s _ hy ↦ weak_of_axis h (axis_weak s b h) hy

/-- All solutions satisfying precisely the original one-ray hypothesis are
regular in the open sector outside the closed disc of radius four. -/
theorem exterior_regular (h : Tritronquee u) {z : ℂ} (hz : 4 < ‖z‖)
    (ha : |z.arg| < 4*Real.pi/5) : AnalyticAt ℂ u z := by
  obtain ⟨t,ht,rfl,hn⟩ := preimage scale hz ha
  have hr := right scale h
  exact reach h hr (left_of_right h hr) ht hn

/-- The tube supplies an explicit growth bound in every exterior direction,
even arbitrarily close to either bounding ray. -/
theorem exterior_bound (h : Tritronquee u) {z : ℂ} (hz : 4 < ‖z‖)
    (ha : |z.arg| < 4*Real.pi/5) : ‖u z‖ ≤ 4*(1+‖z‖) := by
  obtain ⟨t,ht,rfl,hn⟩ := preimage scale hz ha
  have hr := right scale h
  have he := (reach_safe h hr (left_of_right h hr) ht hn).2
  have hq : 3 ≤ q t := by nlinarith [q_pos t,q_sq ht]
  have e : ‖4/(25*U t^3)‖ ≤ 1 := by
    rw [norm_div,norm_mul,norm_pow,Complex.norm_ofNat,Complex.norm_ofNat]
    change 4/(25*q t^3) ≤ 1
    refine le_trans (b := 4/(25*(3:ℝ)^3)) ?_ (by norm_num)
    gcongr
  have hw : (14 + ‖4/(25*U t^3)‖) / ‖U t‖ ≤ 5 := by
    apply (div_le_iff₀ (q_pos t)).mpr
    linarith
  refine (major_le he).trans ?_
  unfold major
  calc
    _ ≤ ‖R scale t‖*(1+5) := by gcongr
    _ ≤ _ := by
      rw [Z,norm_mul,norm_pow,Complex.norm_ofNat]
      nlinarith [sq_nonneg (2*‖R scale t‖-1)]

theorem sector_of_compact
    (compact : ∀ u, Tritronquee u → ∀ z : ℂ, ‖z‖ ≤ 4 →
      |z.arg| < 4*Real.pi/5 → AnalyticAt ℂ u z) : TritronqueeSector :=
  sector_of_sides scale compact fun _ h ↦ ⟨right scale h,left_of_right h (right scale h)⟩

end PadeTaylor.Validated.Tritronquee.Boutroux
