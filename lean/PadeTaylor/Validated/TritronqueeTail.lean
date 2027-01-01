module

public import PadeTaylor.Validated.TritronqueeEnergy
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp

/-!
# Attaching an energy tube to the condition at infinity

A barrier B that decays like the last retained inverse power
cannot be imposed directly at infinity from a two-term asymptotic.
Use B + ε/r instead. The extra term supplies enough slack for
the nonlinear inequality. Propagate from arbitrarily far out,
then take ε down to zero at each fixed r.
-/

@[expose] public section
open Filter Set
open scoped Topology
noncomputable section

namespace PadeTaylor.Validated.Tritronquee

variable {u : ℂ → ℂ} {m w B : ℝ → ℝ} {a r ε : ℝ}

def ray (r : ℝ) := 6*r^2

/-- Conditions on the approximation and residual along z=6r².
Here w approximates the physical derivative du/dz. -/
structure Tail (a : ℝ) (m w B : ℝ → ℝ) : Prop where
  start : 1 ≤ a
  size : ∀ r ≥ a, -2*r ≤ m r ∧ m r ≤ -r/2 ∧ w r ≤ 0 ∧ 0 < B r ∧ B r*r ≤ 1/100
  leading : ∃ C : ℝ, ∀ r ≥ a, |m r+r| *r^4 ≤ C ∧ |12*r*w r+1| *r^5 ≤ C
  approx : ∀ r ≥ a, HasDerivAt m (12*r*w r) r ∧
    ∃ D b : ℝ, HasDerivAt w (12*r*(6*m r^2-ray r)+D) r ∧
      HasDerivAt B b r ∧ 4*r*|D| ≤ B r ∧ r*b ≤ -B r

theorem ray_deriv (r : ℝ) : HasDerivAt ray (12*r) r := by
  convert (((hasDerivAt_id' r).pow 2).const_mul 6) using 1
  · rfl
  ring

theorem Tail.tube (P : Tail a m w B) (hr : a ≤ r) (he : 0 < ε) (he' : ε ≤ 1/100) :
    TubeAt ray m w (fun t ↦ B t + ε/t) r := by
  obtain ⟨_,hm,hw,hb,hb'⟩ := P.size r hr
  obtain ⟨dm,D,b,dw,dB,hD,db⟩ := P.approx r hr
  have h1 := P.start.trans hr
  have h0 : 0 < r := by linarith
  have hp : 0 < B r + ε/r := by positivity
  refine ⟨⟨by linarith,hw,hp⟩, 12*r,D,b-ε/r^2,12,by positivity,by norm_num,
    by linarith,ray_deriv r,dm,dw,?_,?_⟩
  · convert dB.add ((hasDerivAt_const r ε).div (hasDerivAt_id' r) h0.ne') using 1
    ring
  · have e : ε/r*r = ε := div_mul_cancel₀ _ h0.ne'
    have h : 12*(B r+ε/r)*r ≤ 1/4 := by linarith
    have hs := mul_le_mul_of_nonneg_right h hp.le
    have hd : (ε/r^2)*r = ε/r := by field_simp
    apply lt_of_mul_lt_mul_right _ h0.le
    linarith [show 0 < ε/r by positivity]

theorem real_infinity (H : Tritronquee u) :
    ∃ C : ℝ, ∀ᶠ r : ℝ in atTop, reg u (ray r) ∧
      |y u (ray r)+r| *r^4 ≤ C ∧ |12*r*v u (ray r)+1| *r^5 ≤ C := by
  obtain ⟨C,h⟩ := H.infinity
  refine ⟨C,?_⟩
  filter_upwards [h,eventually_ge_atTop (0:ℝ)] with r h hr
  have eq : (ray r : ℂ) = 6*(r:ℂ)^2 := by simp [ray]
  rw [← eq] at h
  refine ⟨h.1, le_trans (mul_le_mul_of_nonneg_right ?_ (by positivity)) h.2.1,
    le_trans (mul_le_mul_of_nonneg_right ?_ (by positivity)) h.2.2⟩
  · simpa [y] using Complex.abs_re_le_norm (u (ray r) + (r:ℂ))
  · simpa [v,Complex.mul_re,mul_comm] using
      Complex.abs_re_le_norm (deriv u (ray r) * (12*r) + 1)

private theorem small_error {x y x' y' C D : ℝ} (hr : 1 ≤ r)
    (hx : |x+r| *r^4 ≤ C) (hy : |y+r| *r^4 ≤ D)
    (hx' : |12*r*x'+1| *r^5 ≤ C) (hy' : |12*r*y'+1| *r^5 ≤ D)
    (he : 0 < ε) (hl : 10*(C+D)/ε ≤ r) :
    |x-y| ≤ ε/(10*r^2) ∧ |x'-y'| ≤ ε/(10*r^2) := by
  have hp : 0 < r := by linarith
  have large := (div_le_iff₀ he).mp hl
  have ex : |x-y| *r^4 ≤ C+D := by
    have h := mul_le_mul_of_nonneg_right (abs_sub (x+r) (y+r)) (pow_nonneg hp.le 4)
    rw [add_sub_add_right_eq_sub] at h
    linarith
  have ey : 12*|x'-y'| *r^6 ≤ C+D := by
    have h := mul_le_mul_of_nonneg_right (abs_sub (12*r*x'+1) (12*r*y'+1)) (pow_nonneg hp.le 5)
    rw [add_sub_add_right_eq_sub, ← mul_sub, abs_mul, abs_of_pos (by positivity : 0 < 12*r)] at h
    linarith
  constructor
  · rw [le_div_iff₀ (by positivity)]
    apply le_of_mul_le_mul_right _ hp
    have h := mul_le_mul_of_nonneg_left hr (show 0 ≤ |x-y| *r^3 by positivity)
    linarith
  · rw [le_div_iff₀ (by positivity)]
    apply le_of_mul_le_mul_right _ hp
    have h := mul_le_mul_of_nonneg_left (one_le_pow₀ hr (n := 3))
      (show 0 ≤ |x'-y'| *r^3 by positivity)
    linarith [show 0 ≤ |x'-y'| *r^6 by positivity]

private theorem energy_small {x y m B : ℝ} (hr : 1 ≤ r) (hm : -2*r ≤ m)
    (hb : 0 < B) (he : 0 < ε)
    (hx : |x| ≤ ε/(10*r^2)) (hy : |y| ≤ ε/(10*r^2)) :
    y^2 - 12*m*x^2 - (B+ε/r)^2 ≤ 0 := by
  have hp : 0 < r := by linarith
  have sq {z : ℝ} (h : |z| ≤ ε/(10*r^2)) : z^2 ≤ (ε/(10*r^2))^2 := by
    rw [← sq_abs z]
    exact pow_le_pow_left₀ (abs_nonneg _) h _
  have bound : (1+24*r)*(ε/(10*r^2))^2 ≤ (ε/r)^2 := by
    field_simp
    nlinarith
  have hl := mul_le_mul_of_nonneg_right hm (sq_nonneg x)
  have hu := mul_le_mul_of_nonneg_left (sq hx) hp.le
  have hs : (ε/r)^2 ≤ (B+ε/r)^2 :=
    pow_le_pow_left₀ (by positivity) (by linarith) _
  linarith [sq hy]

theorem Tail.from_infinity (P : Tail a m w B) (H : Tritronquee u) (hr : a ≤ r) :
    reg u (ray r) ∧ energy u ray m w B r ≤ 0 := by
  obtain ⟨C,hC⟩ := H.real_infinity
  obtain ⟨D,hD⟩ := P.leading
  have all (ε : ℝ) (he : 0 < ε) (he' : ε ≤ 1/100) :
      reg u (ray r) ∧ energy u ray m w (fun x ↦ B x + ε/x) r ≤ 0 := by
    obtain ⟨t, ⟨ht,hx,hx'⟩, tr, tl⟩ :=
      (hC.and ((eventually_ge_atTop r).and (eventually_ge_atTop (10*(C+D)/ε)))).exists
    have ha := hr.trans tr
    have h1 := P.start.trans ha
    obtain ⟨hm,_,_,hb,_⟩ := P.size t ha
    obtain ⟨hy,hy'⟩ := hD t ha
    obtain ⟨e,f⟩ := small_error h1 hx hy hx' hy' he tl
    exact H.propagate (fun x (h : x ∈ Icc a t) ↦ P.tube h.1 he he')
      ⟨ht,energy_small h1 hm hb he e f⟩ r ⟨hr,tr⟩
  refine ⟨(all (1/100) (by norm_num) le_rfl).1,?_⟩
  let f (ε : ℝ) := energy u ray m w (fun x ↦ B x + ε/x) r
  have hf : Continuous f := by unfold f energy; fun_prop
  have hf' : ∀ᶠ e in 𝓝[>] (0:ℝ), f e ≤ 0 := by
    filter_upwards [self_mem_nhdsWithin, mem_nhdsWithin_of_mem_nhds
        (ge_mem_nhds (show (0:ℝ) < 1/100 by norm_num))] with e h h'
    exact (all e h h').2
  have h : f 0 ≤ 0 := le_of_tendsto hf.continuousWithinAt hf'
  simpa [f,energy] using h

end PadeTaylor.Validated.Tritronquee
