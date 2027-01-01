module

public import PadeTaylor.Validated.PainleveCount
import Mathlib.Tactic.NormNum

/-! # Return from the scaled polynomial system to the original PI problem -/

@[expose] public section

namespace PadeTaylor.Validated.PIBox.Certificate

def output (C : Certificate) (a : ℤ) (n : ℕ) : Prop :=
  let v := (start (C.row 112)).1
  let e := (C.bud 112).radius / (scale:ℚ)
  1/2+e ≤ |v| ∧ 1600*e + |100/v^2 - a/(10:ℚ)^n| ≤ 1/(10:ℚ)^n

instance (C : Certificate) (a : ℤ) (n : ℕ) : Decidable (C.output a n) := by
  unfold output; infer_instance

variable (C : Certificate)

theorem at_centre (i : Index) (hi : ¬hot i) :
    AnalyticAt ℂ C.solution (C.centre i) ∧
    C.solution (C.centre i) = poleValue (C.w i (C.centre i)) ∧
    deriv C.solution (C.centre i) = poleSlope (1/100000) (C.centre i) (C.w i (C.centre i)) := by
  have hd : C.centre i ∈ C.openDisc i := Metric.mem_ball_self (by norm_num)
  have hn : C.q i (C.centre i) ≠ 0 := by
    exact C.cold i hi (by norm_num)
  have h := (C.atIndex i).property.1
  have he := C.near i hd
  refine ⟨(h.regular hd hn).congr he.symm,he.eq_of_nhds.trans (h.value hd),?_⟩
  exact he.deriv_eq.trans ((h.rep_eq_near hd).deriv_eq.trans (h.value_deriv hd hn).deriv)

theorem initial :
    AnalyticAt ℂ C.solution 0 ∧ C.solution 0 = 1 ∧ deriv C.solution 0 = -1/200000 := by
  have h := C.at_centre 0 (by decide)
  have h0 : C.centre 0 = 0 := by simp [centre,Row.centre,C.index]
  rw [h0] at h
  have h1 : C.w 0 0 = (-1,-1) := h0 ▸ C.base
  norm_num [h1,poleValue,poleSlope] at h
  simpa only [neg_div] using h

theorem final {a : ℤ} {n : ℕ} (h : C.output a n) :
    AnalyticAt ℂ C.solution 7 ∧
    ‖100*C.solution 7 - a/(10:ℂ)^n‖ ≤ 1/(10:ℝ)^n := by
  have h7 : C.centre 112 = 7 := by norm_num [centre,Row.centre,C.index,Fin.val_ofNat]
  have ha := C.at_centre 112 (by decide)
  rw [← h7, ha.2.1]
  refine ⟨ha.1,?_⟩
  let v := start (C.row 112)
  let e := ((C.bud 112).radius:ℝ)/scale
  have he : 1/2+e ≤ ‖(point v).1‖ := by
    rw [qnorm]
    simpa [e,v] using (Rat.cast_le (K := ℝ)).mpr h.1
  have hb : 1600*e + |100/(v.1:ℝ)^2 - a/(10:ℝ)^n| ≤ 1/(10:ℝ)^n := by
    simpa [e,v] using (Rat.cast_le (K := ℝ)).mpr h.2
  have hu := C.centre_close 112
  have hl := poleValue_lipschitz (by norm_num : (0:ℝ)<1/2)
    (poleCoord_lower hu he) ((le_add_of_nonneg_right (by unfold e; positivity)).trans he)
  have hd : ‖poleValue (C.w 112 (C.centre 112)) - poleValue (point v)‖ ≤ 16*e := by
    apply hl.trans
    norm_num
    gcongr
  have hr : ‖100*poleValue (point v) - a/(10:ℂ)^n‖ = |100/(v.1:ℝ)^2 - a/(10:ℝ)^n| := by
    have heq : 100*poleValue (point v) - a/(10:ℂ)^n =
        ((100/(v.1:ℝ)^2 - a/(10:ℝ)^n:ℝ):ℂ) := by
      simp [poleValue,point,div_eq_mul_inv]
    rw [heq, Complex.norm_real,Real.norm_eq_abs]
  apply (norm_sub_le_norm_sub_add_norm_sub _ (100*poleValue (point v)) _).trans
  rw [← mul_sub,norm_mul,hr,show ‖(100:ℂ)‖=100 by norm_num]
  linarith

theorem digits {a : ℤ} {n : ℕ} (h : C.output a n) : PainleveDigits a n := by
  have hC : (10:ℂ) ≠ 0 := by norm_num
  have hab : (10:ℂ)^5*(1/100000) = 1 := by norm_num
  let s := C.atlas.glue
  have hsub : ∀ z ∈ painleveBox, (10:ℂ)*z ∈ C.U :=
    fun z hz ↦ C.covers ⟨z,hz,rfl⟩
  have h0 := hsub 0 (by norm_num [painleveBox])
  have h7 := hsub (7/10) (by norm_num [painleveBox])
  obtain ⟨ha,hv,hp⟩ := C.initial
  obtain ⟨hf,he⟩ := C.final h
  refine ⟨_,scaleSec hC hab s,fun z hz ↦ hsub z hz, ?_, ?_, ?_, ?_, ?_, ?_⟩
  · rw [scaleSec_regular_iff hC hab s h0, mul_zero]; exact ha
  · rw [scaleSec_value hC hab s h0, mul_zero]
    change 10^2*C.solution 0 = _
    rw [hv]; norm_num
  · have hd := scaleSec_iteratedDeriv hC hab s h0 1
    rw [iteratedDeriv_one,mul_zero,iteratedDeriv_one] at hd
    rw [hd]; change 10^(1+2)*deriv C.solution 0 = _
    rw [hp]; norm_num
  · rw [scaleSec_pole_count hC hab s hsub]; exact C.count
  · rw [scaleSec_regular_iff hC hab s h7,show (10:ℂ)*(7/10)=7 by norm_num]; exact hf
  · rw [scaleSec_value hC hab s h7,show (10:ℂ)*(7/10)=7 by norm_num,
        show (10:ℂ)^2=100 by norm_num]
    exact he

end PadeTaylor.Validated.PIBox.Certificate
