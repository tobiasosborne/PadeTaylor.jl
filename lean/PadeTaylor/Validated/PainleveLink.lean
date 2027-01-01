module

public import PadeTaylor.Validated.PainleveStep
import Mathlib.Tactic.NormNum

/-! # Verified transfer of the full PI state, including coordinate changes -/

@[expose] public section

namespace PadeTaylor.Validated.PIBox

def lipOK (b : Budget) : Prop :=
  let Q : ℚ := b.Q/1000
  let P : ℚ := b.P/1000
  let A : ℚ := 1/100000
  let B := A*8+A*Q+4*Q^2*P
  let D := A*8+2*A*Q+12*Q^2*P
  let LB := A+4*(2*Q*P+Q^2)
  let LD := 2*A+12*(2*Q*P+Q^2)
  max ((Q^4*LB+4*Q^3*B)/4) ((Q*D*LB+(D+Q*LD)*B)/16) ≤ (b.L:ℚ)/2

instance (b : Budget) : Decidable (lipOK b) := by unfold lipOK; infer_instance

theorem lip_sound {b : Budget} (h : lipOK b) :
    poleLipschitz (1/100000) 8 (b.Q/1000) (b.P/1000) ≤ (b.L:ℝ)/2 := by
  unfold lipOK at h
  unfold poleLipschitz
  simpa using (Rat.cast_le (K := ℝ)).mpr h

def half : List ℤ → ℚ
  | [] => 0
  | a::cs => a + half cs / 2

def start (r : Row) : ℚ × ℚ :=
  (r.q.headD 0 / (scale:ℚ), r.p.headD 0 / (scale:ℚ))

def finish (r : Row) : ℚ × ℚ :=
  (half r.q / scale, half r.p / scale)

def gap (x y : ℚ × ℚ) : ℚ := max |x.1 - y.1| |x.2 - y.2|

def change (k : ℕ) (u : ℚ × ℚ) : ℚ × ℚ :=
  (-u.1,-2/u.1^6-(1/100000)*(k/16)/(2*u.1^2)-u.2)

def link (r s : Row) (b c : Budget) (flip : Bool) : Prop :=
  let d : ℚ := if flip then 99/100 else 1/1000
  let x := if flip then change s.k (finish r) else finish r
  let L : ℚ := if flip then 16 else 1
  s.k = r.k+1 ∧ d+b.radius/(scale:ℚ) ≤ |(finish r).1| ∧
  gap (start s) x + L*(b.radius/(scale:ℚ)) ≤ c.input/(scale:ℚ)

instance (r s : Row) (b c : Budget) (f : Bool) : Decidable (link r s b c f) := by
  unfold link; infer_instance

noncomputable section

def point (x : ℚ × ℚ) : ℂ × ℂ := (x.1,x.2)

theorem gap_eq (x y : ℚ × ℚ) : ‖point x - point y‖ = (gap x y:ℝ) := by
  simp only [point, Prod.norm_def, Prod.fst_sub, Prod.snd_sub, ← Rat.cast_sub,
    Complex.norm_ratCast, gap]
  push_cast
  rfl

theorem qnorm (x : ℚ × ℚ) : ‖(point x).1‖ = ((|x.1|:ℚ):ℝ) := by
  simp [point, Complex.norm_ratCast]

theorem switch_eq (r : Row) (x : ℚ × ℚ) :
    poleSwitch (1/100000) r.centre (point x) = point (change r.k x) := by
  simp [poleSwitch, Row.centre, point, change]

open Polynomial in
theorem eval_half (cs : List ℤ) : Row.eval cs (1/2) = (half cs:ℂ) := by
  unfold Row.eval
  induction cs with
  | nil => simp [Packed.poly,half]
  | cons a cs ih =>
    rw [Packed.poly,eval₂_add,eval₂_C,eval₂_mul,eval₂_X,ih,half]
    rw [Int.coe_castRingHom]
    push_cast
    ring

theorem approx_start (r : Row) : r.approx scale 0 = point (start r) := by
  have zero (cs : List ℤ) : Row.eval cs 0 = (cs.headD 0:ℂ) := by
    cases cs <;> simp [Row.eval,Packed.poly,List.headD]
  simp [Row.approx,zero,point,start]

theorem past {r s : Row} (hk : s.k = r.k+1) : s.centre - r.centre = 1/16 := by
  unfold Row.centre
  rw [hk]
  push_cast
  ring

theorem adjacent {r s : Row} (hk : s.k = r.k+1) : s.centre ∈ disc r.centre (1/8) := by
  change dist s.centre r.centre < _
  rw [dist_eq_norm, past hk]
  norm_num

theorem approx_finish {r s : Row} (hk : s.k = r.k+1) :
    r.approxAt s.centre = point (finish r) := by
  unfold Row.approxAt
  rw [past hk, show (1/16:ℂ)/(1/8) = 1/2 by norm_num]
  simp only [Row.approx,eval_half,point,finish]
  push_cast
  rfl

theorem transfer {r s : Row} {b c : Budget} {f : Bool} {w : ℂ → ℂ × ℂ}
    (hw : r.Local b w) (hl : link r s b c f) (hs : s.k ≤ 112) :
    (w s.centre).1 ≠ 0 ∧
    ‖s.approx scale 0 - (if f then poleSwitch (1/100000) s.centre (w s.centre)
      else w s.centre)‖ ≤ (c.input:ℝ)/scale := by
  obtain ⟨hk,hd,hgap⟩ := hl
  have h := hw.2 _ (adjacent hk)
  rw [approx_finish hk] at h
  have hk' : (s.k:ℝ) ≤ 112 := by exact_mod_cast hs
  have ht : ‖s.centre‖ ≤ 8 := by
    rw [Row.centre,norm_div,Complex.norm_natCast]
    norm_num
    linarith
  rw [approx_start]
  cases f
  · have hd' : 1/1000 + (b.radius:ℝ)/scale ≤ ‖(point (finish r)).1‖ := by
      rw [qnorm]; simpa using (Rat.cast_le (K := ℝ)).mpr (show (1:ℚ)/1000 + b.radius/scale ≤ |(finish r).1| from hd)
    refine ⟨norm_pos_iff.mp (lt_of_lt_of_le (by norm_num) (poleCoord_lower h hd')), ?_⟩
    refine (norm_sub_le_norm_sub_add_norm_sub _ (point (finish r)) _).trans ?_
    rw [gap_eq,norm_sub_rev (point (finish r))]
    apply (add_le_add le_rfl h).trans
    have hg : gap (start s) (finish r) + 1*(b.radius/(scale:ℚ)) ≤ c.input/scale := hgap
    rw [one_mul] at hg
    simpa using (Rat.cast_le (K := ℝ)).mpr hg
  · have hd' : 99/100 + (b.radius:ℝ)/scale ≤ ‖(point (finish r)).1‖ := by
      rw [qnorm]; simpa using (Rat.cast_le (K := ℝ)).mpr (show (99:ℚ)/100 + b.radius/scale ≤ |(finish r).1| from hd)
    have hq := poleCoord_lower h hd'
    refine ⟨norm_pos_iff.mp (lt_of_lt_of_le (by norm_num) hq), ?_⟩
    have hq' := (le_add_of_nonneg_right (by positivity : 0 ≤ (b.radius:ℝ)/scale)).trans hd'
    have hsw := poleSwitch_lipschitz (by norm_num : (0:ℝ)<99/100)
      (by norm_num : ‖(1/100000:ℂ)‖ ≤ (1/100000:ℝ)) ht hq' hq
    have hL : poleSwitchLipschitz (1/100000) 8 (99/100) ≤ 16 := by
      norm_num [poleSwitchLipschitz]
    simp only [ite_true] at *
    refine (norm_sub_le_norm_sub_add_norm_sub _ _ _).trans (add_le_add le_rfl hsw |>.trans ?_)
    rw [switch_eq,gap_eq,norm_sub_rev (point (finish r))]
    apply (add_le_add le_rfl (mul_le_mul hL h (norm_nonneg _) (by norm_num))).trans
    simpa using (Rat.cast_le (K := ℝ)).mpr (show gap (start s) (change s.k (finish r)) +
      16*(b.radius/(scale:ℚ)) ≤ c.input/scale from hgap)

end
end PadeTaylor.Validated.PIBox
