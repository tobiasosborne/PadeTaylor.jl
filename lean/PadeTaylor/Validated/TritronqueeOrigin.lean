module

public import PadeTaylor.Validated.TritronqueeLink

/-! # The real tritronquée from infinity down to zero -/

@[expose] public section
noncomputable section

namespace PadeTaylor.Validated

def TritronqueeOrigin (Y V : ℤ) : Prop :=
  ∀ u : ℂ → ℂ, Tritronquee u →
    (∀ x : ℝ, 0 ≤ x → AnalyticAt ℂ u x) ∧
    ‖u 0 - Y / (10:ℂ)^50‖ ≤ 1/(10:ℝ)^50 ∧
    ‖deriv u 0 - V / (10:ℂ)^50‖ ≤ 1/(10:ℝ)^50

namespace Tritronquee.RealRow

variable {u : ℂ → ℂ} {c : RealRow} {Y V : ℤ}

def first (c : RealRow) (Y V : ℤ) : Prop :=
  c.k = 49 ∧ |c.p.sum-Y*10^32| ≤ 10^32 ∧ |8*c.q.sum-3*V*10^32| ≤ 3*10^32

instance (c : RealRow) (Y V : ℤ) : Decidable (c.first Y V) := by unfold first; infer_instance

def last (c : RealRow) (Y V : ℤ) : Prop :=
  c.k = 0 ∧ 2*|alternate c.p-Y*10^36| ≤ 10^36 ∧ 2*|8*alternate c.q-3*V*10^36| ≤ 3*10^36

instance (c : RealRow) (Y V : ℤ) : Decidable (c.last Y V) := by unfold last; infer_instance

theorem start (H : Tritronquee u) (h : TritronqueeGerm Y V) (hg : c.good)
    (hi : c.first Y V) : c.right u := by
  obtain ⟨hr,hy,hv⟩ := h u H
  have ha := hr (75/2) le_rfl
  rw [show (75:ℂ)/2 = ((75/2:ℝ):ℂ) by norm_num,H.y_real ha,
      show (Y:ℂ)/10^54 = ((Y/(10:ℝ)^54:ℝ):ℂ) by push_cast; rfl,
      ← Complex.ofReal_sub,Complex.norm_real,Real.norm_eq_abs] at hy
  rw [show (75:ℂ)/2 = ((75/2:ℝ):ℂ) by norm_num,H.v_real ha,
      show (V:ℂ)/10^54 = ((V/(10:ℝ)^54:ℝ):ℂ) by push_cast; rfl,
      ← Complex.ofReal_sub,Complex.norm_real,Real.norm_eq_abs] at hv
  have hz : c.z 1 = 75/2 := by norm_num [z,hi.1]
  have hR : c.radius 1 = 103/10^54 := by norm_num [radius,hi.1]
  have hp : |(c.p.sum:ℝ)-Y*10^32| ≤ 10^32 := by exact_mod_cast hi.2.1
  have hq : |8*(c.q.sum:ℝ)-3*V*10^32| ≤ 3*10^32 := by exact_mod_cast hi.2.2
  have hs : |y u (75/2) - c.m 1| ≤ 2/10^54 := by
    rw [m,val_one,abs_le]
    rw [abs_le] at hy hp
    simp only [D,Nat.cast_pow,Nat.cast_ofNat]
    constructor <;> linarith
  have ht : |v u (75/2) - c.w 1| ≤ 2/10^54 := by
    rw [w,val_one,abs_le]
    rw [abs_le] at hv hq
    simp only [D,Nat.cast_pow,Nat.cast_ofNat]
    constructor <;> linarith
  have hm := (size hg (t := 1) (by norm_num)).2.2.2.2
  have hu := mul_le_mul_of_nonneg_right (abs_le.mp hm).1 (sq_nonneg (y u (75/2)-c.m 1))
  have hs' := pow_le_pow_left₀ (abs_nonneg _) hs 2
  have ht' := pow_le_pow_left₀ (abs_nonneg _) ht 2
  rw [sq_abs] at hs' ht'
  unfold right energy
  rw [hz,hR]
  exact ⟨hr,by linarith⟩

theorem finish (h : ∀ u, Tritronquee u → c.left u) (hg : c.good) (ho : c.last Y V) :
    TritronqueeOrigin Y V := by
  intro u H
  obtain ⟨hr,he⟩ := h u H
  have hz : c.z (-1) = 0 := by norm_num [z,ho.1]
  have hR : c.radius (-1) = 301/10^54 := by norm_num [radius,ho.1]
  obtain ⟨hm,_,hb,_⟩ := size hg (t := -1) (by norm_num)
  have ⟨hy,hv⟩ := ellipse hm hb.le he
  rw [hz] at hr
  rw [hz,hR,m,val_neg_one] at hy
  rw [hz,hR,w,val_neg_one] at hv
  have hp : 2*|(alternate c.p:ℝ)-Y*10^36| ≤ 10^36 := by exact_mod_cast ho.2.1
  have hq : 2*|8*(alternate c.q:ℝ)-3*V*10^36| ≤ 3*10^36 := by exact_mod_cast ho.2.2
  have hy' := H.y_real (hr 0 le_rfl)
  have hv' := H.v_real (hr 0 le_rfl)
  rw [Complex.ofReal_zero] at hy' hv'
  rw [abs_le] at hy hv
  simp only [D,Nat.cast_pow,Nat.cast_ofNat] at hy hv
  refine ⟨hr,?_,?_⟩
  · rw [hy',show (Y:ℂ)/10^50 = ((Y/(10:ℝ)^50:ℝ):ℂ) by push_cast; rfl,
      ← Complex.ofReal_sub,Complex.norm_real,Real.norm_eq_abs,abs_le]
    have h₁ := le_abs_self ((alternate c.p:ℝ)-Y*10^36)
    have h₂ := neg_le_abs ((alternate c.p:ℝ)-Y*10^36)
    constructor <;> linarith
  · rw [hv',show (V:ℂ)/10^50 = ((V/(10:ℝ)^50:ℝ):ℂ) by push_cast; rfl,
      ← Complex.ofReal_sub,Complex.norm_real,Real.norm_eq_abs,abs_le]
    have h₁ := le_abs_self (8*(alternate c.q:ℝ)-3*V*10^36)
    have h₂ := neg_le_abs (8*(alternate c.q:ℝ)-3*V*10^36)
    constructor <;> linarith

end Tritronquee.RealRow
end PadeTaylor.Validated
