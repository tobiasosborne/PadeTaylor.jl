module

public import PadeTaylor.Validated.TritronqueeResidual
import Mathlib.Analysis.SpecialFunctions.Sqrt
import Mathlib.Tactic.FieldSimp

/-! # The finite germ determined by the asymptotic condition -/

@[expose] public section
open Filter Set
open scoped Topology
noncomputable section

namespace PadeTaylor.Validated

/-- All solutions specified by the asymptotic condition are regular
on the half-line starting at 75/2. Their Cauchy data there are
enclosed within one unit in the last quoted decimal place. -/
def TritronqueeGerm (Y V : ℤ) : Prop :=
  ∀ u : ℂ → ℂ, Tritronquee u →
    (∀ x : ℝ, 75/2 ≤ x → AnalyticAt ℂ u x) ∧
    ‖u (75/2) - Y / (10:ℂ)^54‖ ≤ 1/(10:ℝ)^54 ∧
    ‖deriv u (75/2) - V / (10:ℂ)^54‖ ≤ 1/(10:ℝ)^54

namespace Tritronquee
variable {u : ℂ → ℂ}

theorem y_real (H : Tritronquee u) {x : ℝ} (h : reg u x) : u x = (y u x : ℂ) := by
  apply Complex.ext <;> simp [y, H.real x h]

theorem v_real (H : Tritronquee u) {x : ℝ} (h : reg u x) : deriv u x = (v u x : ℂ) := by
  apply h.differentiableAt.hasDerivAt.comp_ofReal.unique
  apply (dy h).ofReal_comp.congr_of_eventuallyEq
  filter_upwards [Complex.continuous_ofReal.continuousAt.eventually h.eventually_analyticAt]
    with t ht
  exact H.y_real ht

namespace Expansion
variable {c : Expansion} {b : ℕ}

def rounded (c : Expansion) (Y V : ℤ) : Prop :=
  |(-5:ℤ)*((c.D:ℤ)::c.p).sum * 10^54 - 2*c.D*Y| ≤ (c.D:ℤ) ∧
  |-((c.D:ℤ)::c.q).sum * 10^54 - 30*c.D*V| ≤ 15*(c.D:ℤ)

instance (Y V : ℤ) : Decidable (c.rounded Y V) := by unfold rounded; infer_instance

theorem rounded_at {Y V : ℤ} (hs : c.small b) (h : c.rounded Y V) :
    |c.M (5/2) - Y / (10:ℝ)^54| ≤ 1/(2*10^54) ∧
    |c.W (5/2) - V / (10:ℝ)^54| ≤ 1/(2*10^54) := by
  have hd : (0:ℝ) < c.D := by exact_mod_cast hs.1
  have i : S (5/2) = 1 := by norm_num [S]
  rw [M,W,i,P,Q,val_one,val_one]
  have h₁ : |(-5:ℝ)*(((c.D:ℤ)::c.p).sum:ℝ) * 10^54 - 2*c.D*Y| ≤ (c.D:ℝ) := by
    exact_mod_cast h.1
  have h₂ : |-(((c.D:ℤ)::c.q).sum:ℝ) * 10^54 - 30*c.D*V| ≤ 15*(c.D:ℝ) := by
    exact_mod_cast h.2
  rw [abs_le,abs_le] at *
  constructor <;> constructor <;> field_simp <;> linarith

theorem germ {Y V : ℤ} (hc : c.check b = true) (hs : c.small b) (h : c.rounded Y V) :
    TritronqueeGerm Y V := by
  intro u H
  have t := certified hc hs
  constructor
  · intro x hx
    have hp : 0 ≤ x/6 := by linarith
    have sq := Real.sq_sqrt hp
    have r : 5/2 ≤ Real.sqrt (x/6) := by nlinarith [Real.sqrt_nonneg (x/6)]
    have ureg := (t.from_infinity H r).1
    rwa [show x = ray (Real.sqrt (x/6)) by unfold ray; linarith]
  have hr := t.from_infinity H (le_refl (5/2))
  have sz := t.size _ (le_refl (5/2))
  have he := ellipse (by linarith [sz.2.1] : 1 ≤ -12*c.M (5/2)) sz.2.2.2.1.le hr.2
  have hR : c.radius (5/2) = 2/(5*10^54) := by
    rw [radius,show S (5/2) = 1 by norm_num [S],one_pow]
    norm_num
  have ee : ray (5/2) = 75/2 := by norm_num [ray]
  rw [ee,hR] at he
  rw [ee] at hr
  have compare {x m : ℝ} {a : ℤ} (hx : |x-m| ≤ 2/(5*10^54))
      (hm : |m-a/(10:ℝ)^54| ≤ 1/(2*10^54)) :
      ‖(x:ℂ)-a/(10:ℂ)^54‖ ≤ 1/(10:ℝ)^54 := by
    rw [show (x:ℂ)-a/(10:ℂ)^54 = ((x-a/(10:ℝ)^54 : ℝ) : ℂ) by push_cast; rfl,
      Complex.norm_real,Real.norm_eq_abs,abs_le]
    rw [abs_le] at hx hm
    constructor <;> linarith
  obtain ⟨hy,hv⟩ := rounded_at hs h
  rw [show (75:ℂ)/2 = ((75/2:ℝ):ℂ) by norm_num, H.y_real hr.1, H.v_real hr.1]
  exact ⟨compare he.1 hy,compare he.2 hv⟩

end Expansion
end Tritronquee
end PadeTaylor.Validated
