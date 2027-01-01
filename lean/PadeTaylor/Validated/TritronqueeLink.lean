module

public import PadeTaylor.Validated.TritronqueeStep
import Mathlib.Tactic.FieldSimp

/-! # Joining energy enclosures without restarting the radius at each step -/

@[expose] public section
open Set
noncomputable section

namespace PadeTaylor.Validated.Tritronquee.RealRow

private theorem sq_jump {x m n : ℝ} (hm : |x-m| ≤ 301/10^54)
    (h : |m-n| ≤ 1/10^62) : |(x-n)^2-(x-m)^2| ≤ 1/10^112 := by
  rw [show (x-n)^2-(x-m)^2 = (m-n)*((x-m)+(x-m)+(m-n)) by ring, abs_mul]
  have h₁ : |(x-m)+(x-m)+(m-n)| ≤ 1/10^50 := by
    rw [abs_le] at *
    constructor <;> linarith
  exact (mul_le_mul h h₁ (abs_nonneg _) (by norm_num)).trans (by norm_num)

private theorem jump {x y m w n v R : ℝ} (hm : 1 ≤ -12*m)
    (hr : 0 < R) (hr' : R ≤ 301/10^54) (hn : |n| ≤ 3)
    (h : |m-n| ≤ 1/10^62) (h' : |w-v| ≤ 1/10^62)
    (he : (y-w)^2 - 12*m*(x-m)^2 - R^2 ≤ 0) :
    (y-v)^2 - 12*n*(x-n)^2 - (R+2/10^54)^2 ≤ 0 := by
  have ⟨hx,hy⟩ := ellipse hm hr.le he
  have ha := sq_jump (hx.trans hr') h
  have hb := sq_jump (hy.trans hr') h'
  have hu : |(x-m)^2| ≤ 1/10^102 := by
    rw [abs_pow]
    exact (pow_le_pow_left₀ (abs_nonneg _) (hx.trans hr') 2).trans (by norm_num)
  have hc := mul_le_mul hn ha (abs_nonneg _) (by norm_num)
  have hd := mul_le_mul h hu (abs_nonneg _) (by norm_num)
  rw [← abs_mul,abs_le] at hc hd
  rw [abs_le] at hb
  linarith

variable {u : ℂ → ℂ} {c d : RealRow}

def right (c : RealRow) (u : ℂ → ℂ) : Prop :=
  (∀ x ≥ c.z 1, reg u x) ∧ energy u c.z c.m c.w c.radius 1 ≤ 0

def left (c : RealRow) (u : ℂ → ℂ) : Prop :=
  (∀ x ≥ c.z (-1), reg u x) ∧ energy u c.z c.m c.w c.radius (-1) ≤ 0

theorem advance (H : Tritronquee u) (hc : c.check = true) (hg : c.good)
    (h : c.right u) : c.left u := by
  have arc := H.propagate (fun _ ht ↦ tube hc hg ht) ⟨h.1 _ le_rfl,h.2⟩
  refine ⟨?_,(arc (-1) ⟨le_rfl,by norm_num⟩).2⟩
  intro x hx
  by_cases he : c.z 1 ≤ x
  · exact h.1 x he
  let t := 8*x/3 - 2*c.k - 1
  have ht : t ∈ Icc (-1:ℝ) 1 := by
    unfold z at hx he
    unfold t
    constructor <;> linarith
  have eq : c.z t = x := by unfold z t; ring
  exact eq ▸ (arc t ht).1

def next (c d : RealRow) : Prop :=
  c.k = d.k+1 ∧ |alternate c.p - d.p.sum| ≤ 10^23 ∧ |alternate c.q - d.q.sum| ≤ 10^23

instance (c d : RealRow) : Decidable (c.next d) := by unfold next; infer_instance

theorem link (hc : c.good) (hd : d.good) (h : c.next d) (hu : c.left u) : d.right u := by
  have hk : (c.k:ℝ) = d.k+1 := by exact_mod_cast h.1
  have hz : d.z 1 = c.z (-1) := by unfold z; rw [hk]; ring
  have hR : d.radius 1 = c.radius (-1) + 2/10^54 := by unfold radius; rw [hk]; ring
  have hp : |(alternate c.p:ℝ)-d.p.sum| ≤ 10^23 := by exact_mod_cast h.2.1
  have hq : |(alternate c.q:ℝ)-d.q.sum| ≤ 10^23 := by exact_mod_cast h.2.2
  have hm : |c.m (-1)-d.m 1| ≤ 1/10^62 := by
    rw [m,m,val_neg_one,val_one,abs_le]
    rw [abs_le] at hp
    unfold D
    simp only [Nat.cast_pow, Nat.cast_ofNat]
    constructor <;> linarith
  have hw : |c.w (-1)-d.w 1| ≤ 1/10^62 := by
    rw [w,w,val_neg_one,val_one,abs_le]
    rw [abs_le] at hq
    unfold D
    simp only [Nat.cast_pow, Nat.cast_ofNat]
    constructor <;> linarith
  obtain ⟨h₁,_,h₃,h₄,_⟩ := size hc (t := -1) (by norm_num)
  obtain ⟨_,_,_,_,ha⟩ := size hd (t := 1) (by norm_num)
  unfold right energy
  rw [hz,hR]
  exact ⟨hu.1,jump h₁ h₃ h₄ ha hm hw hu.2⟩

end PadeTaylor.Validated.Tritronquee.RealRow
