module

public import PadeTaylor.Validated.TritronqueeGerm
import Mathlib.Tactic.FieldSimp

/-! # A real energy step between the certified tail and the origin -/

@[expose] public section
open Set Polynomial
noncomputable section

namespace PadeTaylor.Validated.Tritronquee
open Packed

def alternate : List ℤ → ℤ
  | [] => 0
  | a :: as => a - alternate as

theorem val_neg_one (cs : List ℤ) : val (poly cs) (-1) = (alternate cs : ℝ) := by
  induction cs with
  | nil => simp [poly,val,alternate]
  | cons c cs ih =>
    unfold val at ih ⊢
    simp only [poly,eval₂_add,eval₂_C,eval₂_mul,eval₂_X,ih]
    simp [alternate, sub_eq_add_neg]

structure RealRow where
  k : ℕ
  p : List ℤ
  q : List ℤ

namespace RealRow
abbrev D : ℕ := 10^86
abbrev b : ℕ := 2^1240

variable (c : RealRow)

def z (t : ℝ) := 3*(2*c.k+1+t)/8
def m (t : ℝ) := val (poly c.p) t / D
def w (t : ℝ) := 8*val (poly c.q) t / (3*D)
def radius (t : ℝ) := (300-4*c.k-t)/10^54

def check : Bool :=
  let p := Pack.jet (B := b) c.p
  let q := Pack.jet (B := b) c.q
  let d : Pack b := .C D
  (p.2 - q.1).check 0 &&
    (Pack.C 512*d*q.2 - Pack.C 432*p.1^2 +
      Pack.C 27*d^2*(Pack.C (2*c.k+1) + Pack.X)).check (10^110)

def good : Prop :=
  c.k < 50 ∧ (Pack.ofList (B := b) c.p).weight ≤ 3*D ∧
  12*(c.p.headD 0 + ((Pack.ofList (B := b) c.p.tail).weight:ℤ)) ≤ -(D:ℤ) ∧
  c.q.headD 0 + ((Pack.ofList (B := b) c.q.tail).weight:ℤ) ≤ 0

instance : Decidable c.good := by unfold good; infer_instance

variable {c} {t : ℝ}

theorem correct (hc : c.check = true) (ht : |t| ≤ 1) :
    val (derivative (poly c.p)) t = val (poly c.q) t ∧
    |512*(D:ℝ)*val (derivative (poly c.q)) t - 432*val (poly c.p) t^2 +
      27*(D:ℝ)^2*(2*c.k+1+t)| ≤ 10^110 := by
  have p := Represents.jet (B := b) c.p
  have q := Represents.jet (B := b) c.q
  have d := Represents.C (B := b) D
  have r := ((((Represents.C 512).mul d).mul q.2).sub ((Represents.C 432).mul (p.1.pow 2))).add
    (((Represents.C 27).mul (d.pow 2)).mul ((Represents.C (2*c.k+1)).add Represents.X))
  simp only [check, Bool.and_eq_true] at hc
  have h := val_zero (p.2.sub q.1) hc.1 ht
  have g := (val_bound _ ht).trans (Nat.cast_le.mpr (r.mass_le hc.2))
  constructor
  · simpa [val,sub_eq_zero] using h
  · norm_num [val,eval₂_pow,D] at g ⊢
    exact g

theorem upper (cs : List ℤ) (ht : |t| ≤ 1) :
    val (poly cs) t ≤ ((cs.headD 0 + ((Pack.ofList (B := b) cs.tail).weight:ℤ) : ℤ) : ℝ) := by
  cases cs with
  | nil => simp [val,poly,List.headD]
  | cons a cs =>
    have h := (val_bound (poly cs) ht).trans (Nat.cast_le.mpr (Represents.ofList (B := b) cs).weight)
    have h' : t * val (poly cs) t ≤ ((Pack.ofList (B := b) cs).weight:ℝ) := (le_abs_self (t * val (poly cs) t)).trans (by
      rw [abs_mul]
      exact (mul_le_of_le_one_left (abs_nonneg _) ht).trans h)
    unfold val at h' ⊢
    simp only [poly,eval₂_add,eval₂_C,eval₂_mul,eval₂_X]
    simpa [List.headD] using h'

theorem size (hg : c.good) (ht : |t| ≤ 1) :
    1 ≤ -12*c.m t ∧ c.w t ≤ 0 ∧ 0 < c.radius t ∧
      c.radius t ≤ 301/10^54 ∧ |c.m t| ≤ 3 := by
  obtain ⟨hk,hp,hm,hw⟩ := hg
  have hk' : (c.k:ℝ) < 50 := by exact_mod_cast hk
  have hm' : 12*(((c.p.headD 0 + ((Pack.ofList (B := b) c.p.tail).weight:ℤ) : ℤ):ℝ))
      ≤ -(D:ℝ) := by exact_mod_cast hm
  have hw' : (((c.q.headD 0 + ((Pack.ofList (B := b) c.q.tail).weight:ℤ) : ℤ):ℝ))
      ≤ 0 := by exact_mod_cast hw
  have hm₀ := upper c.p ht
  have hw₀ := upper c.q ht
  have hs := (val_bound (poly c.p) ht).trans
    (Nat.cast_le.mpr ((Represents.ofList (B := b) c.p).weight.trans hp))
  have hd : (0:ℝ) < D := by norm_num [D]
  obtain ⟨ha,hb⟩ := abs_le.mp ht
  refine ⟨?_,?_,?_,?_,?_⟩
  · unfold m; field_simp; linarith
  · unfold w; field_simp; linarith
  · unfold radius; linarith
  · unfold radius; linarith [Nat.cast_nonneg (α := ℝ) c.k]
  · rw [m,abs_div,abs_of_pos hd,div_le_iff₀ hd]
    simpa using hs

theorem tube (hc : c.check = true) (hg : c.good) (ht : t ∈ Icc (-1:ℝ) 1) :
    TubeAt c.z c.m c.w c.radius t := by
  have ha := abs_le.mpr ht
  obtain ⟨h₁,h₂,h₃,h₄,_⟩ := size hg ha
  obtain ⟨eq,h⟩ := correct hc ha
  let R := 512*(D:ℝ)*val (derivative (poly c.q)) t - 432*val (poly c.p) t^2 +
    27*(D:ℝ)^2*(2*c.k+1+t)
  have hd : (0:ℝ) < D := by norm_num [D]
  refine ⟨⟨h₁,h₂,h₃⟩,3/8,R/(192*(D:ℝ)^2),-1/10^54,3,by norm_num,by norm_num,by linarith,
      ?_,?_,?_,?_,?_⟩
  · unfold z
    convert (((hasDerivAt_id' t).const_add (2*(c.k:ℝ)+1)).const_mul 3).div_const 8 using 1
    norm_num
  · unfold m w
    convert (val_deriv (poly c.p) t).div_const (D:ℝ) using 1
    rw [eq]
    ring
  · unfold m w z
    convert ((val_deriv (poly c.q) t).const_mul 8).div_const (3*(D:ℝ)) using 1
    unfold R
    field_simp
    ring
  · unfold radius
    convert ((hasDerivAt_id' t).const_sub (300-4*(c.k:ℝ))).div_const (10^54) using 1
  · have hR : |R| ≤ 10^110 := h
    rw [abs_div,abs_of_pos (by positivity : 0 < 192*(D:ℝ)^2)]
    have he := pow_le_pow_left₀ h₃.le h₄ 2
    unfold D
    linarith

end RealRow
end PadeTaylor.Validated.Tritronquee
