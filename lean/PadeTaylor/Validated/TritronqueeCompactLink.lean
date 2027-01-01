module

public import PadeTaylor.Validated.TritronqueeCompactRow
public import PadeTaylor.Validated.TritronqueeOrigin
import Mathlib.Analysis.Calculus.Deriv.Star

/-! # Exact transfer between neighbouring discs and their reflections -/

@[expose] public section
open Polynomial Complex
open scoped ComplexConjugate
noncomputable section

namespace PadeTaylor.Validated.Tritronquee.Compact
open Packed

theorem Trial.reflect {P Q W : ℂ → ℂ} {c : ℂ} (h : Trial c P Q W) :
    Trial (conj c) (conj ∘ P ∘ conj) (conj ∘ Q ∘ conj) (conj ∘ W ∘ conj) := by
  constructor
  · intro w
    simpa [map_ofNat] using (h.dp (conj w)).conj_conj
  · intro w
    simpa [map_ofNat] using (h.dq (conj w)).conj_conj
  · intro w hw
    simpa using h.small (conj w) (by simpa)
  · intro w hw
    have hh := h.residual (conj w) (by simpa)
    rw [← Complex.norm_conj] at hh
    simpa [map_ofNat] using hh

def radius (n : ℕ) : ℝ := 10^n/10^37

def Close (u : ℂ → ℂ) (z p q : ℂ) (n : ℕ) : Prop :=
  AnalyticAt ℂ u z ∧ ‖err u z p q‖ ≤ radius n

def Both (u : ℂ → ℂ) (z p q : ℂ) (n : ℕ) : Prop :=
  Close u z p q n ∧ Close u (conj z) (conj p) (conj q) n

theorem extend {u P Q W : ℂ → ℂ} {c : ℂ} {n : ℕ} (H : Tritronquee u)
    (h : Trial c P Q W) (h0 : Close u c (P 0) (Q 0) n) (hn : n ≤ 30)
    (w : ℂ) (hw : ‖w‖ ≤ 1) : Close u (c+w/4) (P w) (Q w) (n+1) := by
  have ht : 8*(radius n + tol) ≤ radius (n+1) := by
    unfold radius tol
    rw [pow_succ (10:ℝ) n]
    norm_num
    linarith [one_le_pow₀ (by norm_num : (1:ℝ) ≤ 10) (n := n)]
  have he : radius (n+1) < 1 := by
    unfold radius
    rw [div_lt_iff₀ (by norm_num),one_mul]
    exact pow_lt_pow_right₀ (by norm_num) (by omega)
  have hh := step H h h0.1 h0.2 (ht.trans_lt he) hw
  exact ⟨hh.1, hh.2.trans ht⟩

namespace Row

abbrev G := ℤ × ℤ
def embed (s : G) : ℂ := s.1+I*s.2

def horner (s : G) : List ℤ → G
  | [] => (0,0)
  | a :: xs =>
    let b := horner s xs
    (a+s.1*b.1-s.2*b.2,s.1*b.2+s.2*b.1)

def atStep (s : G) (x y : List ℤ) : G :=
  let a := horner s x
  let b := horner s y
  (a.1-b.2,a.2+b.1)

theorem horner_eq (s : G) (xs : List ℤ) :
    embed (horner s xs) = val xs (embed s) := by
  induction xs with
  | nil => simp [embed,horner,val,poly]
  | cons a xs ih =>
    rw [show val (a::xs) (embed s) = a + embed s * val xs (embed s) by simp only [val,poly,eval₂_add,eval₂_C,eval₂_mul,eval₂_X,Int.coe_castRingHom],← ih]
    simp only [horner,embed]
    push_cast
    ring_nf
    simp [Complex.I_sq]
    <;> ring

theorem eval_eq (s : G) (x y : List ℤ) :
    val x (embed s)+I*val y (embed s) = embed (atStep s x y) := by
  rw [← horner_eq, ← horner_eq]
  simp only [atStep,embed]
  push_cast
  ring_nf
  simp [Complex.I_sq]
  ring

def start (r : Row) (Y V : ℤ) : Prop :=
  r.i = 0 ∧ r.j = 0 ∧ r.x.headD 0 = Y*10^10 ∧ r.y.headD 0 = 0 ∧
  r.v.headD 0 = V*10^10 ∧ r.w.headD 0 = 0

def link (r s : Row) : Prop :=
  let a := (s.i-r.i,s.j-r.j)
  |a.1| + |a.2| ≤ 1 ∧ atStep a r.x r.y = (s.x.headD 0,s.y.headD 0) ∧
    atStep a r.v r.w = (s.v.headD 0,s.w.headD 0)

instance (r : Row) (Y V : ℤ) : Decidable (r.start Y V) := by unfold start; infer_instance
instance (r s : Row) : Decidable (r.link s) := by unfold link; dsimp; infer_instance

def valid (r : Row) (n : ℕ) : Prop :=
  ∀ u, Tritronquee u → ∀ w : ℂ, ‖w‖ ≤ 1 →
    Both u (pt r.i r.j + w/4) (r.P w) (r.Q w) n

theorem advance {r : Row} {n : ℕ} (hc : r.check = true) (hn : n ≤ 30)
    (a : ∀ u, Tritronquee u → Both u (pt r.i r.j) (r.P 0) (r.Q 0) n) :
    r.valid (n+1) := by
  intro u H w hw
  obtain ⟨h,h'⟩ := a u H
  refine ⟨extend H (sound _ hc) h hn w hw, ?_⟩
  have b := extend H (sound _ hc).reflect (by simpa using h') hn (conj w) (by simpa)
  simpa [map_ofNat] using b

theorem root {r : Row} {Y V : ℤ} (h : TritronqueeOrigin Y V)
    (hc : r.check = true) (h0 : r.start Y V) : r.valid 1 := by
  apply advance (n := 0) hc (by decide)
  intro u H
  obtain ⟨ha,hp,hq⟩ := h u H
  obtain ⟨hi,hj,hx,hy,hv,hw⟩ := h0
  have p : r.P 0 = Y/(10:ℂ)^50 := by
    simp only [P,val,Packed.eval_zero_poly,hx,hy]
    norm_num [D]
    <;> ring
  have q : r.Q 0 = V/(10:ℂ)^50 := by
    simp only [Q,val,Packed.eval_zero_poly,hv,hw]
    norm_num [D]
    <;> ring
  have hz : Close u 0 (Y/(10:ℂ)^50) (V/(10:ℂ)^50) 0 := by
    refine ⟨by simpa using ha 0 le_rfl, max_le ?_ ?_⟩
    · exact hp.trans (by norm_num [radius])
    · change ‖(deriv u 0-V/(10:ℂ)^50)/8‖ ≤ radius 0
      rw [norm_div,show ‖(8:ℂ)‖ = 8 by norm_num]
      unfold radius
      linarith
  simpa [Both,p,q,pt,hi,hj,map_ofNat] using hz

theorem next {r s : Row} {n : ℕ} (h : r.valid n) (hc : s.check = true)
    (ha : r.link s) (hn : n ≤ 30) : s.valid (n+1) := by
  apply advance hc hn
  intro u H
  let a : G := (s.i-r.i,s.j-r.j)
  obtain ⟨hs,hp,hq⟩ := ha
  have small : ‖embed a‖ ≤ 1 := by
    refine (norm_add_le _ _).trans ?_
    rw [norm_mul,Complex.norm_I,one_mul,Complex.norm_intCast,Complex.norm_intCast,
      ← Int.cast_abs,← Int.cast_abs,← Int.cast_add]
    exact_mod_cast hs
  have he : pt r.i r.j + embed a / 4 = pt s.i s.j := by
    simp only [pt,embed,a]
    push_cast
    ring
  have p : r.P (embed a) = s.P 0 := by
    rw [P,eval_eq,show atStep a r.x r.y = _ from hp]
    simp only [P,val,embed,Packed.eval_zero_poly]
  have q : r.Q (embed a) = s.Q 0 := by
    rw [Q,eval_eq,show atStep a r.v r.w = _ from hq]
    simp only [Q,val,embed,Packed.eval_zero_poly]
  simpa only [he,p,q] using h u H (embed a) small

end Row
end PadeTaylor.Validated.Tritronquee.Compact
