module

public import PadeTaylor.Validated.PainleveLink
public import PadeTaylor.Atlas.Gluing
public import PadeTaylor.Validated.PoleCoordCount
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity

/-! # Gluing the PI certificate and locating its three exceptional discs -/

@[expose] public section

namespace PadeTaylor.Validated.PIBox

structure Cell where
  row : Row
  b : Budget

def hot (k : ℕ) : Prop := k = 19 ∨ k = 58 ∨ k = 97
instance (k : ℕ) : Decidable (hot k) := by unfold hot; infer_instance

def Cell.good (c : Cell) (k : ℕ) : Prop :=
  c.row.k = k ∧ c.row.budgets c.b ∧ lipOK c.b ∧
  if hot k then
    c.b.Q ≤ 190 ∧ c.b.P ≤ 650 ∧ |(start c.row).1| ≤ 27/1000 ∧ c.b.radius*1000000 ≤ scale
  else
    26 * Row.mass c.row.q.tail + 100*c.b.radius < 100*(c.row.q.headD 0).natAbs

instance (c : Cell) (k : ℕ) : Decidable (c.good k) := by unfold Cell.good; infer_instance

def Cell.next (c d : Cell) (k : ℕ) : Prop :=
  link c.row d.row c.b d.b (decide (k=38 ∨ k=77))

instance (c d : Cell) (k : ℕ) : Decidable (c.next d k) := by unfold Cell.next; infer_instance

abbrev Index := Fin 113

structure Certificate where
  data : Index → Cell
  verified : ∀ i, (data i).row.checkResidual radix scale limit = true
  good : ∀ i, (data i).good i
  next : ∀ i : Fin 112, (data i.castSucc).next (data i.succ) i
  init : start (data 0).row = (-1,-1)

namespace Certificate
noncomputable section

variable (C : Certificate)
abbrev row (i : Index) := (C.data i).row
abbrev bud (i : Index) := (C.data i).b
abbrev Valid (i : Index) := {w : ℂ → ℂ × ℂ // (C.row i).Local (C.bud i) w}
abbrev openDisc (i : Index) := disc (C.row i).centre (1/8)

theorem index (i : Index) : (C.row i).k = i := (C.good i).1

theorem solve (i : Index) {v : ℂ × ℂ}
    (h : ‖(C.row i).approx scale 0 - v‖ ≤ ((C.bud i).input:ℝ)/scale) :
    ∃ w : C.Valid i, w.val (C.row i).centre = v := by
  obtain ⟨w,hw,hy⟩ := Row.propagate (C.verified i) (C.good i).2.1
    (lip_sound (C.good i).2.2.1) h
  exact ⟨⟨w,hw⟩,hy⟩

theorem first : ∃ w : C.Valid 0, w.val (C.row 0).centre = (-1,-1) := by
  apply C.solve
  rw [approx_start,show start (C.row 0) = _ from C.init]
  simp [point]
  positivity

theorem advance (i : Fin 112) (w : C.Valid i.castSucc) :
    ∃ v : C.Valid i.succ, Matches w.property.1.meroSec v.property.1.meroSec := by
  let f := decide (i.val=38 ∨ i.val=77)
  have hl : link (C.row i.castSucc) (C.row i.succ) (C.bud i.castSucc) (C.bud i.succ) f :=
    C.next i
  obtain ⟨hn,hy⟩ := transfer w.property hl (C.good i.succ).2.1.1
  obtain ⟨v,hv⟩ := C.solve _ hy
  refine ⟨v,w.property.1.matches_step v.property.1 ?_ (adjacent hl.1) ?_ hn ?_⟩
  · exact ((convex_ball _ _).inter (convex_ball _ _)).isPreconnected
  · exact Metric.mem_ball_self (by norm_num)
  · rw [hv]
    split <;> simp

def atIndex : ∀ i, C.Valid i :=
  Fin.induction C.first.choose (fun i w ↦ (C.advance i w).choose)

theorem base : (C.atIndex 0).val (C.row 0).centre = (-1,-1) := by
  simpa [atIndex] using C.first.choose_spec

def part (i : Index) := piece (C.atIndex i).property.1.meroSec

theorem neighbours (i : Fin 112) :
    Matches (C.part i.castSucc).sec (C.part i.succ).sec := by
  change Matches (C.atIndex i.castSucc).property.1.meroSec (C.atIndex i.succ).property.1.meroSec
  unfold atIndex
  rw [Fin.induction_succ]
  exact (C.advance i _).choose_spec

theorem middle {i j k : Index} (h : i ≤ j) (g : j ≤ k) {z : ℂ}
    (a : z ∈ C.openDisc i) (b : z ∈ C.openDisc k) : z ∈ C.openDisc j := by
  change dist z (C.row i).centre < 1/8 at a
  change dist z (C.row k).centre < 1/8 at b
  change dist z (C.row j).centre < 1/8
  have H : (i.val:ℝ) ≤ j.val := by exact_mod_cast h
  have G : (j.val:ℝ) ≤ k.val := by exact_mod_cast g
  simp only [dist_eq_norm, Row.centre, C.index] at a b ⊢
  rw [← sq_lt_sq₀ (norm_nonneg _) (by norm_num : (0:ℝ) ≤ 1/8), Complex.sq_norm,
    Complex.normSq_apply] at a b ⊢
  simp only [Complex.sub_re,Complex.sub_im,Complex.div_ofNat_re,Complex.div_ofNat_im,
    Complex.natCast_re,Complex.natCast_im,zero_div,sub_zero] at a b ⊢
  rcases le_total z.re (j.val/16:ℝ) with h'|h'
  · nlinarith [mul_nonneg (sub_nonneg.mpr G) (sub_nonneg.mpr h')]
  · nlinarith [mul_nonneg (sub_nonneg.mpr H) (sub_nonneg.mpr h')]

theorem forward (i j : Index) (le : i ≤ j) : Matches (C.part i).sec (C.part j).sec := by
  induction j using Fin.induction with
  | zero =>
    have : i = 0 := Fin.ext (Nat.eq_zero_of_le_zero le)
    subst i
    exact fun _ _ _ ↦ rfl
  | succ j ih =>
    by_cases h : i = j.succ
    · subst i; exact fun _ _ _ ↦ rfl
    have hg : i ≤ j.castSucc := Nat.le_of_lt_succ (show i.val < j.val+1 from lt_of_le_of_ne le (fun e ↦ h (Fin.ext e)))
    intro z a b
    have hz := C.middle hg (show j.castSucc ≤ j.succ from Nat.le_succ _) a b
    exact (ih hg z a hz).trans (C.neighbours j z hz b)

def atlas : Atlas (PainleveRule (1/100000)) Index where
  pieces := C.part
  matching i j := (le_total i j).elim (C.forward i j) (fun h ↦ (C.forward j i h).symm)

end
end Certificate
end PadeTaylor.Validated.PIBox
