module

public import PadeTaylor.Validated.TritronqueeBracket
import Mathlib.Analysis.Calculus.Deriv.MeanValue

/-! # Backward comparison up to the earlier of two possible blow-ups -/

@[expose] public section
open Set Filter
open scoped Topology
noncomputable section

namespace PadeTaylor.Validated.Tritronquee
open RealRow

/-- A positive gap with negative slope at the right endpoint persists to
the left when the gap is convex wherever it is nonnegative. -/
theorem gap {a b : ℝ} {f g : ℝ → ℝ} (hab : a ≤ b)
    (df : ∀ t ∈ Icc a b, HasDerivAt f (g t) t)
    (dg : ∀ t ∈ Icc a b, 0 ≤ f t → ∃ d ≥ 0, HasDerivAt g d t)
    (hf : 0 < f b) (hg : g b < 0) : 0 ≤ f a := by
  let S := {t | 0 ≤ f t}
  have main : IsClosed (S ∩ Icc a b) := by
    rw [isClosed_iff_frequently]
    intro t h
    have ht : t ∈ Icc a b := isClosed_iff_frequently.mp isClosed_Icc t (h.mono fun _ hy ↦ hy.2)
    exact ⟨isClosed_Ici.mem_of_frequently_of_tendsto
      (h.mono fun _ hy ↦ hy.1) (df t ht).continuousAt,ht⟩
  have closed : IsClosed (S ∩ @Icc ℝᵒᵈ _ b a) := by
    convert main using 1
    ext x
    exact and_congr_right fun _ ↦ and_comm
  suffices hh : @Icc ℝᵒᵈ _ b a ⊆ S from hh ⟨hab,le_rfl⟩
  apply IsClosed.Icc_subset_of_forall_mem_nhdsGT_of_Icc_subset (α := ℝᵒᵈ) closed hf.le
  intro t ht hs
  change ℝ at t
  have sub : Icc t b ⊆ Icc a b := Icc_subset_Icc_left ht.2.le
  have end₁ : t ∈ Icc t b := ⟨le_rfl,ht.1⟩
  have end₂ : b ∈ Icc t b := ⟨ht.1,le_rfl⟩
  have md (x) (hx : x ∈ Icc t b) : ∃ d ≥ 0, HasDerivAt g d x :=
    dg x (sub hx) (hs ⟨hx.2,hx.1⟩)
  have mg : MonotoneOn g (Icc t b) := by
    apply monotoneOn_of_deriv_nonneg (convex_Icc _ _)
    · intro x hx
      obtain ⟨_,_,hd⟩ := md x hx
      exact hd.continuousAt.continuousWithinAt
    · intro x hx
      obtain ⟨_,_,hd⟩ := md x (interior_subset hx)
      exact hd.differentiableAt.differentiableWithinAt
    · intro x hx
      obtain ⟨_,hn,hd⟩ := md x (interior_subset hx)
      rwa [hd.deriv]
  have mf : AntitoneOn f (Icc t b) :=
    antitoneOn_of_hasDerivWithinAt_nonpos (convex_Icc _ _)
      (fun x hx ↦ (df x (sub hx)).continuousAt.continuousWithinAt)
      (fun x hx ↦ (df x (sub (interior_subset hx))).hasDerivWithinAt)
      (fun _ hx ↦ (mg (interior_subset hx) end₂ (interior_subset hx).2).trans hg.le)
  have hp := hf.trans_le (mf end₁ end₂ ht.1)
  exact ((df t (sub end₁)).continuousAt.eventually (le_mem_nhds hp)).filter_mono nhdsWithin_le_nhds

namespace Laurent
variable {c : Laurent} {a : Negative} {k : ℤ} {u : ℂ → ℂ}

def time (c : Laurent) (x : ℝ) := (x+(3/2+c.r))/c.r

theorem compare (H : Tritronquee u) (h : c.good a k) (hc : c.check = true)
    (hy : |y u (-3/2)-(alternate a.p:ℝ)/D| ≤ 1/10^39)
    (hv : |v u (-3/2)-4*(alternate a.q:ℝ)/(3*D)| ≤ 1/10^39)
    (hy' : 0 < y u (-3/2)) (hv' : v u (-3/2) < 0)
    {x : ℝ} (hx : -(3/2+c.r) < x) (hb : x ≤ -3/2)
    (ha : ∀ s ∈ Icc x (-3/2), reg u s) :
    0 ≤ k*(c.Y (c.time x)-y u x) := by
  have hr := (size h).1
  have along (s) (hs : s ∈ Icc x (-3/2)) : c.time s ∈ Ioc (0:ℝ) 1 := by
    unfold time
    exact ⟨div_pos (by linarith [hs.1]) hr, (div_le_iff₀ hr).mpr (by linarith [hs.2])⟩
  have dt (s) : HasDerivAt c.time (1/c.r) s :=
    ((hasDerivAt_id' s).add_const (3/2+c.r)).div_const c.r
  have d₁ (s) (hs : s ∈ Icc x (-3/2)) :
      HasDerivAt (c.Y ∘ c.time) (c.V (c.time s)) s := by
    convert (dY hc hr (along s hs)).comp s (dt s) using 1
    field_simp
  have d₂ (s) (hs : s ∈ Icc x (-3/2)) :
      HasDerivAt (c.V ∘ c.time) (6*c.Y (c.time s)^2-s+c.defect (c.time s)) s := by
    convert (dV hc hr (along s hs)).comp s (dt s) using 1
    rw [show c.z (c.time s) = s by unfold z time; field_simp; ring]
    field_simp
  have pos (s) (hs : s ∈ Icc x (-3/2)) : 0 ≤ y u s := by
    have sub : Icc s (-3/2) ⊆ Icc x (-3/2) := Icc_subset_Icc_left hs.1
    exact gap hs.2 (fun t ht ↦ dy (ha t (sub ht)))
      (fun t ht _ ↦ ⟨_, by linarith [sq_nonneg (y u t),ht.2],H.dv (ha t (sub ht))⟩) hy' hv'
  have eq : c.time (-3/2) = 1 := by unfold time; field_simp; ring
  obtain ⟨st,sv⟩ := start h hy hv
  apply gap (f := fun s ↦ k*(c.Y (c.time s)-y u s))
    (g := fun s ↦ k*(c.V (c.time s)-v u s)) hb
  · exact fun s hs ↦ ((d₁ s hs).sub (dy (ha s hs))).const_mul (k:ℝ)
  · intro s hs hp
    refine ⟨_,?_,((d₂ s hs).sub (H.dv (ha s hs))).const_mul (k:ℝ)⟩
    have hp' := add_nonneg (positive h hc (along s hs)).2.le (pos s hs)
    linarith [mul_nonneg hp hp',signed h hc (along s hs)]
  · rwa [eq]
  · rw [eq]
    linarith

end Laurent
end PadeTaylor.Validated.Tritronquee
