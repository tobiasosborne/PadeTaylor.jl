module

public import PadeTaylor.Validated.TritronqueeCompare
public import PadeTaylor.Validated.TritronqueeDisc

/-! # The rightmost real pole of the tritronquée from its asymptotic condition -/

@[expose] public section
open Set Filter
open scoped Topology
noncomputable section

namespace PadeTaylor.Validated.Tritronquee
open Laurent RealRow

theorem digits_of_certificate {Y V : ℤ} {a : Negative} {l b : Laurent}
    (ho : TritronqueeOrigin Y V)
    (disc : ∀ u, Tritronquee u → ∀ z : ℂ, ‖z‖ ≤ 1/4 → AnalyticAt ℂ u z)
    (ha : a.check = true) (hs : a.start Y V)
    (h₁ : 10^47 < alternate a.p) (h₂ : 4*alternate a.q < -3*10^47)
    (hl : l.good a (-1)) (hcl : l.check = true)
    (hb : b.good a 1) (hcb : b.check = true) :
    TritronqueeDigits := by
  intro u H
  refine ⟨fun z _ hz ↦ disc u H z (hz.trans (by norm_num)),?_⟩
  obtain ⟨hr,hy,hv⟩ := Negative.arc ho ha hs H
  have hp : 0 < y u (-3/2) := by
    have h : (10:ℝ)^47 < (alternate a.p:ℝ) := by exact_mod_cast h₁
    have hx := (abs_le.mp hy).1
    norm_num only [D,Nat.cast_pow,Nat.cast_ofNat] at hx
    linarith
  have hn : v u (-3/2) < 0 := by
    have h : 4*(alternate a.q:ℝ) < -3*10^47 := by exact_mod_cast h₂
    have hx := (abs_le.mp hv).2
    norm_num only [D,Nat.cast_pow,Nat.cast_ofNat] at hx
    linarith
  let L := -(3/2+l.r)
  let R := -(3/2+b.r)
  have lr : L < R := by norm_num [L,R,r,hl.2.1,hb.2.1,N]
  have rb : R < -3/2 := by unfold R; linarith [(size hb).1]
  have lower {x : ℝ} (hx : L < x) (hx' : x ≤ -3/2) (hs' : ∀ s ∈ Icc x (-3/2), reg u s) :
      0 < y u x ∧ 1 ≤ (x-L)^2*(y u x + 1/2) := by
    have ht : l.time x ∈ Ioc (0:ℝ) 1 := by
      unfold time
      unfold L at hx
      exact ⟨div_pos (by linarith) (size hl).1,
        (div_le_iff₀ (size hl).1).mpr (by linarith)⟩
    obtain ⟨h,hh⟩ := positive hl hcl ht
    have le := compare H hl hcl hy hv hp hn hx hx' hs'
    norm_num at le
    have eq : l.r*l.time x = x-L := by
      unfold L time
      rw [mul_div_cancel₀ _ (size hl).1.ne']
      ring
    rw [eq] at h
    refine ⟨by linarith,?_⟩
    rw [mul_comm, ← div_le_iff₀ (sq_pos_of_pos (sub_pos.mpr hx))]
    linarith
  -- Regularity down to L would force 1 ≤ 0 by the lower Laurent barrier.
  have ne : (Icc L (-3/2) ∩ {x | reg u x}ᶜ).Nonempty := by
    by_contra he
    have ha' (x) (hx : x ∈ Icc L (-3/2)) : reg u x := by
      by_contra bad
      exact he ⟨x,hx,bad⟩
    have lim : Tendsto (fun x ↦ (x-L)^2*(y u x+1/2)) (𝓝[>] L) (𝓝 ((L-L)^2*(y u L+1/2))) :=
      (((continuousAt_id.sub continuousAt_const).pow 2).mul
        ((dy (ha' L ⟨le_rfl, (lr.trans rb).le⟩)).continuousAt.add continuousAt_const)).continuousWithinAt
    have hz : 1 ≤ (L-L)^2*(y u L+1/2) := by
      apply ge_of_tendsto lim
      filter_upwards [self_mem_nhdsWithin,
        mem_nhdsWithin_of_mem_nhds (ge_mem_nhds (lr.trans rb))] with x hx hx'
      exact (lower hx hx' (fun s hs' ↦ ha' s ⟨le_trans (le_of_lt hx) hs'.1,hs'.2⟩)).2
    norm_num at hz
  have closed : IsClosed {x | reg u x}ᶜ :=
    ((isOpen_analyticAt ℂ u).preimage Complex.continuous_ofReal).isClosed_compl
  obtain ⟨p,⟨⟨hpl,hpr⟩,bad⟩,hmax⟩ :=
    (isCompact_Icc.inter_right closed).exists_isMaxOn ne continuousOn_id
  change ¬reg u p at bad
  have right (x : ℝ) (hx : p < x) : reg u x := by
    by_cases h : -3/2 ≤ x
    · exact hr x h
    by_contra h'
    exact hx.not_ge (show x ≤ p from hmax ⟨⟨hpl.trans hx.le,le_of_not_ge h⟩,h'⟩)
  -- A pole before the upper barrier (coming from the right) would be locally bounded.
  have pR : p ≤ R := by
    by_contra! h
    have pb : p < -3/2 := lt_of_le_of_ne hpr fun e ↦ bad (hr p e.ge)
    have ht : b.time p ∈ Ioc (0:ℝ) 1 := by
      unfold R at h
      exact ⟨div_pos (by linarith) (size hb).1,(div_le_iff₀ (size hb).1).mpr (by linarith)⟩
    have ct : ContinuousAt b.time p :=
      (continuousAt_id.add continuousAt_const).div_const _
    have cm : ContinuousAt (b.Y ∘ b.time) p := (dY hcb (size hb).1 ht).continuousAt.comp ct
    apply bad
    refine H.regular_limit (hasDerivAt_id' p) one_ne_zero cm ?_
    have hf : ∀ᶠ x in 𝓝[>] p, reg u x ∧ |y u x| ≤ (b.Y ∘ b.time) x := by
      filter_upwards [self_mem_nhdsWithin,mem_nhdsWithin_of_mem_nhds (ge_mem_nhds pb)] with x hx hx'
      change p < x at hx
      have ha' : ∀ s ∈ Icc x (-3/2), reg u s := fun s hs' ↦ right s (hx.trans_le hs'.1)
      refine ⟨right x hx,?_⟩
      rw [abs_of_pos (lower (hpl.trans_lt hx) hx' ha').1,Function.comp_apply]
      simpa using compare H hb hcb hy hv hp hn (h.trans hx) hx' ha'
    exact hf.frequently.filter_mono nhdsWithin_le_nhds
  refine ⟨p,(H.regular p).resolve_left bad,?_,right⟩
  norm_num [L,R,r,hl.2.1,hb.2.1,N] at hpl pR
  rw [abs_le]
  constructor <;> linarith

end PadeTaylor.Validated.Tritronquee
