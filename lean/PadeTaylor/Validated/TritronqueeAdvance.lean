module

public import PadeTaylor.Validated.TritronqueeOscillators
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring

/-! # A continuation criterion that includes the terminal point -/

@[expose] public section
open Complex Filter Set
open scoped Topology
noncomputable section
namespace PadeTaylor.Validated.Tritronquee.Boutroux

variable {b : Scale} {u : ℂ → ℂ} {t : ℂ}

def major (b : Scale) (t : ℂ) (B : ℝ) :=
  ‖R b t‖ * (1 + (B + ‖4/(25*U t^3)‖) / ‖U t‖)

theorem major_le {B : ℝ} (h : ‖E b u t‖ ≤ B) :
    ‖u (Z b t)‖ ≤ major b t B := by
  have hd : ‖D b u t‖ ≤ B := (le_max_left _ _).trans h
  have hh : ‖H b u t‖ ≤ B + ‖4/(25*U t^3)‖ := by
    unfold D at hd
    linarith [norm_sub_norm_le (H b u t) (4/(25*U t^3))]
  have e : u (Z b t) = -R b t * (1 + H b u t/U t) := by
    have := Une t
    have := Rne b t
    unfold H
    field_simp
    ring
  rw [e,norm_mul,norm_neg]
  refine mul_le_mul_of_nonneg_left ((norm_add_le _ _).trans ?_) (norm_nonneg _)
  rw [norm_one,norm_div]
  exact add_le_add_right (div_le_div_of_nonneg_right hh (norm_nonneg _)) _

def safe (b : Scale) (u : ℂ → ℂ) (t : ℂ) (B : ℝ) :=
  reg b u t ∧ ‖E b u t‖ ≤ B

variable {γ : ℝ → ℂ} {B : ℝ → ℝ} {a c : ℝ}

theorem safe_closed (h : Tritronquee u)
    (hγ : ∀ x ∈ Icc a c, ContinuousAt γ x)
    (hB : ∀ x ∈ Icc a c, ContinuousAt B x)
    (ht : ∀ x ∈ Icc a c, γ x ∈ slitPlane) :
    IsClosed ({x | safe b u (γ x) (B x)} ∩ Icc a c) := by
  rw [isClosed_iff_frequently]
  intro x hf
  have hx := isClosed_Icc.mem_of_frequently_of_tendsto
    (hf.mono fun _ e ↦ e.2) tendsto_id
  have hU := (dU (ht x hx)).continuousAt.comp (hγ x hx)
  have hR := (dR b (ht x hx)).continuousAt.comp (hγ x hx)
  have hZ := (dZ b (ht x hx)).continuousAt.comp (hγ x hx)
  have hr : reg b u (γ x) := by
    rcases h.regular (Z b (γ x)) with ha | pole
    · exact ha
    by_contra hn
    have hi := (tendsto_norm_cobounded_atTop.comp
      (tendsto_cobounded_of_meromorphicOrderAt_neg pole)).eventually
        (eventually_gt_atTop (major b (γ x) (B x)+1))
    rw [eventually_nhdsWithin_iff] at hi
    have M : ContinuousAt (fun y ↦ major b (γ y) (B y)) x := by
      have h0 := Une (γ x)
      refine hR.norm.mul (continuousAt_const.add
        (((hB x hx).add (continuousAt_const.div (continuousAt_const.mul (hU.pow 3))
          ?_).norm).div hU.norm ?_))
      · exact mul_ne_zero (by norm_num) (pow_ne_zero _ h0)
      · exact norm_ne_zero_iff.mpr h0
    have lo := M.eventually (gt_mem_nhds (show major b (γ x) (B x) <
      major b (γ x) (B x)+1 by linarith))
    obtain ⟨y, ⟨⟨hy,he⟩,_⟩, hbig,hsmall⟩ :=
      (hf.and_eventually ((hZ.eventually hi).and lo)).exists
    have ne : Z b (γ y) ≠ Z b (γ x) := by
      intro e
      unfold reg at hy
      rw [e] at hy
      exact hn hy
    exact (hbig ne).not_ge ((major_le he).trans hsmall.le)
  refine ⟨⟨hr,?_⟩,hx⟩
  exact le_of_tendsto_of_tendsto_of_frequently
    (((dE h (ht x hx) hr).continuousAt.comp (hγ x hx)).norm.tendsto)
    (hB x hx).tendsto (hf.mono fun _ e ↦ e.1.2)

theorem advance (h : Tritronquee u) 
    (hγ : ∀ x ∈ Icc a c, ContinuousAt γ x)
    (hB : ∀ x ∈ Icc a c, ContinuousAt B x)
    (ht : ∀ x ∈ Icc a c, γ x ∈ slitPlane)
    (start : safe b u (γ a) (B a))
    (step : ∀ x ∈ Ico a c, (∀ y ∈ Icc a x, safe b u (γ y) (B y)) →
      ‖E b u (γ x)‖ < B x) :
    ∀ x ∈ Icc a c, safe b u (γ x) (B x) := by
  apply IsClosed.Icc_subset_of_forall_mem_nhdsGT_of_Icc_subset
    (safe_closed h hγ hB ht) start
  intro x hx hs
  have w := Ico_subset_Icc_self hx
  have hr := (hs (right_mem_Icc.mpr hx.1)).1
  have lt := step x hx (fun _ hy ↦ hs hy)
  apply mem_nhdsWithin_of_mem_nhds
  have hr' := ((dZ b (ht x w)).continuousAt.comp (hγ x w)).eventually hr.eventually_analyticAt
  have hE := ((dE h (ht x w) hr).continuousAt.comp (hγ x w)).norm
  filter_upwards [hr', hE.eventually_lt (hB x w) lt] with y hy he
  exact ⟨hy,he.le⟩

/-- Scalar supersolution for a path of speed at most one. A loose cap
keeps the stopped interval closed. Only the moving boundary needs the
strict derivative inequality. -/
theorem fence (h : Tritronquee u) {v : ℂ} (hv : ‖v‖ ≤ 1) {C : ℝ} {dB : ℝ → ℝ}
    (hac : a ≤ c)
    (hγ : ∀ x ∈ Icc a c, HasDerivAt γ v x)
    (hB : ∀ x ∈ Icc a c, HasDerivAt B (dB x) x)
    (ht : ∀ x ∈ Icc a c, γ x ∈ slitPlane)
    (cap : ∀ x ∈ Icc a c, B x < C)
    (start : safe b u (γ a) (B a))
    (ineq : ∀ x ∈ Icc a c, ‖E b u (γ x)‖ = B x → ‖F b u (γ x)‖ < dB x) :
    safe b u (γ c) (B c) := by
  have bound (x : ℝ) (hx : x ∈ Icc a c) (hs : ∀ y ∈ Icc a x, safe b u (γ y) C) :
      ‖E b u (γ x)‖ ≤ B x := by
    have sub : Icc a x ⊆ Icc a c := fun _ hy ↦ ⟨hy.1,hy.2.trans hx.2⟩
    have de (y : ℝ) (hy : y ∈ Icc a x) :
        HasDerivAt (fun z ↦ E b u (γ z)) (v • F b u (γ y)) y :=
      (dE h (ht y (sub hy)) (hs y hy).1).scomp y (hγ y (sub hy))
    refine image_norm_le_of_norm_deriv_right_lt_deriv_boundary'
      (fun y hy ↦ (de y hy).continuousAt.continuousWithinAt)
      (fun y hy ↦ (de y (Ico_subset_Icc_self hy)).hasDerivWithinAt)
      start.2 (fun y hy ↦ (hB y (sub hy)).continuousAt.continuousWithinAt)
      (fun y hy ↦ (hB y (sub (Ico_subset_Icc_self hy))).hasDerivWithinAt)
      ?_ (right_mem_Icc.mpr hx.1)
    intro y hy he
    rw [norm_smul]
    exact (mul_le_of_le_one_left (norm_nonneg _) hv).trans_lt
      (ineq y (sub (Ico_subset_Icc_self hy)) he)
  have path := advance (b := b) (B := fun _ ↦ C) h
    (fun x hx ↦ (hγ x hx).continuousAt) (fun _ _ ↦ continuousAt_const) ht
    ⟨start.1,start.2.trans (cap a (left_mem_Icc.mpr hac)).le⟩
    (fun x hx hs ↦ (bound x (Ico_subset_Icc_self hx) hs).trans_lt
      (cap x (Ico_subset_Icc_self hx)))
  have hc := right_mem_Icc.mpr hac
  exact ⟨(path c hc).1,bound c hc path⟩

end PadeTaylor.Validated.Tritronquee.Boutroux
