module

public import PadeTaylor.Validated.TritronqueeCorrected
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring

/-! # Exclude poles in the two left quadrants above height four -/

@[expose] public section
open Complex Filter Set
open scoped Topology
noncomputable section
namespace PadeTaylor.Validated.Tritronquee.Boutroux

variable {b : Scale} {u : ℂ → ℂ} {t : ℂ}

variable {s : Direction} {x y w : ℝ}

theorem r_ge (w : ℝ) (hy : 4 ≤ y) : 4 ≤ r y w := by
  nlinarith [r_sq y w, sq_nonneg w, show 0 ≤ r y w from Real.sqrt_nonneg _]

theorem q_ge (s : Direction) (x : ℝ) (hy : 4 ≤ y) : 2 ≤ q (line s x y) := by
  have he := q_sq (line_slit (x := x) (y := y) s (.inr (by linarith)))
  have hn : 4 ≤ ‖line s x y‖ := by
    simpa [across] using (r_ge (-x) hy).trans_eq (norm_across s y (-x)).symm
  nlinarith [q_pos (line s x y)]

private theorem decreasing (s : Direction) (x : ℝ) (hy : 4 ≤ y) {z : ℝ} (hz : y ≤ z) :
    weight (line s x z) ≤ weight (line s x y) := by
  unfold weight
  apply inv_anti₀ (q_pos _)
  · have hn : ‖line s x y‖ ≤ ‖line s x z‖ := by
      apply le_of_sq_le_sq _ (norm_nonneg _)
      rw [line_sq,line_sq]
      have : 0 ≤ y := by linarith
      gcongr
    apply le_of_sq_le_sq _ (q_pos _).le
    rw [q_sq (line_slit s (.inr (by linarith))),q_sq (line_slit s (.inr (by linarith)))]
    exact hn

def column (s : Direction) (b : Scale) (u : ℂ → ℂ) (x : ℝ) :=
  ∀ y ≥ 4, safe b u (line s x y) 0.1

theorem m_bound (h : Tritronquee u) (col : column s b u x) (hy : 4 ≤ y) :
    ‖m s b u (line s x y)‖ ≤ 0.009 * weight (line s x y) := by
  refine incoming_bound (M := 0.1) (G := fun t ↦ -(s.i*N b u t/2)) ?_ ?_ ?_
  · intro z hz
    rw [← sub_eq_add_neg]
    exact dm s h (line_slit s (.inr (by linarith))) (col z (hy.trans hz)).1
  · intro z hz
    exact (pm_le s).2.trans (col z (hy.trans hz)).2
  · intro z hz
    rw [norm_neg,norm_div,norm_mul,s.unit,one_mul,Complex.norm_ofNat]
    have hn := N_left (q_ge s x (hy.trans hz)) (col z (hy.trans hz)).2
    linarith [decreasing s x hy hz]

theorem n_bound (h : Tritronquee u) (col : column s b u x) (hy : 4 ≤ y) :
    ‖n s b u (line s x y)‖ ≤ 0.0145 * weight (line s x y)^2 := by
  refine incoming_bound (M := 1) (G := Gn s b u) ?_ ?_ ?_
  · intro z hz
    exact dn s h (line_slit s (.inr (by linarith))) (col z (hy.trans hz)).1
  · intro z hz
    have he := (col z (hy.trans hz)).2
    have hp := (pm_le s).1.trans he
    have hm := (pm_le s).2.trans he
    have hw := weight_le (q_ge s x (hy.trans hz))
    unfold n Modes.incoming
    refine (norm_add_le _ _).trans ?_
    rw [norm_div,norm_mul,norm_pow,norm_g,Complex.norm_ofNat]
    refine le_trans (b := 0.1 + 0.5/2 * 0.1^2 / 6) ?_ (by norm_num)
    gcongr
  · intro z hz
    refine (Gn_le (q_ge s x (hy.trans hz)) (col z (hy.trans hz)).2
      (m_bound h col (hy.trans hz))).trans ?_
    have := weight_pos (line s x z)
    gcongr
    exact decreasing s x hy hz

private theorem axis (hr : Right b u) (s : Direction) (hy : 4 ≤ y) :
    safe b u (line s 0 y) 0.1 ∧ ‖p s b u (line s 0 y)‖ ≤ 0.0125 := by
  have hq := q_ge s 0 hy
  have hn : 4 ≤ ‖line s 0 y‖ := by
    rw [← q_sq (line_slit s (.inr (by linarith)))]
    nlinarith
  obtain ⟨reg,hp,hm⟩ := hr s 0 y le_rfl (by linarith) hn
  have hi : 0.35/q (line s 0 y)^5 ≤ 0.0125 := by
    refine le_trans (b := 0.35/(2:ℝ)^5) ?_ (by norm_num)
    gcongr
  exact ⟨⟨reg,(E_le s).trans (by linarith)⟩,hp.trans hi⟩

private theorem improved (h : Tritronquee u) (hr : Right b u)
    (hw : 0 ≤ w) (hy : 4 ≤ y)
    (cols : ∀ a ∈ Icc 0 w, column s b u (-a)) :
    safe b u (across s y w) 0.063 := by
  have hs (a : ℝ) : across s y a ∈ slitPlane := line_slit _ (.inr (by linarith))
  have hp (a : ℝ) : 0 < r y a := lt_of_lt_of_le (by norm_num) (r_ge a hy)
  have he (a : ℝ) (ha : a ∈ Icc 0 w) := cols a ha y hy
  have ho := horizontal s.re hw
    (fun a ha ↦ dP s h (hs a) (he a ha).1)
    (fun a ha ↦ west_deriv (hp a) ha.1)
    (fun a ha ↦ by
      have col := cols a ha
      refine (GP_le (q_ge s (-a) hy) (he a ha).2 (m_bound h col hy)
        (n_bound h col hy)).trans ?_
      have hh := west_bound (hp a) ha.1
      rwa [← q_across (hs a),div_eq_mul_inv,← inv_pow] at hh)
  have hw0 : -0.0425 ≤ west y 0 := by
    have hq : 2 ≤ Real.sqrt (r y 0+0) := by
      apply Real.le_sqrt_of_sq_le
      linarith [r_ge 0 hy]
    unfold west
    rw [le_div_iff₀ (by linarith : 0 < Real.sqrt (r y 0+0))]
    linarith
  have hww : west y w ≤ 0 := div_nonpos_of_nonpos_of_nonneg (by norm_num) (Real.sqrt_nonneg _)
  have h0 : ‖p s b u (across s y 0)‖ ≤ 0.0125 := by simpa [across] using (axis hr s hy).2
  have hc (a : ℝ) (ha : a ∈ Icc 0 w) :
      ‖P s b u (across s y a) - p s b u (across s y a)‖ ≤ 0.0013 :=
    corr_le (q_ge s (-a) hy) (he a ha).2
  have h1 := hc 0 (left_mem_Icc.mpr hw)
  have h2 := hc w (right_mem_Icc.mpr hw)
  have hm : ‖m s b u (across s y w)‖ ≤ 0.0045 :=
    (m_bound h (cols w (right_mem_Icc.mpr hw)) hy).trans (by
      linarith [weight_le (q_ge s (-w) hy)])
  refine ⟨(he w (right_mem_Icc.mpr hw)).1, (E_le s).trans ?_⟩
  have e1 := norm_sub_norm_le (P s b u (across s y 0)) (p s b u (across s y 0))
  have e2 := norm_sub_norm_le (p s b u (across s y w)) (P s b u (across s y w))
  rw [norm_sub_rev] at e2
  linarith only [e1,e2,h1,h2,ho,hw0,hww,h0,hm]

private theorem extend (h : Tritronquee u) {a : ℝ} (ha : a ≤ w) (hw : w ≤ a + 0.01)
    (start : ∀ y ≥ 4, safe b u (across s y a) 0.063) :
    column s b u (-w) := by
  intro y hy
  let B := fun z : ℝ ↦ 0.063 + (z-a)
  have dB (z : ℝ) (_ : z ∈ Icc a w) : HasDerivAt B 1 z :=
    ((hasDerivAt_id' z).sub_const a).const_add _
  have small (z : ℝ) (hz : z ∈ Icc a w) : B z < 0.1 := by unfold B; linarith [hz.2]
  have init : safe b u (across s y a) (B a) := by simpa [B] using start y hy
  have hh := fence h (by simp : ‖(-1:ℂ)‖ ≤ 1) ha (fun z _ ↦ dacross s y z)
    dB (fun _ _ ↦ line_slit _ (.inr (by linarith))) small init (by
      intro z hz he
      have e := he.le.trans (small z hz).le
      have hn := N_left (q_ge s (-z) hy) e
      refine F_le.trans_lt ?_
      unfold across at *
      linarith [weight_le (q_ge s (-z) hy)])
  exact ⟨hh.1,hh.2.trans (small _ (right_mem_Icc.mpr ha)).le⟩

/-- Each induction step extends a whole vertical half-line. The length
is independent of the height and of the width already covered. -/
theorem left_of_right (h : Tritronquee u) (hr : Right b u) : Left b u := by
  intro s x y hx hy
  have all (k : ℕ) : ∀ a ∈ Icc (0:ℝ) (k*0.01), column s b u (-a) := by
    induction k with
    | zero =>
      intro a ha z hz
      have ea : a = 0 := by simpa using ha
      simpa [ea] using (axis hr s hz).1
    | succ k ih =>
      intro a ha
      rcases le_total a (k*0.01) with h1 | h1
      · exact ih a ⟨ha.1,h1⟩
      have h2 : a ≤ k*0.01+0.01 := by push_cast at ha; linarith [ha.2]
      exact extend h h1 h2 (fun z hz ↦ improved h hr (by positivity) hz ih)
  obtain ⟨k,hk⟩ := exists_nat_gt (-100*x)
  have cols : ∀ a ∈ Icc (0:ℝ) (-x), column s b u (-a) :=
    fun a ha ↦ all k a ⟨ha.1,by linarith [ha.2]⟩
  simpa [across] using improved h hr (neg_nonneg.mpr hx) hy cols

end PadeTaylor.Validated.Tritronquee.Boutroux
