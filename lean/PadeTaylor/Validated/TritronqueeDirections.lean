module

public import PadeTaylor.Validated.TritronqueeDescent
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring
import Mathlib.Analysis.SpecialFunctions.Pow.Real

/-! # Reaching every direction strictly inside the sector -/

@[expose] public section
open Complex Filter Set
open scoped Topology
noncomputable section
namespace PadeTaylor.Validated.Tritronquee.Boutroux

variable {b : Scale} {u : ℂ → ℂ} {t : ℂ}

def line (s : Direction) (x y : ℝ) : ℂ := x + s.i*y

theorem line_re (s : Direction) (x y : ℝ) : (line s x y).re = x := by
  simp [line,s.re]

theorem line_sq (s : Direction) (x y : ℝ) : ‖line s x y‖^2 = x^2 + y^2 := by
  have hs := congrArg Complex.re s.sq
  simp [sq,s.re] at hs
  rw [Complex.sq_norm,Complex.normSq_apply,line_re]
  simp only [line,add_im,ofReal_im,mul_im,ofReal_re,zero_add,mul_zero]
  linear_combination y^2 * hs

theorem line_slit (s : Direction) {x y : ℝ} (h : 0 < x ∨ 0 < y) :
    line s x y ∈ slitPlane := by
  rw [mem_slitPlane_iff,line_re]
  rcases h with hx | hy
  · exact Or.inl hx
  right
  have hi : s.i.im ≠ 0 := by
    intro he
    have e : s.i = 0 := by apply Complex.ext <;> simp [s.re,he]
    simpa [e] using s.unit
  simpa [line] using mul_ne_zero hi hy.ne'

theorem line_x (s : Direction) (x y : ℝ) : HasDerivAt (fun z ↦ line s z y) 1 x := by
  simpa [line] using (hasDerivAt_id' x).ofReal_comp.add_const (s.i*y)

theorem line_y (s : Direction) (x y : ℝ) : HasDerivAt (line s x) s.i y := by
  unfold line
  simpa only [mul_one,Complex.ofReal_one] using ((hasDerivAt_id' y).ofReal_comp.const_mul s.i).const_add (x:ℂ)

def upper : Direction := ⟨I,I_sq,norm_I,I_re⟩
def lower : Direction := ⟨-I,by rw [neg_sq,I_sq],by simp,by simp⟩

theorem on_line (t : ℂ) : ∃ s : Direction, line s t.re |t.im| = t := by
  rcases le_total 0 t.im with h | h
  · refine ⟨upper,?_⟩
    rw [abs_of_nonneg h]
    apply Complex.ext <;> simp [line,upper]
  · refine ⟨lower,?_⟩
    rw [abs_of_nonpos h]
    apply Complex.ext <;> simp [line,lower]

def scale : Scale where
  a := (25/6912 : ℝ) ^ ((5:ℝ)⁻¹)
  pos := Real.rpow_pos_of_pos (by norm_num) _
  fifth := by simpa using Real.rpow_inv_natCast_pow (x := 25/6912) (n := 5) (by norm_num) (by decide)

theorem preimage (b : Scale) {z : ℂ} (hz : 4 < ‖z‖) (ha : |z.arg| < 4*Real.pi/5) :
    ∃ t ∈ slitPlane, Z b t = z ∧ 10 < ‖t‖ := by
  have h0 : z ≠ 0 := norm_pos_iff.mp (by linarith)
  have hc : 0 < 6*b.a^2 := by have := b.pos; positivity
  let v : ℂ := 5*(log z - (Real.log (6*b.a^2) : ℂ))/4
  have hv : -Real.pi < v.im ∧ v.im < Real.pi := by
    obtain ⟨h1,h2⟩ := abs_lt.mp ha
    norm_num [v,Complex.log_im]
    constructor <;> linarith
  have hl := Complex.log_exp hv.1 hv.2.le
  have ht : exp v ∈ slitPlane := by
    apply mem_slitPlane_iff_arg.mpr
    refine ⟨?_,exp_ne_zero _⟩
    rw [← Complex.log_im,hl]
    exact hv.2.ne
  have ez : Z b (exp v) = z := by
    unfold Z R
    rw [hl,mul_pow,← Complex.exp_natCast_mul]
    have he : (2:ℕ) * (2*v/5) = log z - (Real.log (6*b.a^2) : ℂ) := by
      unfold v
      push_cast
      ring
    rw [he,Complex.exp_sub,Complex.exp_log h0,← Complex.ofReal_exp,Real.exp_log hc]
    push_cast
    have ha' := Complex.ofReal_ne_zero.mpr b.pos.ne'
    field_simp
  refine ⟨exp v,ht,ez,?_⟩
  have ee : z^5 = 6^5 * (25/6912)^2 * exp v ^ 4 := by
    rw [← ez,Z,mul_pow,← pow_mul, Nat.mul_comm 2 5,pow_mul,Rfive]
    conv_rhs => rhs; rw [← Usq ht]
    ring
  have en := congrArg norm ee
  simp only [norm_pow,norm_mul,norm_div,Complex.norm_ofNat] at en
  by_contra! h
  have hz5 : (4:ℝ)^5 < ‖z‖^5 := by gcongr
  have ht4 : ‖exp v‖^4 ≤ (10:ℝ)^4 := by gcongr
  linarith

/-- Smallness from the positive ray to the imaginary axis. -/
def Right (b : Scale) (u : ℂ → ℂ) : Prop :=
  ∀ (s : Direction) (x y : ℝ), 0 ≤ x → 0 ≤ y → 4 ≤ ‖line s x y‖ →
    reg b u (line s x y) ∧ ‖p s b u (line s x y)‖ ≤ 0.35/q (line s x y)^5 ∧
      ‖m s b u (line s x y)‖ ≤ 0.35/q (line s x y)^5

/-- The horizontal and incoming estimates on the other side. -/
def Left (b : Scale) (u : ℂ → ℂ) : Prop :=
  ∀ (s : Direction) (x y : ℝ), x ≤ 0 → 4 ≤ y → safe b u (line s x y) 0.063

theorem reach_safe (h : Tritronquee u) (hr : Right b u) (hl : Left b u)
    (ht : t ∈ slitPlane) (hn : 10 < ‖t‖) : safe b u t 14 := by
  obtain ⟨s,e⟩ := on_line t
  rcases le_total 0 t.re with hx | hx
  · rw [← e]
    obtain ⟨h0,hp,hm⟩ := hr s _ _ hx (abs_nonneg _) (by rw [e]; linarith)
    have hq : 1 ≤ q (line s t.re |t.im|) := by
      rw [e]
      nlinarith [q_pos t,q_sq ht]
    have hi : 0.35 / q (line s t.re |t.im|)^5 ≤ 0.35 := by
      exact div_le_self (by norm_num) (one_le_pow₀ hq)
    exact ⟨h0,(E_le s).trans (by linarith)⟩
  rcases le_total 4 |t.im| with hy | hy
  · rw [← e]
    obtain ⟨h0,h1⟩ := hl s _ _ hx hy
    exact ⟨h0,h1.trans (by norm_num)⟩
  have hp := abs_pos.mpr ((mem_slitPlane_iff.mp ht).resolve_left hx.not_gt)
  have hc : 4 - |t.im| ∈ Icc (0:ℝ) 4 := ⟨by linarith, by linarith⟩
  let γ := fun w : ℝ ↦ line s t.re (4-w)
  have hg (w : ℝ) (_ : w ∈ Icc 0 (4-|t.im|)) : HasDerivAt γ (-s.i) w := by
    simpa [γ,Function.comp_def] using
      (line_y s t.re (4-w)).scomp w ((hasDerivAt_id' w).const_sub 4)
  have hs (w : ℝ) (hw : w ∈ Icc 0 (4-|t.im|)) : γ w ∈ slitPlane :=
    line_slit s (.inr (by linarith [hw.2]))
  have hq (w : ℝ) (_ : w ∈ Icc 0 (4-|t.im|)) : 8 ≤ ‖γ w‖ := by
    have e' := line_sq s t.re |t.im|
    rw [e] at e'
    unfold γ
    nlinarith [line_sq s t.re (4-w),sq_nonneg (4-w),norm_nonneg (line s t.re (4-w))]
  have start : safe b u (γ 0) 0.063 := by
    simpa [γ] using hl s _ 4 hx le_rfl
  have r := (descent h (by rw [norm_neg,s.unit]) hc hg hs hq start)
  simpa [γ,e] using r

theorem reach (h : Tritronquee u) (hr : Right b u) (hl : Left b u)
    (ht : t ∈ slitPlane) (hn : 10 < ‖t‖) : reg b u t :=
  (reach_safe h hr hl ht hn).1

theorem sector_of_sides (b : Scale)
    (compact : ∀ u, Tritronquee u → ∀ z : ℂ, ‖z‖ ≤ 4 →
      |z.arg| < 4*Real.pi/5 → AnalyticAt ℂ u z)
    (sides : ∀ u, Tritronquee u → Right b u ∧ Left b u) : TritronqueeSector := by
  intro u h z ha
  rcases le_or_gt ‖z‖ 4 with hz | hz
  · exact compact u h z hz ha
  obtain ⟨t,ht,rfl,hn⟩ := preimage b hz ha
  exact reach h (sides u h).1 (sides u h).2 ht hn

end PadeTaylor.Validated.Tritronquee.Boutroux
