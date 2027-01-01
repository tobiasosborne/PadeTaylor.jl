module

public import PadeTaylor.Validated.TritronqueePrimitives
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring

/-! # Numerical bounds for the corrected modes on the left -/

@[expose] public section
open Complex Filter Set
open scoped Topology
noncomputable section
namespace PadeTaylor.Validated.Tritronquee.Boutroux

variable {b : Scale} {u : ℂ → ℂ} {t : ℂ}

variable {s : Direction}

def weight (t : ℂ) := (q t)⁻¹
def L (s : Direction) (b : Scale) (u : ℂ → ℂ) (t : ℂ) :=
  N b u t - g t * p s b u t^2
def n (s : Direction) (b : Scale) (u : ℂ → ℂ) (t : ℂ) :=
  Modes.incoming (p s b u t) (m s b u t) (g t)
def P (s : Direction) (b : Scale) (u : ℂ → ℂ) (t : ℂ) :=
  Modes.outgoing (p s b u t) (g t)
def Gn (s : Direction) (b : Scale) (u : ℂ → ℂ) (t : ℂ) :=
  -s.i * L s b u t / 2 + dg t * p s b u t^2 / 6 + s.i * g t * p s b u t * N b u t / 6
def GP (s : Direction) (b : Scale) (u : ℂ → ℂ) (t : ℂ) :=
  s.i * V t (D b u t) / 2 + s.i * g t * p s b u t * n s b u t + s.i * g t * m s b u t^2 / 2
    - dg t * p s b u t^2 / 2 - s.i * g t * p s b u t * L s b u t / 2 +
    2 * g t * dg t * p s b u t^3 / 3 + s.i * g t^2 * p s b u t^2 * N b u t / 2

theorem dn (s : Direction) (h : Tritronquee u) (ht : t ∈ slitPlane) (hr : reg b u t) :
    HasDerivAt (n s b u) (-s.i*n s b u t + Gn s b u t) t := by
  convert Modes.incoming_deriv (dp s h ht hr) (dm s h ht hr) (g_deriv ht) using 1
  · rfl
  · unfold n Gn L
    ring

theorem dP (s : Direction) (h : Tritronquee u) (ht : t ∈ slitPlane) (hr : reg b u t) :
    HasDerivAt (P s b u) (s.i*P s b u t + GP s b u t) t := by
  convert Modes.outgoing_deriv (dp s h ht hr) (g_deriv ht) (N_eq s) using 1
  · rfl
  · unfold P GP L n
    ring

theorem weight_pos (t : ℂ) : 0 < weight t := inv_pos.mpr (q_pos t)

theorem weight_le (hq : 2 ≤ q t) : weight t ≤ 0.5 := by
  rw [weight, inv_le_iff_one_le_mul₀ (q_pos t)]
  linarith

theorem norm_g (t : ℂ) : ‖g t‖ = weight t / 2 := by
  simp only [g,norm_div,norm_mul,norm_one,Complex.norm_ofNat,weight,q]
  ring

theorem norm_dg (t : ℂ) : ‖dg t‖ = weight t^3 / 4 := by
  simp only [dg,norm_div,norm_mul,norm_neg,norm_one,norm_pow,Complex.norm_ofNat,weight,q]
  ring

theorem V_le (hq : 2 ≤ q t) (he : ‖E b u t‖ ≤ 0.1) :
    ‖V t (D b u t)‖ ≤ 0.0517 * weight t^3 := by
  have hd : ‖D b u t‖ ≤ 0.1 := (le_max_left _ _).trans he
  have hw := weight_le hq
  have hp := weight_pos t
  unfold V
  refine (norm_add_le _ _).trans ?_
  simp only [norm_div,norm_mul,norm_pow,Complex.norm_ofNat]
  calc
    _ ≤ 0.1/(4*q t^4) + 392/(625*q t^7) := by unfold q; gcongr
    _ = (0.025*weight t+0.6272*weight t^4)*weight t^3 := by unfold weight; ring
    _ ≤ (0.025*0.5+0.6272*0.5^4)*weight t^3 := by gcongr
    _ = _ := by ring

theorem N_left (hq : 2 ≤ q t) (he : ‖E b u t‖ ≤ 0.1) :
    ‖N b u t‖ ≤ 0.018 * weight t := by
  have hd : ‖D b u t‖ ≤ 0.1 := (le_max_left _ _).trans he
  have hw := weight_le hq
  have hp := weight_pos t
  rw [N_eq upper,p_add_m]
  refine (norm_add_le _ _).trans ?_
  rw [norm_mul,norm_pow,norm_g]
  calc
    _ ≤ 0.0517*weight t^3 + weight t/2 * 0.1^2 := by gcongr; exact V_le hq he
    _ = (0.0517*weight t^2+0.005)*weight t := by ring
    _ ≤ (0.0517*0.5^2+0.005)*weight t := by gcongr
    _ ≤ _ := by gcongr; norm_num

theorem L_le (hq : 2 ≤ q t) (he : ‖E b u t‖ ≤ 0.1)
    (hm : ‖m s b u t‖ ≤ 0.009 * weight t) :
    ‖L s b u t‖ ≤ 0.0268 * weight t^2 := by
  have h := (pm_le s).1.trans he
  have hw := weight_le hq
  have hp := weight_pos t
  have eq : L s b u t = V t (D b u t) + g t * m s b u t * (2*p s b u t + m s b u t) := by
    unfold L
    rw [N_eq s]
    ring
  rw [eq]
  refine (norm_add_le _ _).trans ?_
  rw [norm_mul,norm_mul,norm_g]
  have hi := norm_add_le (2*p s b u t) (m s b u t)
  rw [norm_mul,Complex.norm_ofNat] at hi
  calc
    _ ≤ 0.0517*weight t^3 + weight t/2 * (0.009*weight t) * (2*0.1+0.009*weight t) := by
      gcongr
      · exact V_le hq he
      · exact hi.trans (by gcongr)
    _ = (0.0517*weight t + 0.009/2*(0.2+0.009*weight t))*weight t^2 := by ring
    _ ≤ (0.0517*0.5 + 0.009/2*(0.2+0.009*0.5))*weight t^2 := by gcongr
    _ ≤ _ := by gcongr; norm_num

theorem Gn_le (hq : 2 ≤ q t) (he : ‖E b u t‖ ≤ 0.1)
    (hm : ‖m s b u t‖ ≤ 0.009 * weight t) :
    ‖Gn s b u t‖ ≤ 0.0145 * weight t^2 := by
  have h := (pm_le s).1.trans he
  have hw := weight_le hq
  have hp := weight_pos t
  have hl := L_le hq he hm
  have hn := N_left hq he
  unfold Gn
  refine (norm_add_le _ _).trans ((add_le_add_left (norm_add_le _ _) _).trans ?_)
  simp only [norm_div,norm_mul,norm_neg,norm_pow,s.unit,one_mul,norm_g,norm_dg,
    Complex.norm_ofNat]
  calc
    _ ≤ 0.0268*weight t^2/2 + weight t^3/4*0.1^2/6 +
        weight t/2*0.1*(0.018*weight t)/6 := by gcongr
    _ = (0.0268/2 + weight t/4*0.1^2/6 + 0.1*0.018/12)*weight t^2 := by ring
    _ ≤ (0.0268/2 + 0.5/4*0.1^2/6 + 0.1*0.018/12)*weight t^2 := by gcongr
    _ ≤ _ := by gcongr; norm_num

theorem corr_le (hq : 2 ≤ q t) (he : ‖E b u t‖ ≤ 0.1) :
    ‖P s b u t - p s b u t‖ ≤ 0.0013 := by
  have h := (pm_le s).1.trans he
  have hw := weight_le hq
  have eq : P s b u t - p s b u t = -(g t * p s b u t^2 / 2) + g t^2 * p s b u t^3 / 3 := by
    unfold P Modes.outgoing
    ring
  rw [eq]
  refine (norm_add_le _ _).trans ?_
  simp only [norm_div,norm_mul,norm_neg,norm_pow,norm_g,Complex.norm_ofNat]
  have hp := weight_pos t
  refine le_trans (b := 0.5/2*0.1^2/2+(0.5/2)^2*0.1^3/3) ?_ (by norm_num)
  gcongr

private theorem seven (a b c d e f g : ℂ) :
    ‖a+b+c-d-e+f+g‖ ≤ ‖a‖+‖b‖+‖c‖+‖d‖+‖e‖+‖f‖+‖g‖ := by
  linarith only [norm_add_le a b,norm_add_le (a+b) c,norm_sub_le (a+b+c) d,
    norm_sub_le (a+b+c-d) e,norm_add_le (a+b+c-d-e) f,norm_add_le (a+b+c-d-e+f) g]

set_option maxHeartbeats 600000 in
theorem GP_le (hq : 2 ≤ q t) (he : ‖E b u t‖ ≤ 0.1)
    (hm : ‖m s b u t‖ ≤ 0.009 * weight t)
    (hn : ‖n s b u t‖ ≤ 0.0145 * weight t^2) :
    ‖GP s b u t‖ ≤ 0.029 * weight t^3 := by
  have h := (pm_le s).1.trans he
  have hw := weight_le hq
  have hp := weight_pos t
  have hl := L_le hq he hm
  have hN := N_left hq he
  have hv := V_le hq he
  unfold GP
  refine (seven _ _ _ _ _ _ _).trans ?_
  simp only [norm_div,norm_mul,norm_pow,s.unit,one_mul,norm_g,norm_dg,
    Complex.norm_ofNat]
  let a := weight t
  calc
    _ ≤ 0.0517*a^3/2 + a/2*0.1*(0.0145*a^2) + a/2*(0.009*a)^2/2 +
        a^3/4*0.1^2/2 + a/2*0.1*(0.0268*a^2)/2 + 2*(a/2)*(a^3/4)*0.1^3/3 +
        (a/2)^2*0.1^2*(0.018*a)/2 := by unfold a; gcongr
    _ = (0.0517/2 + 0.05*0.0145 + 0.009^2/4 + 0.01/8 + 0.025*0.0268 +
        a*0.001/12 + 0.01*0.018/8)*a^3 := by ring
    _ ≤ (0.0517/2 + 0.05*0.0145 + 0.009^2/4 + 0.01/8 + 0.025*0.0268 +
        0.5*0.001/12 + 0.01*0.018/8)*a^3 := by unfold a; gcongr
    _ ≤ _ := by unfold a; gcongr; norm_num

end PadeTaylor.Validated.Tritronquee.Boutroux
