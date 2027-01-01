module

public import PadeTaylor.Validated.PainleveZeros
import Mathlib.Tactic.NormNum

/-! # Exact pole count on the whole closed rectangle -/

@[expose] public section

open Metric
noncomputable section

namespace PadeTaylor.Validated.PIBox.Certificate

def strip := (fun z : ℂ ↦ 10*z) '' painleveBox

theorem strip_iff (z : ℂ) : z ∈ strip ↔ 0 ≤ z.re ∧ z.re ≤ 7 ∧ |z.im| ≤ 1/1000 := by
  constructor
  · rintro ⟨x, ⟨h0,h1,h2⟩, rfl⟩
    simp [Complex.mul_re,Complex.mul_im]
    all_goals constructor <;> try linarith
    all_goals constructor <;> linarith
  · rintro ⟨h0,h1,h2⟩
    refine ⟨z/10, ?_, by ring⟩
    simp [painleveBox,abs_div]
    all_goals constructor <;> try linarith
    all_goals constructor <;> linarith

variable (C : Certificate)

theorem centre_re (i : Index) : (C.centre i).re = (i.val:ℝ)/16 := by
  simp [centre,Row.centre,C.index]

theorem nearest {z : ℂ} (hz : z ∈ strip) :
    ∃ i : Index, dist z (C.centre i) ≤ 13/400 := by
  obtain ⟨a,b,c⟩ := (strip_iff z).mp hz
  let k := ⌊16*z.re+1/2⌋₊
  have h : (k:ℝ) ≤ 16*z.re+1/2 := Nat.floor_le (by linarith)
  have g : 16*z.re+1/2 < (k:ℝ)+1 := Nat.lt_floor_add_one _
  have hk : k < 113 := by exact_mod_cast (show (k:ℝ)<113 by linarith)
  refine ⟨⟨k,hk⟩,?_⟩
  rw [dist_eq_norm]
  apply (Complex.norm_le_abs_re_add_abs_im _).trans
  rw [Complex.sub_re,Complex.sub_im,C.centre_re]
  simp only [centre,Row.centre,Complex.div_ofNat_im,Complex.natCast_im,zero_div,sub_zero]
  apply (add_le_add (show |z.re - (k:ℝ)/16| ≤ 1/32 by rw [abs_le]; constructor <;> linarith) c).trans
  norm_num

theorem covers {t : ℂ} (h : t ∈ strip) : t ∈ C.U := by
  obtain ⟨i,hi⟩ := C.nearest h
  exact C.mem i t (show dist t (C.centre i)<1/8 by linarith)

theorem one (i : Index) (hi : hot i) :
    ∃ z, |z.re - (i.val:ℝ)/16| ≤ 3/100 ∧
      (z ∈ strip ∧ meromorphicOrderAt C.solution z < 0) ∧
      ∀ t ∈ C.openDisc i, meromorphicOrderAt C.solution t < 0 → t = z := by
  obtain ⟨z,hz,him,hq,hu⟩ := C.isolate i hi
  have hr := Complex.abs_re_le_norm (z-C.centre i)
  rw [Complex.sub_re,C.centre_re,← dist_eq_norm] at hr
  have hd : z ∈ C.openDisc i := show dist z (C.centre i)<1/8 by linarith
  refine ⟨z,hr.trans hz,⟨(strip_iff z).mpr ⟨?_,?_,him⟩,(C.pole i hd).mpr hq⟩,
    fun t ht h ↦ hu t ht ((C.pole i ht).mp h)⟩
  all_goals
    have hh := abs_le.mp (hr.trans hz)
    rcases hi with h|h|h <;> rw [h] at hh <;> norm_num at hh <;> linarith

theorem count : {t ∈ strip | meromorphicOrderAt C.solution t < 0}.ncard = 3 := by
  obtain ⟨x,hx,ax,ux⟩ := C.one 19 (by decide)
  obtain ⟨y,hy,ay,uy⟩ := C.one 58 (by decide)
  obtain ⟨z,hz,az,uz⟩ := C.one 97 (by decide)
  norm_num [Fin.val_ofNat,abs_le] at hx hy hz
  refine Set.ncard_eq_three.mpr ⟨x,y,z,?_,?_,?_,?_⟩
  · rintro rfl; linarith
  · rintro rfl; linarith
  · rintro rfl; linarith
  ext t
  simp only [Set.mem_setOf,Set.mem_insert_iff,Set.mem_singleton_iff]
  constructor
  · rintro ⟨ht,hp⟩
    obtain ⟨i,hi⟩ := C.nearest ht
    have hd : t ∈ C.openDisc i := show dist t (C.centre i)<1/8 by linarith
    have hh : hot i := by
      by_contra hn
      exact C.cold i hn hi ((C.pole i hd).mp hp)
    rcases hh with h|h|h
    · have he : i=19 := Fin.ext h
      subst i
      exact Or.inl (ux t hd hp)
    · have he : i=58 := Fin.ext h
      subst i
      exact Or.inr (Or.inl (uy t hd hp))
    · have he : i=97 := Fin.ext h
      subst i
      exact Or.inr (Or.inr (uz t hd hp))
  · rintro (rfl|rfl|rfl)
    · exact ax
    · exact ay
    · exact az

end PadeTaylor.Validated.PIBox.Certificate
