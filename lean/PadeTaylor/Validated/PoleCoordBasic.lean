module

public import Mathlib.Analysis.Analytic.Constructions
public import Mathlib.Analysis.Complex.Basic
public import Mathlib.Tactic.FieldSimp
public import Mathlib.Tactic.Ring

/-!
# Regular coordinates for a double pole

Write `u = 1/q²` and `u' = -2/q³ - q (a t + a q + 4 q² p)/2`.
The two first order equations in `(q,p)` below are polynomial, even at `q = 0`.
They represent `u'' = 6 u² + a t`. Here `a = 0` is the elliptic equation,
and `a = 1` is Painlevé I. At a regular point either sign of `q` can be used
provided the second coordinate is changed as in `poleSwitch`.
-/

@[expose] public section

noncomputable section
namespace PadeTaylor.Validated

def painleveRHS (a : ℂ) (x : ℂ × (Fin 2 → ℂ)) : ℂ := 6 * (x.2 0) ^ 2 + a * x.1

theorem painleveRHS_analytic (a : ℂ) (x : ℂ × (Fin 2 → ℂ)) :
    AnalyticAt ℂ (painleveRHS a) x :=
  (analyticAt_const.mul ((((ContinuousLinearMap.proj (R := ℂ) (φ := fun _ : Fin 2 ↦ ℂ)
    0).analyticAt _).comp analyticAt_snd).pow 2)).add (analyticAt_const.mul analyticAt_fst)

/-- Polynomial vector field with the positive orientation `q' = 1` at each pole. -/
def poleField (a t : ℂ) (w : ℂ × ℂ) : ℂ × ℂ :=
  let q := w.1
  let p := w.2
  let B := a * t + a * q + 4 * q ^ 2 * p
  (1 + q ^ 4 * B / 4, -q * (a * t + 2 * a * q + 12 * q ^ 2 * p) * B / 16)

theorem poleField_analytic_comp {E : Type*} [NormedAddCommGroup E] [NormedSpace ℂ E]
    {t : E → ℂ} {w : E → ℂ × ℂ} {x : E} (a : ℂ)
    (ht : AnalyticAt ℂ t x) (hw : AnalyticAt ℂ w x) :
    AnalyticAt ℂ (fun z ↦ poleField a (t z) (w z)) x := by
  have hq : AnalyticAt ℂ (fun z ↦ (w z).1) x := analyticAt_fst.comp hw
  have hp : AnalyticAt ℂ (fun z ↦ (w z).2) x := analyticAt_snd.comp hw
  have hB : AnalyticAt ℂ (fun z ↦ a * t z + a * (w z).1 + 4 * (w z).1 ^ 2 * (w z).2) x :=
    ((analyticAt_const.mul ht).add (analyticAt_const.mul hq)).add
      ((analyticAt_const.mul (hq.pow 2)).mul hp)
  exact (analyticAt_const.add ((hq.pow 4).mul hB).div_const).prod
    ((hq.neg.mul (((analyticAt_const.mul ht).add (analyticAt_const.mul hq)).add
      ((analyticAt_const.mul (hq.pow 2)).mul hp))).mul hB).div_const

theorem poleField_analytic (a : ℂ) (x : ℂ × (ℂ × ℂ)) :
    AnalyticAt ℂ (fun z : ℂ × (ℂ × ℂ) ↦ poleField a z.1 z.2) x :=
  poleField_analytic_comp a analyticAt_fst analyticAt_snd

/-- Value of the meromorphic function. The normal form sets the value at a pole to zero. -/
def poleValue (w : ℂ × ℂ) : ℂ := 1 / w.1 ^ 2

/-- Derivative at a regular point. -/
def poleSlope (a t : ℂ) (w : ℂ × ℂ) : ℂ :=
  -2 / w.1 ^ 3 - w.1 * (a * t + a * w.1 + 4 * w.1 ^ 2 * w.2) / 2

/-- Change the sign of the local inverse square root, preserving both initial data. -/
def poleSwitch (a t : ℂ) (w : ℂ × ℂ) : ℂ × ℂ :=
  (-w.1, -2 / w.1 ^ 6 - a * t / (2 * w.1 ^ 2) - w.2)

@[simp] theorem poleSwitch_fst (a t : ℂ) (w : ℂ × ℂ) : (poleSwitch a t w).1 = -w.1 := rfl

@[simp] theorem poleSwitch_involutive (a t : ℂ) (w : ℂ × ℂ) :
    poleSwitch a t (poleSwitch a t w) = w := by
  apply Prod.ext <;> simp only [poleSwitch] <;> ring

@[simp] theorem poleValue_switch (a t : ℂ) (w : ℂ × ℂ) :
    poleValue (poleSwitch a t w) = poleValue w := by simp [poleValue]

theorem poleSlope_switch (a t : ℂ) {w : ℂ × ℂ} (hq : w.1 ≠ 0) :
    poleSlope a t (poleSwitch a t w) = poleSlope a t w := by
  simp only [poleSlope, poleSwitch]
  field_simp
  ring

end PadeTaylor.Validated
