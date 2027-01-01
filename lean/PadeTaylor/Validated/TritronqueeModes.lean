module

public import PadeTaylor.Validated.TritronqueeSector
import Mathlib.Tactic.Ring

/-! # The two mode corrections in the exterior proof

See scripts/validated/tritronquee_sector.md. After correction the
outgoing equation has no pure quadratic or cubic term in p. -/

@[expose] public section
open Complex
noncomputable section

namespace PadeTaylor.Validated.Tritronquee.Modes

variable {p m g : ℂ → ℂ} {z N V dg : ℂ}

def incoming (p m g : ℂ) := m + g * p^2 / 6
def outgoing (p g : ℂ) := p - g * p^2 / 2 + g^2 * p^3 / 3

theorem incoming_deriv
    (hp : HasDerivAt p (I * p z + I * N / 2) z)
    (hm : HasDerivAt m (-I * m z - I * N / 2) z)
    (hg : HasDerivAt g dg z) :
    HasDerivAt (fun w => incoming (p w) (m w) (g w))
      (-I * incoming (p z) (m z) (g z) - I * (N - g z * p z^2) / 2 +
        dg * p z^2 / 6 + I * g z * p z * N / 6) z := by
  convert hm.add ((hg.mul (hp.pow 2)).div_const 6) using 1
  · rfl
  · unfold incoming
    simp only [Pi.pow_apply]
    ring

theorem outgoing_deriv
    (hp : HasDerivAt p (I * p z + I * N / 2) z)
    (hg : HasDerivAt g dg z)
    (force : N = V * (p z + m z) + g z * (p z + m z)^2) :
    HasDerivAt (fun w => outgoing (p w) (g w))
      (I * outgoing (p z) (g z) + I * V * (p z + m z) / 2 +
        I * g z * p z * incoming (p z) (m z) (g z) + I * g z * m z^2 / 2 -
        dg * p z^2 / 2 - I * g z * p z * (N - g z * p z^2) / 2 +
        2 * g z * dg * p z^3 / 3 + I * g z^2 * p z^2 * N / 2) z := by
  convert (hp.sub ((hg.mul (hp.pow 2)).div_const 2)).add
    (((hg.pow 2).mul (hp.pow 3)).div_const 3) using 1
  · rfl
  · unfold incoming outgoing
    rw [force]
    simp only [Pi.pow_apply]
    ring

end PadeTaylor.Validated.Tritronquee.Modes
