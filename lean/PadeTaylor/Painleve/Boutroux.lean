module

public import Mathlib.Tactic.LinearCombination
public import Mathlib.Tactic.Ring

/-!
# Elliptic primitives for PI and homogeneous PII

The identities in `lib/Painleve/src/connection/boutroux.md` and
`pii_elliptic.md` after multiplying by the cubic or quartic P.
The three equations give the Y and constant coefficients of
∂Q_f/∂s and the Y coefficient of ∂Q_g/∂s. In particular they
rule out a secular term in the first averaging step, even for
directions of irrational slope on the torus.
-/

@[expose] public section
namespace PadeTaylor.Painleve.Boutroux

variable {K : Type*} [Field K] [CharZero K]

theorem first (l A p V : K) (h : 8*(8*l^3+27*A^2)*V = -15) :
    let P := 4*p^3+2*l*p+A
    let dP := 12*p^2+2*l
    let C := -(8*l*p+6*A)/5
    let U := V*(32*l*p^2/5-24*A*p/5+32*l^2/15)
    let dU := V*(64*l*p/5-24*A/5)
    let W := 64*V*l^2/25
    P*dU-dP*U/2+2*V*C*P = 1/2 ∧ U*C+W*P = -2*p/5 ∧
      (2*P-p*dP)/5 = -P/5-C/2 := by
  dsimp only
  constructor
  · linear_combination (-1/30)*h
  constructor
  · linear_combination (2*p/75)*h
  · ring

theorem second (l A p V : K) (h : 8*A*(l^2-4*A)*V = 3) :
    let P := p^4+l*p^2+A
    let dP := 4*p^3+2*l*p
    let C := -(2*l*p^2+4*A)/3
    let U := 4*V*(l*p^3+(l^2-2*A)*p)/3
    let dU := 4*V*(3*l*p^2+l^2-2*A)/3
    let W := 4*l^2*V/9
    P*dU-dP*U/2+2*V*C*P = 1/2 ∧ U*C+2*W*p*P = -p/3 ∧
      (P-p*dP/2)/3 = -P/3-C/2 := by
  dsimp only
  constructor
  · linear_combination (1/6)*h
  constructor
  · linear_combination (-p/9)*h
  · ring

end PadeTaylor.Painleve.Boutroux
