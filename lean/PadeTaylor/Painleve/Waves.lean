module

public import Mathlib.Tactic.Ring

/-!
# Polynomial laws of the oscillator charts

Here e is the inverse square root of the independent variable t.
The triples w,v,x are W,W′,W″ in t. In particular
(eW)′ = e(2v−e²w)/2 and (eW)″+(eW)′/t = e(4x+e⁴w)/4.
Products are cleared of denominators before expanding. These are
the residuals majorized in the PIII, PIV and PV wave solvers.
-/

@[expose] public section
namespace PadeTaylor.Painleve.Waves

variable {K : Type*} [CommRing K]

/-- At the PIII equilibrium r=1, with r=q/c and t=ωz. -/
theorem third (e w v x A B : K) :
    let r := 1+e*w
    r*e*(4*x+e^4*w) - e^2*(2*v-e^2*w)^2 + r^4-1 - 4*e^2*(A*r^3+B*r) =
      e * (4*r*(x+w) - e*(4*(A+B)+4*v^2-2*w^2)
        - 4*e^2*((3*A+B)*w-w^3) - e^3*(12*A*w^2-w^4-4*w*v)
        - e^4*(4*A*w^3-w)) := by
  dsimp
  ring

/-- Elimination of h in the polynomial chart of PIV. -/
theorem fourth (z u h θ m : K) :
    let v := u*(u+2*z+2*h)-4*θ
    let j := -h*(h+2*z+2*u)+2*(m+θ)
    2*u*((2*u+2*z+2*h)*v + 2*u*(1+j)) - v^2 =
      3*u^4+8*z*u^3+4*(z^2+1+2*m)*u^2-16*θ^2 := by
  dsimp
  ring

/-- PV after the Möbius map y=(q+1)/(q−1). In particular the
terms of order e⁷ from the kinetic energy and the rescaling cancel. -/
theorem fifth (e w v x g a b : K) :
    let y := e*w
    let D := 1-y^2
    D*e*(4*x+e^4*w+4*w) + y*e^2*(2*v-e^2*w)^2 - 4*y^3*D
      - 4*g*e^2*D^2 - 8*e^4*(a*(1+y)^2+b*(1-y)^2) =
      e * (4*D*(x+w) - 4*e*g - 4*e^2*(w^3-w*v^2)
        - 8*e^3*(a+b-g*w^2) - e^4*(4*w^2*v-4*w^5+(16*(a-b)-1)*w)
        - 4*e^5*(g*w^4+2*(a+b)*w^2)) := by
  dsimp
  ring

/-- The two resonances can be solved at every positive integer
order after the logarithmic phase has absorbed the leading coupling. -/
theorem resonanceDet (n i p q c : K) :
    (c*p*q-i*n)*(c*p*q+i*n)-(c*p^2)*(c*q^2) = -(i^2)*n^2 := by
  ring

end PadeTaylor.Painleve.Waves
