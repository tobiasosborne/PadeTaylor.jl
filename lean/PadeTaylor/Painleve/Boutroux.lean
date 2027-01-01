module

public import Mathlib.Tactic.LinearCombination
public import Mathlib.Tactic.Ring

/-!
# Elliptic primitives for PI through PV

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

/-- The extra terms in both primitives for nonzero α. -/
theorem forcing (l A p : K) :
    let P := p^4+l*p^2+A
    let dP := 4*p^3+2*l*p
    let C := -(2*l*p^2+4*A)/3
    4*p*P-(2*p^2+l)*dP/2 = (4*A-l^2)*p ∧
      2*(2*p*P-p^2*dP/2)/3 = -C*p := by
  dsimp only
  constructor <;> ring

/-- The extra primitive T treats the linear equation parameter. -/
theorem fourth (A p V : K) (h : 16*A*(8-27*A)*V = 3) (ha : A ≠ 0) :
    let P := p^4+4*p^3+4*p^2+4*A*p
    let dP := 4*p^3+12*p^2+8*p+4*A
    let C := -2*p^2-4*p-6*A
    let U := V*(4*p^3+40*p^2/3+(32/3-12*A)*p)
    let dU := V*(12*p^2+80*p/3+32/3-12*A)
    let dW := V*(8*p+32/3)
    let T := 4*U/3-(p^2+2*p)/(6*A)
    let dT := 4*dU/3-(2*p+2)/(6*A)
    P*dU-dP*U/2+2*V*C*P = p/2 ∧ U*C+dW*P = -p/2 ∧
      P*dT-dP*T/2+8*V*C*P/3 = -p^2 ∧
      (2*P-p*dP)/4 = (-P-C*p)/2 ∧ 2*p*P-p^2*dP/2 = -C*p^2 := by
  dsimp only
  constructor
  · linear_combination (p/6)*h
  constructor
  · linear_combination (-p/6)*h
  constructor
  · apply mul_left_cancel₀ ha
    have hinv := mul_inv_cancel₀ ha
    linear_combination (2*A*p/9)*h - (A*p*(2/3+p))*hinv
  constructor <;> ring

/-- The common Legendre wave of complete PIII and PV. The third
identity treats the square-root term in the forcing of PIII. -/
theorem legendre (A p : K) :
    let H := (1-p^2)*(A-p^2)/4
    let dH := (4*p^3-2*(A+1)*p)/4
    let C := 2*(p^2-A)
    H*(1-3*p^2)-p*(1-p^2)*dH/2+C*H/2 = A*(1-A)*(1-p^2)/4 ∧
      -2*p*H-(1-p^2)*dH/2 = (1-A)*p*(1-p^2)/4 ∧
      (2*p^2-1)*H-p*(p^2-1)*dH/2 = A*(p^2-1)*(1-p^2)/4 ∧
      p*(1-p^2)*C+8*p*H = 0 := by
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring

/-- Complete III on the zero section. In the spectral coordinate
t = 1/λ this is the characteristic correction in the
scalar reduction, with ν = θ₀+1 and μ = θ∞−1. -/
theorem third_scalar (i x C t m n : K) (hi : i^2 = -1) :
    let a := i*x*(1-t^2)/2 + m*t
    let da := i*x*t^3 - m*t^2
    let V := x^2*(C/4-1/2)-m^2
    a^2 + t*(V*t-i*x*(n-m)*t^2) + da + t*a - t^2/4 =
      -x^2/4*(1-C*t^2+t^4) + i*x/2*((1-2*n)*t^3-(-2*m-1)*t) - t^2/4 := by
  dsimp only
  linear_combination x^2*(1-t^2)^2/4 * hi

/-- K = D + 8h′ + 4q − 4/X expressed after multiplying by q²/X.
Here r is 1/x, H is q_X, the hypothesis is T² = I/4 with the lower
entry eliminated via tr(RT) = n. -/
theorem third_energy (q r m n a W A : K)
    (det : a^2 + q*r*(n-2*m*a) - q^2*W = 1/4) :
    let H := ((1+4*m)*q*r - 2*q^2 - 4*a)/8
    let D := (q^2+1)^2/4 - A*q^2 - 4*H^2 -
      ((8*m+4)*q^3+8*n*q)*r/8
    q^2*(1/2-A-a-W-m^2*r^2) = D + H*q*r + q^3*r/2 - q^2*r^2/16 := by
  dsimp only
  linear_combination det

omit [CharZero K] in
/-- At the two simple turns with positive outgoing phases the shears
have opposite signs. The off-diagonal product survives the diagonal
normalization. A reverse turn exchanges the two basis labels. -/
theorem third_airy (i e d : K) (hi : i^2 = -1) (he : e*d = 1) :
    let a := e
    let b := i*e
    let c := -i*e
    let f := d + (-i)*i*e
    a*f-b*c = 1 ∧ b*c = e^2 ∧ a*f = 1+e^2 := by
  dsimp only
  refine ⟨?_,?_,?_⟩
  · linear_combination he
  · linear_combination -e^2*hi
  · linear_combination he - e^2*hi

omit [CharZero K] in
/-- PV on y = −1, with limiting slope −u. The numerator of the
leading spectral matrix in ζ = 2ξ−1 has diagonal h and opposite
off-diagonals b, −b. At the two simple turns the actual ratios
are +1 and −1, which cannot be inferred from their squares. -/
theorem fifth_section (u z : K) (h0 : u ≠ 0) (h1 : u ≠ 1) :
    let h (z : K) := u-z^2
    let b (z : K) := (u-1)*z
    h z ^ 2 - b z ^ 2 = (1-z^2)*(u^2-z^2) ∧
      b (-u) / h (-u) = 1 ∧ b u / h u = -1 := by
  dsimp only
  have hn : u-u^2 ≠ 0 := by
    rw [show u-u^2 = u*(1-u) by ring]
    exact mul_ne_zero h0 (sub_ne_zero.mpr (Ne.symm h1))
  rw [neg_sq,div_eq_iff hn,div_eq_iff hn]
  exact ⟨by ring,by ring,by ring⟩

end PadeTaylor.Painleve.Boutroux
