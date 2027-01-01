module

public import Mathlib.Tactic.Ring
public import Mathlib.Tactic.LinearCombination
public import Mathlib.Tactic.FieldSimp

/-!
# Polynomial laws for the spectral frames

Traceless matrices are triples of diagonal, upper and lower entries. The
curvature is A_z − B_λ + [A,B]. For PI and PII compute it directly. For
the other irregular frames eliminate the auxiliary diagonal entry from
the coefficient equations of zero curvature, clearing denominators.
See lib/Painleve/src/connection/bounds.md for the gauges.
-/

@[expose] public section
namespace PadeTaylor.Painleve.Lax

variable {K : Type*} [Field K]

def curvature (A B D : K × K × K) : K × K × K :=
  (D.1 + A.2.1 * B.2.2 - A.2.2 * B.2.1,
   D.2.1 + 2 * (A.1 * B.2.1 - B.1 * A.2.1),
   D.2.2 + 2 * (A.2.2 * B.1 - B.2.2 * A.1))

theorem first (z u v w l : K) :
    curvature (-v, 2*l^2+2*u*l+z+2*u^2, 2*(l-u)) (0,l+2*u,1)
      (-w, 2*v*l+4*u*v, -2*v) = (6*u^2+z-w,0,0) := by
  unfold curvature
  ext <;> ring

/-- Multiply the Flaschka–Newell curvature by λ to include the residue. -/
theorem second (z u v w l i α : K) (hi : i^2 = -1) :
    curvature (-i*l*(4*l^2+z+2*u^2), 4*l^2*u+2*i*l*v-α, 4*l^2*u-2*i*l*v-α)
      (-i*l,u,u) (-4*i*l*u*v,4*l^2*v+2*i*l*w,4*l^2*v-2*i*l*w) =
      (0,2*i*l*(w-2*u^3-z*u-α),-2*i*l*(w-2*u^3-z*u-α)) := by
  unfold curvature
  ext
  · ring
  · linear_combination 4*l^2*v * hi
  · linear_combination 4*l^2*v * hi

variable [CharZero K]

/-- Third equation in the coordinate u = z T₁₂ / Q₁₂. -/
theorem third (z u v m n p c : K) (hz : z ≠ 0) (hu : u ≠ 0) :
    let a := ((1+4*m)*u/z - 4*p*u^2-v)/4
    (1+4*m)*(v/z-u/z^2) - 8*p*u*v - 4*(4*(c^2-a^2)/u+4*(m*a-c*n)/z) =
      v^2/u - v/z + (-8*p*(2*m+1)*u^2+16*c*n)/z + 16*p^2*u^3 - 16*c^2/u := by
  dsimp only
  field_simp
  ring

/-- Fourth equation in the coordinate u = −2 R₁₂ / Q₁₂. -/
theorem fourth (z u v m h : K) (hu : u ≠ 0) :
    let a := (v-u^2-2*z*u)/4
    2*(u+z)*v + 2*u + 4*(2*(a^2-h)/u+u*(m-a)) =
      (v^2/2-8*h)/u + u*(3*u^2/2+4*z*u+2*(z^2+1+2*m)) := by
  dsimp only
  field_simp
  ring

/- Fifth equation in the coordinate u = w₁ / w₀. -/
set_option maxHeartbeats 1600000 in
theorem fifth (z u v m k A B : K) (hu : u ≠ 0) (hz : z ≠ 0) (hu1 : 1-u ≠ 0) :
    let a := (m-(z*(v-k*u)/(1-u)+(1+u)*(A+B))/(1-u))/2
    let U := -(a+A)-u*(m-a+B)
    let V := a-A+(m-a-B)/u
    let da := (U*(a-A)+V*(a+A))/z
    k*v+(-2*(1-u)*v*(m-2*a)-2*(1-u)^2*da+2*u*v*(A+B)-(v-k*u))/z =
      (1/(2*u)-1/(1-u))*v^2-v/z + ((1-u)/z)^2 *
      ((m-A+B)^2*u/2-(m+A-B)^2/(2*u))+k*(1-2*A-2*B)*u/z+k^2*u*(u+1)/(2*(1-u)) := by
  dsimp only
  field_simp
  ring

omit [CharZero K] in
/-- Each component of the PVI curvature times l(l−1)(l−z), after
cancelling the double pole. Here c₀ and c₁ are the corresponding
entries of [Aₜ,A₀] and [Aₜ,A₁], d₀,dₜ,d₁ the residue derivatives. -/
theorem sixth (z l d₀ dₜ d₁ c₀ c₁ : K)
    (h₀ : z*d₀ = c₀) (h₁ : (z-1)*d₁ = c₁) (h : d₀+dₜ+d₁ = 0) :
    (l-1)*(l-z)*d₀ + l*(l-1)*dₜ + l*(l-z)*d₁ + (l-1)*c₀ + l*c₁ = 0 := by
  linear_combination l*(l-1)*h - (l-1)*h₀ - l*h₁

end PadeTaylor.Painleve.Lax
