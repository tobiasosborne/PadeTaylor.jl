module

public import Mathlib.Algebra.Polynomial.Derivative
public import Mathlib.Algebra.Polynomial.Reverse

/-!
# Packed integer polynomials

For a polynomial with signed integer coefficients, record its value at a large
natural base and that of its reflection, with a common degree bound. Evaluating
polynomial expressions on these records lets the kernel check a whole residual
using integer arithmetic. The middle digit of the product of the two evaluations
gives the sum of squares, provided that the base is large enough.

The executable part of the checker is here. The proofs in `Packed` relate its
operations to the abstract polynomial and justify both the base test and the
resulting norm bound.
-/

@[expose] public section

namespace PadeTaylor.Validated.Packed

open Polynomial

/-- Coefficients in ascending degree, as emitted by Julia. -/
noncomputable def poly : List ℤ → ℤ[X]
  | [] => 0
  | a :: as => C a + X * poly as

/-- The sum of the absolute values of the coefficients. -/
noncomputable def mass (P : ℤ[X]) : ℕ := P.sum fun _ c ↦ c.natAbs

/-- A pair of Kronecker substitutions at base `B`. The two bounds allow
cancellation in arithmetic operations without having to unpack the digits. -/
structure Pack (B : ℕ) where
  degree : ℕ
  weight : ℕ
  forward : ℤ
  reverse : ℤ

variable {B : ℕ}

/-- The exact polynomial represented by the record has the claimed bounds
and evaluations. We allow trailing zeros, including for the zero polynomial. -/
structure Represents (p : Pack B) (P : ℤ[X]) : Prop where
  degree : P.natDegree ≤ p.degree
  weight : mass P ≤ p.weight
  forward : p.forward = P.eval (B : ℤ)
  reverse : p.reverse = (P.reflect p.degree).eval (B : ℤ)

namespace Pack

def C (a : ℤ) : Pack B := ⟨0, a.natAbs, a, a⟩

def X : Pack B := ⟨1, 1, (B : ℤ), 1⟩

instance : Add (Pack B) where
  add p q :=
    let n := max p.degree q.degree
    ⟨n, p.weight + q.weight, p.forward + q.forward,
      p.reverse * (B : ℤ) ^ (n - p.degree) + q.reverse * (B : ℤ) ^ (n - q.degree)⟩

instance : Neg (Pack B) where
  neg p := ⟨p.degree, p.weight, -p.forward, -p.reverse⟩

instance : Sub (Pack B) where
  sub p q := p + -q

instance : Mul (Pack B) where
  mul p q := ⟨p.degree + q.degree, p.weight * q.weight,
    p.forward * q.forward, p.reverse * q.reverse⟩

instance : Pow (Pack B) ℕ where
  pow p k := ⟨p.degree * k, p.weight ^ k, p.forward ^ k, p.reverse ^ k⟩

/-- Horner's rule for a polynomial and its derivative at once. -/
def jet : List ℤ → Pack B × Pack B
  | [] => (C 0, C 0)
  | a :: as =>
    let t := jet as
    (C a + X * t.1, t.1 + X * t.2)

def ofList (a : List ℤ) : Pack B := (jet a).1

def derivList (a : List ℤ) : Pack B := (jet a).2

/-- Round to the nearest multiple of `B^degree` before reading the middle digit.
This allows signed digits and works for odd bases as well. -/
def squares (p : Pack B) : ℕ :=
  let d := (B : ℤ) ^ p.degree
  (((2 * (p.forward * p.reverse) + d) / (2 * d)) % (B : ℤ)).toNat

/-- A sufficient test that the norm everywhere on the closed unit disc is
at most `D`. The first test excludes carries, the second is Cauchy–Schwarz. -/
def check (p : Pack B) (D : ℕ) : Bool :=
  decide (2 * p.weight ^ 2 < B) && decide ((p.degree + 1) * p.squares ≤ D ^ 2)

end Pack
end PadeTaylor.Validated.Packed
