module

public import Mathlib.Algebra.Polynomial.Basic

namespace PadeTaylor.Approximants

/-- Exact polynomials in the local coordinate. -/
public abbrev PolynomialModel (R : Type*) [Semiring R] := Polynomial R

end PadeTaylor.Approximants
