module

public import Mathlib.Algebra.Polynomial.Basic
public import PadeTaylor.Approximants.Pade
public import PadeTaylor.Approximants.Radius
public import PadeTaylor.Approximants.Tail
public import PadeTaylor.Approximants.Tau

namespace PadeTaylor.Approximants

/-- Exact polynomials in the local coordinate. -/
public abbrev PolynomialModel (R : Type*) [Semiring R] := Polynomial R

end PadeTaylor.Approximants
