module

public import Mathlib.Data.Set.Basic

namespace PadeTaylor.Charts

/-- The domain on which a chart can be read at a given tolerance. -/
public def ReadDomain {X E : Type*} [LE E] (profile : X → E) (tol : E) : Set X :=
  {x | profile x ≤ tol}

end PadeTaylor.Charts
