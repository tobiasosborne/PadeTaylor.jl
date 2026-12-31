module

public import Mathlib.Data.Set.Basic

namespace PadeTaylor.Growth

/-- The part of the target gained by adding a proposed domain. -/
public def CoverGain {X : Type*} (target covered proposed : Set X) : Set X :=
  (target ∩ proposed) \ covered

end PadeTaylor.Growth
