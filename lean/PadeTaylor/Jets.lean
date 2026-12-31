module

public import Mathlib.Data.Fin.Basic

namespace PadeTaylor.Jets

/-- A jet of order `n` includes the constant coefficient. -/
public abbrev CoefficientIndex (n : ℕ) := Fin (n + 1)

end PadeTaylor.Jets
