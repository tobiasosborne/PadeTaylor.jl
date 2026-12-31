module

public import Mathlib.Data.Set.Lattice.Indexed

namespace PadeTaylor.Atlas

/-- Coverage of a family of read domains. -/
public def Cover {I X : Type*} (domains : I → Set X) : Set X :=
  ⋃ i, domains i

end PadeTaylor.Atlas
