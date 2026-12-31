module

public import Mathlib.Data.Set.Basic

namespace PadeTaylor.Problems

/-- Candidate solutions obeying a problem's defining predicate. -/
public def SolutionSet {S : Type*} (satisfies : S → Prop) : Set S :=
  {s | satisfies s}

end PadeTaylor.Problems
