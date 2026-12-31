module

public import Mathlib.Topology.MetricSpace.Pseudo.Defs

namespace PadeTaylor.Geometry

/-- The open domain of a disc in the metric model. -/
public abbrev OpenDisc {X : Type*} [PseudoMetricSpace X] (c : X) (r : ℝ) :=
  Metric.ball c r

end PadeTaylor.Geometry
