"""
    PadeTaylor

A solution is an atlas of charts. A chart is one local approximant that owns
its centre, scale, trust radius, error estimate and sheet label, and can be
evaluated at any `z`.

The concepts are fixed in `DESIGN.md` and the capabilities in `PLAN.md`.
"""
module PadeTaylor

include("geometry/geometry.jl")

end
