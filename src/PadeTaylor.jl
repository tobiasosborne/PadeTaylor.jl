"""
    PadeTaylor

A solution is an atlas of charts. A chart is one local approximant that owns
its centre, scale, trust radius, error estimate and sheet label, and can be
evaluated at any `z`.

The concepts are fixed in `DESIGN.md` and the capabilities in `PLAN.md`.
"""
module PadeTaylor

export LocalJet, TaylorKernel, PadeKernel, TauKernel, KernelTolerance, KernelWorkspace
export SimplePole, DoublePole, LogDensity, Approximant, ClosedForm, DensityMismatch, densitycheck
export build, build!, derivatives, evaluation_error, radius, singularities, functionzeros
export errorprofile, radius_at, read_domain, radial_error, CutFeature, UnboundedTail

include("approximants/interface.jl")
include("approximants/tail.jl")
include("approximants/build.jl")
include("approximants/evaluate.jl")
include("approximants/profile.jl")
include("approximants/domains.jl")
include("approximants/radius.jl")
include("approximants/roots.jl")
include("approximants/precompile.jl")

end
