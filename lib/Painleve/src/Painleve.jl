"""
    Painleve

The six Painlevé equations on top of PadeTaylor: the equations and the
coordinates that open their fixed singularities (`equations.jl`), their
Hamiltonians and `τ` densities (`tau.jl`), Bäcklund transformations as sheaf maps
(`backlund.jl`), named solutions (`named.jl`), rational solutions (`rational.jl`)
and classical solutions (`classical.jl`).
"""
module Painleve

using PadeTaylor
using PadeTaylor: Series, ODE

export Equation, PI, PII, PIII, PIV, PV, PVI, parameters, coordinate, label
export pii_airy_tail
export Direct, Exponential, Logistic, position, speed, transport, incoordinate, residual

include("equations.jl")
include("tau.jl")
include("backlund.jl")
include("airy_tail.jl")
include("named.jl")
include("rational.jl")
include("classical.jl")

end
