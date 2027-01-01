"""
    PadeTaylor

A solution is an atlas of charts. A chart is one local approximant that owns
its centre, scale, trust radius, error estimate and sheet label, and can be
evaluated at any `z`.

The concepts are described in `DESIGN.md` and the capabilities are listed in `PLAN.md`.
"""
module PadeTaylor

using StaticArrays: SVector

export AnalysisError, SingularSeries, NotRepresentable
export Series, order, valuation, derivative, integral, rescale, affine, compose, reversion
export Problem, ODE, System, Opaque, Driven
export jet, jet!, JetWorkspace, TaylorState
export UntraceableRHS, InconsistentRHS, SingularGerm, JetOverflow, UndecidedBranch

export LocalJet, TaylorKernel, PadeKernel, TauKernel, KernelTolerance, KernelWorkspace
export SimplePole, DoublePole, LogDensity, Approximant, ClosedForm, DensityMismatch, densitycheck
export build, build!, derivatives, evaluation_error, radius, singularities, functionzeros
export errorprofile, radius_at, read_domain, radial_error, CutFeature, UnboundedTail
export SphereProfile, chordal, absolute_error, homogeneous

# `scripts/cap` sets PADETAYLOR_WORKLOAD=0: in development the source changes more often than it is loaded,
# and precompiling everything at every change takes a minute.
const PRECOMPILE_ALL = get(ENV, "PADETAYLOR_WORKLOAD", "1") != "0"

include("errors.jl")

include("series/scalars.jl")
include("series/kernels.jl")
include("series/twofold.jl")
include("series/series.jl")
include("series/arithmetic.jl")
include("series/reparametrise.jl")

include("problems/constants.jl")
include("problems/tape.jl")
include("problems/problems.jl")
include("problems/trace.jl")
include("problems/taylor_data.jl")

include("jets/errors.jl")
include("jets/units.jl")
include("jets/push.jl")
include("jets/jet.jl")
include("jets/cost.jl")
include("jets/local.jl")
include("jets/doubling.jl")
include("jets/driven.jl")

include("approximants/interface.jl")
include("approximants/tail.jl")
include("approximants/build.jl")
include("approximants/evaluate.jl")
include("approximants/profile.jl")
include("approximants/domains.jl")
include("approximants/radius.jl")
include("approximants/roots.jl")
include("approximants/sphere.jl")
include("approximants/precompile.jl")

include("validated/validated.jl")

include("geometry/geometry.jl")
include("charts/charts.jl")
include("charts/from_taylor.jl")
include("atlas/atlas.jl")
include("growth/growth.jl")
include("surfaces/paths.jl")
include("curves/implicit.jl")
include("curves/puiseux.jl")
include("curves/theta.jl")
include("surfaces/lifting.jl")
include("surfaces/transport.jl")
include("surfaces/overlap.jl")
include("surfaces/character.jl")
include("makers/makers.jl")

# This runs when the package is precompiled, not when it is loaded. It puts the
# code that every equation shares into the package image: each operation for each
# common number type. The module itself is interpreted. Compiling it would take
# as long as all the rest and is of no use later.
module Workload
    Base.Experimental.@compiler_options compile = min optimize = 0 infer = false
    using ..PadeTaylor

    function run()
        rational(z, u, p) = (z * u - p / 2)^2 + inv(1 + u^2) / z - 3 * sqrt(z) * u^3 * p
        general(z, u, p) = rational(z, u, p) + exp(p) * sin(u) + cos(z) * tan(u) + tanh(p) * log(z) + z^u +
            atan(u) - asin(u / 9) * sinh(p) + cosh(u) + u^(1 // 3)
        rotation(z, u) = (u[2], z * u[1] - u[2])
        for T in (Float64, ComplexF64, BigFloat, Complex{BigFloat}, Rational{BigInt})
            R, state = one(real(T)) / 2, (T(1), T(2))
            f = T <: Rational ? rational : general
            jet(ODE(f; order = 2), T(1), state, R, 4)
            jet(ODE(Opaque(f); order = 2), T(1), state, R, 4)
            jet(System(rotation, 2), T(1), state, R, 4)
            jet(System(Opaque(rotation), 2), T(1), state, R, 4)
            a = Series([k == 0 ? zero(T) : one(T) / k for k in 0:4])
            for g in (exp, sin, cos, sinh, cosh, tan, tanh, atan, asin, reversion, derivative, integral)
                g(a)
            end
            b = 1 + a
            foreach(g -> g(b), (inv, sqrt, log, x -> x^3, x -> x^(2 // 3), x -> a / x - 2 * x + x * a))
            compose(b, a)
            rescale(affine(b, R, R), R)
            sprint(show, b)
        end
        for f in (rational, (z, u, p) -> z^4 * u^2 - u / p, (z, u, p) -> 6u^2 + z, (z, u, p) -> sqrt(u) + z / (1 + z^2))
            PadeTaylor.write_all_code(PadeTaylor.tape(ODE(f; order = 2)), Float64)
        end
        return
    end

end
PRECOMPILE_ALL && Workload.run()

end
