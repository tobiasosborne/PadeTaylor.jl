"""
    Painleve

The six Painlevé equations on top of PadeTaylor: the equations and the
coordinates that open their fixed singularities (`equations.jl`), their
Hamiltonians and `τ` densities (`tau.jl`), Bäcklund transformations as sheaf maps
(`backlund.jl`), named solutions (`named.jl`), rational solutions (`rational.jl`)
and classical solutions (`classical.jl`).
"""
module Painleve

using Base.ScopedValues: ScopedValue, @with
using PrecompileTools: @compile_workload
using Serialization: Serialization, deserialize
using Statistics: Statistics, quantile, mean, var, std
using PadeTaylor
using PadeTaylor: Series, ODE

# The words of PadeTaylor for what one asks of a transcendent, so that `using Painleve` is enough
export poles, error_at, chordal_error_at, homogeneous, cover!, iscovered, Box, Disc, Segment, Outwards, sector
export OutOfReach, Equation, PI, PII, PIII, PIV, PV, PVI, parameters, coordinate, label
export PVISurface, pvi_surface, seams, disc_sheets
export PVIBranches, pvi_branches, branching, pvi_picard, pvi_hitchin, pvi_algebraic, pvi_parametrisation, pvi_residual
export PVIOrbit, pvi_orbit, pvi_finite
export hastings_mcleod, ablowitz_segur, pii_airy_tail, pii_airy, pi_tritronquee, tronquee, pi_tronquee, pii_tronquee, pii_tronquee_left, piv_tronquee, airy_edge, airy_edge_poles, airy_edge_curves
export named_solutions, tracy_widom, logcdf, ccdf, quantile, mean, var, std, skewness, kurtosis
export pii_rational, piii_rational, piv_hermite, piv_okamoto, pv_rational, pvi_rational
export pii_classical, piii_classical, piv_classical, pv_classical, pvi_classical
export Direct, Reflected, Exponential, Logistic, Modular, modular_forms, turn, unturn, locate, speed_at, position, speed, transport, incoordinate, residual

include("equations.jl")
include("tau.jl")
import Nemo
include("realline.jl")
include("transcendent.jl")
include("store.jl")
include("airy_tail.jl")
include("surface.jl")
include("backlund.jl")
include("named.jl")
include("hastings_mcleod.jl")
include("tronquee.jl")
include("airy_edge.jl")
include("rational.jl")
include("classical.jl")
include("closed.jl")
include("pvi.jl")
include("pvi_finite.jl")
include("tau_atlas.jl")
include("tracy_widom.jl")
include("catalogue.jl")
include("connection/spectral.jl")
include("connection/stokes.jl")
include("connection/irregular.jl")
include("connection/inverse.jl")
include("connection/critical.jl")
include("connection/jimbo.jl")
include("connection/oscillatory.jl")
include("connection/hastings.jl")
include("connection/waves.jl")
include("connection/pi_waves.jl")
include("connection/piv_waves.jl")
include("connection/wave_read.jl")
include("connection/circle.jl")
include("connection/kapaev.jl")
include("connection/matching.jl")
include("connection/blocks.jl")
include("connection/pole_ray.jl")
include("connection/pole_disc.jl")
include("connection/pv_waves.jl")
include("connection/piii_waves.jl")
include("connection/bose.jl")
include("connection/its.jl")
include("connection/bridge.jl")
include("connection/join.jl")
include("connection/ray.jl")
include("connection/wave_chart.jl")
include("connection/pole_array.jl")
include("connection/certified.jl")
include("connection/angular.jl")
include("connection/elliptic.jl")
include("connection/boutroux.jl")
include("connection/pii_elliptic.jl")
include("connection/elliptic_atlas.jl")
include("connection/piv_elliptic.jl")
include("connection/legendre.jl")
include("workload.jl")

end
