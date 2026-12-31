export Germ, Chart, ErrorProfile, Maker, Continuation, makechart
export error_at, germ_domain, germ_at, sheet, state

"""
    Germ(z, state; error=0, sheet=1)

Initial data at a physical point. For an order-d ODE use a tuple of the
value and its first d-1 derivatives, for a system use the component values.
The numerical state and sheet label belong to the problem. In particular
the state may contain balls even when the point and error are ordinary reals.
"""
struct Germ{Z,U,E,S}
    z::Z
    state::U
    error::E
    sheet::S
end
Germ(z, u; error=0, sheet=1) = Germ(z, u, error, sheet)
Germ(z, u, error; sheet=1) = Germ(z, u, error, sheet)

"""
    ErrorProfile(estimate; tol, germ_tol, inherited=0, flow=...)

One absolute error estimate in the local parameter t, with separate read
and germination budgets. The local estimate includes truncation and rounding.
The contribution of the initial state is `flow(t) * inherited`. An estimate
can be a constant or a callable. A maker may also supply its own profile.
Use [`error_at`](@ref) to query it in physical coordinates.
"""
struct ErrorProfile{P,T,E,F}
    estimate::P
    tol::T
    germ_tol::T
    inherited::E
    flow::F
end
_unitflow(t) = one(real(t))
function ErrorProfile(estimate; tol=1e-10, germ_tol=tol/100, inherited=0, flow=_unitflow)
    r, g = promote(tol, germ_tol)
    isfinite(r) && 0 <= g <= r || throw(ArgumentError("Use finite 0 ≤ germ_tol ≤ tol."))
    return ErrorProfile(estimate, r, g, inherited, flow)
end
_estimate(p, t) = p(t)
_estimate(p::Number, t) = p
(p::ErrorProfile)(t) = _estimate(p.estimate, t) + _estimate(p.flow, t) * p.inherited
function radius_at(p::ErrorProfile, tol=p.tol, dirs...)
    iszero(p.inherited) || p.flow === _unitflow ||
        throw(ArgumentError("Supply the maker's domain for a nonconstant variational flow."))
    available = tol - p.inherited
    available >= 0 || return zero(tol)
    p.estimate isa Number && return p.estimate <= available ? Inf : zero(tol)
    return radius_at(p.estimate, available, dirs...)
end
function read_domain(p::ErrorProfile, tol=p.tol)
    iszero(p.inherited) || p.flow === _unitflow ||
        throw(ArgumentError("Supply the maker's domain for a nonconstant variational flow."))
    return read_domain(p.estimate, tol - p.inherited)
end
germ_domain(p::ErrorProfile) = read_domain(p, p.germ_tol)

"""
    Chart(coordinate, approximant; domain=natural_domain(coordinate),
          germ_domain=domain, profile=0, germ=nothing, provenance=nothing,
          sheet=...)

A local section. Both `chart(z)` and the approximant take **physical** z.
The coordinate maps z to the local parameter of the error profile. `z in chart`
tests the read domain. Direct evaluation allows extrapolation, atlas reads
require membership. The germ is optional for makers such as an oracle.
A custom domain need only implement `in` to take part in ownership.

    c = Chart(Affine(0, 2), ClosedForm((sin, cos)); sheet=:principal)
    c(1im) == sin(1im)
"""
struct Chart{C<:Coordinate,A,P,G,V,S,D,H}
    coordinate::C
    approximant::A
    profile::P
    germ::G
    provenance::V
    sheet::S
    domain::D
    germ_domain::H
end
function Chart(coordinate::Coordinate, approximant; domain=natural_domain(coordinate),
               germ_domain=domain, profile=0, germ=nothing, provenance=nothing,
               sheet=isnothing(germ) ? 1 : germ.sheet)
    return Chart(coordinate, approximant, profile, germ, provenance, sheet, domain, germ_domain)
end
Chart(φ::Coordinate, a, p, g, v, s; kwargs...) =
    Chart(φ, a; profile=p, germ=g, provenance=v, sheet=s, kwargs...)

"""The sheet label of a germ or a chart."""
sheet(c::Union{Germ,Chart}) = c.sheet
_sheet_at(c::Chart, z) = c.sheet
"""The initial state represented by a germ."""
state(g::Germ) = g.state
(c::Chart)(z) = c.approximant(z)
Base.in(z::Number, c::Chart) = z in c.domain
depth(c::Chart, z::Number) = depth(c.coordinate, z)
center(c::Chart) = from_local(c.coordinate, 0)
natural_domain(c::Chart) = natural_domain(c.coordinate)
read_domain(c::Chart) = c.domain
"""The physical region of a chart trusted for seeding children."""
germ_domain(c::Chart) = c.germ_domain
errorprofile(c::Chart) = c.profile
"""Estimated absolute error at a physical point, including inherited error."""
error_at(c::Chart, z) = _estimate(c.profile, to_local(c.coordinate, z))
derivatives(c::Chart, z, d::Val) = derivatives(c.approximant, z, d)
singularities(c::Chart) = singularities(c.approximant)
functionzeros(c::Chart) = functionzeros(c.approximant)

"""
    germ_at(problem, chart, z; sheet)

Recover a germ, with physical derivatives, for continuation at z. By default
transport the chart label to z, accounting for any crossed cuts.
"""
function germ_at(eq, c::Chart, z; sheet=_sheet_at(c, z))
    return Germ(z, state(eq, c, z); error=error_at(c, z), sheet)
end
state(::ODE{D}, c::Chart, z) where {D} = derivatives(c, z, Val(D))
state(::System, c::Chart, z) = Tuple(c(z))

include("continuation.jl")
