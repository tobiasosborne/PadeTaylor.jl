export Germ, Chart, ErrorProfile, Maker, Continuation, makechart
export error_at, germ_domain, germ_at, sheet, state
export chordal_error_at, value_scale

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
absolute_error(p::ErrorProfile, t) = _absolute(p.estimate, t) + _estimate(p.flow, t) * p.inherited
_absolute(p, t) = absolute_error(p, t)
_absolute(p::Number, t) = p
# The scale of the values at which a profile measures distances, Inf for the
# absolute metric, and the profile in the metric of another scale.
value_scale(p) = Inf
value_scale(p::SphereProfile) = p.scale
value_scale(p::ErrorProfile) = value_scale(p.estimate)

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
"""
    error_at(c, z)

Estimated absolute error at a physical point, including inherited error. It is
infinite at a pole, see [`chordal_error_at`](@ref).
"""
error_at(c::Chart, z) = _absolute(c.profile, to_local(c.coordinate, z))
"""
    value_scale(c)

The value scale `s` of a chart that measures errors on the Riemann sphere, and
`Inf` for a chart that measures them absolutely.
"""
value_scale(c::Chart) = value_scale(c.profile)
"""
    chordal_error_at(c, z, s=value_scale(c))

Estimated error of a read as a [`chordal`](@ref) distance at the value scale `s`.
Finite at a pole.
"""
function chordal_error_at(c::Chart, z, s=value_scale(c))
    t = to_local(c.coordinate, z)
    s == value_scale(c) && return _estimate(c.profile, t)
    return _chordal_error(c.profile, t, s, homogeneous(c, z))
end
_chordal_error(p, t, s, u) = _absolute(p, t) / maximum(_flatness(s), _components(u))
_chordal_error(p::ErrorProfile, t, s, u) =
    iszero(p.inherited) ? _chordal_error(p.estimate, t, s, u) : _absolute(p, t) / maximum(_flatness(s), _components(u))
_chordal_error(p::SphereProfile, t, s, u) = rescaled(p, s)(t)
_flatness(s) = ((p, q),) -> _norm2(p, q, s) / abs2(q)
_components(u::Tuple{Number,Number}) = (u,)
_components(u) = u
"""
    homogeneous(c, z)

The value at `z` as a pair `(P, Q)` standing for `P/Q`, finite and nonzero also at a
pole, or a tuple of such pairs for a system.
"""
homogeneous(c::Chart, z) = homogeneous(c.approximant, z)
homogeneous(a, z) = _pairs(a(z))
_pairs(u::Number) = (u, one(u))
_pairs(u) = map(_pairs, Tuple(u))
homogeneous(a::Model{<:PadeKernel}, z) = _pair(a, _parameter(a, z))
derivatives(c::Chart, z, d::Val) = derivatives(c.approximant, z, d)
singularities(c::Chart) = singularities(c.approximant)
functionzeros(c::Chart) = functionzeros(c.approximant)

_narrowed(::Disc{T}, z) where {T} = Complex{T}(z)
_narrowed(_, z) = z
"""
    germ_at(problem, chart, z; sheet)

Recover a germ, with physical derivatives, for continuation at z. By default
transport the chart label to z, accounting for any crossed cuts.
"""
function germ_at(eq, c::Chart, z; sheet=_sheet_at(c, z))
    # The estimates of a chart are made for numbers of its own type.
    return Germ(z, state(eq, c, z); error=error_at(c, z isa Complex ? _narrowed(c.domain, z) : z), sheet)
end
state(::ODE{D}, c::Chart, z) where {D} = derivatives(c, z, Val(D))
state(::System, c::Chart, z) = Tuple(c(z))

include("continuation.jl")
