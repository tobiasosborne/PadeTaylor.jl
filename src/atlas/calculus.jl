struct IntersectionDomain{D,V}
    domain::D
    region::V
end
Base.in(z::Number, d::IntersectionDomain) = z in d.region && z in d.domain
_cut(d, v) = IntersectionDomain(d, v)
_cut(::Nothing, v) = nothing

"""
    restrict(c, V)
    restrict(A, V)

Intersect the read and germination domains with V. Neither the underlying
section nor its error changes. Direct chart evaluation still extrapolates.
"""
function restrict(c::Chart, V)
    return Chart(c.coordinate, c.approximant, c.profile, c.germ, c.provenance, c.sheet,
                 _cut(c.domain, V), _cut(c.germ_domain, V))
end

struct PulledDomain{C,D}
    coordinate::C
    domain::D
end
function Base.in(z::Number, d::PulledDomain)
    try
        return d.coordinate(z) in d.domain
    catch e
        e isa CoordinateSingularity || rethrow()
        return false
    end
end
_pull_domain(φ, d) = PulledDomain(φ, d)
_pull_domain(φ, ::Nothing) = nothing
_pull_domain(φ::Affine, d::Disc) = preimage(φ, d)

struct PulledSection{C,A} <: Approximant
    coordinate::C
    section::A
end
(a::PulledSection)(z) = a.section(a.coordinate(z))
derivatives(a::PulledSection, z, ::Val{1}) = (a(z),)
function derivatives(a::PulledSection, z, ::Val{2})
    u, du = derivatives(a.section, a.coordinate(z), Val(2))
    return u, du * local_derivative(a.coordinate, z)
end

"""
    pullback(φ::Coordinate, c)
    pullback(φ::Coordinate, A)

Compose the section with φ. The new coordinate is `c.coordinate ∘ φ`,
so the profile and depth are transported along with the section.
"""
function pullback(φ::Coordinate, c::Chart)
    return Chart(c.coordinate ∘ φ, PulledSection(φ, c.approximant), c.profile, nothing,
                 (; source=c, pullback=φ), c.sheet, _pull_domain(φ, c.domain),
                 _pull_domain(φ, c.germ_domain))
end

struct MappedSection{F,A} <: Approximant
    f::F
    section::A
end
(a::MappedSection)(z) = a.f(a.section(z))
struct MappedError{P,L,C}
    profile::P
    lipschitz::L
    coordinate::C
end
function (p::MappedError)(t)
    L = p.lipschitz isa Number ? p.lipschitz : p.lipschitz(from_local(p.coordinate, t))
    L >= 0 || throw(ArgumentError("Supply a nonnegative Lipschitz bound."))
    return L * _estimate(p.profile, t)
end

"""
    map(f, c::Chart; lipschitz=1)
    map(f, A::Atlas; lipschitz=1)

Apply f to each value, multiplying the error estimate by a nonnegative
Lipschitz bound, either constant or a function of the physical point.
Extend this method for a morphism needing derivatives.
"""
function Base.map(f, c::Chart; lipschitz=1)
    return Chart(c.coordinate, MappedSection(f, c.approximant),
                 MappedError(c.profile, lipschitz, c.coordinate), nothing,
                 (; source=c, map=f), c.sheet, c.domain, c.germ_domain)
end

function _transform(f, A, problem)
    B = Atlas(problem; tol=A.tol, germ_tol=A.germ_tol, scale=A.scale,
              T=numbertype_of(eltype(A.index.discs)))
    for c in A
        glue!(B, f(c); check=false)
    end
    return B
end
restrict(A::Atlas, V) = _transform(c -> restrict(c, V), A, A.problem)
pullback(φ::Coordinate, A::Atlas; problem=nothing) = _transform(c -> pullback(φ, c), A, problem)
Base.map(f, A::Atlas; problem=nothing, kwargs...) = _transform(c -> map(f, c; kwargs...), A, problem)

"""Glue two atlases into a fresh family, checking matching across atlases."""
function Base.merge(A::Atlas, B::Atlas; check=true)
    C = _transform(identity, A, A.problem)
    for c in B
        glue!(C, c; check)
    end
    return C
end
