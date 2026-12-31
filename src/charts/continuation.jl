"""A chart construction method. Extend [`makechart`](@ref) for new methods."""
abstract type Maker end

"""
    Continuation(kernel=PadeKernel(15,15); order=...)

Compute a jet at one germ and build a local approximant. Padé needs order
at least m+n. Taylor and tau models use the whole jet.
"""
struct Continuation{K} <: Maker
    kernel::K
    order::Int
end
_defaultorder(k::PadeKernel) = k.m + k.n
_defaultorder(k) = 30
Continuation(k; order=_defaultorder(k)) = Continuation(k, Int(order))
Continuation(; kernel=PadeKernel(15,15), order=_defaultorder(kernel)) = Continuation(kernel; order)

# A system is read in its original shape. All components use the same local
# coordinate, and the maximum norm determines the error and the domain.
struct ComponentModels{A} <: Approximant
    models::A
end
(a::ComponentModels)(z) = map(m -> m(z), a.models)
derivatives(a::ComponentModels, z, d::Val{D}) where {D} =
    ntuple(i -> map(m -> derivatives(m, z, d)[i], a.models), d)
singularities(a::ComponentModels) = mapreduce(singularities, vcat, a.models)
struct ComponentErrors{P}
    profiles::P
end
(p::ComponentErrors)(t) = maximum(q -> q(t), p.profiles)
radius_at(p::ComponentErrors, tol, args...) = minimum(q -> radius_at(q, tol, args...), p.profiles)
errorprofile(a::ComponentModels) = ComponentErrors(map(errorprofile, a.models))

_model(k, u::Series, z, r) = build(k, LocalJet(u.coefficients, z, r))
_model(k, u, z, r) = ComponentModels(map(v -> _model(k, v, z, r), u))
_absmax(x::Number) = abs(x)
_absmax(x) = maximum(abs, x)

# The disc is the all-directions part of the ray-wise trust region. An
# unbounded estimate needs only a finite working window for the disc index.
function _working_radius(p, budget, scale)
    r = radius_at(p, budget)
    return isfinite(r) ? r * scale : scale
end
function _germ_radius(p, scale, r)
    try
        return min(r, _working_radius(p, p.germ_tol, scale))
    catch e
        e isa KernelFailure || rethrow()
        return zero(r) # usable for reads only
    end
end

"""
    makechart(maker, problem, germ; tol, germ_tol, ...)

Single dispatch point for every maker. A maker receives absolute budgets and
returns a [`Chart`](@ref) with domains in the physical plane. A method with
no seed may accept `nothing` and one needing two germs may take a pair.
For [`Continuation`](@ref), `scale` is the jet scale, and `workspace` may
be a private [`JetWorkspace`](@ref) reused across calls.
"""
function makechart(m::Continuation, eq::Problem, g::Germ;
                   tol=1e-10, germ_tol=tol/100, scale=one(float(real(g.z))),
                   workspace=nothing, parent=0)
    u = isnothing(workspace) ? jet(eq, g.z, g.state, scale, m.order) :
                               jet!(workspace, g.z, g.state, scale)
    a = _model(m.kernel, u, g.z, scale)
    p = ErrorProfile(errorprofile(a); tol, germ_tol, inherited=_absmax(g.error))
    r = _working_radius(p, p.tol, scale)
    r > 0 || throw(KernelFailure("The inherited error exhausts the read budget."))
    h = _germ_radius(p, scale, r)
    return Chart(Affine(g.z, r), a; domain=Disc(g.z, r),
                 germ_domain=iszero(h) ? nothing : Disc(g.z, h),
                 germ=g, profile=_scaled_profile(p, r / scale),
                 provenance=(; maker=m, parent))
end

# The chart is normalised on its physical read disc, the kernel on its jet
# scale. Change the parameter of the profile as well.
struct RescaledEstimate{P,T}
    profile::P
    factor::T
end
(p::RescaledEstimate)(t) = p.profile(p.factor * t)
radius_at(p::RescaledEstimate, tol, dirs...) = radius_at(p.profile, tol, dirs...) / p.factor
function _scaled_profile(p::ErrorProfile, factor)
    return ErrorProfile(RescaledEstimate(p.estimate, factor); tol=p.tol,
                        germ_tol=p.germ_tol, inherited=p.inherited)
end

struct ScaledDomain{D,T}
    domain::D
    factor::T
end
Base.in(t::Number, d::ScaledDomain) = t * d.factor in d.domain
read_domain(p::RescaledEstimate, tol) = ScaledDomain(read_domain(p.profile, tol), p.factor)
struct CommonDomain{D}
    domains::D
end
Base.in(t::Number, d::CommonDomain) = all(v -> t in v, d.domains)
read_domain(p::ComponentErrors, tol) = CommonDomain(map(q -> read_domain(q, tol), p.profiles))
