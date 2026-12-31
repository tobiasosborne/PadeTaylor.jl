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
homogeneous(a::ComponentModels, z) = map(m -> homogeneous(m, z), Tuple(a.models))
struct ComponentErrors{P}
    profiles::P
end
(p::ComponentErrors)(t) = maximum(q -> q(t), p.profiles)
_absolute(p::ComponentErrors, t) = maximum(q -> _absolute(q, t), p.profiles)
_chordal_error(p::ComponentErrors, t, s, u) = maximum(map((q, v) -> _chordal_error(q, t, s, v), Tuple(p.profiles), u))
value_scale(p::ComponentErrors) = value_scale(first(p.profiles))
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

# The error of a germ is a factor L of a covariance: its columns are independent
# errors of the state, and errors made at different steps of a lineage add in the
# mean square. Bounds in a norm would be multiplied by the norm of the flow at every step
# and grow exponentially even where the solution is stable.
_error_factor(e::AbstractMatrix, D) = e
_error_factor(e::Number, D) = iszero(e) ? zeros(typeof(e), D, 0) : [i == j ? e : zero(e) for i in 1:D, j in 1:D]
_error_factor(e, D) = [i == j ? e[i] : zero(e[i]) for i in 1:D, j in 1:D]
_total(e::Number) = e
_total(e::AbstractMatrix) = sqrt(maximum(sum(abs2, e; dims=2); init=zero(real(eltype(e)))))
_total(e) = _absmax(e)

# The Cholesky factor of Σ c c* + diag(own²).
function _compress(own::NTuple{D,S}, columns) where {D,S}
    T = isempty(columns) ? S : promote_type(S, eltype(first(columns)))
    L = zeros(T, D, D)
    for j in 1:D, i in j:D
        x = i == j ? T(own[i]^2) : zero(T)
        for c in columns
            x += c[i] * conj(c[j])
        end
        for k in 1:(j - 1)
            x -= L[i, k] * conj(L[j, k])
        end
        if i == j
            L[j, j] = sqrt(max(real(x), own[j]^2 / 4))
        elseif !iszero(L[j, j])
            L[i, j] = x / L[j, j]
        end
    end
    return L
end

# Move the germ along each column of its error and take the difference of the jets.
# The step is half the digits, so the response has the other half.
_coefficients(u::Series) = (u.coefficients,)
_coefficients(u) = map(v -> v.coefficients, Tuple(u))
_models(a::ComponentModels) = Tuple(a.models)
_models(a) = (a,)
function _responses(a, eq, g::Germ, nextjet, R, s)
    u = Tuple(entries(g.state))
    D = length(u)
    L = _error_factor(g.error, D)
    models = _models(a)
    T, S = eltype(first(models).p), typeof(first(models).profile.h)
    W = map(m -> zeros(T, m.order + 1, Base.size(L, 2)), models)
    weight(i) = eq isa ODE ? S(R)^(i - 1) : one(S)
    for j in axes(L, 2)
        size = maximum(i -> S(abs(L[i, j])) * weight(i), 1:D)
        iszero(size) && continue
        η = sqrt(eps(S)) * max(S(s), maximum(i -> S(abs(u[i])) * weight(i), 1:D)) / size
        V = _coefficients(nextjet(ntuple(i -> u[i] + oftype(u[i], η * L[i, j]), D)))
        for (m, w, v) in zip(models, W, V)
            d = T[(v[k] - m.data[k]) / η for k in 1:(m.order + 1)]
            response!(view(w, :, j), m, d)
        end
    end
    return W
end

# Padé pairs are maps to the sphere. The error of a Taylor chart is absolute.
_metric(::PadeKernel, s) = s
_metric(::TaylorKernel, s) = Inf
_profile(a::ComponentModels, k, W, s) = ComponentErrors(map((m, w) -> _profile(m, k, (w,), s), Tuple(a.models), W))
_profile(a, k, W, s) = SphereProfile(a, oftype(a.profile.h, _metric(k, s)), only(W))

"""
    makechart(maker, problem, germ; tol, germ_tol, ...)

Single dispatch point for every maker. A maker receives absolute budgets and
returns a [`Chart`](@ref) with domains in the physical plane. A method with
no seed may accept `nothing` and one needing two germs may take a pair.
For [`Continuation`](@ref), `scale` is the jet scale, and `workspace` may
be a private [`JetWorkspace`](@ref) reused across calls. A Padé chart measures its
error on the Riemann sphere at `value_scale` (DESIGN.md §3), so its read disc may
contain poles.
"""
function makechart(m::Continuation, eq::Problem, g::Germ;
                   tol=1e-10, germ_tol=tol/100, scale=one(float(real(g.z))),
                   value_scale=_seedscale(eq, g), workspace=nothing, parent=0)
    nextjet(u) = isnothing(workspace) ? jet(eq, g.z, u, scale, m.order) : jet!(workspace, g.z, u, scale)
    a = _model(m.kernel, nextjet(g.state), g.z, scale)
    return _continued(m, m.kernel, eq, g, a, nextjet; tol, germ_tol, scale, value_scale, parent)
end
function _continued(m, k::Union{PadeKernel,TaylorKernel}, eq, g, a, nextjet; tol, germ_tol, scale, value_scale, parent)
    e = _profile(a, k, _responses(a, eq, g, nextjet, scale, value_scale), value_scale)
    p = ErrorProfile(e; tol, germ_tol)
    r = try
        _working_radius(p, p.tol, scale)
    catch err
        err isa KernelFailure || rethrow()
        throw(KernelFailure("The inherited error exhausts the read budget."))
    end
    r > 0 || throw(KernelFailure("The inherited error exhausts the read budget."))
    d = Disc(g.z, r)
    return Chart(Affine(g.z, r), a; domain=d, germ_domain=_germ_domain(eq, a, e, g.z, scale, r, germ_tol),
                 germ=g, profile=_scaled_profile(p, r / scale),
                 provenance=(; maker=m, parent))
end
# The other kernels bound the absolute error only.
function _continued(m, k, eq, g, a, nextjet; tol, germ_tol, scale, value_scale, parent)
    p = ErrorProfile(errorprofile(a); tol, germ_tol, inherited=_total(g.error))
    r = _working_radius(p, p.tol, scale)
    r > 0 || throw(KernelFailure("The inherited error exhausts the read budget."))
    h = try
        min(r, _working_radius(p, p.germ_tol, scale))
    catch e
        e isa KernelFailure || rethrow()
        zero(r) # usable for reads only
    end
    return Chart(Affine(g.z, r), a; domain=Disc(g.z, r),
                 germ_domain=iszero(h) ? nothing : Disc(g.z, h),
                 germ=g, profile=_scaled_profile(p, r / scale),
                 provenance=(; maker=m, parent))
end

"""
    GermDomain

Points where a chart determines the state `(u, u′, …)` of a germ within the germ
tolerance, in absolute terms. It is a disc without the neighbourhoods of the poles: the
disc is where the model's own error meets the tolerance on the sphere, and `in` tests the
state point by point. Poles between the centre and a germ do no harm, since the
chart is regular there (Lean `Painleve/Globalization`). The derivatives are weighted with the
scale of the jet. The error the chart itself inherited is not counted: no choice of germ
avoids it, and it reduces the read disc of the child instead.
"""
struct GermDomain{D<:Disc,P,S}
    disc::D
    profiles::P
    order::Int
    scale::S
    tol::S
    poles::Vector{Complex{S}} # zeros of the denominators near the disc
end
function _germ_domain(eq, a, e, z, R, r, tol)
    ps = map(own, _profiles(e))
    h = try
        minimum(p -> radius_at(p, tol), ps) * R
    catch err
        err isa KernelFailure || rethrow()
        zero(r) # usable for reads only
    end
    h > 0 || return nothing
    S = typeof(h)
    zs = Complex{S}[]
    for q in ps
        q.model.n == 0 && continue
        append!(zs, (z + R * x for x in _simple_roots(q.model.q, q.model.n) if abs(x) * R < 2r))
    end
    return GermDomain(Disc(z, min(h, r)), ps, eq isa ODE ? order(eq) : 1, S(R), S(tol), zs)
end
_clearance(d::GermDomain, z) = minimum(p -> abs(z - p), d.poles; init=oftype(d.scale, Inf))
_clearance(d, z) = Inf
_profiles(p::ComponentErrors) = Tuple(p.profiles)
_profiles(p) = (p,)
function Base.in(z::Number, d::GermDomain)
    z in d.disc || return false
    t = (z - d.disc.center) / d.scale
    return all(p -> _germ_state(p, t, Val(d.order), d.scale) <= d.tol, d.profiles)
end
function _germ_state(p, t, v::Val{D}, R) where {D}
    e, _ = state_errors(p, t, v)
    x = maximum(ntuple(i -> e[i] * R^(i - 1), v))
    return isnan(x) ? oftype(x, Inf) : x
end

# All errors of the state at z: a factor of their covariance.
const PairChart = Chart{<:Affine,<:Union{Model{<:Union{PadeKernel,TaylorKernel}},ComponentModels},<:ErrorProfile}
_unscaled(p::ErrorProfile) = _unscaled(p.estimate)
germ_error(eq::ODE{D}, c::PairChart, z) where {D} = _germ_error(eq, c, z, _unscaled(c.profile), Val(D))
germ_error(eq::System, c::PairChart, z) = _germ_error(eq, c, z, _unscaled(c.profile), nothing)
_germ_error(eq, c, z, ::Nothing, _) = error_at(c, z)
_localparameter(p, z) = (z - p.model.centre) / p.model.scale
function _germ_error(eq, c, z, p::SphereProfile, v::Val)
    e, columns = state_errors(p, _localparameter(p, z), v)
    return _compress(e, columns)
end
function _germ_error(eq, c, z, p::ComponentErrors, _)
    e = map(q -> state_errors(q, _localparameter(q, z), Val(1)), Tuple(p.profiles))
    n = length(last(first(e)))
    return _compress(map(x -> only(first(x)), e), [map(x -> only(last(x)[j]), e) for j in 1:n])
end

# The chart is normalised on its physical read disc, the kernel on its jet
# scale. Change the parameter of the profile as well.
struct RescaledEstimate{P,T}
    profile::P
    factor::T
end
(p::RescaledEstimate)(t) = p.profile(p.factor * t)
_absolute(p::RescaledEstimate, t) = _absolute(p.profile, p.factor * t)
_chordal_error(p::RescaledEstimate, t, s, u) = _chordal_error(p.profile, p.factor * t, s, u)
value_scale(p::RescaledEstimate) = value_scale(p.profile)
_unscaled(p::RescaledEstimate) = _unscaled(p.profile)
_unscaled(p::SphereProfile) = p
_unscaled(p::ComponentErrors) = all(q -> q isa SphereProfile, p.profiles) ? p : nothing
_unscaled(p) = nothing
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
