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
# Orders beyond m+n measure the omitted terms of a Padé pair.
const MEASURED = 8
_jet_order(m) = m.order
Continuation(k; order=_defaultorder(k)) = Continuation(k, Int(order))
Continuation(; kernel=PadeKernel(15,15), order=_defaultorder(kernel)) = Continuation(kernel; order)

# A system is read in its original shape. All components use the same local
# coordinate, and the maximum norm determines the error and the domain.
_jet_order(m::Continuation{<:PadeKernel}) = max(m.order, m.kernel.m + m.kernel.n + MEASURED)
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
_forecast(k::PadeKernel, u) = length(u.coefficients) - 1 - k.m - k.n < FEWEST
_model(k::PadeKernel, u::Series, z, r) =
    measured_tail(build(k, LocalJet(u.coefficients, z, r); forecast=_forecast(k, u)), u.coefficients)
_model(k, u, z, r) = ComponentModels(map(v -> _model(k, v, z, r), u))
# The same with the arrays of a workspace. The model keeps copies of what it needs.
_model(k, u, z, r, ::Nothing) = _model(k, u, z, r)
_model(k, u::Series, z, r, ws::KernelWorkspace) = _model(k, u, z, r)
function _model(k::PadeKernel, u::Series, z, r, ws::KernelWorkspace)
    a = _detached(build!(ws, k, LocalJet(u.coefficients, z, r); forecast=_forecast(k, u)))
    return measured_tail(a, u.coefficients)
end
_model(k, u, z, r, ws::KernelWorkspace) = ComponentModels(map(v -> _model(k, v, z, r, ws), u))
_absmax(x::Number) = abs(x)
_absmax(x) = maximum(abs, x)

# The disc is the all-directions part of the ray-wise trust region. An
# unbounded estimate needs only a finite working window for the disc index.
const WINDOW = 4
function _working_radius(p, budget, scale)
    r = radius_at(p, budget)
    return isfinite(r) ? r * scale : WINDOW * scale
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
# The convolution with q² cancels (r/d)^order beyond the nearest pole at distance d,
# so it is done in the wide type, if there is one, and only the result is rounded.
function _responses(b, eq, g::Germ, nextjet, state, R, s)
    u = map(float, Tuple(state))
    D = length(u)
    L = _error_factor(g.error, D)
    models = _models(b)
    N = typeof(_narrow(zero(eltype(first(models).p))))
    all(iszero, L) && return map(m -> zeros(N, m.order + 1, 0), models)
    T, S = eltype(first(models).p), typeof(first(models).profile.h)
    W = map(m -> zeros(N, m.order + 1, Base.size(L, 2)), models)
    base = map(copy, _coefficients(nextjet(u)))
    weight(i) = eq isa ODE ? S(R)^(i - 1) : one(S)
    for j in axes(L, 2)
        size = maximum(i -> S(abs(L[i, j])) * weight(i), 1:D)
        iszero(size) && continue
        η = sqrt(eps(S)) * max(S(s), maximum(i -> S(abs(u[i])) * weight(i), 1:D)) / size
        V = _coefficients(nextjet(ntuple(i -> u[i] + oftype(u[i], η * L[i, j]), D)))
        for (m, w, v, c) in zip(models, W, V, base)
            d = T[(v[k] - c[k]) / η for k in 1:(m.order + 1)]
            response!(d, m, d)
            w[:, j] .= _narrow.(d)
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
contain poles. A Float64 chart computes its jet in [`Twofold`](@ref) and passes germs on in
it, so that rounding does not accumulate along a lineage. A right-hand side that has no
`Twofold` method falls back to Float64.
"""
function makechart(m::Continuation, eq::Problem, g::Germ;
                   tol=1e-10, germ_tol=tol/100, scale=one(float(real(g.z))),
                   value_scale=_seedscale(eq, g), workspace=nothing, parent=0)
    ws = isnothing(workspace) ? _single_jets(eq, g, scale, _jet_order(m)) : workspace
    u, v = _germ_jets(ws, g, scale)
    _representable(something(v, u)) || throw(JetOverflow("the modulus of a coefficient of the jet at z = $(g.z) is not representable"))
    wide = !isnothing(v) && m.kernel isa PairKernel
    b = wide ? _model(m.kernel, v, _widen(g.z), _widen(scale), _kernel_workspace(ws)) : _model(m.kernel, u, g.z, scale)
    a = wide ? _rounded(b) : b
    state, nextjet = wide ? (_wide_state(g), w -> _wide_jet(ws.wide, _widen(g.z), w, _widen(scale))) :
                            (_plain_state(g), w -> _plain_jet(ws, g.z, w, scale))
    return _continued(m, m.kernel, eq, g, a, b, state, nextjet; tol, germ_tol, scale, value_scale, parent)
end

# The modulus of a finite number may overflow on the way, and the kernel balances its rows by moduli.
_representable(u::Series) = all(x -> isfinite(_narrow(abs(x))), u.coefficients)
_representable(u) = all(_representable, u)

# Jets in the number type of the chart, and in a wider one for its germs if there is one.
struct GermWorkspace{V,W,K}
    plain::V
    wide::W
    kernel::K
end
_kernel_workspace(ws::GermWorkspace) = ws.kernel
_kernel_workspace(ws) = nothing
_widen(x::Float64) = Twofold(x)
_widen(z::ComplexF64) = Complex(Twofold(real(z)), Twofold(imag(z)))
_widen(x) = x
_narrow(x::Twofold) = Float64(x)
_narrow(z::Complex{Twofold}) = complex(Float64(real(z)), Float64(imag(z)))
_narrow(x) = x
_narrow(u::Series) = Series(map(_narrow, u.coefficients))
_narrow(u::Union{Tuple,AbstractVector}) = map(_narrow, u)
_plain_state(g) = map(_narrow, Tuple(entries(g.state)))
_wide_state(g) = map(_widen, Tuple(entries(g.state)))
_germ_type(g) = typeof(float(sum(zero, _plain_state(g)) + zero(g.z)))
_plain_jet(ws::GermWorkspace, z, u, R) = jet!(ws.plain, z, u, R)
_plain_jet(ws::JetWorkspace, z, u, R) = jet!(ws, z, u, R)
_plain_jet(ws, z, u, R) = ws.plain(z, u, R)
_germ_jets(ws, g, R) = isnothing(ws.wide) ? (_plain_jet(ws, g.z, _plain_state(g), R), nothing) :
    _both(_wide_jet(ws.wide, _widen(g.z), _wide_state(g), _widen(R)))
_germ_jets(ws::JetWorkspace, g, R) = jet!(ws, g.z, _plain_state(g), R), nothing
_wide_jet(ws::JetWorkspace, z, u, R) = jet!(ws, z, u, R)
_wide_jet(f, z, u, R) = f(z, u, R)
function _both(v)
    u = _narrow(v)
    all(x -> all(isfinite, x), _coefficients(u)) || throw(KernelFailure("Nonfinite jet. Supply a regular germ or change scale."))
    return u, v
end
function GermWorkspace(eq, g::Germ, ::Type{T}, n) where {T}
    plain = JetWorkspace(eq, T, n)
    W = typeof(_widen(zero(T)))
    W === T && return GermWorkspace(plain, nothing, nothing)
    wide = JetWorkspace(eq, W, n)
    return _supports(() -> jet!(wide, _widen(T(g.z)), _wide_state(g), _widen(one(real(T))))) ?
           GermWorkspace(plain, wide, KernelWorkspace(W, n)) : GermWorkspace(plain, nothing, nothing)
end
function _single_jets(eq, g, R, n)
    T = _germ_type(g)
    f(z, u, r) = jet(eq, z, u, r, n)
    W = typeof(_widen(zero(T)))
    wide = W !== T && _supports(() -> f(_widen(g.z), _wide_state(g), _widen(R)))
    return (; plain=f, wide=wide ? f : nothing)
end
function _supports(f)
    try
        f()
        return true
    catch e
        e isa Union{MethodError,InconsistentRHS,UntraceableRHS} && return false
        e isa Union{JetOverflow,SingularGerm} && return true
        rethrow()
    end
end
# Twofold has 32 digits, which only the state needs. Its error estimates are read in Float64.
_shadow(a::Model) = _shadow(a, eltype(a.p))
_shadow(a, ::Type) = a
function _shadow(a, ::Type{T}) where {T<:Union{Twofold,Complex{Twofold}}}
    e = a.profile
    F(x) = Float64(x)
    data, p, q = _narrow(a.data), _narrow(a.p), _narrow(a.q)
    profile = KernelProfile(data, p, q, e.order, e.m, e.n, F(e.h), F(e.base), F(e.value), F(e.roundoff),
                            F(e.loss), F(e.tail), F(e.rate), e.power, e.denominator, F(e.sound), false, F(e.limit))
    return Model(a.kernel, _narrow(a.centre), F(a.scale), data, p, q, a.order, a.m, a.n, a.defect,
                 F(a.condition), profile, a.suspect, F(a.limit))
end

# The model that is read: the wide pair rounded to Float64. A Float64 solve would turn the rounding
# of the jet into errors that grow like (r/d)^30 beyond the nearest pole, at distance d. Rounding the pair
# itself moves the wedge by a unit in |P||Q| and no more.
_rounded(a::ComponentModels) = ComponentModels(map(_rounded, a.models))
function _rounded(a::Model)
    c = _shadow(a)
    e, u = c.profile, eps(Float64) / 2
    polynomial = e.denominator == 0
    base = polynomial ? u * abs(float(c.data[1])) : 0.0
    profile = KernelProfile(c.data, c.p, c.q, e.order, e.m, e.n, e.h, base, base, u, polynomial ? u : 0.0,
                            e.tail, e.rate, e.power, e.denominator, e.sound, a.profile.compensate, e.limit)
    return Model(c.kernel, c.centre, c.scale, c.data, c.p, c.q, c.order, c.m, c.n, c.defect,
                 c.condition, profile, c.suspect, c.limit)
end

const PairKernel = Union{PadeKernel,TaylorKernel}
function _continued(m, k::PairKernel, eq, g, a, b, state, nextjet; tol, germ_tol, scale, value_scale, parent)
    e = _profile(a, k, _responses(b, eq, g, nextjet, state, scale, value_scale), value_scale)
    p = ErrorProfile(e; tol, germ_tol)
    r = try
        _working_radius(p, p.tol, scale)
    catch err
        err isa KernelFailure || rethrow()
        throw(KernelFailure("The inherited error exhausts the read budget."))
    end
    r > 0 || throw(KernelFailure("The inherited error exhausts the read budget."))
    d = Disc(g.z, r)
    return Chart(Affine(g.z, r), a; domain=d, germ_domain=_germ_domain(eq, b, k, value_scale, g.z, scale, r, tol, germ_tol),
                 germ=_carried(eq, g, state), profile=_scaled_profile(p, r / scale),
                 provenance=(; maker=m, parent))
end
# A germ as `germ_at` gives it, so that the chart of a seed has the type of its descendants.
function _carried(eq, g, state)
    eq isa ODE || return g
    u = Tuple(state)
    N = typeof(_narrow(zero(eltype(u))))
    return Germ(g.z, u, convert(Matrix{N}, _error_factor(g.error, length(u))), g.sheet)
end
# The other kernels bound the absolute error only.
function _continued(m, k, eq, g, a, b, state, nextjet; tol, germ_tol, scale, value_scale, parent)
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
chart is regular there (Lean `Painleve/Globalization`). The omitted terms have to meet the germ
tolerance. No choice of germ takes rounding below its floor, so it may be up to a hundred times what it is at the
centre, but no more than a twentieth of the read tolerance, if that is more. The derivatives are weighted with the
scale of the jet. The error the chart itself inherited is not counted: no choice of germ
avoids it, and it reduces the read disc of the child instead.
"""
struct GermDomain{D<:Disc,P,M,O<:Val,S}
    disc::D
    profiles::P # own errors of the models that give the state
    models::M
    order::O # Val of the number of values in a state
    scale::S
    tol::S
    floor::S
    poles::Vector{Complex{S}} # zeros of the denominators near the disc
end
_state_length(::ODE{D}) where {D} = Val(D)
_state_length(eq) = Val(1)
function _germ_domain(eq, b, k, s, z, R, r, read_tol, tol)
    ps = map(_models(b)) do a
        c = _shadow(a)
        SphereProfile(c, oftype(c.profile.h, _metric(k, s)), zeros(eltype(c.p), 0, 0))
    end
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
        append!(zs, (z + R * Complex{S}(x) for x in _simple_roots(_rough_vector(q.model.q), q.model.n) if abs(x) * R < 2r))
    end
    v = _state_length(eq)
    centre = maximum(p -> _weighted(state_errors(p, zero(S), v)[2], S(R)), ps)
    floor = max(S(tol), min(GERM_ROUNDING * centre, S(read_tol) / 20))
    return GermDomain(Disc(z, min(h, r)), ps, _models(b), v, S(R), S(tol), floor, zs)
end
# Rounding at a germ, in units of the rounding at the centre of its chart. Without this limit a chart that is good to
# 1e-30 at its centre gave germs with 1e-17, which matters where neighbouring solutions diverge.
const GERM_ROUNDING = 100
_weighted(x::Tuple, R) = maximum(ntuple(i -> x[i] * R^(i - 1), Val(length(x))))
_clearance(d::GermDomain, z) = minimum(p -> abs(z - p), d.poles; init=oftype(d.scale, Inf))
_clearance(d, z) = Inf
function Base.in(z::Number, d::GermDomain)
    z in d.disc || return false
    t = (z - d.disc.center) / d.scale
    return all(p -> _meets(p, t, d.order, d), d.profiles)
end
function _meets(p, t, v::Val{D}, d) where {D}
    e, f, _ = state_errors(p, t, v)
    return _weighted(e, d.scale) <= d.tol && _weighted(f, d.scale) <= d.floor
end

# The state of a germ at z comes from the wide models, and its error is a factor of the
# covariance of their own errors and of those the chart inherited.
_wide_point(::Type{Z}, z) where {Z} = _widen(convert(Z, z))
_wide_point(::Type{ComplexF64}, z::Complex{Twofold}) = z # not rounded: a germ from another sheet lies between the floats
const PairChart = Chart{<:Affine,<:Approximant,<:ErrorProfile,<:Any,<:Any,<:Any,<:Any,<:GermDomain}
# The state of a germ at z, without its errors
function _germ_state(eq, c::PairChart, z)
    d = c.germ_domain
    x = _wide_point(typeof(d.disc.center), z)
    return eq isa ODE ? derivatives(only(d.models), x, d.order) : map(m -> m(x), d.models)
end
function germ_at(eq, c::PairChart, z; sheet=_sheet_at(c, z))
    d = c.germ_domain
    u, z = _germ_state(eq, c, z), _narrow(z)
    v = d.order
    e = map(p -> state_errors(p, _localparameter(p, z), v), d.profiles)
    f = map(p -> state_errors(p, _localparameter(p, z), v)[3], _sphere_profiles(_unscaled(c.profile)))
    own = eq isa ODE ? only(e)[1] .+ only(e)[2] : map(x -> only(x[1]) + only(x[2]), e)
    columns = map(eachindex(first(f))) do j
        eq isa ODE ? only(f)[j] : map(x -> only(x[j]), f)
    end
    return Germ(z, u, _compress(own, columns), sheet)
end
_sphere_profiles(p::ComponentErrors) = Tuple(p.profiles)
_sphere_profiles(p) = (p,)
_localparameter(p, z) = (z - p.model.centre) / p.model.scale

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
_unscaled(p::ErrorProfile) = _unscaled(p.estimate)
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
