# The error of a chart in the metric of its values (DESIGN.md §3).
#
# A Padé pair is a map to the Riemann sphere, z ↦ [P : Q], and its regular data
# are the pair itself and the wedge P Q* − P* Q with the exact pair. All errors
# are first bounded as wedges: polynomials or majorants, finite at a pole. With
# n² = |Q|² + |P/s|² the wedge W reads
#
#     s·(chordal distance at scale s)   W/n²
#     absolute error                    W/|Q|²
#
# The first has the units of the values and tends to the absolute error for
# s → ∞. So a holomorphic chart is the case s = Inf, and both kinds of chart
# take the same absolute budgets.

"""
    chordal(u, v, s=1)

Distance of two values on the Riemann sphere, in units of the values:
`|u - v| / √((1 + |u/s|²)(1 + |v/s|²))`. It is at most `s`, and tends to `|u - v|`
as the scale `s` grows. A value may be a pair `(P, Q)` standing for `P/Q`, so
that poles are read like other points.

```julia
chordal(1e300, (1, 0)) < 1e-299
```
"""
function chordal(u, v, s=1)
    (a, b), (c, d) = _homogeneous(u), _homogeneous(v)
    return abs(a * d - b * c) / sqrt(_norm2(a, b, s) * _norm2(c, d, s))
end
_homogeneous(u::Number) = (u, one(u))
_homogeneous(u::Tuple{Number,Number}) = u
@inline _norm2(p, q, s) = abs2(q) + abs2(p / s)

"""
    SphereProfile(model, scale, response)

Error of a model as a function of the local parameter, in the chordal metric at
the value `scale` (`Inf` gives the absolute error). Three wedges add up: the
omitted terms, the rounding, and the response of the pair to the error of the
germ. `response` holds one polynomial for each independent error of the germ,
`q²·(∂u/∂state)·error` for a Padé pair, and their moduli add in the mean square.
"""
struct SphereProfile{A,S,T}
    model::A
    scale::S
    response::Matrix{T}
end
SphereProfile(a::Model, s::Real) = SphereProfile(a, oftype(a.profile.h, s), zeros(eltype(a.p), 0, 0))

# The mean square of the errors a lineage collected, times this, is the error that is stated. On an atlas of
# 3,300 charts of ℘ the mean square alone was exceeded by up to a third.
const COVERAGE = 2
@inline function _wedges(p::SphereProfile, t)
    x = zero(p.scale)
    W = p.response
    n = Base.size(W, 1)
    @inbounds for j in axes(W, 2)
        y = W[n, j] + zero(t)
        for k in (n - 1):-1:1
            y = muladd(t, y, W[k, j])
        end
        x += abs2(y)
    end
    return COVERAGE * sqrt(x)
end
# The absolute estimate counts one unit of rounding for each coefficient, added in the mean square.
# The last steps of the two Horner rules do not average out: a complex product and a sum
# cost 1 + √5 units, and the leading coefficient one more, in P as in Q. This is measured and not a bound:
# over 256,000 reads of rational Painlevé solutions the true error reached 6.6 units.
const ROUNDINGS = 8
# The majorant of the omitted terms is sharp: where its first term dominates it is the error itself, up to the ratio
# of that coefficient to the majorant. In 256 bits, where no rounding hides this, the true error reached 0.99 of
# it. It rests on eight measured orders, so it gets the factor of the inherited errors, for 1 % of the radius.
const TRUNCATION = 2
# The wedge of the model itself in two parts, the omitted terms and the
# rounding, from the parts of its absolute estimate.
@inline function _own_wedge(e, (a, b, c, tail, q), x, y)
    e.denominator == 0 && return TRUNCATION * tail, ROUNDINGS * a
    # The rounding q of the denominator moves the pair by |P| there.
    return TRUNCATION * tail * max(one(x), x / oftype(x, e.sound)), ROUNDINGS * ((a * x + b) * x + max(c, q * y))
end
# Of a pair rounded from a wider type nothing is wrong but the coefficients and the evaluation, by
# independent roundings of each term, which add in the mean square.
@inline _purely_rounded(e) = e.denominator == 2 && iszero(e.base) && iszero(e.loss) && !iszero(e.roundoff)
@inline function _root_sum(v, n, r)
    x, y = zero(r), one(r)
    @inbounds for k in 1:(n + 1)
        x += abs2(v[k]) * (y * y)
        y *= r
    end
    return sqrt(x)
end
@inline function _sphere_parts(e, r)
    _purely_rounded(e) && return (zero(r), e.roundoff * _root_sum(e.p, e.m, r), zero(r), _tail(e, r), e.roundoff * _root_sum(e.q, e.n, r))
    return _majorant_parts(e, r)
end
@inline _majorant_parts(e, r) = (_parts(e, r)..., e.denominator == 0 ? zero(r) : e.roundoff * _normpoly(e.q, e.n, r))
@inline function _pair(a::Model{<:Union{PadeKernel,TaylorKernel}}, t)
    return first(_horner(a.p, a.m, t, Val(1))), first(_horner(a.q, a.n, t, Val(1)))
end
@inline function _at(p::SphereProfile, t, parts)
    P, Q = _pair(p.model, t)
    x = abs(Q)
    tail, rounding = _own_wedge(p.model.profile, parts, x, abs(P))
    return tail, rounding, _wedges(p, t), x, _norm2(P, Q, p.scale)
end
_infinite(x) = isnan(x) ? oftype(x, Inf) : x
@inline function _sphere(p::SphereProfile, t, parts)
    tail, rounding, inherited, _, n² = _at(p, t, parts)
    return _infinite((tail + rounding + inherited) / n²)
end
@inline (p::SphereProfile)(t) = _sphere(p, float(t), _sphere_parts(p.model.profile, abs(float(t))))
"""The profile in the metric of another value scale."""
rescaled(p::SphereProfile, s) = SphereProfile(p.model, oftype(p.scale, s), p.response)
"""The profile without the error inherited from the germ."""
own(p::SphereProfile) = SphereProfile(p.model, p.scale, p.response[:, 1:0])

"""
    absolute_error(profile, t)

The absolute error at a local parameter. For a [`SphereProfile`](@ref) it is
derived from the same wedges, and infinite at a pole.
"""
@inline function absolute_error(p::SphereProfile, t)
    x = float(t)
    tail, rounding, inherited, q, _ = _at(p, x, _sphere_parts(p.model.profile, abs(x)))
    return _infinite((tail + rounding + inherited) / (q * q))
end
absolute_error(p, t) = p(t)

# The estimate on circles. Its wedge grows like a high power of the depth while
# the norm of the pair varies on the scale of the poles, so that the largest value on a
# disc lies on the rim, except next to a common near-zero of P and Q.
const RIM = 24
function _rim(p::SphereProfile, r)
    parts = _sphere_parts(p.model.profile, r)
    e = zero(r)
    p.model.profile.denominator == 0 && iszero(length(p.response)) && return _infinite(ROUNDINGS * parts[1] + TRUNCATION * parts[4])
    for k in 0:(RIM - 1)
        e = max(e, _sphere(p, r * _unitroot(typeof(r), k), parts))
    end
    return e
end
const UNITROOTS = ntuple(k -> cispi(2 * (k - 1) / RIM), RIM)
@inline _unitroot(::Type{Float64}, k) = @inbounds UNITROOTS[k + 1]
_unitroot(::Type{S}, k) where {S} = cispi(S(2k) / RIM)

# Radius to a per cent, by secants in logarithms, rounded down.
function radius_at(p::SphereProfile, tol)
    _tolerance(tol)
    _bounded(p.model.profile)
    S = typeof(p.scale)
    x = S(tol)
    p(zero(S)) <= x || throw(KernelFailure("Empty read domain. Increase precision or the tolerance."))
    isinf(x) && return S(Inf)
    limit = p.model.suspect ? p.model.limit : S(Inf)
    y = _rough(p, x)
    isnothing(y) && return _level_radius(p, x, limit)
    return S(_level_radius(y, Float64(x), Float64(limit)))
end
function _level_radius(p::SphereProfile, x, limit)
    S, e = typeof(p.scale), p.model.profile
    r = e.tail > 0 && x > 0 ? min(e.h * (x / e.tail)^(one(S) / e.power), 4e.h) : e.h
    e.rate > 0 && (r = min(r, e.h / e.rate * S(0.9)))
    y = _rim(p, r)
    lo, flo, hi, fhi = zero(S), zero(S), S(Inf), S(Inf)
    while true
        if y <= x
            lo, flo = r, y
            isinf(hi) || break
            r *= S(1.15)
            r > 2.0^20 * e.h && return _clear_of_common_zeros(p, x, S(Inf), limit)
        else
            hi, fhi = r, y
            lo > 0 && break
            r /= S(1.15)
            # The estimate at the centre is the tolerance itself, up to rounding. The least float over 1.15 is itself.
            r > eps(S) * e.h || return zero(S)
        end
        y = _rim(p, r)
    end
    while hi > S(1.01) * lo
        s = flo > 0 && isfinite(fhi) ? lo * (hi / lo)^(log(x / flo) / log(fhi / flo)) : sqrt(lo * hi)
        s = clamp(s * S(0.998), lo * S(1.002), hi / S(1.002))
        y = _rim(p, s)
        y <= x ? ((lo, flo) = (s, y)) : ((hi, fhi) = (s, y))
        # Close in from above as well.
        if y <= x && hi > S(1.01) * lo
            s = lo * S(1.008)
            y = _rim(p, s)
            y <= x ? ((lo, flo) = (s, y)) : ((hi, fhi) = (s, y))
        end
    end
    return _clear_of_common_zeros(p, x, lo, limit)
end
# An estimate needs a few digits only, so the radius of a wider profile is found in Float64, if its numbers fit. What
# underflows is far below the tolerance. Rounding moves a common zero of P and Q by far less than the hole about it that matters.
_rough(p::SphereProfile, tol) = nothing
function _rough(p::SphereProfile{<:Model{<:Union{PadeKernel,TaylorKernel}},BigFloat}, tol)
    1e-140 < tol < 1e140 || return nothing
    q = SphereProfile(_in_float64(p.model), Float64(p.scale), _float64.(p.response))
    e = q.model.profile
    fits = all(v -> all(isfinite, v), (q.model.p, q.model.q, q.response)) && isfinite(e.tail) && isfinite(e.base) && e.h > 0
    return fits ? q : nothing
end
# Coefficients in Float64 where roots are only a start or a measure of distance
_rough_vector(q) = q
function _rough_vector(q::Vector{<:Union{BigFloat,Complex{BigFloat}}})
    v = _float64.(q)
    return all(isfinite, v) && all(((x, y),) -> iszero(x) == iszero(y), zip(q, v)) ? v : q
end
_float64(x::Real) = Float64(x)
_float64(z::Complex) = ComplexF64(z)
function _in_float64(a::Model)
    e, F = a.profile, Float64
    data, p, q = _float64.(a.data), _float64.(a.p), _float64.(a.q)
    profile = KernelProfile(data, p, q, e.order, e.m, e.n, F(e.h), F(e.base), F(e.value), F(e.roundoff), F(e.loss),
                            F(e.tail), F(e.rate), e.power, e.denominator, F(e.sound), false, F(e.limit))
    return Model(a.kernel, _float64(a.centre), F(a.scale), data, p, q, a.order, a.m, a.n, a.defect,
                 F(a.condition), profile, a.suspect, F(a.limit))
end
# At a spurious pole P and Q nearly vanish together, and the map to the
# sphere is not determined. The disc ends before such a point, unless the
# estimate meets the tolerance on it.
function _clear_of_common_zeros(p, tol, r, limit)
    r = min(r, limit)
    a = p.model
    (a.n == 0 || isinf(r)) && return r
    for z in _simple_roots(a.q, a.n)
        x = abs(z)
        x < r || continue
        p(z) <= tol && continue
        # Near z the pair is z′ (P′, Q′), and the wedge is nearly constant.
        (P, dP), (Q, dQ) = _horner(a.p, a.m, z, Val(2)), _horner(a.q, a.n, z, Val(2))
        δ = sqrt(p(z) / tol * _norm2(P, Q, p.scale) / _norm2(dP, dQ, p.scale))
        r = max(x - δ, zero(r))
    end
    return r
end
# A start in Float64, if the coefficients fit, saves nearly all steps in a wider type.
_start_roots(v::Vector{Complex{Float64}}) = _seeds(v)
function _start_roots(v::Vector{Complex{S}}) where {S}
    size = maximum(abs, v)
    w = ComplexF64[x / size for x in v]
    any(((x, y),) -> iszero(x) != iszero(y), zip(v, w)) && return _seeds(v)
    zs = _aberth!(_seeds(w), w, (; refine=1e-9))
    length(zs) == length(v) - 1 && all(isfinite, zs) || return _seeds(v)
    return Vector{Complex{S}}(zs)
end
function _simple_roots(q::Vector{T}, n, refine=_measuretype(T)(1) / 1000) where {T}
    S = _measuretype(T)
    n = _previous(q, n)
    v = Complex{S}[q[k] for k in 1:(n + 1)]
    n <= 0 && return Complex{S}[]
    b = _balance(v, n)
    for k in 0:n
        v[k + 1] = _weight(v[k + 1], b * k)
    end
    all(isfinite, v) || return Complex{S}[]
    return map(z -> _binary(z, b), _aberth!(_start_roots(v), v, (; refine)))
end

function read_domain(p::SphereProfile, tol)
    isfinite(_tolerance(tol)) || throw(ArgumentError("Supply a finite nonnegative tolerance."))
    x = oftype(p.scale, tol)
    return ReadDomain(p, x, p(zero(x)) <= x ? radius_at(p, x) : -one(x))
end
function Base.in(t::Number, d::ReadDomain{<:SphereProfile})
    r, x = abs(float(t)), d.disc
    r <= x && return isfinite(r)
    isfinite(r) && x >= 0 && d.profile(t) <= d.tolerance || return false
    x = max(x, r / 1024)
    while x < r
        d.profile(t * (x / r)) <= d.tolerance || return false
        x *= oftype(x, 1.01)
    end
    return true
end
radius_at(p::SphereProfile, tol, dir::Number) = _along(p, tol, dir)
function _along(p::SphereProfile, tol, dir)
    w = float(dir) / abs(dir)
    r = radius_at(p, tol)
    while isfinite(r) && p(r * w) <= tol
        r *= oftype(r, 1.01)
        r > 2.0^20 * p.model.profile.h && return oftype(r, Inf)
    end
    return r
end

"""
    response!(W, model, V)

Turn the derivative `V` of the coefficients of the solution with respect to its
germ into the wedge polynomial of the model, `q² V` through the order of the jet.
For a Padé pair this is `P′Q - P Q′` in exact arithmetic: a pair that agrees with the
jet through order `m+n` moves with it, and the wedge has degree `m+n`.
"""
function response!(W, a::Model{<:Union{PadeKernel,TaylorKernel}}, V, N=a.order)
    for _ in 1:(a.n == 0 ? 0 : 2), j in N:-1:0
        y = V[j + 1]
        for i in 1:min(j, a.n)
            y += a.q[i + 1] * V[j - i + 1]
        end
        V[j + 1] = y
    end
    W === V || copyto!(W, V)
    return W
end
const FEWEST = 4 # orders beyond m+n from which the omitted terms can be measured

"""
    measured_tail(model, u)

The model with the omitted terms of its wedge measured instead of forecast. `u` holds the
jet beyond the order `m+n` of a Padé pair. There the wedge `q²u - pq` has the coefficients of `q²u`,
since `pq` has degree `m+n`. The geometric majorant of the terms that `u` reaches bounds the
rest of the series, whose rate is the distance of the first pole the pair misses.
"""
function measured_tail(a::Model{<:PadeKernel}, u)
    N, K = a.order, length(u) - 1 - a.order
    e = a.profile
    S = typeof(e.h)
    (K < FEWEST || a.defect > 0) && return a
    V = u isa Vector ? copy(u) : collect(u)
    response!(V, a, V, N + K)
    # At the depth where the first terms are read, in units of h.
    x = ntuple(j -> S(abs(V[N + j + 1])) * e.h^(N + j), Val(4))
    late = ntuple(j -> S(abs(V[N + K - 4 + j + 1])) * e.h^(N + K - 4 + j), Val(4))
    first_, last_ = maximum(x), maximum(late)
    iszero(first_) && iszero(last_) && return _with_tail(a, zero(S), zero(S))
    # Four consecutive terms hide no gap of a pair of poles. The rate must not be taken from noise.
    rate = K > 4 && first_ > 0 ? (last_ / first_)^(one(S) / (K - 4)) : S(1)
    rate = max(rate, S(1) / 8)
    tail = zero(S)
    for j in 1:K
        tail = max(tail, S(abs(V[N + j + 1])) * e.h^(N + j) / rate^(j - 1))
    end
    return _with_tail(a, tail, rate)
end
measured_tail(a, u) = a
# A model on arrays of its own, so that the workspace it was built in can be used again.
function _detached(a::Model)
    e = a.profile
    data, p, q = copy(a.data), copy(a.p), copy(a.q)
    profile = KernelProfile(data, p, q, e.order, e.m, e.n, e.h, e.base, e.value, e.roundoff, e.loss,
                            e.tail, e.rate, e.power, e.denominator, e.sound, e.compensate, e.limit)
    return Model(a.kernel, a.centre, a.scale, data, p, q, a.order, a.m, a.n, a.defect, a.condition,
                 profile, a.suspect, a.limit)
end
function _with_tail(a::Model, tail, rate)
    e = a.profile
    profile = KernelProfile(e.data, e.p, e.q, e.order, e.m, e.n, e.h, e.base, e.value, e.roundoff, e.loss,
                            tail, rate, a.order + 1, e.denominator, oftype(e.sound, Inf), e.compensate, e.limit)
    return Model(a.kernel, a.centre, a.scale, a.data, a.p, a.q, a.order, a.m, a.n, a.defect, a.condition,
                 profile, a.suspect, a.limit)
end

"""
    state_errors(profile, t, Val(D))

Errors of the value and its first `D-1` derivatives at a local parameter, in physical units:
those of the omitted terms, those of rounding, and for each independent error of the germ the
response to it.
"""
function state_errors(p::SphereProfile, t, ::Val{D}) where {D}
    a, x = p.model, float(t)
    parts = _sphere_parts(a.profile, abs(x))
    tail, rounding, _, q, _ = _at(p, x, parts)
    Q = _horner(a.q, a.n, x, Val(D))
    # The omitted terms behave as t^power/q², the rounding varies on the
    # scale of the jet and of the nearest pole.
    pole = D > 1 ? 2 * abs(Q[2]) / q : zero(q)
    fast = a.profile.power / max(abs(x), eps(q) * a.profile.h) + pole
    slow = 2 / a.profile.h + pole
    omitted = ntuple(i -> tail * fast^(i - 1) / (q * q) / a.scale^(i - 1), Val(D))
    rounded = ntuple(i -> rounding * slow^(i - 1) / (q * q) / a.scale^(i - 1), Val(D))
    columns = map(axes(p.response, 2)) do j
        w = _horner(view(p.response, :, j), Base.size(p.response, 1) - 1, x, Val(D))
        _physical(_divide(_divide(w, Q, Val(D)), Q, Val(D)), a.scale, Val(D))
    end
    return omitted, rounded, columns
end

"""
    contained_poles(profile, own, model, radius)

The poles of a chart within the local `radius` where its estimate holds. They are the zeros of `Q`
there. `profile` is that of the chart, `model` the most precise pair at hand, and `own` the profile of its
own errors. A cluster of `l` zeros is one `l`-fold pole if this moves the pair by no more than
its stated wedge. The location solves `Q^(l-1) = 0` in the arithmetic of `model`. An error `w` of
the wedge moves it by `|w^(l-1)| / |P Q^(l)|`.
"""
function contained_poles(profile::SphereProfile, own::SphereProfile, model::Model{<:PadeKernel}, radius, scale=profile.scale)
    a = profile.model
    S = typeof(a.profile.h)
    out = Feature{S}[]
    a.n == 0 && return out
    # The roots are only a start: `_pole` finishes them in the wide pair.
    q = _rough_vector(a.q)
    u = _measuretype(eltype(q))
    zs = sort!(Complex{S}.(_simple_roots(q, a.n, max(8eps(u), u(1) / 10^10))); by=abs)
    used = falses(length(zs))
    for i in eachindex(zs)
        used[i] && continue
        abs(zs[i]) <= radius * S(1.01) || break
        near = sort!([j for j in eachindex(zs) if !used[j]]; by=j -> abs(zs[j] - zs[i]))
        for l in min(length(near), 8):-1:1
            # Members of a cluster are closer than the resolution of the jet.
            l > 1 && abs(zs[near[l]] - zs[i]) * a.order > abs(zs[i]) && continue
            f = _pole(profile, own, model, sum(j -> zs[j], near[1:l]) / l, l, scale)
            isnothing(f) && continue
            used[near[1:l]] .= true
            abs(f.location - a.centre) <= radius * a.scale && push!(out, f)
            break
        end
    end
    return out
end
# The pair of 1/(u - value). Such a map leaves the wedge of two pairs as it is up to the sign, and with it the errors.
function _inverted(a::Model, value)
    n = max(a.m, a.n)
    at(v, k, last) = k <= last ? v[k + 1] : zero(eltype(v))
    q = [at(a.p, k, a.m) - oftype(a.p[1], value) * at(a.q, k, a.n) for k in 0:n]
    return Model(a.kernel, a.centre, a.scale, a.data, [at(a.q, k, a.n) for k in 0:n], q, a.order, n, n, a.defect, a.condition, a.profile,
                 a.suspect, a.limit)
end
"""
    contained_zeros(profile, own, model, radius, value)

The points within the local `radius` where a chart has the value `value`, with multiplicities and errors: the [`contained_poles`](@ref) of
`1/(u - value)`. `leading` is the first coefficient of `u - value` there.
"""
function contained_zeros(profile::SphereProfile, own::SphereProfile, model::Model{<:PadeKernel}, radius, value)
    a = _inverted(profile.model, value)
    all(iszero, a.q) && return Feature{typeof(a.profile.h)}[]
    found = contained_poles(SphereProfile(a, profile.scale, profile.response), own, _inverted(model, value), radius, inv(profile.scale))
    return map(f -> typeof(f)(f.location, f.multiplicity, inv(f.leading), zero(f.residue), f.error, false, false, false, f.uncertain, true), found)
end
function _pole(profile, own, b, z0::Complex{S}, l, scale) where {S}
    a = profile.model
    z = convert(complex(eltype(b.q)), z0)
    left = S(Inf)
    for _ in 1:30
        q = _horner(b.q, b.n, z, Val(l + 1))
        iszero(q[l + 1]) && return nothing
        step = q[l] / (l * q[l + 1])
        abs(step) * a.order * l <= 2 * abs(z) || return nothing
        z -= step
        left = S(abs(step))
        abs(step) <= 8eps(typeof(real(z))) * abs(z) && break
    end
    t = Complex{S}(z)
    r = abs(t)
    q = _horner(b.q, b.n, z, Val(l + 1))
    p = _horner(b.p, b.m, z, Val(1))[1]
    P, top = S(abs(p)), S(abs(q[l + 1]))
    (iszero(P) || iszero(top)) && return nothing
    tail, rounding, _, _, _ = _at(own, t, _sphere_parts(own.model.profile, r))
    # The wedge and its divided derivatives, in the same three parts as for a state.
    own_wedge(k) = tail * binomial(own.model.profile.power, k) / r^k + rounding * (2 / own.model.profile.h)^k
    inherited = zeros(S, l)
    for j in axes(profile.response, 2)
        w = _horner(view(profile.response, :, j), Base.size(profile.response, 1) - 1, t, Val(l))
        inherited .+= abs2.(w)
    end
    # The 2,000 independent reciprocal enclosures in connection_poles_256
    # found a pole displaced by over 2.59 times the propagated RMS. Report
    # three for pole locations. This is still an empirical estimate.
    wedge(k) = own_wedge(k) + max(COVERAGE,3) * sqrt(inherited[k + 1])
    for k in 0:(l - 2)
        # At the nearest l-fold pole the lower derivatives of Q vanish.
        P * S(abs(q[k + 1])) <= 10 * wedge(k) || return nothing
    end
    moved = wedge(l - 1) / (l * P * top)
    left <= moved + 8eps(S) * r || return nothing # the steps did not come to an end, so this is no root
    # The jet of a rational function leaves many pairs of a pole and a zero that all but cancel. Such a pole has a residue so small that ten errors away the value
    # is an ordinary one. Then there is none.
    l == 1 && P <= 10moved * top * scale && return nothing
    x = b.centre + b.scale * z
    location = Complex{S}(x)
    error = a.scale * moved + eps(S) * abs(location)
    p, q = b.p[1:(b.m + 1)], b.q[1:(b.n + 1)]
    lead, residue = _laurent(p, q, z, l)
    R = a.scale
    return Feature{S}(location, l, Complex{S}(lead * R^l), Complex{S}(residue * R), error, false, false, false,
                      !(error * a.order < r * R), true)
end
