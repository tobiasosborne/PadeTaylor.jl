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
    return sqrt(x)
end
# The absolute estimate counts one unit of rounding for each coefficient. A jet comes from
# a recurrence, and its errors are a few units, correlated like a small change of the germ.
# On ℘, tan and rational solutions the true error at the rounding floor was up to three times
# the estimate, and a read must not exceed it.
const ROUNDINGS = 4
# The wedge of the model itself in two parts, the omitted terms and the
# rounding, from the parts of its absolute estimate.
@inline function _own_wedge(e, (a, b, c, tail, q), x, y)
    e.denominator == 0 && return tail, ROUNDINGS * a
    # The rounding q of the denominator moves the pair by |P| there.
    return tail * max(one(x), x / oftype(x, e.sound)), ROUNDINGS * ((a * x + b) * x + max(c, q * y))
end
@inline _sphere_parts(e, r) = (_parts(e, r)..., e.denominator == 0 ? zero(r) : e.roundoff * _normpoly(e.q, e.n, r))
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
    p.model.profile.denominator == 0 && iszero(length(p.response)) && return _infinite(parts[1] + parts[4])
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
    e = p.model.profile
    _bounded(e)
    S = typeof(p.scale)
    x = S(tol)
    p(zero(S)) <= x || throw(KernelFailure("Empty read domain. Increase precision or the tolerance."))
    isinf(x) && return S(Inf)
    limit = p.model.suspect ? p.model.limit : S(Inf)
    r = e.tail > 0 && x > 0 ? min(e.h * (x / e.tail)^(one(S) / e.power), 4e.h) : e.h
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
            iszero(r) && return r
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
function _simple_roots(q::Vector{T}, n) where {T}
    S = _measuretype(T)
    n = _previous(q, n)
    v = Complex{S}[q[k] for k in 1:(n + 1)]
    n <= 0 && return Complex{S}[]
    b = _balance(v, n)
    for k in 0:n
        v[k + 1] = _weight(v[k + 1], b * k)
    end
    all(isfinite, v) || return Complex{S}[]
    return map(z -> _binary(z, b), _aberth!(_seeds(v), v, (; refine=S(1) / 1000)))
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
function response!(W, a::Model{<:Union{PadeKernel,TaylorKernel}}, V)
    N = a.order
    for _ in 1:(a.n == 0 ? 0 : 2), j in N:-1:0
        y = V[j + 1]
        for i in 1:min(j, a.n)
            y += a.q[i + 1] * V[j - i + 1]
        end
        V[j + 1] = y
    end
    copyto!(W, V)
    return W
end

"""
    state_errors(profile, t, Val(D))

Errors of the value and its first `D-1` derivatives at a local parameter, as a pair:
their moduli for the model itself, and a matrix whose columns are the responses to the
independent errors of the germ. Physical units.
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
    local_ = ntuple(Val(D)) do i
        (tail * fast^(i - 1) + rounding * slow^(i - 1)) / (q * q) / a.scale^(i - 1)
    end
    columns = map(axes(p.response, 2)) do j
        w = _horner(view(p.response, :, j), Base.size(p.response, 1) - 1, x, Val(D))
        _physical(_divide(_divide(w, Q, Val(D)), Q, Val(D)), a.scale, Val(D))
    end
    return local_, columns
end
