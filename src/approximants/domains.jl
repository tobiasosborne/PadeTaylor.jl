struct ReadDomain{P, S}
    profile::P
    tolerance::S
    disc::S
end
function _tolerance(tol)
    tol >= 0 || throw(ArgumentError("Supply a nonnegative tolerance."))
    return tol
end
function read_domain(p, tol)
    isfinite(_tolerance(tol)) || throw(ArgumentError("Supply a finite nonnegative tolerance."))
    return ReadDomain(p, tol, oftype(tol, Inf))
end
function read_domain(p::KernelProfile{T, S}, tol) where {T, S}
    isfinite(_tolerance(tol)) || throw(ArgumentError("Supply a finite nonnegative tolerance."))
    _bounded(p)
    x = S(tol)
    return ReadDomain(p, x, p(zero(S)) <= x ? _disc(p, x) : -one(S))
end
Base.in(t::Number, d::ReadDomain{OracleProfile}) = isfinite(t)

_bounded(p) = isfinite(p.tail) || throw(UnboundedTail(p.order))
@inline _den(p, z) = first(_horner(p.q, p.n, z, Val(1)))

# With G the Taylor polynomial of 1/q of degree K, qG = 1 - t^(K+1) s for a
# polynomial s. Where the remainder has modulus below one, q has no zero and
# |1/q| ≤ |G|/(1 - |t^(K+1) s|). Majorants of G and s by the moduli of their
# coefficients make this one increasing function of the depth. It is
# exact for a single pole. The coefficients refer to the depth h, near the first zero.
struct ReciprocalBound{S, V}
    h::S
    g::V
    s::V
end
# The binary exponent of the depth, the number of terms, and room for them.
function _terms(p::KernelProfile{T, S}) where {T, S}
    n = p.n
    # With h^l |q_l| ≤ 1 for all l the first zero is beyond h/2, and G grows by at
    # most a factor 2 per term.
    b, size = typemax(Int), zero(S)
    @inbounds for l in 0:n
        x = p.q[l + 1]
        size += _amp(p.q, l, _exponent(p.h))
        l == 0 || iszero(x) || (b = min(b, fld(-_exponent(x) - 1, l)))
    end
    n == 0 && return 0, 0
    # The coefficients of s exceed those of G by up to ‖q‖. The number of terms makes
    # up for it close to the first zero.
    return b, clamp(16 * _exponent(size), n + 16, max(n + 16, min(256, exponent(floatmax(S)) ÷ 2)))
end
_scratch(::Type{T}, n, K) where {T} = zeros(float(T), K + 3n + 9), zeros(_measuretype(T), K + n + 2)
function _reciprocal(p::KernelProfile{T, S}, size = _terms(p), scratch = _scratch(T, p.n, last(size))) where {T, S}
    n = p.n
    (b, K), (G, g) = size, scratch
    fill!(G, zero(eltype(G)))
    # The reversed q comes first, then n zeros, G, and n more.
    @inbounds for i in 1:n
        G[n + 1 - i] = _weight(eltype(G)(p.q[i + 1]), b * i)
    end
    c = 2n + 4
    G[c + 1] = one(eltype(G))
    g[1] = one(S)
    @inbounds for k in 1:K
        G[c + k + 1] = -_correlate(G, 0, G, c - n + k, n - 1)
        g[k + 1] = abs(G[c + k + 1])
    end
    g[K + 2] = zero(S)
    @inbounds for j in 1:n
        g[K + 1 + j] = abs(_correlate(G, 0, G, c - n + K + j, n - 1))
    end
    return ReciprocalBound(ldexp(one(S), b), view(g, 1:(K + 1)), view(g, (K + 2):(K + 1 + max(n, 1))))
end
@inline function (w::ReciprocalBound)(r)
    x = r / w.h
    K = length(w.g)
    rest = 1 - _power(x, K) * _normpoly(w.s, length(w.s) - 1, x)
    return rest > 0 ? _normpoly(w.g, K - 1, x) / rest : oftype(r, Inf)
end
@inline function _disc_error(p, w, r)
    r < p.limit || return oftype(p.base, Inf)
    u = w(r)
    return isfinite(u) ? _assemble(p, _parts(p, r), inv(u)) : oftype(u, Inf)
end
function radial_error(p::KernelProfile{T, S}, ρ::Real) where {T, S}
    ρ >= 0 || throw(ArgumentError("Supply a nonnegative depth."))
    return _disc_error(p, _reciprocal(p), S(ρ))
end

# The last floating-point number with f ≤ tol, given f(lo) ≤ tol < f(hi) and f
# nondecreasing. In logarithms the estimate is nearly linear, so secants through
# the two latest points converge fast. Halve the bracket if they do not.
function _last(f::F, tol, lo, hi, flo, fhi) where {F}
    x, y, z, v = lo, flo, hi, fhi
    slow = 0
    while true
        width = hi - lo
        mid = lo + width / 2
        lo < mid < hi || return lo
        if slow < 3 && x > 0 && tol > 0 && 0 < y < Inf && 0 < v < Inf && y != v
            s = z * exp2(log2(x / z) * log2(tol / v) / log2(y / v))
            # Aim past the root by the expected error of the secant, so
            # that both ends of the bracket move.
            e = abs(s - z)
            δ = max(eps(z), min(e / 16, 4e * (e / z)))
            s += v <= tol ? δ : -δ
            lo < s < hi && (mid = s)
        elseif iszero(lo)
            mid = hi / 4
        elseif hi > 4lo
            mid = sqrt(lo) * sqrt(hi)
        end
        x, y = z, v
        z, v = mid, f(mid)
        v <= tol ? (lo = z) : (hi = z)
        slow = slow == 3 || hi - lo <= width / 2 ? 0 : slow + 1
    end
    return
end

function _constant_error(p)
    return _previous(p.q, p.n) == 0 && iszero(p.tail) &&
        (iszero(p.roundoff) || _previous(p.data, p.order) <= 0)
end
# No depth, or every depth, qualifies. Otherwise nothing.
function _trivial_radius(p::KernelProfile{T, S}, tol) where {T, S}
    _tolerance(tol)
    _bounded(p)
    p(zero(S)) <= tol || throw(KernelFailure("Empty read domain. Increase precision or the tolerance."))
    (isinf(tol) || _constant_error(p)) && return S(Inf)
    iszero(tol) && !iszero(p.tail) && return zero(S)
    return nothing
end

function _disc(p::KernelProfile{T, S}, tol, size = _terms(p), scratch = _scratch(T, p.n, last(size))) where {T, S}
    w = _reciprocal(p, size, scratch)
    f(r) = _disc_error(p, w, r)
    r = p.h
    y = f(r)
    if y <= tol
        while true
            lo, flo = r, y
            r *= 2
            isfinite(r) || return S(Inf)
            y = f(r)
            y <= tol || return _last(f, tol, lo, r, flo, y)
        end
    end
    while true
        hi, fhi = r, y
        r /= 2
        iszero(r) && return r
        y = f(r)
        y <= tol && return _last(f, tol, r, hi, y, fhi)
    end
    return
end
function radius_at(p::KernelProfile{T, S}, tol) where {T, S}
    r = _trivial_radius(p, tol)
    return r === nothing ? _disc(p, S(tol)) : r
end

# The exit from a cell on which the estimate increases.
function _crossing(p, tol, w, a, b)
    f(r) = _assemble(p, _parts(p, r), abs(_den(p, r * w)))
    y = f(a)
    return y <= tol ? _last(f, tol, a, b, y, f(b)) : a
end

# Expand q along the ray at the middle c of a cell [a,b], with eight terms and a
# majorant for the rest. The order-eight divided derivative of |q| at depth b
# bounds the whole remainder of the expansion on the cell.
const TERMS = 8
@inline _shift(v, x) = (x, Base.front(v)...)
@inline function _taylor(v, n, t, ::Val{D}) where {D}
    top = @inbounds v[n + 1] + zero(t)
    a, b = reim(t)
    r = ntuple(i -> i == 1 ? real(top) : zero(a), Val(D))
    s = ntuple(i -> i == 1 ? imag(top) : zero(a), Val(D))
    @inbounds for k in n:-1:1
        x, y = reim(v[k])
        u, l = _shift(r, oftype(a, x)), _shift(s, oftype(a, y))
        r, s = muladd.(-b, s, muladd.(a, r, u)), muladd.(b, r, muladd.(a, s, l))
    end
    return complex.(r, s)
end
function _expand(p, w, c, b)
    d = _taylor(p.q, p.n, c * w, Val(TERMS))
    y = _size(@inbounds p.q[p.n + 1])
    m = ntuple(i -> i == 1 ? y : zero(y), Val(TERMS + 1))
    @inbounds for k in p.n:-1:1
        m = muladd.(b, m, _shift(m, _size(p.q[k])))
    end
    x = one(w)
    for j in 2:TERMS
        x *= w
        d = Base.setindex(d, d[j] * x, j)
    end
    return d, m[TERMS + 1]
end
# The least distance of a segment from the origin.
@inline function _chord(x, y)
    d = y - x
    iszero(d) && return abs(x)
    a = clamp(-real(conj(x) * d) / abs2(d), 0, 1)
    return abs(x + a * d)
end
# A lower bound of |q| at the right end of the cell.
@inline function _right(d, m, u)
    y = d[TERMS]
    for j in (TERMS - 1):-1:1
        y = muladd(u, y, d[j])
    end
    return max(abs(y) - m * u^TERMS, zero(u))
end

# Does the estimate stay below the tolerance on the cell with middle c and half
# width u? The weights v belong to its right end b, where |q| ≥ y. Return
# :inside, :unknown, or :crossing if the estimate only increases and ends above.
#
# Two tests clear a cell. The weights increase with the depth, so the least |q|
# with the weights at b bounds the estimate. This suffices far from the edge of
# the domain. Write otherwise E = a + F + tail with F = (b + c/|q|)/|q|, and let
# L ≥ 0 bound the logarithmic derivative of |q| along the ray from above. The
# term a never decreases, and b and c grow at the relative rate growth/b or
# faster. So F falls at most at the rate h = 2L - growth/b, and the tail grows
# at the rate g = power/b - 2L or faster. If h ≤ 0 ≤ g, then E increases.
# Otherwise it increases where the tail exceeds h/g of the largest F, and
# elsewhere it is at most a + (1 + h/g) F. If this is below the tolerance, the
# value at b decides, and no subdivision towards the edge is needed. On the way
# to a pole L vanishes and all terms increase. The pointwise estimate can dip below
# the tolerance again behind a pole, so endpoint values alone prove nothing.
@inline function _clear(p, tol, d, sizes, m, u, b, y, v, growth)
    rest, slope = m * u, TERMS * m * u
    for j in TERMS:-1:3
        rest = (rest + sizes[j]) * u
        slope = (slope + (j - 1) * sizes[j]) * u
    end
    rest *= u
    low = _chord(d[1] - u * d[2], d[1] + u * d[2]) - rest
    low > 0 || return :unknown
    _assemble(p, v, low) <= tol && return :inside
    # Re(q̄ q′) with q = d₁ + d₂x + O(rest) and q′ = d₂ + O(slope).
    x = sizes[2]
    L = real(conj(d[1]) * d[2]) + abs2(d[2]) * u + (sizes[1] + x * u + rest) * slope + rest * x
    if L > 0
        g = inv(low)
        L *= g * g
        rate = p.power / b - 2L
        fall = max(2L - growth / b, zero(L))
        rate > 0 || return :unknown
        iszero(fall) || v[1] + (v[2] + v[3] * g) * g * (1 + fall / rate) <= tol || return :unknown
    end
    return _assemble(p, v, y) <= tol ? :inside : :crossing
end

# The rate rB′/B of a sum or a maximum B of monomials with positive coefficients never
# decreases in the depth r, and rates of a product add. So the rate of the rounding terms
# b and c at one depth is a lower bound for all later ones.
@inline function _growth(v, n, r)
    x, d = _majorants(v, n, r, Val(2))
    return iszero(x) ? oftype(x, Inf) : r * d / x
end
function _growth(p, r)
    x = _growth(p.q, p.n, r)
    p.denominator == 1 || return min(x, _growth(p.p, p.m, r))
    # For tau c has the factor a, a constant plus the largest term of the jet.
    y, top, k = one(r), zero(r), 0
    for l in 0:p.order
        z = _size(p.data[l + 1]) * y
        z > top && ((top, k) = (z, l))
        y *= r
    end
    top *= p.loss
    return iszero(top) ? x : x + k * top / (p.base + top)
end

# The first exit from the sublevel set on [a,b], or b. The left end belongs to
# the set. `v` and `q` are the weights and |q| at b. March in cells, and take the
# next width from the expansion at hand. Without `locate` any number below b will
# do for an exit. The weights a, b, c at the far end bound those of all cells.
# They cost a pass over the jet, so renew them only if small cells fail.
@inline _weights(p, v, r, renew) = renew ? _parts(p, r) : (v[1], v[2], v[3], _tail(p, r))
function _exit(p, tol, w, a::S, b::S, q::S, v, locate)::S where {S}
    u = (b - a) / 2
    small, grow, renew = u / 16, true, false
    growth = zero(S)
    while a < b
        # Leave no sliver behind.
        last = 8u >= 3 * (b - a)
        last && (u = (b - a) / 2)
        c = a + u
        r = last ? b : c + u
        a < c < r || return a
        d, m = _expand(p, w, c, r)
        sizes = map(_size, d)
        y, x = last ? (q, v) : (_right(d, m, u), _weights(p, v, r, renew))
        state = _clear(p, tol, d, sizes, m, u, r, y, x, growth)
        if state === :unknown && iszero(growth)
            # Rounding may decide here. This needs another pass over the model.
            growth = _growth(p, a)
            state = _clear(p, tol, d, sizes, m, u, r, y, x, growth)
        end
        if state === :crossing && !last
            # The estimate increases, so its exact value at r decides.
            y, x = abs(_den(p, r * w)), _parts(p, r)
            _assemble(p, x, y) <= tol && (state = :inside)
        end
        if state === :inside
            a = r
            grow && (u *= 2)
            grow = true
            continue
        elseif state === :crossing
            return locate ? _crossing(p, tol, w, a, r) : a
        end
        # The middle may lie outside already.
        z = abs(d[1])
        x = _weights(p, v, c, renew)
        if _assemble(p, x, z) > tol
            x = _parts(p, c)
            if _assemble(p, x, z) > tol
                locate || return a
                b, q, v = c, z, x
            end
            renew = true
        end
        l = u / 2
        while l > u / 16 && _clear(p, tol, d, sizes, m, l, c, z, x, growth) !== :inside
            l /= 2
        end
        u, grow = l, false
        renew |= u < small
    end
    return b
end
function Base.in(t::Number, d::ReadDomain{<:KernelProfile{T, S}}) where {T, S}
    p = d.profile
    z = t isa Real ? S(t) : Complex{S}(t)
    r = abs(z)
    r <= d.disc && return isfinite(r)
    isfinite(r) && r < p.limit && d.disc >= 0 || return false
    q, v = abs(_den(p, z)), _parts(p, r)
    _assemble(p, v, q) <= d.tolerance || return false
    return _exit(p, d.tolerance, z / r, oftype(r, d.disc), r, q, v, false) == r
end
function radius_at(p::KernelProfile{T, S}, tol, dir::Number) where {T, S}
    isfinite(dir) && !iszero(dir) || throw(ArgumentError("Supply a finite nonzero direction."))
    r = _trivial_radius(p, tol)
    r === nothing || return r
    return _along(p, S(tol), dir isa Real ? S(sign(dir)) : Complex{S}(dir) / S(abs(dir)))
end
function _along(p::KernelProfile{T, S}, x, w) where {T, S}
    lo = _disc(p, x)
    # Without a denominator the estimate depends on the depth only.
    p.n == 0 && return lo
    while lo < p.limit && isfinite(lo)
        hi = min(iszero(lo) ? p.h : 3lo / 2, p.limit)
        r = _exit(p, x, w, lo, hi, abs(_den(p, hi * w)), _parts(p, hi), true)
        r < hi && return r
        lo = hi
    end
    return lo
end
