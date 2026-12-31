struct ReadDomain{P, S}
    profile::P
    tolerance::S
end
function read_domain(p, tol)
    tol >= 0 && isfinite(tol) || throw(ArgumentError("Supply a finite nonnegative tolerance."))
    return ReadDomain(p, tol)
end
Base.in(t::Number, d::ReadDomain{OracleProfile}) = isfinite(t)

@inline _den(p, z) = first(_horner(p.q, p.n, z, Val(1)))

# Schur reduction of q(r z). Cancelling the leading coefficient against
# the reversed conjugate preserves the interior zero count by Rouché.
function _zero_inside(p, r)
    p.n == 0 && return false
    a = [float(p.q[i + 1]) * r^i for i in 0:p.n]
    for k in p.n:-1:1
        abs(a[k + 1]) < abs(a[1]) || return true
        c = a[k + 1] / conj(a[1])
        for i in 1:((k + 2) ÷ 2)
            j = k + 2 - i
            x, y = a[i], a[j]
            a[i] = x - c * conj(y)
            a[j] = y - c * conj(x)
        end
    end
    return false
end

# The chord misses the curve by at most max|f''| (b-a)^2/8. This
# gives a lower bound even for a very narrow dip between two samples.
@inline function _chord(x, y)
    d = y - x
    iszero(d) && return abs(x)
    a = clamp(-real(conj(x) * d) / abs2(d), 0, 1)
    return abs(x + a * d)
end
function _arc(p, r, lo, hi, x, y, remainder, best, accuracy, need)
    best < need && return best
    lower = _chord(x, y) - remainder
    lower >= (iszero(need) ? best - accuracy : min(best - accuracy, need)) && return best
    mid = (lo + hi) / 2
    (mid == lo || mid == hi) && return best
    point = r * cis(mid)
    if p.n * (hi - lo) < 1
        z, d, dd = _horner(p.q, p.n, point, Val(3))
        # Near a cut the global bound may exceed the local curvature
        # by many orders. Bound the third derivative by n times the
        # global second derivative majorant and expand at the midpoint.
        localrem = abs(point * d + 2point^2 * dd) * (hi - lo)^2 / 8
        localrem += remainder * p.n * (hi - lo) / 2
        _chord(x, y) - localrem >= (iszero(need) ? best - accuracy : min(best - accuracy, need)) && return best
    else
        z = _den(p, point)
    end
    best = min(best, abs(z))
    left = _arc(p, r, lo, mid, x, z, remainder / 4, best, accuracy, need)
    return _arc(p, r, mid, hi, z, y, remainder / 4, left, accuracy, need)
end

function _circlemin(p, r, need = zero(r))
    p.n == 0 && return one(r)
    _zero_inside(p, r) && return zero(r)
    curvature = zero(r)
    for i in p.n:-1:1
        curvature = r * (curvature + i^2 * abs(float(p.q[i + 1])))
    end
    x = _den(p, complex(r))
    # Work to the accuracy resolvable in the polynomial, including
    # cancellation, and no finer.
    S = typeof(r)
    accuracy = eps(S) * (p.n + 1) * _normpoly(p.q, p.n, r)
    θ = 2S(π)
    return _arc(p, r, zero(r), θ, x, x, curvature * θ^2 / 8, abs(x), accuracy, need)
end

function radial_error(p::KernelProfile{T, S}, ρ::Real) where {T, S}
    ρ >= 0 || throw(ArgumentError("Supply a nonnegative depth."))
    r = S(ρ)
    r >= p.limit && return S(Inf)
    # The radial weights increase, and 1/q is holomorphic up to the
    # first pole. The maximum over that disc is on its boundary.
    return _assemble(_parts(p, r), _circlemin(p, r))
end

function _inside_disc(p, r, tol)
    r < p.limit || return false
    a, b, c = _parts(p, r)
    a > tol && return false
    p.n == 0 && return a + b + c <= tol
    if b == 0 && c == 0
        return !_zero_inside(p, r)
    end
    a == tol && return false
    need = (b + sqrt(b * b + 4c * (tol - a))) / (2 * (tol - a))
    return _assemble((a, b, c), _circlemin(p, r, need)) <= tol
end
function _constant_error(p)
    return _previous(p.q, p.n) == 0 && iszero(p.tail) &&
        (iszero(p.roundoff) || _previous(p.data, p.order) <= 0)
end

function radius_at(p::KernelProfile{T, S}, tol) where {T, S}
    p(zero(S)) <= tol || throw(KernelFailure("Empty read domain. Increase precision or the tolerance."))
    (isinf(tol) || _constant_error(p)) && return S(Inf)
    iszero(tol) && !iszero(p.tail) && return zero(S)
    lo, hi = zero(S), p.h
    while _inside_disc(p, hi, tol)
        lo, hi = hi, hi * 2
        isfinite(hi) || return S(Inf)
    end
    while true
        mid = lo + (hi - lo) / 2
        (lo == mid || mid == hi) && return lo
        if tol isa AbstractFloat && hi - lo <= eps(typeof(tol)) * lo
            return lo
        end
        if _inside_disc(p, mid, tol)
            lo = mid
        else
            hi = mid
        end
    end
    return
end

# Second derivative of q along a ray, bounded over [0, r].
function _bend(p, r)
    rem = zero(r)
    for i in p.n:-1:2
        rem = rem * r + i * (i - 1) * abs(float(p.q[i + 1]))
    end
    return rem
end

# Search left first. The pointwise estimate can dip back below tolerance
# after a pole, so a bisection on endpoint values alone would be unsound.
# The curvature bound is taken over [0, hi] and not over the whole ray.
# A denominator with large high coefficients otherwise forces an
# enormous subdivision close to the centre.
function _visible(p, tol, dir, lo, hi, x, y)
    parts = _parts(p, hi)
    lower = _chord(x, y) - _bend(p, hi) * (hi - lo)^2 / 8
    lower > 0 && _assemble(parts, lower) <= tol && return hi
    mid = (lo + hi) / 2
    (mid == lo || mid == hi) && return lo
    z = _den(p, dir * mid)
    left = _visible(p, tol, dir, lo, mid, x, z)
    left < mid && return left
    return _visible(p, tol, dir, mid, hi, z, y)
end
function _segment(p, tol, dir, r)
    return _visible(p, tol, dir, zero(r), r, one(dir), _den(p, dir * r))
end
function Base.in(t::Number, d::ReadDomain{<:KernelProfile})
    p = d.profile
    isfinite(t) && p(t) <= d.tolerance || return false
    iszero(t) && return true
    r = abs(float(t))
    return _segment(p, d.tolerance, t / r, r) == r
end
function radius_at(p::KernelProfile{T, S}, tol, dir::Number) where {T, S}
    isfinite(dir) && !iszero(dir) || throw(ArgumentError("Supply a finite nonzero direction."))
    p(zero(S)) <= tol || throw(KernelFailure("Empty read domain. Increase precision or the tolerance."))
    (isinf(tol) || _constant_error(p)) && return S(Inf)
    iszero(tol) && !iszero(p.tail) && return zero(S)
    w = float(dir) / abs(float(dir))
    r = min(p.h, p.limit)
    while isfinite(r)
        z = _segment(p, tol, w, r)
        (z < r || r == p.limit) && return z
        r = min(2r, p.limit)
    end
    return S(Inf)
end
