# All polynomials are in the local coordinate. The absolute truncation
# coefficient is stored at a power-of-two depth h to preserve covariance.
struct KernelProfile{T, S}
    data::Vector{T}
    p::Vector{T}
    q::Vector{T}
    order::Int
    m::Int
    n::Int
    h::S
    base::S
    value::S
    roundoff::S
    loss::S
    tail::S
    rate::S
    power::Int
    denominator::Int
    sound::S
    compensate::Bool
    limit::S
end
struct OracleProfile end
errorprofile(::ClosedForm) = OracleProfile()
errorprofile(a::Model) = a.profile
(::OracleProfile)(t) = zero(real(t))
radial_error(::OracleProfile, r) = zero(r)
radius_at(::OracleProfile, tol) = tol >= 0 ? Inf : throw(ArgumentError("Use a nonnegative tolerance."))
radius_at(p::OracleProfile, tol, dir) = radius_at(p, tol)

_amp(v, i, b) = ldexp(abs(float(v[i + 1])), b * i)
function _previous(v, k)
    while k >= 0 && iszero(v[k + 1])
        k -= 1
    end
    return k
end

# Next innovation of the table times SAFETY bounds the tail of an entry. The
# first missing term is not the only one, and innovations scatter
# about their envelope.
const SAFETY = 3 // 2
function _table_forecast!(ws::KernelWorkspace{T}, N, size, best, start) where {T}
    S = _measuretype(T)
    a, _ = _forecast!(ws.levels, ws.record, N, 0, S)
    sound = size
    if !_sound(size, best, 0)
        # The entry itself carries a spurious pair. Its residual combines the
        # known ones of the sound entry with weights that sum to size/best.
        sound = best
        @inbounds for k in start:N
            a = max(a, ws.record[k + 1])
        end
    end
    return a * S(SAFETY) * size * sound, sound
end

function _profile(ws::KernelWorkspace{T}, k, N, m, n, d, cond, loss, origin, b, R, suspect, limit, tol, forecast=true) where {T}
    S = _measuretype(T)
    h = ldexp(one(S), b)
    u, y = ws.data, ws.levels
    e = _isexact(T) ? zero(S) : eps(S)
    value = max(e * _amp(u, 0, b), e / 2 * origin)
    base = max(value, e * origin)
    power = N + 1
    rate, sound = zero(S), S(Inf)
    denominator = 0
    compensate = false
    if k isa TauKernel
        denominator = 1
        H = _height(k.density)
        a, rate = _forecast!(y, ws.record, N + H, b, S)
        a *= S(abs(_logweight(k.density)))
        for l in H:-1:1
            a *= (power + l) / h / S(R)
        end
    elseif k isa PadeKernel && k.n > 0
        denominator = 2
        size = zero(S)
        for l in 0:n
            size += _amp(ws.q, l, b)
        end
        # Evaluating q near the depth h loses this factor in accuracy.
        # A line of poles and zeros along a cut loses many digits.
        compensate = size > 32
        if d > 0
            # The contact is known to fail within the jet.
            power = N + 1 - d
            v = zero(T)
            for i in 0:min(power, n)
                v += ws.q[i + 1] * u[power + 1 - i]
            end
            a = ldexp(S(abs(v)), b * power)
        elseif !forecast
            a = zero(S)
        else
            best, start, c, L = _record!(ws, k.m, k.n)
            gap = iszero(e) ? e : _disagreement(ws, N, n, b, ws.columns, c, L)
            a, sound = _table_forecast!(ws, N, size, best, start)
            if !iszero(e)
                noise = e * _jet_noise(ws, N, n, b)
                # Either solution may have lost its accuracy on weak pivots. Then
                # the record of the recurrence is not to be trusted.
                if gap > max(a, 10noise)
                    best, start = _solve_record!(ws, k.m, k.n, tol)
                    a, sound = _table_forecast!(ws, N, size, best, start)
                    gap = min(10cond * noise, _sensitivity(ws, k.m, k.n, N, n, b, tol))
                end
                # The other denominator suffers from rounding as well, so allow
                # three times the disagreement.
                a = max(a, 3gap) + noise
            end
        end
    else
        a, rate = _forecast!(y, ws.w, N, 0, S)
    end
    h > 0 && all(isfinite, (h, base)) || throw(KernelFailure("Error estimate overflow. Rescale or increase precision."))
    return KernelProfile(u, ws.p, ws.q, N, m, n, h, base, value, e, denominator == 2 ? max(2e, loss) : 2e, a, rate, power, denominator, sound, compensate, suspect ? limit : S(Inf))
end

# Majorants of polynomials on a disc. Four interleaved Horner chains
# keep them as cheap as one evaluation.
@inline _coefficient(v, k, n) = @inbounds k <= n ? _size(v[k + 1]) : zero(_size(v[1]))
@inline _link(f::F, x, s, v, k) where {F} = ntuple(j -> f(x[j] * s, @inbounds _size(v[k + j])), Val(4))
@inline function _chains(f::F, v, n, r) where {F}
    top = 4 * ((n + 1) ÷ 4)
    s = (r * r) * (r * r)
    x = ntuple(j -> zero(r) + _coefficient(v, top + j - 1, n), Val(4))
    for k in (top - 4):-4:0
        x = _link(f, x, s, v, k)
    end
    return f(x[1], r * f(x[2], r * f(x[3], r * x[4])))
end
@inline _normpoly(v, n, r) = _chains(+, v, n, r)
@inline _largest(v, n, r) = _chains(max, v, n, r)

# Repeated squaring. The compensated power of Base is several times slower.
@inline function _power(x, k)
    y = one(x)
    while k > 0
        isodd(k) && (y *= x)
        x *= x
        k >>= 1
    end
    return y
end
@inline function _tail(p, r)
    (iszero(p.tail) || iszero(r)) && return zero(p.tail)
    x = r / p.h
    gap = 1 - p.rate * x
    return gap > 0 ? p.tail * _power(x, p.power) / gap : oftype(p.tail, Inf)
end

# E = a + (b + c/|q|)/|q| + tail/(|q| w), where w=1 for tau and
# w=min(|q|,sound) for Padé. A denominator grown beyond the sound one contains
# a far spurious factor, which numerator and denominator share.
@inline function _parts(p, r)
    e = p.roundoff
    a = p.base
    iszero(e) || (a += p.loss * _largest(p.data, p.order, r))
    tail = _tail(p, r)
    p.denominator == 0 && return (a, zero(a), zero(a), tail)
    c = (p.denominator == 1 ? a : p.value) * _normpoly(p.q, p.n, r)
    b = p.denominator == 1 ? zero(a) : e * _normpoly(p.p, p.m, r)
    return (a, b, c, tail)
end
@inline _width(p, q) = p.denominator == 2 ? min(q, oftype(q, p.sound)) : one(q)
@inline function _assemble(p, (a, b, c, tail), q)
    iszero(q) && return oftype(float(q), Inf)
    x = a + (b + c / q) / q + tail / (q * _width(p, q))
    # Far outside, products of zero and infinity.
    return isnan(x) ? oftype(x, Inf) : x
end
@inline function (p::KernelProfile)(t)
    r = abs(float(t))
    r >= p.limit && return oftype(p.base, Inf)
    q = abs(first(_horner(p.q, p.n, float(t), Val(1))))
    return _assemble(p, _parts(p, r), q)
end

_decay(ws, k, N, n, b, tol) = (false, one(_measuretype(eltype(ws.q))))
function _decay(ws, k::TauKernel, N, n, b, tol)
    S = _measuretype(eltype(ws.q))
    q = ws.q
    i = _previous(q, n)
    j = _previous(q, i - 1)
    l = _previous(q, j - 1)
    l < 4 && return false, one(S)
    u, v, w = _amp(q, i, b), _amp(q, j, b), _amp(q, l, b)
    r = (v / u)^(one(S) / (i - j))
    s = (w / v)^(one(S) / (j - l))
    stationary = abs(r / s - 1) * i < inv(sqrt(S(i))) && u * r^i > tol.rank
    info = _radius(ws.data, N, one(S))
    mismatch = info isa RadiusEstimate && info.kind == Pole && info.exponent_error < inv(sqrt(S(N))) &&
        abs(info.exponent + _height(k.density)) > info.exponent_error
    # Compare convergence at the scale of the original jet. A stationary
    # ratio far out in a decaying tau tail does not indicate a residual
    # singularity at the first obstruction of u.
    if info isa NoSingularity
        stationary = false
    else
        scale = info.distance
        stationary &= abs(float(q[i + 1])) * scale^i > sqrt(tol.noise) * _normpoly(q, i, scale)
    end
    return stationary || mismatch, ldexp(r, b)
end
