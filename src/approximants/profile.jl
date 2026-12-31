# All polynomials are in the local coordinate. The absolute truncation
# coefficient is stored at a power-of-two depth h to preserve covariance.
struct KernelProfile{T, S}
    data::Vector{T}
    projection::Vector{T}
    projected::Bool
    p::Vector{T}
    q::Vector{T}
    order::Int
    m::Int
    n::Int
    h::S
    base::S
    roundoff::S
    tail::S
    power::Int
    denominator::Int
    cut::Bool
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

# Estimate the support lattice before computing a ratio. Relative roundoff
# at a symmetry zero is set by neighbouring occupied terms. The two end
# bands refine a secant that may start or end on a roundoff-sized sample.
function _support!(v, projection, N, b, tol)
    S = _measuretype(eltype(v))
    exact = _isexact(eltype(v))
    # Two resolved consecutive coefficients disprove a proper sublattice.
    if N >= 1 && !iszero(v[1]) && !iszero(v[2])
        exact && return 1, 0
        peak = zero(S)
        for k in 0:min(4, N)
            peak = max(peak, _amp(v, k, b))
        end
        if min(_amp(v, 0, b), _amp(v, 1, b)) > sqrt(tol.rank) * peak
            return 1, 0
        end
    end
    i = 0
    while i < N && iszero(v[i + 1])
        i += 1
    end
    j = _previous(v, N)
    i >= j && return 1, i
    if !exact
        @inbounds for k in (i + 1):min(i + N ÷ 4, j - 1)
            _amp(v, k, b) > _amp(v, i, b) && (i = k)
        end
        @inbounds for k in (j - 1):-1:max(j - N ÷ 4, i + 1)
            _amp(v, k, b) > _amp(v, j, b) && (j = k)
        end
        b = fld(exponent(abs(v[i + 1])) - exponent(abs(v[j + 1])), j - i)
    end
    start, g = -1, 0
    !exact && fill!(projection, zero(eltype(v)))
    @inbounds for k in 0:N
        iszero(v[k + 1]) && continue
        if !exact
            level = _amp(v, k, b)
            localmax = level
            # Until a smaller common divisor appears the full candidate
            # stride must be visible, even at the last available sample.
            reach = max(3, g)
            for l in max(0, k - reach):min(N, k + reach)
                localmax = max(localmax, _amp(v, l, b))
            end
            if level <= sqrt(tol.rank) * localmax
                projection[k + 1] = v[k + 1]
                continue
            end
        end
        if start < 0
            start = k
        else
            g = gcd(g, k - start)
            g == 1 && return 1, start
        end
    end
    # A ratio of two uncertain entries loses precision at both ends.
    # Require half the working digits for lattice detection, then charge
    # every projected coefficient to the profile at its full magnitude.
    if g > 1 && !exact
        for k in 0:N
            missed = k < start || (k - start) % g != 0 || !iszero(projection[k + 1])
            projection[k + 1] = missed ? v[k + 1] : zero(eltype(v))
            missed && (v[k + 1] = zero(eltype(v)))
        end
    end
    return max(1, g), max(0, start)
end

# A lacunary jet need not lie on a single proper sublattice. Inspect
# a whole suffix for a resolved term before estimating a slope.
function _occupied(v, k, b, tol, last)
    i = _previous(v, k)
    while i > 0
        level = _amp(v, i, b)
        peak = maximum(j -> _amp(v, j, b), max(0, i - 3):min(last, i + 3))
        level > sqrt(tol.rank) * peak && break
        i = _previous(v, i - 1)
    end
    return i
end

# Estimate a log slope over two successive gaps, with the most recent
# slope as a safeguard against a disappearing penultimate coefficient.
function _next(v, k, b, step, tol)
    S = _measuretype(eltype(v))
    i = _occupied(v, k, b, tol, k)
    i < step && return zero(S), k + 1
    j = _occupied(v, i - step, b, tol, k)
    j < 0 && return zero(S), k + 1
    l = _occupied(v, j - step, b, tol, k)
    gap = i - j
    a, c = _amp(v, i, b), _amp(v, j, b)
    # A geometric progression of occupied-index gaps is observable
    # only with at least four terms. Continue the gap ratio as well as
    # the coefficient rate, with no assumed absolute period.
    if l >= step && gap > j - l
        last = _occupied(v, l - step, b, tol, k)
        if last >= 0 && gap * (l - last) == (j - l)^2
            forecast = round(Int, gap^2 // (j - l))
            if i + forecast > k
                return a * (a / c)^(S(forecast) / gap), i + forecast
            end
        end
    end
    next = i + gap
    if next <= k
        # The observed gap failed to repeat. Forecast at the first
        # unknown index rather than extrapolating a known zero.
        return a * (a / c)^(S(k + 1 - i) / gap), k + 1
    end
    recent = a / c
    l < 0 && return a * recent, next
    previous = _amp(v, l, b)
    if i - j == j - l
        trend = sqrt(a / previous)
        return a * max(trend, min(recent, sqrt(trend))), next
    end
    return a * (a / previous)^(S(gap) / (i - l)), next
end

# For gapped jets compare distinct entries in the table of the occupied
# powers. The unknown next input term cancels, just as on the dense table.
function _neighbor!(ws, m, n, b, degree, tol, step)
    T = eltype(ws.data)
    S = _measuretype(T)
    h = _isexact(T) ? 0 : b
    j, _ = _dependence!(ws, m, n, tol)
    V = ws.witness
    iszero(V[1, j]) && return zero(S)
    k = m + n + step
    acc = zero(T)
    for i in step:max(j - 1, degree)
        x = i < j ? V[i + 1, j] / V[1, j] : zero(T)
        y = i <= degree ? _weight(ws.q[i + 1], h * i) : zero(T)
        acc += (x - y) * ws.w[k + 1 - i]
    end
    return ldexp(S(abs(acc)), (b - h) * k)
end

# Linearise qf=p with fixed contact. The error in p/q has numerator
# trunc_N(q² δf). The first term lost by truncation is an uncertainty
# in the neighbour spread even when both fitted entries nearly coincide.
# The products can overflow when the data do not, so balance every
# factor. The witness columns are free once the entry is known.
function _spread_noise(ws, n, N, b, e)
    v = zero(e)
    n == 0 && return v
    q = ws.witness
    @inbounds for j in 0:n
        q[j + 1, 1] = _weight(ws.q[j + 1], b * j)
    end
    @inbounds for k in 1:min(2n, N + 1)
        s = zero(eltype(q))
        @simd for j in max(0, k - n):min(k, n)
            s += q[j + 1, 1] * q[k - j + 1, 1]
        end
        v += abs(s * _weight(ws.data[N + 2 - k], b * (N + 1 - k)))
    end
    return e * v
end

# Two comparable modes can cancel in the last coefficient. Extrapolate
# the order-two recurrence as an independent alternative to a ratio.
function _two_mode(v, n, b, step, tol)
    S = _measuretype(eltype(v))
    n < 3step && return zero(S)
    x, y, z, w = ntuple(4) do i
        k = n - (4 - i) * step
        _weight(float(v[k + 1]), b * k)
    end
    Δ = x * z - y * y
    abs(Δ) > sqrt(tol.rank) * (abs(x * z) + abs2(y)) || return zero(S)
    next = ((w * x - y * z) * w + (z * z - y * w) * z) / Δ
    return S(abs(next))
end

function _profile(ws::KernelWorkspace{T}, k, N, m, n, d, spread, b, R, stride, offset, tol, suspect, limit) where {T}
    S = _measuretype(T)
    h = ldexp(one(S), b)
    u = ws.data
    e = _isexact(T) ? zero(S) : eps(S)
    base = e * _amp(u, offset, b)
    if !iszero(e) && N >= 2
        # The scale at the origin must also reflect the uncertainty
        # of translating a jet by working precision.
        base = max(base, e * _amp(u, 1, b), e * _amp(u, 2, b))
    end
    power = N + 1
    cut = false
    denom = 0
    if k isa TauKernel
        H = _height(k.density)
        step = gcd(stride, offset + H)
        a, power = _next(ws.q, n, b, step, tol)
        if power <= N + H && _previous(ws.q, N + H) == n
            a = zero(S)
        end
        # On an order-two Cauchy envelope the ratio over a support
        # gap s falls like n^(-s/2). Advance it by one gap.
        if n > step && power == n + step
            a *= (S(n) / power)^(S(step) / 2)
        end
        power = max(1, power - H)
        a *= 2S(abs(_logweight(k.density)))
        for l in H:-1:1
            a *= (power + l) / h / S(R)
        end
        denom = _factorial_decay_safe(u, N) ? 3 : 1
    elseif k isa PadeKernel && k.n > 0
        denom = 2
        if d > 0
            power = N + 1 - d
            v = zero(T)
            for i in 0:min(power, n)
                v += ws.q[i + 1] * u[power + 1 - i]
            end
            a = ldexp(S(abs(v)), b * power)
        elseif !iszero(spread)
            a = spread
        else
            gap = stride - mod(N - offset, stride)
            power = N + gap
            a = zero(S)
            # Skip non-normal blocks, including the two adjacent columns
            # that round to the same reduced entry on a symmetry lattice.
            for shift in stride:max(k.m, k.n)
                left = shift <= k.m ? _neighbor!(ws, k.m - shift, k.n + shift, b, n, tol, gap) : zero(S)
                right = shift <= k.n ? _neighbor!(ws, k.m + shift, k.n - shift, b, n, tol, gap) : zero(S)
                a = left + right
                if !iszero(a)
                    if shift > stride && min(left, right) > 0
                        a = sqrt(left) * sqrt(right)
                    end
                    break
                end
                # A relation with slack on both sides may reproduce a
                # rational function exactly through all given data.
                m + n + 2stride < N && break
            end
        end
        # A long terminal gap can put all neighbours in the same
        # polynomial block. Absence of a spread is then no evidence for
        # zero truncation (for example at a lacunary natural boundary).
        if iszero(a) && n == 0 && m < N
            a, power = _next(u, N, b, stride, tol)
        end
        if !iszero(e) && power == N + 1 && n > 0
            a += _spread_noise(ws, n, N, b, e)
        end
        if n > 0
            info = _radius(u, N, one(S))
            cut = info isa RadiusEstimate && info.kind != Pole
        end
    else
        a, power = _next(u, N, b, stride, tol)
        if power == N + stride
            a = hypot(a, _two_mode(u, N, b, stride, tol))
        end
    end
    h > 0 && all(isfinite, (h, base, a)) || throw(KernelFailure("Error estimate overflow. Rescale or increase precision."))
    return KernelProfile(u, ws.projection, stride > 1 && !_isexact(T), ws.p, ws.q, N, m, n, h, base, e, a, power, denom, cut, suspect ? limit : S(Inf))
end

@inline function _normpoly(v, n, r)
    x = abs(float(v[n + 1]))
    @inbounds for i in n:-1:1
        x = muladd(x, r, abs(float(v[i])))
    end
    return x
end

# The largest weighted data term, one majorant for the numerator
# and one for the denominator. The two reciprocals are essential at poles.
@inline function _parts(p, r)
    tail = iszero(p.tail) ? zero(p.tail) : p.tail * (r / p.h)^p.power
    e = p.roundoff
    a = p.base
    p.projected && (a += _normpoly(p.projection, p.order, r))
    if !iszero(e)
        x = zero(a)
        @inbounds for i in (p.order + 1):-1:1
            x = max(r * x, abs(float(p.data[i])))
        end
        a += 2e * x
    end
    p.denominator == 0 && return (a + tail, zero(a), zero(a))
    if p.denominator == 1 || p.denominator == 3
        if p.denominator == 3
            # For an entire input, the product of its known polynomial
            # with τ also resolves terms beyond the contact order. Track
            # their scale when the truncated exponential grows rapidly.
            high = zero(a)
            @inbounds for i in p.order:-1:1
                high = r * (high + abs(float(p.data[i + 1])))
            end
            tail += high * r^p.n * abs(float(p.q[p.n + 1]))
        end
        return (a, tail, a * _normpoly(p.q, p.n, r))
    end
    num = e * _normpoly(p.p, p.m, r)
    den = p.base * _normpoly(p.q, p.n, r)
    return (a, num, tail + den)
end
@inline function _assemble(w, q)
    iszero(q) && return oftype(float(q), Inf)
    return w[1] + (w[2] + w[3] / q) / q
end
@inline function (p::KernelProfile)(t)
    r = abs(float(t))
    r >= p.limit && return oftype(p.base, Inf)
    q = abs(first(_horner(p.q, p.n, float(t), Val(1))))
    return _assemble(_parts(p, r), q)
end

_factorial_decay_safe(u, N) = N >= 6 && _factorial_decay(u, N)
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
