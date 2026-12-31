# Error = local roundoff + sensitivity to data in the tail + truncation.
# All three amplitudes refer to the same binary reference depth h.
struct KernelProfile{S}
    h::S
    base::S
    slope::S
    build::S
    degree::Int
    tail::S
    power::Int
    rate::S
    cutoff::S
    cut::S
    branch::S
end
struct OracleProfile end
errorprofile(::ClosedForm) = OracleProfile()
errorprofile(a::Model) = a.profile
(::OracleProfile)(ρ) = zero(ρ)
radius_at(::OracleProfile, tol) = tol >= 0 ? Inf : throw(ArgumentError("Use a nonnegative tolerance."))

@inline function (p::KernelProfile)(ρ)
    ρ >= 0 || throw(ArgumentError("Supply a nonnegative depth."))
    x = ρ / p.h
    r = iszero(p.slope) ? p.base : p.base + p.slope * x
    iszero(p.build) || (r += p.build * x^p.degree)
    if !iszero(p.cut)
        # Uniformise a single radial slit. For sqrt(1-z) the diagonal
        # error involves the (N+1)st power of this coordinate.
        u = min(one(x), x * p.cut)
        w = u / (1 + sqrt(1 - u))^2
        r += p.branch * w^p.power
    end
    iszero(p.tail) && return r
    # The two neighboring denominators contribute two rms gains. Their
    # product is a geometric sum in squared depth, clipped at N+1.
    gain = iszero(p.rate) ? one(x) : inv(max(p.cutoff, one(x) - (p.rate * x)^2))
    return r + p.tail * x^p.power * gain
end
function radius_at(p::KernelProfile{S}, tol) where {S}
    tol >= p.base || throw(KernelFailure("Empty read domain. Increase precision or the tolerance."))
    (isinf(tol) || (iszero(p.slope) && iszero(p.build) && iszero(p.tail))) && return S(Inf)
    lo, hi = zero(S), p.h
    while p(hi) <= tol
        lo, hi = hi, 2hi
        isfinite(hi) || throw(KernelFailure("Radius out of range. Change the local scale."))
    end
    while true
        m = lo + (hi - lo) / 2
        (lo == m || m == hi) && return lo
        if p(m) <= tol
            lo = m
        else
            hi = m
        end
    end
    return
end

_amp(v, i, b) = ldexp(abs(float(v[i + 1])), b * i)
function _previous(v, k)
    while k >= 0 && iszero(v[k + 1])
        k -= 1
    end
    return k
end
function _next(v, k, b)
    i = _previous(v, k)
    j = _previous(v, i - 1)
    j < 0 && return zero(_measuretype(eltype(v))), k + 1
    # Continue the observed lattice of occupied powers (e.g. odd jets).
    step = i - j
    next = i + step
    next <= k && return zero(_measuretype(eltype(v))), k + 1
    a = _amp(v, i, b)
    return a * (a / _amp(v, j, b)), next
end

# The two rational functions agree through degree N. In their first
# unconstrained coefficient the unknown f[N+1] cancels. Sum the spread
# on the two sides of the table, avoiding ratios of small residuals.
function _neighbor!(ws, m, n, b, degree, tol)
    T = eltype(ws.data)
    S = _measuretype(T)
    h = _isexact(T) ? 0 : b
    j, _ = _dependence!(ws, m, n, tol)
    V = ws.witness
    iszero(V[1, j]) && return zero(S)
    k = m + n + 1
    acc = zero(T)
    for i in 1:max(j - 1, degree)
        x = i < j ? V[i + 1, j] / V[1, j] : zero(T)
        y = i <= degree ? _weight(ws.q[i + 1], h * i) : zero(T)
        acc += (x - y) * ws.w[k + 1 - i]
    end
    return ldexp(S(abs(acc)), (b - h) * k)
end

function _profile(ws::KernelWorkspace{T}, k, N, m, n, d, cond, b, R) where {T}
    S = _measuretype(T)
    h = ldexp(one(S), b)
    u = ws.data
    e = _isexact(T) ? zero(S) : eps(S)
    head = _amp(u, 0, b)
    slope = N == 0 ? zero(S) : 4e * _amp(u, 1, b)
    last = maximum(i -> _amp(u, i, b), max(0, N - 2):N)
    base = 4e * head
    degree = max(1, N)
    rate = zero(S)
    cut, branch = zero(S), zero(S)
    noise = e * last
    a, power = _next(u, N, b)
    if k isa TauKernel
        H = _height(k.density)
        a, power = _next(ws.q, n, b)
        # Exact terminal zeros are information. A polynomial τ such as
        # 1-t leaves no truncation residual in the given jet.
        if power <= N + H && _previous(ws.q, N + H) == n
            a = zero(S)
        end
        power = max(1, power - H)
        a *= 2
        # Differentiating the first neglected term restores physical units.
        r = S(abs(_logweight(k.density)))
        a *= r * (power + H) / h / S(R)
        for l in 1:(H - 1)
            a *= (power + l) / h / S(R)
        end
        noise *= sqrt(S(N + 1))
    elseif k isa PadeKernel
        if d > 0
            power = N + 1 - d
            v = zero(T)
            for i in 0:min(power, n)
                v += ws.q[i + 1] * u[power + 1 - i]
            end
            a = ldexp(S(abs(v)), b * power)
        elseif n < k.n && m < k.m
            a = zero(S)
        elseif k.n > 0
            tol = _settings(k, T)
            a = _neighbor!(ws, k.m + 1, k.n - 1, b, n, tol)
            k.m > 0 && (a += _neighbor!(ws, k.m - 1, k.n + 1, b, n, tol))
            power = N + 1
            i = _previous(u, N)
            j = _previous(u, i ÷ 2)
            if i > j >= 0
                rate = (_amp(u, i, b) / _amp(u, j, b))^(one(S) / (i - j))
            end
        end
        if d == 0 && n > 0
            info = _radius(u, N, one(S))
            if info isa RadiusEstimate && info.kind != Pole
                cut = h / info.distance
                branch = max(head, S(abs(float(u[2]))) * info.distance) / sqrt(S(N + 1))
            end
        end
        # Forward errors in coefficients may be large while their quotient
        # is stable. Use the actual coefficient majorant for the latter.
        if !_isexact(T)
            pnorm = sum(i -> _amp(ws.p, i, b), 0:m)
            qnorm = sum(i -> _amp(ws.q, i, b), 0:n)
            # With compensated Horner the leading uncertainty is in the
            # shared build data. Count that scale once for both polynomials.
            slope += e * (iszero(cut) ? pnorm + qnorm * head : max(pnorm, qnorm * head))
            if m + n < N - 1
                # A rank-reduced denominator can dominate rounding already
                # at low orders, even for an exactly reproducible quotient.
                degree = max(1, m, n)
                noise = e * (pnorm + qnorm * head)
                if d == 0 && m < k.m && n < k.n && n > 0
                    # A second reciprocal factor occurs when a perturbation
                    # in the denominator is propagated through the quotient.
                    rate = _amp(ws.q, n, b)^(one(S) / n)
                    power = N + 1
                    a = e * qnorm * head * rate^power
                end
            end
        end
    end
    h > 0 && all(isfinite, (h, base, slope, noise, a, rate, cut, branch)) || throw(KernelFailure("Error estimate overflow. Rescale or increase precision."))
    return KernelProfile(h, base, slope, noise, degree, a, power, rate, inv(S(N + 1)), cut, branch)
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
    # A geometric or algebraic tail has an asymptotically stationary
    # ratio, unlike the factorial decay of a finite-order entire function.
    unresolved = abs(r / s - 1) * i < inv(sqrt(S(i))) && u * r^i > tol.rank
    return unresolved, ldexp(r, b)
end
