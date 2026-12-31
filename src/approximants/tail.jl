# One rule for the terms a jet does not contain.
#
# Every kernel reads its coefficients in order, and each order k brings an
# innovation v_k, the part of the coefficient that lower orders did not
# predict. It is u_k for Taylor, τ_k for tau, and for Padé the discrepancy of
# the recurrence of the table. The rule assumes that |v_k| has a log-concave
# envelope which some innovation touches in every GAP consecutive orders.
# Then the least line above log|v_k| at the centre of the last 2GAP orders
# touches one innovation on each side of the centre, and concavity keeps all
# later innovations below its extension (Lean Approximants.Tail.tail_le). The value of the line at the first
# missing order is the forecast and its slope is the rate of the remaining
# tail. A symmetry lane, however faint, lies below the line and is not seen.
#
# A window with nothing on one side of its centre contradicts the assumption.
# It is doubled. If the whole record is empty right of its centre, the series is
# taken to have ended. If it is empty on the left, the tail has no bound, and
# the forecast is Inf.
const GAP = 5

# Logarithms split off the integer exponent, so a binary change of scale moves
# them by exact integers and leaves every comparison unchanged.
@inline _split(x) = exponent(x), Float64(significand(x))
@inline _exponent(x) = exponent(abs(float(x)))
# log₂ on [1,2) to six digits, by three terms of the series of artanh.
@inline function _log2(y)
    x = (y - sqrt(2.0)) / (y + sqrt(2.0))
    s = x * x
    return muladd(2 / log(2.0) * x, muladd(s, muladd(s, 0.2, 1 / 3), 1.0), 0.5)
end
@inline function _level(x, shift)
    iszero(x) && return -Inf
    e, y = _split(abs(float(x)))
    return (e + shift) + _log2(y)
end
function _levels!(y, v, lo, hi, b, ref)
    return @inbounds for k in lo:hi
        y[k + 1] = _level(v[k + 1], b * k - ref)
    end
end
# The same without branches, for normal numbers and zeros.
function _levels!(y, v::Vector{Float64}, lo, hi, b, ref)
    normal = true
    @inbounds @simd ivdep for k in lo:hi
        u = reinterpret(UInt64, v[k + 1]) & 0x7fffffffffffffff
        e = (u >> 52) % Int
        z = reinterpret(Float64, u & 0x000fffffffffffff | 0x3ff0000000000000)
        y[k + 1] = ifelse(iszero(u), -Inf, Float64(e - 1023 + b * k - ref) + _log2(z))
        normal &= iszero(u) | (0 < e < 0x07ff)
    end
    normal || @inbounds for k in lo:hi
        y[k + 1] = _level(v[k + 1], b * k - ref)
    end
    return
end

# Contacts (i,j) of the least line above y on lo:hi at mid+1/2, with
# i ≤ mid < j. A side without finite levels gives -1.
function _bridge(y, lo, mid, hi)
    i, j = -1, -1
    @inbounds for k in lo:mid
        isfinite(y[k + 1]) && (i = k)
    end
    @inbounds for k in hi:-1:(mid + 1)
        isfinite(y[k + 1]) && (j = k)
    end
    (i < 0 || j < 0) && return i, j, 0.0
    @inbounds while true
        β = (y[j + 1] - y[i + 1]) / (j - i)
        l, r = i, j
        for k in lo:mid
            y[k + 1] - y[l + 1] > β * (k - l) && (l = k)
        end
        for k in (mid + 1):hi
            y[k + 1] - y[r + 1] > β * (k - r) && (r = k)
        end
        l == i && r == j && return i, j, β
        i, j = l, r
    end
    return
end
_first(v, hi) = (k = findfirst(!iszero, view(v, 1:(hi + 1))); k === nothing ? -1 : k - 1)
function _antilog(::Type{S}, z, ref) where {S}
    f = floor(Int, z)
    return ldexp(S(exp2(z - f)), f + ref)
end

# Forecast the innovation of order hi+1 in units of 2^-b, and the rate.
function _forecast!(y, v, hi, b, ::Type{S}) where {S}
    k = _first(v, hi)
    k < 0 && return zero(S), zero(S)
    ref = _exponent(v[k + 1]) + b * k
    g = min(GAP, max(1, (hi + 1) ÷ 2))
    while true
        lo = max(hi - 2g + 1, 0)
        _levels!(y, v, lo, hi, b, ref)
        i, j, β = _bridge(y, lo, hi - g, hi)
        if i >= 0 && j >= 0
            return _antilog(S, y[j + 1] + β * (hi + 1 - j), ref), S(exp2(β))
        elseif 2g > hi
            return j < 0 ? (zero(S), zero(S)) : (S(Inf), S(Inf))
        end
        g = min(2g, (hi + 2) ÷ 2)
    end
    return
end

# The same line at the other end of the record, continued to order zero. A
# value computed along with its derivatives inherits their rounding, also
# when the value itself nearly vanishes.
function _origin!(y, v, N, ::Type{S}) where {S}
    k = _first(v, N)
    k < 0 && return zero(S)
    ref = _exponent(v[k + 1])
    g = min(GAP, max(1, (N + 1) ÷ 2))
    hi = min(2g - 1, N)
    _levels!(y, v, 0, hi, 0, ref)
    i, j, β = _bridge(y, 0, g - 1, hi)
    if i < 0 || j < 0
        top = maximum(view(y, 1:(hi + 1)))
        return isfinite(top) ? _antilog(S, top, ref) : zero(S)
    end
    return _antilog(S, y[i + 1] - β * i, ref)
end

# The rounding of neighbours reaches every order. The largest balanced
# coefficient within GAP orders stands for the envelope. Recurrences over some
# tens of terms lose up to ten bits against it. A smaller coefficient may be
# noise. Drop it from the equations, so that rounding does not turn a gap of the
# jet into an ill-conditioned one. Return the largest loss relative to the
# envelope, which the profile charges.
function _denoise!(ws, N, tol)
    s, a, x = ws.w, ws.record, ws.envelope
    loss = zero(eltype(a))
    @inbounds for k in 1:(N + 1)
        a[k] = x[k] = _size(s[k])
    end
    @inbounds for l in 1:min(GAP, N)
        @simd ivdep for k in 1:(N + 1 - l)
            x[k] = max(x[k], a[k + l])
        end
        @simd ivdep for k in (l + 1):(N + 1)
            x[k] = max(x[k], a[k - l])
        end
    end
    @inbounds for k in 1:(N + 1)
        if 0 < a[k] <= tol * x[k]
            loss = max(loss, a[k] / x[k])
            s[k] = zero(s[k])
        end
    end
    return loss
end

# Blocks of four become vector instructions also for the short lengths met
# here. The arrays are padded with zeros.
@inline _blocks(L) = 0:4:(4 * (L ÷ 4))
@inline _load(v, i) = @inbounds (v[i + 1], v[i + 2], v[i + 3], v[i + 4])
@inline function _store!(v, i, x)
    @inbounds v[i + 1] = x[1]
    @inbounds v[i + 2] = x[2]
    @inbounds v[i + 3] = x[3]
    @inbounds v[i + 4] = x[4]
    return
end
@inline _sum(x) = (x[1] + x[2]) + (x[3] + x[4])
# Here i and j are the linear offsets of the two factors.
@inline function _correlate(C, i, t, j, L)
    x = map(zero, _load(t, j))
    for k in _blocks(L)
        x = muladd.(_load(C, i + k), _load(t, j + k), x)
    end
    return _sum(x)
end
@inline function _correlate_size(C, i, t, j, L)
    x = map(zero, _size.(_load(t, j)))
    for k in _blocks(L)
        x = muladd.(_size.(_load(C, i + k)), _size.(_load(t, j + k)), x)
    end
    return _sum(x)
end
# v[j+1:j+L+1] += a v[i+1:i+L+1], up to the padding.
@inline function _axpy!(v, j, a, i, L)
    for k in _blocks(L)
        _store!(v, j + k, muladd.(a, _load(v, i + k), _load(v, j + k)))
    end
    return
end

# Linearise qf=p with fixed contact. An error δf in the jet moves the numerator
# of the error by q²δf from order N+1 on. The rounding of f at order k has the
# size of its envelope there.
function _jet_noise(ws, N, n, b)
    A, x = ws.columns, ws.envelope
    back = Base.size(A, 1)
    shift = back + n + 4
    @inbounds for i in 1:2back
        A[i] = zero(A[i])
    end
    _balance!(A, ws.q, n, b)
    @inbounds for i in 0:n
        A[shift + i + 1] = A[n + 1 - i]
    end
    v = zero(eltype(x))
    @inbounds for k in 1:min(2n, N + 1)
        y = _correlate(A, 0, A, shift + n - k, min(k, n))
        v = muladd(eltype(x)(_size(y)), x[N + 2 - k], v)
    end
    return v
end

# The innovations of the staircase of entries [j+o+1/j], [j+o/j], o=m-n, below
# [m/n]. With q the denominator of an entry, q(0)=1, and d the first nonzero
# coefficient of qf-p, the error of the entry starts with d t^k/q², so its
# innovation is d/‖q‖².
#
# A denominator much larger than its predecessors carries a spurious pole
# next to a zero. Such an entry is no better than the last sound one, whose
# residual at the current order is recorded instead. Denominators also
# grow for good reasons, so the size is accepted if it lasts for GAP orders.
#
# A residual that rounding the jet can produce is recorded at no less than its
# rounding error. Exact zeros stay zero.
const SPREAD = 10
@inline _sound(size, best, age) = size <= SPREAD * best || age >= GAP
@inline function _sizes(A, i, L)
    z = map(zero, _size.(_load(A, i)))
    for k in _blocks(L)
        z = z .+ _size.(_load(A, i + k))
    end
    return _sum(z)
end
# w = c + a t^shift b for denominators at these offsets, of degree L at most.
# Return the size of w. Reads start up to three places before b.
@inline function _combine!(A, w, c, a, b, shift, L)
    z = map(zero, _size.(_load(A, c)))
    for k in _blocks(L)
        x = _load(A, c + k)
        k + 3 >= shift && (x = muladd.(a, _load(A, b + k - shift), x))
        _store!(A, w + k, x)
        z = z .+ _size.(x)
    end
    return _sum(z)
end
@inline function _copy!(y, j, x, i, L)
    for k in _blocks(L)
        _store!(y, j + k, _load(x, i + k))
    end
    return
end
@inline function _residual(A, i, t, j, L, bound, e)
    x = oftype(bound, abs(_correlate(A, i, t, j, L)))
    return x <= bound ? max(x, e * oftype(bound, _correlate_size(A, i, t, j, L))) : x
end

# Berlekamp and Massey's recurrence visits the entries [j+o/j]. After a jump it
# has a member of the family which misses one condition. Another member has a
# vanishing last coefficient, and this is the entry [j+o+1/j].
#
# Return the size of the last sound denominator, the order of its first residual,
# and the offset and degree of the denominator of [m/n].
function _record!(ws::KernelWorkspace{T}, m, n) where {T}
    s, t, A, r = ws.w, ws.reversed, ws.columns, ws.record
    N = m + n
    S = eltype(r)
    e = _isexact(T) ? zero(S) : 4eps(S)
    o = m - n + 1
    peak = zero(S)
    @inbounds for k in 0:N
        peak = max(peak, S(_size(s[k + 1])))
    end
    @inbounds for k in 0:(o - 1)
        r[k + 1] = S(abs(s[k + 1]))
    end
    lead = Base.size(A, 1)
    # Offsets of the current denominator, the one before the last jump, the
    # last sound one, and a spare column.
    c, b, g, w = 4, lead + 4, 2lead + 4, 3lead + 4
    @inbounds for i in 1:4lead
        A[i] = zero(T)
    end
    A[c + 1] = A[b + 1] = A[g + 1] = one(T)
    L, LB, LG, first = 0, 0, 0, max(0, -o)
    @inbounds for k in 0:(first + o - 1)
        r[k + 1] = S(abs(s[k + 1]))
    end
    shift, age = first + 1, 0
    last = one(T)
    size, best, share = one(S), S(Inf), one(S)
    @inbounds for k in first:(N - o)
        j = N - k - o
        d = _correlate(A, c, t, j, L)
        x = S(abs(d))
        i, LE, z = c, L, size
        # Below the diagonal the zero function comes first. It is not an entry.
        found = 2L <= k && (L > 0 || o >= 0)
        if 2L == k + 1 && !iszero(A[b + LB + 1])
            z = S(_combine!(A, w, c, -A[c + L + 1] / A[b + LB + 1], b, L - LB, L))
            A[w + L + 1] = zero(T)
            i, LE = w, L - 1
            found = isfinite(z)
        end
        known = false
        if found && _sound(z, best, age)
            best, share, age, LG = z, inv(z), 0, LE
            if i == w
                g, w = w, g
            else
                _copy!(A, g, A, c, L)
                known = x > e * best * peak
            end
        else
            age += 1
        end
        r[k + o + 1] = (known ? x : _residual(A, g, t, j, LG, e * best * peak, e)) * share * share
        lost = iszero(x)
        if x <= e * size * peak
            near = zero(S)
            for l in max(k + o - L, 0):(k + o)
                near = max(near, S(_size(s[l + 1])))
            end
            lost = x <= e * size * near
        end
        if lost
            shift += 1
            continue
        end
        jump = 2L <= k
        LN = jump ? k + 1 - L : L
        size = S(_combine!(A, w, c, -d / last, b, shift, LN))
        if jump
            c, b, w = w, c, b
            LB, L = L, LN
            last, shift = d, 1
        else
            c, w = w, c
            shift += 1
        end
    end
    return best, N - age, c, L
end

# The same record from a pivoted solve for every entry. It costs several
# builds, and is needed only where the recurrence breaks down.
function _solve_record!(ws::KernelWorkspace{T}, m, n, tol) where {T}
    t, r, x, g = ws.reversed, ws.record, ws.spare, ws.sound
    N = m + n
    S = eltype(r)
    e = 4eps(S)
    o = m - n
    peak = zero(S)
    @inbounds for k in 0:N
        peak = max(peak, S(_size(ws.w[k + 1])))
        r[k + 1] = S(abs(ws.w[k + 1]))
    end
    best, age, LG = S(Inf), 0, 0
    for k in (max(o, -o - 1) + 1):N
        # The entry with contact through order k-1.
        l = (k - 1 - o) ÷ 2
        a = k - 1 - l
        found, _ = l == 0 ? (true, one(S)) : _solve!(ws, x, N, a, l, tol)
        if l == 0
            fill!(x, zero(T))
            x[1] = one(T)
        end
        z = S(_sizes(x, 0, l))
        if found && isfinite(z) && _sound(z, best, age)
            best, age, LG = z, 0, l
            _copy!(g, 0, x, 0, l)
        else
            age += 1
        end
        isfinite(best) || continue
        r[k + 1] = _residual(g, 0, t, N - k, LG, e * best * peak, e) / best / best
    end
    return best, N - age
end

# Two algorithms give the same entry in exact arithmetic. Their denominators
# predict the next coefficient of the jet differently by the first term of the
# difference of the two approximants, which measures what rounding does to the
# entry. No condition number is needed. The second denominator starts at A[c+1]
# and has degree L.
function _disagreement(ws::KernelWorkspace{T}, N, n, b, A, c, L) where {T}
    s, q = ws.w, ws.q
    d = zero(T)
    @inbounds for l in 1:min(max(L, n), N + 1)
        x = l <= L ? A[c + l + 1] : zero(T)
        y = l <= n ? _weight(q[l + 1], b * l) : zero(T)
        d += (x - y) * s[N + 2 - l]
    end
    return _measuretype(T)(abs(d))
end

# The same measure without the recurrence. Move every coefficient by one unit in
# the last place of its envelope, with the signs of Thue and Morse, and solve
# again.
function _sensitivity(ws::KernelWorkspace{T}, m, n, N, l, b, tol) where {T}
    s, t, x = ws.w, ws.reversed, ws.spare
    S = _measuretype(T)
    e = eps(S)
    @inbounds for k in 0:N
        iszero(s[k + 1]) && continue
        y = e * ws.envelope[k + 1]
        s[k + 1] += iseven(count_ones(k)) ? y : -y
        t[N + 1 - k] = s[k + 1]
    end
    found, _ = _solve!(ws, x, N, m, n, tol)
    return found ? _disagreement(ws, N, l, b, x, 0, n) : S(Inf)
end
