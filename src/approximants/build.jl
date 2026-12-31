function KernelWorkspace(::Type{T}, N::Integer) where {T}
    N >= 0 || throw(ArgumentError("Supply a nonnegative order."))
    return KernelWorkspace(
        zeros(T, N + 3), zeros(T, N + 8), zeros(T, N + 1), zeros(T, N + 2),
        zeros(T, 2N + 12), zeros(_measuretype(T), N + 3), zeros(_measuretype(T), N + 3), zeros(N + 3),
        zeros(T, 2N + 12, max(N + 1, 4)), zeros(T, N + 1, N + 1), zeros(Int, N + 1),
        zeros(T, N + 8), zeros(T, N + 8)
    )
end

_measuretype(::Type{T}) where {T} = float(real(T))
_isexact(::Type{T}) where {T} = real(T) <: Rational
_fixed(::Type{T}) where {T} = real(T) <: Rational{<:Base.BitInteger}
# Within a factor √2 of the modulus, without its square root.
@inline _size(x::Real) = abs(float(x))
@inline _size(x) = abs(float(real(x))) + abs(float(imag(x)))
function KernelTolerance(::Type{T}) where {T}
    S = _measuretype(T)
    e = eps(S)
    return KernelTolerance(_isexact(T) ? zero(S) : 8e, cbrt(e), sqrt(e), sqrt(e), 8e, e)
end
_settings(k::TaylorKernel, T) = KernelTolerance(T)
_settings(k, T) = k.tolerance isa WorkingPrecision ? KernelTolerance(T) : k.tolerance
_order(::Union{TaylorKernel, TauKernel}, N) = N
function _order(k::PadeKernel, N)
    k.n <= N && k.m <= N - k.n || throw(ArgumentError("Supply coefficients through order m+n or reduce the degrees."))
    return k.m + k.n
end

# A binary change of independent variable. Multiplying f_j by 2^(sj)
# subtracts s from this exponent, even with missing terms. Take it from the
# least line above all exponents at the middle order, so that faint
# coefficients at either end have no say.
function _balance(a, N)
    i = _first(a, N)
    i < 0 && return 0
    j = N
    while iszero(a[j + 1])
        j -= 1
    end
    i == j && return 0
    c = i + j
    while true
        l, r, d = i, j, j - i
        yi, yj = _exponent(a[i + 1]), _exponent(a[j + 1])
        yl, yr = yi, yj
        for k in 0:N
            iszero(a[k + 1]) && continue
            y = _exponent(a[k + 1])
            if 2k <= c
                (y - yl) * d > (yj - yi) * (k - l) && ((l, yl) = (k, y))
            else
                (y - yr) * d > (yj - yi) * (k - r) && ((r, yr) = (k, y))
            end
        end
        # Round to the nearest binade, ties towards the lower.
        l == i && r == j && return fld(2 * (yi - yj) + d - 1, 2d)
        i, j = l, r
    end
    return
end
_binary(x::Real, b) = ldexp(x, b)
_binary(x::Complex, b) = complex(ldexp(real(x), b), ldexp(imag(x), b))
_weight(x, b) = iszero(b) ? x : _binary(x, b)
_weight(x::Union{Rational, Complex{<:Rational}}, b) = b < 0 ? x // big(2)^-b : x * big(2)^b
_weight(x::Union{Rational{I}, Complex{Rational{I}}}, b) where {I <: Base.BitInteger} = x
# w_j = 2^(bj) v_j. Multiplication by a power of two is exact and faster than
# ldexp as long as the power itself is a normal number.
function _balance!(w, v, N, b)
    S = _measuretype(eltype(v))
    if S <: Base.IEEEFloat && abs(b) * N < exponent(floatmax(S))
        h = c = ldexp(one(S), b)
        w[1] = v[1]
        @inbounds for j in 1:N
            w[j + 1] = v[j + 1] * c
            c *= h
        end
    else
        @inbounds for j in 0:N
            w[j + 1] = _weight(v[j + 1], b * j)
        end
    end
    return
end

build(k, v::AbstractVector) = build(k, LocalJet(v))
function build(k, j::LocalJet; forecast=true)
    N = _order(k, length(j.coefficients) - 1)
    extra = k isa TauKernel ? max(0, _height(k.density) - 2) : 0
    return build!(KernelWorkspace(eltype(j.coefficients), N + extra), k, j; forecast)
end
build!(ws::KernelWorkspace, k, v::AbstractVector) = build!(ws, k, LocalJet(v))
# With `forecast=false` the omitted terms of a Padé pair are not estimated, for a caller that
# measures them.
function build!(ws::KernelWorkspace{T}, k, j::LocalJet; forecast=true) where {T}
    N = _order(k, length(j.coefficients) - 1)
    length(ws.data) > N || throw(ArgumentError("Increase the workspace to at least the requested order."))
    real(T) <: Union{AbstractFloat, Rational} || throw(ArgumentError("Use rational or floating coefficients."))
    @inbounds for i in 1:(N + 1)
        x = convert(T, j.coefficients[i])
        isfinite(x) || throw(KernelFailure("Nonfinite jet. Supply a regular germ or change scale."))
        ws.data[i] = x
    end
    tol = _settings(k, T)
    # A power of two may overflow a machine rational.
    b = _fixed(T) ? 0 : _balance(ws.data, N)
    _balance!(ws.w, ws.data, N, b)
    exact = _isexact(T)
    loss = exact ? zero(_measuretype(T)) : _denoise!(ws, N, 128tol.rank)
    origin = exact ? loss : _origin!(ws.levels, ws.w, N, _measuretype(T))
    m, n, d, cond = _construct!(ws, k, N, j.scale, tol, b)
    for (v, l) in ((ws.p, m), (ws.q, n)), i in 1:(l + 1)
        isfinite(v[i]) || throw(KernelFailure("Coefficient overflow. Rescale or increase precision."))
    end
    suspect, limit = _decay(ws, k, N, n, b, tol)
    profile = _profile(ws, k, N, m, n, d, cond, loss, origin, b, j.scale, suspect, limit, tol, forecast)
    return Model(k, j.centre, j.scale, ws.data, ws.p, ws.q, N, m, n, d, cond, profile, suspect, limit)
end

function _construct!(ws::KernelWorkspace{T}, ::TaylorKernel, N, R, tol, b) where {T}
    copyto!(ws.p, 1, ws.data, 1, N + 1)
    ws.q[1] = one(T)
    return N, 0, 0, one(_measuretype(T))
end

# The signed residual of column j is A*witness[:,j]. No normality
# assumption, no division by q₀ and no consecutive-minor assumption.
function _dependence!(ws::KernelWorkspace{T}, m, n, tol) where {T}
    A, V, f, rows = ws.columns, ws.witness, ws.w, ws.pivot
    S = _measuretype(T)
    largest, smallest = zero(S), S(Inf)
    @inbounds for j in 1:(n + 1)
        for i in 1:n
            A[i, j] = m + i + 1 >= j ? f[m + i + 2 - j] : zero(T)
        end
        for l in 1:(j - 1)
            V[l, j] = zero(T)
        end
        V[j, j] = one(T)
        for l in 1:(j - 1)
            row = rows[l]
            c = A[row, j] / A[row, l]
            for i in 1:n
                A[i, j] -= c * A[i, l]
            end
            A[row, j] = zero(T)
            for i in 1:l
                V[i, j] -= c * V[i, l]
            end
        end
        pivot = 0
        for i in 1:n
            if !iszero(A[i, j]) && (pivot == 0 || _size(A[i, j]) > _size(A[pivot, j]))
                pivot = i
            end
        end
        pivot == 0 && return j, j == 1 ? one(S) : largest / smallest
        # Componentwise backward error. A small coefficient in a rapidly
        # decaying series need not be noise relative to its own equation.
        if !_isexact(T)
            dependent = true
            for i in 1:n
                iszero(A[i, j]) && continue
                scale = zero(S)
                for l in 1:min(j, m + i + 1)
                    scale += abs(f[m + i + 2 - l]) * abs(V[l, j])
                end
                if abs(A[i, j]) > tol.rank * scale
                    dependent = false
                    break
                end
            end
            dependent && return j, j == 1 ? one(S) : largest / smallest
        end
        rows[j] = pivot
        v = S(abs(A[pivot, j]))
        smallest = min(smallest, v)
        largest = max(largest, v)
    end
    throw(KernelFailure("No finite convolution relation. Rescale the jet or increase precision."))
end

# Solve the normalised system of the entry [m/n] by row-pivoted elimination, with
# rows stored contiguously and the right hand side as last column. The reversed
# jet has order N ≥ m+n.
function _solve!(ws::KernelWorkspace{T}, q, N, m, n, tol) where {T}
    A, f, t = ws.columns, ws.w, ws.reversed
    S = _measuretype(T)
    peak, small = zero(S), S(Inf)
    lead = size(A, 1)
    @inbounds for i in 1:n
        row = (i - 1) * lead
        for k in _blocks(n - 1)
            _store!(A, row + k, _load(t, N - m - i + k + 1))
        end
        A[row + n + 1] = -f[m + i + 1]
        # The blocks below reach past the last column. A NaN of an earlier build would spread from there.
        for k in 2:4
            A[row + n + k] = zero(T)
        end
    end
    @inbounds for j in 1:n
        l, x = j, _size(A[j, j])
        for i in (j + 1):n
            y = _size(A[j, i])
            l = ifelse(y > x, i, l)
            x = max(x, y)
        end
        peak = max(peak, x)
        small = min(small, x)
        pivot = inv(A[j, l])
        # Numerical rank loss returns to the homogeneous algorithm.
        x > tol.rank * peak && isfinite(pivot) || return false, one(S)
        if l != j
            for k in (4 * ((j - 1) ÷ 4)):4:n
                upper, lower = _load(A, (j - 1) * lead + k), _load(A, (l - 1) * lead + k)
                _store!(A, (j - 1) * lead + k, lower)
                _store!(A, (l - 1) * lead + k, upper)
            end
        end
        A[j, j] = pivot
        # Whole blocks also overwrite entries left of the pivot, which
        # are not used again.
        for i in (j + 1):n
            first = 4 * (j ÷ 4)
            _axpy!(A, (i - 1) * lead + first, -A[j, i] * pivot, (j - 1) * lead + first, n - first)
        end
    end
    @inbounds for l in (n + 2):(n + 4)
        q[l] = zero(T)
    end
    @inbounds for i in n:-1:1
        s = A[n + 1, i] - (i < n ? _correlate(A, (i - 1) * lead + i, q, i + 1, n - i - 1) : zero(T))
        q[i + 1] = s * A[i, i]
    end
    q[1] = one(T)
    return true, peak / small
end

function _construct!(ws::KernelWorkspace{T}, k::PadeKernel, N, R, tol, b) where {T}
    m, n = k.m, k.n
    # Reverse the jet, so that a convolution runs forward in both factors.
    V, q, t = ws.witness, ws.q, ws.reversed
    dropped = false
    @inbounds for i in 0:N
        t[N + 1 - i] = ws.w[i + 1]
        dropped |= iszero(ws.w[i + 1]) & !iszero(ws.data[i + 1])
    end
    @inbounds for i in (N + 2):length(t)
        t[i] = zero(T)
    end
    S = _measuretype(T)
    d = 0
    normal, cond = !_isexact(T) && min(m, n) > 0 ? _solve!(ws, q, N, m, n, tol) : (false, one(S))
    if normal
        while n > 0 && iszero(q[n + 1])
            n -= 1
        end
    else
        j, cond = _dependence!(ws, m, n, tol)
        while d < j - 1 && iszero(V[d + 1, j])
            d += 1
        end
        n = j - 1 - d
        @inbounds for l in 0:n
            q[l + 1] = V[d + l + 1, j] / V[d + 1, j]
        end
    end
    q[1] = one(T)
    @inbounds for l in (n + 2):(n + 4)
        q[l] = zero(T)
    end
    # Coefficients dropped from the equations still belong to the numerator.
    if dropped
        t = ws.spare
        _balance!(ws.sound, ws.data, N, b)
        @inbounds for i in 0:N
            t[N + 1 - i] = ws.sound[i + 1]
        end
        @inbounds for i in (N + 2):length(t)
            t[i] = zero(T)
        end
    end
    m = _numerator!(ws, t, N, m - d, n, tol, b)
    _balance!(q, q, n, -b)
    return m, n, d, cond
end

# The numerator of degree at most m from the balanced denominator and the
# reversed balanced jet t of order N. Return its true degree.
function _numerator!(ws::KernelWorkspace{T}, t, N, m, n, tol, b) where {T}
    p, q = ws.p, ws.q
    p[1] = zero(T)
    m < 0 && return 0
    @inbounds for i in 0:m
        x = _correlate(q, 0, t, N - i, min(i, n))
        if !_isexact(T) && abs(x) <= tol.rank * _correlate_size(q, 0, t, N - i, min(i, n))
            x = zero(T)
        end
        p[i + 1] = x
    end
    _balance!(p, p, m, -b)
    while m > 0 && iszero(p[m + 1])
        m -= 1
    end
    return m
end

_height(::SimplePole) = 1
_height(::DoublePole) = 2
_height(::LogDensity{J}) where {J} = J
_logweight(d::SimplePole) = d.residue
_logweight(::DoublePole) = -1
_logweight(d::LogDensity) = d.weight

function _density!(w, u, N, R, d::LogDensity{J}) where {J}
    T = eltype(u)
    length(d.entire) <= N + 1 || throw(ArgumentError("Supply the jet through the degree of the entire part."))
    for i in 1:(J - 1)
        w[i] = zero(T)
    end
    for i in 0:N
        x = i < length(d.entire) ? u[i + 1] - convert(T, d.entire[i + 1]) : u[i + 1]
        x = x * R / convert(T, d.weight)
        for k in 1:(J - 1)
            x = x * R / (i + k)
        end
        w[i + J] = x
    end
    return
end
function _density!(w, u, N, R, d::SimplePole)
    c = R / convert(eltype(u), d.residue)
    return @inbounds for i in 1:(N + 1)
        w[i] = c * u[i]
    end
end
function _density!(w, u, N, R, ::DoublePole)
    w[1] = zero(eltype(w))
    return @inbounds for i in 1:(N + 1)
        w[i + 1] = -((u[i] * R) * R) / i
    end
end

function _construct!(ws::KernelWorkspace{T}, k::TauKernel, N, R, tol, b) where {T}
    w, q = ws.w, ws.q
    L = N + _height(k.density)
    length(w) >= L || throw(ArgumentError("Use a workspace of order N+J-2 for a Jth log derivative."))
    _density!(w, ws.data, N, convert(real(T), R), k.density)
    q[1] = one(T)
    degree = L
    @inbounds for i in 1:L
        s = zero(T)
        for j in 1:i
            s += w[j] * q[i + 1 - j]
        end
        q[i + 1] = s / i
    end
    # A coefficient below the rounding error of its own sum says nothing about the
    # later ones. The estimate charges its error through the jet.
    S = _measuretype(T)
    r = ws.record
    r[1] = one(S)
    @inbounds for i in 1:L
        x, scale = S(_size(q[i + 1])), zero(S)
        for j in 1:i
            scale += S(_size(w[j])) * S(_size(q[i + 1 - j]))
        end
        r[i + 1] = _isexact(T) || i * x > tol.noise * scale ? x : zero(S)
    end
    # Drop only the terminal run. Interior gaps may be genuine symmetry.
    while degree > 0 && iszero(r[degree + 1])
        degree -= 1
    end
    ws.p[1] = one(T)
    return 0, degree, 0, one(_measuretype(T))
end

function Base.show(io::IO, a::Model)
    print(io, nameof(typeof(a.kernel)), "(order ", a.order, ", centre ", a.centre, ", scale ", a.scale)
    a.kernel isa PadeKernel && print(io, ", [", a.m, "/", a.n, "], defect ", a.defect)
    a.suspect && print(io, ", suspect tau density")
    return print(io, ")")
end
Base.show(io::IO, a::ClosedForm) = print(io, "ClosedForm(", length(a.functions), " supplied derivatives including value)")
densitycheck(a::Model{<:TauKernel}) = a.suspect ? DensityMismatch(a.limit) : DecayObserved()
