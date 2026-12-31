function KernelWorkspace(::Type{T}, N::Integer) where {T}
    N >= 0 || throw(ArgumentError("Supply a nonnegative order."))
    return KernelWorkspace(
        zeros(T, N + 3), zeros(T, N + 3), zeros(T, N + 1), zeros(T, N + 1), zeros(T, N + 2),
        zeros(T, N + 4, N + 1), zeros(T, N + 1, N + 1), zeros(Int, N + 1)
    )
end

_measuretype(::Type{T}) where {T} = float(real(T))
_isexact(::Type{T}) where {T} = real(T) <: Rational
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
# subtracts s from this exponent, even with missing terms.
function _balance(a, N)
    i, j = 0, N
    while i < j && iszero(a[i + 1])
        i += 1
    end
    while i < j && iszero(a[j + 1])
        j -= 1
    end
    i == j && return 0
    return fld(exponent(abs(float(a[i + 1]))) - exponent(abs(float(a[j + 1]))), j - i)
end
_binary(x::Real, b) = ldexp(x, b)
_binary(x::Complex, b) = complex(ldexp(real(x), b), ldexp(imag(x), b))
_weight(x, b) = iszero(b) ? x : _binary(x, b)
_weight(x::Rational, b) = x
_weight(x::Complex{<:Rational}, b) = x

build(k, v::AbstractVector) = build(k, LocalJet(v))
function build(k, j::LocalJet)
    N = _order(k, length(j.coefficients) - 1)
    extra = k isa TauKernel ? max(0, _height(k.density) - 2) : 0
    return build!(KernelWorkspace(eltype(j.coefficients), N + extra), k, j)
end
build!(ws::KernelWorkspace, k, v::AbstractVector) = build!(ws, k, LocalJet(v))
function build!(ws::KernelWorkspace{T}, k, j::LocalJet) where {T}
    N = _order(k, length(j.coefficients) - 1)
    length(ws.data) > N || throw(ArgumentError("Increase the workspace to at least the requested order."))
    real(T) <: Union{AbstractFloat, Rational} || throw(ArgumentError("Use rational or floating coefficients."))
    @inbounds for i in 1:(N + 1)
        x = convert(T, j.coefficients[i])
        isfinite(x) || throw(KernelFailure("Nonfinite jet. Supply a regular germ or change scale."))
        ws.data[i] = x
    end
    tol = _settings(k, T)
    b = _balance(ws.data, N)
    stride, offset = _support!(ws.data, ws.projection, N, b, tol)
    stride > 1 && (b = _balance(ws.data, N))
    m, n, d, cond, spread = _construct!(ws, k, N, j.scale, tol, b, stride)
    for (v, l) in ((ws.p, m), (ws.q, n)), i in 1:(l + 1)
        isfinite(v[i]) || throw(KernelFailure("Coefficient overflow. Rescale or increase precision."))
    end
    suspect, limit = _decay(ws, k, N, n, b, tol)
    profile = _profile(ws, k, N, m, n, d, spread, b, j.scale, stride, offset, tol, suspect, limit)
    return Model(k, j.centre, j.scale, ws.data, ws.p, ws.q, N, m, n, d, cond, profile, suspect, limit)
end

function _construct!(ws::KernelWorkspace{T}, ::TaylorKernel, N, R, tol, b, stride) where {T}
    copyto!(ws.p, 1, ws.data, 1, N + 1)
    ws.q[1] = one(T)
    return N, 0, 0, one(_measuretype(T)), zero(_measuretype(T))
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
            if !iszero(A[i, j]) && (pivot == 0 || abs2(A[i, j]) > abs2(A[pivot, j]))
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

# Solve the normalised system by row-pivoted elimination. One border
# (row m, column n+1) and a right hand side e₁ give both neighbours
# without two further factorisations. Store rows contiguously.
function _border!(ws::KernelWorkspace{T}, m, n, tol) where {T}
    A, f, q = ws.columns, ws.w, ws.q
    S = real(T)
    peak, small = zero(S), S(Inf)
    @inbounds for i in 1:(n + 1)
        k = i == n + 1 ? m : m + i
        for j in 1:(n + 1)
            A[j, i] = j > k ? zero(T) : f[k + 1 - j]
        end
        A[n + 2, i] = -f[k + 1]
        A[n + 3, i] = i == 1 ? one(T) : zero(T)
    end
    @inbounds for j in 1:n
        l = j
        for i in (j + 1):n
            if abs(A[j, i]) > abs(A[j, l])
                l = i
            end
        end
        x = abs(A[j, l])
        peak = max(peak, x)
        small = min(small, x)
        # Numerical rank loss returns to the homogeneous algorithm.
        x > tol.rank * peak || return false, one(S), zero(S)
        if l != j
            for k in j:(n + 3)
                A[k, j], A[k, l] = A[k, l], A[k, j]
            end
        end
        for i in (j + 1):(n + 1)
            c = A[j, i] / A[j, j]
            @simd for k in (j + 1):(n + 3)
                A[k, i] -= c * A[k, j]
            end
        end
    end
    @inbounds for i in n:-1:1
        s = A[n + 2, i]
        for j in (i + 1):n
            s -= A[j, i] * q[j + 1]
        end
        q[i + 1] = s / A[i, i]
    end
    q[1] = one(T)
    # Right neighbour: cancel qₙ by adding a multiple of A⁻¹e₁.
    # Left neighbour: divide the residual in row m by the Schur pivot.
    invcorner = A[n + 3, n] / A[n, n]
    schur = A[n + 1, n + 1]
    if iszero(invcorner) || iszero(schur) || !isfinite(peak / small)
        return false, one(S), zero(S)
    end
    # Divide before multiplying: the square of a small residual underflows.
    left = abs(A[n + 2, n + 1])
    c = abs2(q[n + 1]) / abs(invcorner) + left * (left / abs(schur))
    return isfinite(c), peak / small, c
end

function _construct!(ws::KernelWorkspace{T}, k::PadeKernel, N, R, tol, b, stride) where {T}
    m, n = k.m, k.n
    h = _isexact(T) ? 0 : b
    # Minimise the spread of the equilibrated endpoints for pivoting.
    # This rounds to the nearest binade, breaking ties towards the lower.
    if !_isexact(T) && N > 0 && !iszero(ws.data[1]) && !iszero(ws.data[N + 1])
        diff = exponent(abs(ws.data[1])) - exponent(abs(ws.data[N + 1]))
        h += 2 * (diff - h * N) > N
    end
    @inbounds for i in 0:N
        ws.w[i + 1] = _weight(ws.data[i + 1], h * i)
    end
    V, p, q = ws.witness, ws.p, ws.q
    S = _measuretype(T)
    d = 0
    normal, cond, spread = if !_isexact(T) && stride == 1 && min(m, n) > 0
        _border!(ws, m, n, tol)
    else
        false, one(S), zero(S)
    end
    if normal
        spread = ldexp(spread, (b - h) * (N + 1))
    else
        if !_isexact(T) && h != b
            h = b
            @inbounds for i in 0:N
                ws.w[i + 1] = _weight(ws.data[i + 1], h * i)
            end
        end
        j, cond = _dependence!(ws, m, n, tol)
        while d < j - 1 && iszero(V[d + 1, j])
            d += 1
        end
        n = j - 1 - d
        @inbounds for l in 0:n
            q[l + 1] = V[d + l + 1, j] / V[d + 1, j]
        end
        spread = zero(S)
    end
    @inbounds for l in 1:n
        q[l + 1] = _weight(q[l + 1], -h * l)
    end
    q[1] = one(T)
    m -= d
    if m < 0
        p[1] = zero(T)
        return 0, n, d, cond, spread
    end
    @inbounds for i in 0:m
        s = zero(T)
        scale = zero(_measuretype(T))
        for l in 0:min(i, n)
            x = q[l + 1] * ws.data[i - l + 1]
            s += x
            if !_isexact(T)
                scale += abs(x)
            end
        end
        p[i + 1] = !_isexact(T) && abs(s) <= tol.rank * scale ? zero(T) : s
    end
    while m > 0 && iszero(p[m + 1])
        m -= 1
    end
    return m, n, d, cond, spread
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

function _construct!(ws::KernelWorkspace{T}, k::TauKernel, N, R, tol, b, stride) where {T}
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
    # Inspect only the terminal run. Interior gaps may be genuine symmetry.
    if !_isexact(T)
        @inbounds while degree > 0
            scale = zero(real(T))
            for j in 1:degree
                scale += abs(w[j]) * abs(q[degree + 1 - j])
            end
            degree * abs(q[degree + 1]) > tol.noise * scale && break
            degree -= 1
        end
    end
    ws.p[1] = one(T)
    return 0, degree, 0, one(_measuretype(T)), zero(_measuretype(T))
end

function Base.show(io::IO, a::Model)
    print(io, nameof(typeof(a.kernel)), "(order ", a.order, ", centre ", a.centre, ", scale ", a.scale)
    a.kernel isa PadeKernel && print(io, ", [", a.m, "/", a.n, "], defect ", a.defect)
    a.suspect && print(io, ", suspect tau density")
    return print(io, ")")
end
Base.show(io::IO, a::ClosedForm) = print(io, "ClosedForm(", length(a.functions), " supplied derivatives including value)")
densitycheck(a::Model{<:TauKernel}) = a.suspect ? DensityMismatch(a.limit) : DecayObserved()
