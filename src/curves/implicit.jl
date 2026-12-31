export AlgebraicCurve, xdegree, ydegree, partial_y, fibre, criticalvalues

"""
    AlgebraicCurve(coefficients)
    AlgebraicCurve((i,j) => c, ...)

A plane curve `P(x,y) = 0`, projected onto the x-coordinate. Entry
`coefficients[i+1,j+1]` multiplies `x^i y^j`. Repeated terms add.
`C(x,y)` evaluates the polynomial, including on two [`Series`](@ref).
An ordinary germ gives one root in the fibre, away from `P_y = 0`.

```jldoctest
julia> C = AlgebraicCurve((0,2)=>1, (0,0)=>-1, (1,0)=>1);

julia> jet(C, 0//1, 1//1, 1//1, 3)
1 - (1//2)t - (1//8)t² - (1//16)t³ + O(t⁴)
```
"""
struct AlgebraicCurve{T <: Number} <: Problem{1, 1}
    coefficients::Matrix{T}
    function AlgebraicCurve(A::AbstractMatrix{<:Number})
        Base.require_one_based_indexing(A)
        all(isfinite, A) || throw(ArgumentError("Use finite polynomial coefficients."))
        m = findlast(j -> any(!iszero, view(A, :, j)), axes(A, 2))
        (m !== nothing && m >= 2) || throw(ArgumentError("The equation must depend on y."))
        d = findlast(i -> any(!iszero, view(A, i, :)), axes(A, 1))
        T = isconcretetype(eltype(A)) ? eltype(A) : mapreduce(typeof, promote_type, A)
        return new{T}(Matrix{T}(view(A, 1:d, 1:m)))
    end
end

function AlgebraicCurve(terms::Union{AbstractDict, AbstractVector{<:Pair}, Tuple})
    isempty(terms) && throw(ArgumentError("Supply at least one polynomial term."))
    d = m = 0
    for (powers, _) in terms
        powers isa Tuple{Integer, Integer} && min(powers...) >= 0 ||
            throw(ArgumentError("Use pairs of nonnegative integer powers (i,j)."))
        d, m = max(d, Int(powers[1])), max(m, Int(powers[2]))
    end
    T = mapreduce(p -> typeof(last(p)), promote_type, terms)
    A = zeros(T, d + 1, m + 1)
    for ((i, j), c) in terms
        A[i + 1, j + 1] += c
    end
    return AlgebraicCurve(A)
end
AlgebraicCurve(term::Pair, terms::Pair...) = AlgebraicCurve((term, terms...))

"Degree of the defining polynomial in x."
xdegree(C::AlgebraicCurve) = size(C.coefficients, 1) - 1
"Degree of the defining polynomial in y, the size of an ordinary fibre."
ydegree(C::AlgebraicCurve) = size(C.coefficients, 2) - 1
Base.show(io::IO, C::AlgebraicCurve) = print(io, "AlgebraicCurve of bidegree ", (xdegree(C), ydegree(C)))

# Horner evaluation also works when the arguments are truncated series.
function _curve_column(A, j, x)
    v = A[end, j]
    for i in (size(A, 1) - 1):-1:1
        v = v * x + A[i, j]
    end
    return v
end
function (C::AlgebraicCurve)(x, y)
    A = C.coefficients
    v = _curve_column(A, ydegree(C) + 1, x)
    for j in ydegree(C):-1:1
        v = v * y + _curve_column(A, j, x)
    end
    return v
end

"Evaluate the partial derivative ∂P/∂y at (x,y)."
function partial_y(C::AlgebraicCurve, x, y)
    A, m = C.coefficients, ydegree(C)
    v = m * _curve_column(A, m + 1, x)
    for j in (m - 1):-1:1
        v = v * y + j * _curve_column(A, j + 1, x)
    end
    return v
end

struct ImplicitWorkspace{T, C <: AlgebraicCurve} <: JetWorkspace{T}
    problem::C
    shifted::Matrix{T}     # p_j(c + Rt), one polynomial per column
    horner::Matrix{T}      # q_j = p_j + y q_{j+1}
    slopes::Vector{T}      # ∂q_j/∂y at the germ
    result::Series{T}
    cyclic::Bool
end
order(ws::ImplicitWorkspace) = order(ws.result)

function JetWorkspace(C::AlgebraicCurve, ::Type{T}, n::Integer) where {T <: Number}
    n = enough(n, 1)
    m = ydegree(C)
    shifted = zeros(T, size(C.coefficients))
    cyclic = all(iszero, view(C.coefficients, :, 2:m)) &&
        all(iszero, view(C.coefficients, 2:size(C.coefficients, 1), m + 1))
    return ImplicitWorkspace(C, shifted, zeros(T, n + 1, m + 1), zeros(T, m + 1), Series(zeros(T, n + 1)), cyclic)
end

function jet(C::AlgebraicCurve{S}, centre::Number, state, scale::Number, n::Integer) where {S}
    T = fieldtype_of(promote_type(S, typeof(centre), typeof(scale), map(typeof, Tuple(entries(state)))...))
    return jet!(JetWorkspace(C, T, n), centre, state, scale)
end

function jet!(ws::ImplicitWorkspace{T}, centre::Number, state, scale::Number) where {T}
    c, R = convert(T, centre), convert(scalartype(T), scale)
    check_germ(c, R)
    u = entries(state)
    length(u) == 1 || wrong_state(length(u), 1)
    y₀ = convert(T, first(u))
    isfinite(y₀) || not_finite(u)
    A, q, b = ws.shifted, ws.horner, ws.slopes
    y, m, n = ws.result.coefficients, ydegree(ws.problem), order(ws)
    y[1] = y₀
    copyto!(A, ws.problem.coefficients)
    if !iszero(c) || !isone(R)
        for j in axes(A, 2)
            affine!(view(A, :, j), R, c)
        end
    end
    q[1, m + 1] = A[1, m + 1]
    b[m + 1] = zero(T)
    for j in m:-1:1
        b[j] = muladd(y₀, b[j + 1], q[1, j + 1])
        q[1, j] = muladd(y₀, q[1, j + 1], A[1, j])
    end
    _curve_check_root(ws.problem, c, y₀, q[1, 1])
    iszero(b[1]) && throw(SingularGerm("divides by", "P_y", true, c))
    isfinite(b[1]) || throw(JetOverflow("P_y at the germ is not representable"))
    if ws.cyclic && !iszero(A[1, 1])
        # y^m = f(x). In m f y' = f' y the convolution has width deg f,
        # independent of the requested order.
        for k in 1:n
            v = zero(T)
            for i in 1:min(k, size(A, 1) - 1)
                a = A[i + 1, 1]
                iszero(a) || (v += ((m + 1) * i - m * k) * a * y[k - i + 1])
            end
            y[k + 1] = v / (m * k * A[1, 1])
        end
    else
        # Coefficient k depends affinely on y_k. Evaluate it at y_k = 0,
        # solve P_k = 0, then propagate the correction through every q_j.
        for k in 1:n
            q[k + 1, m + 1] = k < size(A, 1) ? A[k + 1, m + 1] : zero(T)
            for j in m:-1:1
                p = k < size(A, 1) ? A[k + 1, j] : zero(T)
                q[k + 1, j] = p + conv(y, 1, view(q, :, j + 1), k + 1, k)
            end
            y[k + 1] = -q[k + 1, 1] / b[1]
            for j in 2:m
                q[k + 1, j] += b[j] * y[k + 1]
            end
        end
    end
    all(isfinite, y) || throw(JetOverflow("an implicit coefficient at x = $c is not representable"))
    return ws.result
end

function _curve_check_root(C, c, y₀, r::T) where {T}
    iszero(r) && return
    if T <: Floating && isfinite(r)
        # Allow a germ transported by numerical continuation. Use the
        # coefficient majorant before translation to account for cancellation.
        X, Y = abs(c), abs(y₀)
        bound = zero(X)
        for j in reverse(axes(C.coefficients, 2))
            p = zero(X)
            for i in reverse(axes(C.coefficients, 1))
                p = p * X + abs(convert(T, C.coefficients[i, j]))
            end
            bound = bound * Y + p
        end
        abs(r) <= sqrt(eps(scalartype(T))) * bound && return
    end
    throw(ArgumentError("The supplied germ is off the curve: P($c,$y₀) = $r. Use a root from fibre."))
end

# Distinct roots with multiplicities. Shared by fibres, the branch locus
# and the characteristic polynomials in the Newton polygon.
function _curve_roots(p::Vector{Complex{T}}) where {T <: AbstractFloat}
    all(isfinite, p) || throw(ArgumentError("Nonfinite fibre polynomial. Increase precision."))
    n = findlast(!iszero, p)
    n === nothing && throw(ArgumentError("The fibre polynomial vanishes identically."))
    d = n - 1
    d == 0 && return Tuple{Complex{T}, Int}[]
    if all(iszero, view(p, 2:d))
        iszero(p[1]) && return [(zero(Complex{T}), d)]
        a = -p[1] / p[n]
        r = if !isfinite(a) || iszero(a)
            # The root can fit the number type when its d-th power does not.
            exp((log(-p[1]) - log(p[n])) / d)
        elseif d == 1
            a
        elseif d == 2
            sqrt(a)
        else
            exp(log(a) / d)
        end
        isfinite(r) && !iszero(r) || throw(ArgumentError("Root outside the working range. Use BigFloat."))
        return [(r * cispi(2T(j) / d), 1) for j in 0:(d - 1)]
    end
    roots = _roots(p, KernelTolerance(T))
    any(r -> r.unresolved || !isfinite(r.z), roots) &&
        throw(ArgumentError("Unresolved polynomial roots. Increase the working precision."))
    return [(r.z, r.count) for r in roots]
end

"""
    fibre(C, x[, T])

The finite roots in y above x, repeated with their multiplicities.
By default use the floating precision of the arguments. Pass `BigFloat`
as the last argument to compute in the current MPFR precision.
"""
function fibre(C::AlgebraicCurve{S}, x::Number, ::Type{T} = float(real(promote_type(S, typeof(x))))) where {S, T <: AbstractFloat}
    isfinite(x) || throw(ArgumentError("Use a finite x for fibre."))
    z = Complex{T}(x)
    p = Complex{T}[_curve_column(C.coefficients, j, z) for j in axes(C.coefficients, 2)]
    roots = _curve_roots(p)
    return Complex{T}[r for (r, count) in roots for _ in 1:count]
end

# Exact univariate arithmetic over the rationals or the Gaussian rationals.
# Empty vectors are zero. Do not squarefree a rounded resultant: even a
# simple ramification of order m gives a zero of multiplicity m-1.
function _curve_trim!(p)
    while !isempty(p) && iszero(last(p))
        pop!(p)
    end
    return p
end
function _curve_divrem(a, b)
    r = copy(a)
    q = zeros(eltype(a), max(0, length(a) - length(b) + 1))
    while length(r) >= length(b)
        k = length(r) - length(b)
        c = q[k + 1] = r[end] / b[end]
        for j in eachindex(b)
            r[j + k] -= c * b[j]
        end
        _curve_trim!(r)
    end
    return q, r
end
function _curve_squarefree(p)
    a, b = p, _polyderivative(p)
    while !isempty(b)
        _, r = _curve_divrem(a, b)
        a, b = b, isempty(r) ? r : r ./ last(r)
    end
    q, _ = _curve_divrem(p, a)
    return q ./ last(q)
end

# Res(A,B) = (-1)^(mn) lc(B)^(m-r) Res(B,A mod B).
function _curve_resultant(p)
    iszero(last(p)) && return zero(eltype(p))
    a, b, u = p, _polyderivative(p), one(eltype(p))
    while length(b) > 1
        m, n = length(a) - 1, length(b) - 1
        _, r = _curve_divrem(a, b)
        isempty(r) && return zero(u)
        u *= last(b)^(m - length(r) + 1)
        isodd(m * n) && (u = -u)
        a, b = b, r
    end
    return u * only(b)^(length(a) - 1)
end

function _curve_projection(C)
    A = exact.(C.coefficients)
    m, d = ydegree(C), xdegree(C)
    if all(iszero, view(A, :, 2:m))
        # For a(x)y^m + b(x), Res is proportional to a^m b^(m-1).
        return _curve_trim!(m == 1 ? A[:, 2] : _polymul(A[:, 1], A[:, end]))
    end
    # Degree of the Sylvester determinant in x is at most (2m-1)d.
    # Interpolate its values at the integers by forward differences.
    N = (2m - 1) * d
    v = [_curve_resultant([_curve_column(A, j, x) for j in 1:(m + 1)]) for x in 0:N]
    p = zeros(eltype(A), N + 1)
    basis = [one(eltype(A))]
    for k in 0:N
        for i in eachindex(basis)
            p[i] += basis[i] * v[1]
        end
        k == N && break
        for i in 1:(N - k)
            v[i] = v[i + 1] - v[i]
        end
        basis = _polymul(basis, eltype(A)[-k, 1]) ./ (k + 1)
    end
    return _curve_trim!(p)
end

"""
    criticalvalues(C, T=Float64)

The finite zeros of `Res_y(P,P_y)`, without multiplicity, computed in
precision `T` after exact elimination. These include the exceptional values
of x at crossings and where a leading coefficient vanishes. A path for
ordinary implicit jets should avoid them all.
"""
function criticalvalues(C::AlgebraicCurve, ::Type{T} = Float64) where {T <: AbstractFloat}
    p = _curve_projection(C)
    isempty(p) && throw(ArgumentError("The resultant vanishes identically. Use a squarefree polynomial in y."))
    length(p) == 1 && return Complex{T}[]
    roots = _curve_roots(Complex{T}.(_curve_squarefree(p)))
    all(t -> last(t) == 1, roots) || throw(ArgumentError("Ambiguous critical values. Increase the working precision."))
    return first.(roots)
end

state(::AlgebraicCurve, c::Chart, z) = (c(z),)
