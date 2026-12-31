# Whole-series operations. The `!` forms write into a vector (index `k + 1`
# holds coefficient `k`), take their scratch vectors as arguments and allocate
# nothing for bits types. The operators allocate the result and call them.

function check_vectors(out, inputs...)
    for v in inputs
        length(v) >= length(out) || throw(DimensionMismatch("An operand has $(length(v)) coefficients but the result needs $(length(out)). Shorten the result."))
        Base.mightalias(out, v) && throw(ArgumentError("The result shares memory with an operand. Pass a separate vector."))
    end
    return firstindex(out) == 1 || throw(ArgumentError("Pass vectors with indices starting at 1."))
end

function require_unit(operation, b)
    iszero(b[1]) || return
    throw(
        SingularSeries(
            operation, "the constant coefficient of the denominator is zero",
            "Use `a / b` on `Series`, which cancels common powers of t, or expand about another point."
        )
    )
end

"""
    mul!(c, a, b)

`c ← a b`. Cost to order `n`: `(n+1)(n+2)/2 M + n(n+1)/2 A`.
Lean: `Series.coeff_mul_range`, `Series.count_mul`.
"""
function mul!(c::AbstractVector, a::AbstractVector, b::AbstractVector)
    check_vectors(c, a, b)
    for k in 0:(length(c) - 1)
        c[k + 1] = mulcoeff(a, b, k)
    end
    return c
end

"""
    sqr!(c, a)

`c ← a²`. Cost to order `n`: `⌊(n+2)²/4⌋ M + (⌊n²/4⌋ + 2n - min(n,2)) A`.
Lean: `Series.coeff_sq_range`, `Series.count_sq`.
"""
function sqr!(c::AbstractVector, a::AbstractVector)
    check_vectors(c, a)
    for k in 0:(length(c) - 1)
        c[k + 1] = sqrcoeff(a, k)
    end
    return c
end

"""
    div!(q, a, b)

`q ← a / b`, `b_0 ≠ 0`. Cost to order `n`: `n(n+1)/2 M + (n+1) D + n(n+1)/2 A`.
Lean: `Series.div_eq`, `Series.count_skip`.
"""
function div!(q::AbstractVector, a::AbstractVector, b::AbstractVector)
    check_vectors(q, a, b)
    require_unit("division", b)
    for k in 0:(length(q) - 1)
        q[k + 1] = divcoeff(a, b, q, k)
    end
    return q
end

"""
    inv!(q, b)

`q ← 1 / b`, `b_0 ≠ 0`. Cost as [`div!`](@ref). Lean: `Series.inv_iff`.
"""
function inv!(q::AbstractVector, b::AbstractVector)
    check_vectors(q, b)
    require_unit("reciprocal", b)
    for k in 0:(length(q) - 1)
        q[k + 1] = invcoeff(b, q, k)
    end
    return q
end

"`θ ← t a'`: the scratch row shared by all chain-rule functions of `a`."
function theta!(θ::AbstractVector, a::AbstractVector)
    check_vectors(θ, a)
    for k in 0:(length(θ) - 1)
        θ[k + 1] = thetacoeff(a, k)
    end
    return θ
end

"""
    exp!(e, a, θ)

`e ← exp(a)` with scratch `θ`. Cost to order `n`: `n(n+1)/2 M + (2n+1) S + n(n-1)/2 A`
and one `exp`. Lean: `Series.exp_recurrence`.
"""
function exp!(e::AbstractVector, a::AbstractVector, θ::AbstractVector)
    check_vectors(e, a, θ)
    theta!(θ, a)
    e[1] = leading(exp, a[1])
    for k in 1:(length(e) - 1)
        e[k + 1] = chaincoeff(θ, e, k)
    end
    return e
end

# s' = c a' and c' = σ s a': rotation for σ = -1, hyperbolic rotation for σ = +1.
function rotate!(s, c, a, θ, s₀, c₀, σ)
    check_vectors(s, a, θ)
    check_vectors(c, a, θ, s)
    theta!(θ, a)
    s[1], c[1] = s₀, c₀
    for k in 1:(length(s) - 1)
        s[k + 1] = chaincoeff(θ, c, k)
        x = chaincoeff(θ, s, k)
        c[k + 1] = σ < 0 ? -x : x
    end
    return s, c
end

"""
    sincos!(s, c, a, θ)

`s ← sin(a)` and `c ← cos(a)` by the coupled recurrence `s' = c a'`, `c' = -s a'`.
Cost to order `n`: `n(n+1) M + (3n+1) S + n² A` for both.
Lean: `Series.sincos_recurrence`.
"""
sincos!(s, c, a, θ) = rotate!(s, c, a, θ, leading(sin, a[1]), leading(cos, a[1]), -1)

"""
    sinhcosh!(s, c, a, θ)

`s ← sinh(a)`, `c ← cosh(a)`; as [`sincos!`](@ref) with both signs positive, and
`n` fewer `A`. Lean: `Series.sinhcosh_unique`.
"""
sinhcosh!(s, c, a, θ) = rotate!(s, c, a, θ, leading(sinh, a[1]), leading(cosh, a[1]), 1)

# x' = (1 + σ x²) a'; w is scratch for 1 + σ x².
function riccati!(x, a, θ, w, x₀, σ)
    check_vectors(x, a, θ, w)
    theta!(θ, a)
    x[1] = x₀
    for k in 0:(length(x) - 1)
        k > 0 && (x[k + 1] = chaincoeff(θ, w, k))
        y = sqrcoeff(x, k)
        σ < 0 && (y = -y)
        w[k + 1] = k == 0 ? one(y) + y : y
    end
    return x
end

"""
    tan!(x, a, θ, w)

`x ← tan(a)` from `x' = (1 + x²) a'` with scratch `θ` and `w`: one and a half
products instead of the three of `sin/cos`: to order `n`
`(n(n+1)/2 + ⌊(n+2)²/4⌋) M + (2n+1) S`. Lean: `Series.tan_unique`.
"""
tan!(x, a, θ, w) = riccati!(x, a, θ, w, leading(tan, a[1]), 1)

"`x ← tanh(a)`; as [`tan!`](@ref) from `x' = (1 - x²) a'`. Lean: `Series.tanh_unique`."
tanh!(x, a, θ, w) = riccati!(x, a, θ, w, leading(tanh, a[1]), -1)

"""
    log!(l, a)

`l ← log(a)`, `a_0 ≠ 0`. The quotient `t a'/a` is built in `l` itself and then
divided by `k`. Cost to order `n`: `n(n-1)/2 M + 2n S + n D + n(n-1)/2 A` and one
`log`. Lean: `Series.log_recurrence`.
"""
function log!(l::AbstractVector, a::AbstractVector)
    check_vectors(l, a)
    iszero(a[1]) && throw(
        SingularSeries(
            "log", "the constant coefficient is zero, a logarithmic branch point",
            "Expand about another point, or write a = t^v b and treat log(t) separately."
        )
    )
    l[1] = leading(log, a[1])
    for k in 1:(length(l) - 1)
        l[k + 1] = logdivcoeff(a, l, k)
    end
    for k in 1:(length(l) - 1)
        l[k + 1] /= k
    end
    return l
end

"""
    sqrt!(s, a)

`s ← √a`, `a_0 ≠ 0`. Cost to order `n`: `⌊n²/4⌋ M + n D + (⌊n²/4⌋ + 2n - min(n,2)) A`
and one `sqrt`.
Lean: `Series.sqrt_iff`, `Series.count_sqrt`.
"""
function sqrt!(s::AbstractVector, a::AbstractVector)
    check_vectors(s, a)
    require_root("sqrt", a)
    s[1] = leading(sqrt, a[1])
    for k in 1:(length(s) - 1)
        s[k + 1] = sqrtcoeff(a, s, k)
    end
    return s
end

function require_root(operation, a)
    iszero(a[1]) || return
    throw(
        SingularSeries(
            operation, "the constant coefficient is zero",
            "Use the operator on `Series`, which factors out the power of t when the result is a power series."
        )
    )
end

"""
    pow!(p, a, r)

`p ← a^r` by Miller's recurrence, `a_0 ≠ 0`, `r` integer, rational, real or
complex. Cost to order `n`: `n(n+1)/2 M + n(n+3)/2 S + n D + n(n-1)/2 A` and one
power. Lean: `Series.miller_recurrence`, `Series.miller_rational`.
"""
function pow!(p::AbstractVector{T}, a::AbstractVector, r::Number) where {T}
    check_vectors(p, a)
    require_root("power", a)
    ρ = exponent_in(T, r)
    p[1] = leading_power(a[1], ρ)
    for k in 1:(length(p) - 1)
        p[k + 1] = powcoeff(a, p, ρ, k)
    end
    return p
end

# --- Operators ------------------------------------------------------------

common_order(a::Series, b::Series) = min(order(a), order(b))
fresh_vector(::Type{T}, n::Integer) where {T} = Vector{T}(undef, n + 1)

Base.:+(a::Series) = a
Base.:-(a::Series) = map(-, a)
Base.:+(a::Series, b::Series) = Series([a[k] + b[k] for k in 0:common_order(a, b)])
Base.:-(a::Series, b::Series) = Series([a[k] - b[k] for k in 0:common_order(a, b)])

function add_constant(a::Series{S}, c::T) where {S, T <: Number}
    v = convert(Vector{promote_type(S, T)}, copy(a.coefficients))
    v[1] += c
    return Series(v)
end
Base.:+(a::Series, c::Number) = add_constant(a, c)
Base.:+(c::Number, a::Series) = add_constant(a, c)
Base.:-(a::Series, c::Number) = add_constant(a, -c)
Base.:-(c::Number, a::Series) = add_constant(-a, c)
Base.:*(a::Series, c::Number) = map(x -> x * c, a)
Base.:*(c::Number, a::Series) = map(x -> c * x, a)
Base.:/(a::Series, c::Number) = map(x -> x / c, a)
Base.://(a::Series, c::Number) = map(x -> x // c, a)
Base.:\(c::Number, a::Series) = a / c

function Base.:*(a::Series{S}, b::Series{T}) where {S, T}
    a === b && return sqr(a)
    c = fresh_vector(promote_type(S, T), common_order(a, b))
    return Series(mul!(c, a.coefficients, b.coefficients))
end
sqr(a::Series{T}) where {T} = Series(sqr!(fresh_vector(T, order(a)), a.coefficients))

"Drop the first `v` coefficients: `a / t^v`."
lower(a::Series, v::Integer) = Series(a.coefficients[(v + 1):end])
"Multiply by `t^v`, keeping the terms up to order `n`."
function raise(a::Series{T}, v::Integer, n::Integer) where {T}
    return Series(T[k < v ? zero(T) : a[k - v] for k in 0:n])
end

vanishes_throughout(operation) = SingularSeries(
    operation, "every known coefficient is zero, so the leading term is unknown",
    "Compute the operand to higher order."
)

"The coefficients of `a` in the field where quotients live."
infield(a::Series{T}) where {T} = Series{fieldtype_of(T)}(a)

# With b = t^v b̃ and b̃_0 ≠ 0, a/b is a power series exactly when t^v divides a,
# and then a and b known to order n determine it to order n - v.
function Base.:/(a::Series{S}, b::Series{T}) where {S, T}
    F = fieldtype_of(promote_type(S, T))
    v = valuation(b)
    if v > 0
        v > order(b) && throw(vanishes_throughout("division"))
        valuation(a) >= v || throw(
            SingularSeries(
                "division", "the quotient has a pole of order $(v - valuation(a)) at t = 0",
                "Multiply by t^$(v - valuation(a)) first, or expand about another point."
            )
        )
        n = common_order(a, b)
        n >= v || throw(vanishes_throughout("division"))
        return lower(Series(a[0:n]), v) / lower(Series(b[0:n]), v)
    end
    q = fresh_vector(F, common_order(a, b))
    return Series(div!(q, a.coefficients, b.coefficients))
end
function Base.inv(b::Series{T}) where {T}
    iszero(b[0]) && throw(
        SingularSeries(
            "reciprocal", valuation(b) > order(b) ? "every known coefficient is zero" : "it has a pole of order $(valuation(b)) at t = 0",
            "Divide a series that vanishes to the same order, or expand about another point."
        )
    )
    return Series(inv!(fresh_vector(fieldtype_of(T), order(b)), b.coefficients))
end
Base.:/(c::Number, b::Series) = c * inv(b)

# Integer powers are products, which works in any ring and for any leading
# coefficient. Miller's recurrence (`pow!`) needs fewer operations from the
# seventh power on, but divides by a_0 and amplifies rounding when a_0 is small.
function Base.:^(a::Series, m::Integer)
    m < 0 && return inv(a^(-widen(m)))
    m == 0 && return one(a)
    base = a
    for _ in 1:trailing_zeros(m)
        base = sqr(base)
    end
    result = base
    m >>= trailing_zeros(m) + 1
    while m > 0
        base = sqr(base)
        isodd(m) && (result *= base)
        m >>= 1
    end
    return result
end

exact_integer(x::Integer) = x
exact_integer(x::Rational) = Integer(x)
exact_integer(x::AbstractFloat) = abs(x) < Float64(1 << 62) ? Int(x) : BigInt(x)
exact_integer(x::Real) = Integer(x)

function Base.:^(a::Series{T}, r::Number) where {T}
    r isa Floating && !isfinite(r) && throw(DomainError(r, "The exponent must be finite."))
    isreal(r) && isinteger(real(r)) && return infield(a)^exact_integer(real(r))
    r == 1 // 2 && return sqrt(a)
    return root_series("power $r", a, r) do b
        c = infield(b)
        Series(pow!(fresh_vector(eltype(c), order(c)), c.coefficients, r))
    end
end
function Base.sqrt(a::Series)
    return root_series("sqrt", a, 1 // 2) do b
        c = infield(b)
        Series(sqrt!(fresh_vector(eltype(c), order(c)), c.coefficients))
    end
end
Base.:^(::Series, ::Series) = throw(ArgumentError("Write `exp(b * log(a))` for a series exponent."))

# a = t^v b with b_0 ≠ 0: a^r = t^{vr} b^r is a power series exactly when vr is
# a nonnegative integer. b is known to order n - v, hence a^r to order n - v + vr.
function root_series(f, operation, a::Series, r)
    v = valuation(a)
    v == 0 && return f(a)
    v > order(a) && throw(vanishes_throughout(operation))
    w = isreal(r) ? v * exponent_in(Rational{BigInt}, real(r)) : 1 // 2
    isinteger(w) || throw(
        SingularSeries(
            operation, "the series vanishes to order $v at t = 0, which makes it a branch point of the result",
            "Expand about another point, or substitute t = s^q to remove the branching."
        )
    )
    w >= 0 || throw(
        SingularSeries(
            operation, "the result has a pole of order $(-w) at t = 0",
            "Multiply by a power of t first, or expand about another point."
        )
    )
    n = order(a) - v + Int(w)
    return raise(f(lower(a, v)), Int(w), min(n, order(a)))
end

function Base.log(a::Series)
    c = infield(a)
    return Series(log!(fresh_vector(eltype(c), order(c)), c.coefficients))
end

scratch(c::Series) = similar(c.coefficients)
function Base.exp(a::Series)
    c = infield(a)
    return Series(exp!(scratch(c), c.coefficients, scratch(c)))
end
function Base.sincos(a::Series)
    c = infield(a)
    return map(Series, sincos!(scratch(c), scratch(c), c.coefficients, scratch(c)))
end
function sinhcosh(a::Series)
    c = infield(a)
    return map(Series, sinhcosh!(scratch(c), scratch(c), c.coefficients, scratch(c)))
end
Base.sin(a::Series) = sincos(a)[1]
Base.cos(a::Series) = sincos(a)[2]
Base.sinh(a::Series) = sinhcosh(a)[1]
Base.cosh(a::Series) = sinhcosh(a)[2]
function Base.tan(a::Series)
    c = infield(a)
    return Series(tan!(scratch(c), c.coefficients, scratch(c), scratch(c)))
end
function Base.tanh(a::Series)
    c = infield(a)
    return Series(tanh!(scratch(c), c.coefficients, scratch(c), scratch(c)))
end

# The derivative of `asin` at `a` is 1/cos(asin(a)). The principal √(1 - a²) can
# differ from the cosine in sign, but only on the branch cuts |a| > 1.
branch_sign(f, x₀, w₀) = 1
branch_sign(::typeof(asin), x₀::Complex{<:AbstractFloat}, w₀) = real(conj(cos(x₀)) * w₀) < 0 ? -1 : 1

# x = f(a) from t x' = t a' / w. Lean: `Series.atan_spec`, `Series.asin_spec`.
function from_derivative(f, a::Series, w::Series)
    x = Series(theta!(scratch(a), a.coefficients)) / w
    x₀ = leading(f, a[0])
    σ = branch_sign(f, x₀, w[0])
    return Series([k == 0 ? x₀ : σ * x[k] / k for k in 0:order(x)])
end
function Base.atan(a::Series)
    c = infield(a)
    return from_derivative(atan, c, 1 + sqr(c))
end
function Base.asin(a::Series)
    c = infield(a)
    return from_derivative(asin, c, sqrt(1 - sqr(c)))
end
