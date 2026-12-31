"""
    derivative(a)

`a'`, known to one order less than `a`.

```jldoctest
julia> derivative(Series([1, 2, 3]))
2 + 6t + O(t²)
```
"""
function derivative(a::Series)
    order(a) == 0 && throw(
        SingularSeries("derivative", "a series known to order 0 determines no coefficient of its derivative", "Compute the series to order 1 or higher.")
    )
    return Series([k * a[k] for k in 1:order(a)])
end

"""
    integral(a, constant = 0)

The antiderivative with the given constant term, known to one order more.

```jldoctest
julia> integral(Series([2, 6]), 1)
1.0 + 2.0t + 3.0t² + O(t³)
```
"""
function integral(a::Series{T}, constant::Number = zero(T)) where {T}
    F = promote_type(fieldtype_of(T), typeof(constant))
    v = fresh_vector(F, order(a) + 1)
    v[1] = constant
    for k in 1:(order(a) + 1)
        v[k + 1] = convert(F, a[k - 1]) / k
    end
    return Series(v)
end

# Powers of `λ` are formed on their own, so `λ` needs the range and precision of
# the coefficients. A real `λ` stays real, as that halves the work.
widened(::Type{T}, λ::Real) where {T} = convert(promote_type(scalartype(T), typeof(λ)), λ)
widened(::Type{T}, λ::Number) where {T} = convert(promote_type(T, typeof(λ)), λ)

"""
    rescale!(b, a, λ)

`b(t) ← a(λ t)`, that is `b_k = λ^k a_k`. `b === a` is allowed. The power of
`λ` is carried as a mantissa and a binary exponent, so no intermediate
overflows, and a `λ` that is a power of two gives exact results.
Cost to order `n`: `n` products with a coefficient and `n - 1` to form powers.
Lean: `Series.coeff_rescale'`, and scale covariance `Jets.Tape.jet_inVariable`.
"""
function rescale!(b::AbstractVector, a::AbstractVector, λ::Number)
    length(b) == length(a) || throw(DimensionMismatch("Both vectors must have the same length."))
    b[1] = a[1]
    length(b) == 1 && return b
    if iszero(λ)
        b[2:end] .= zero(eltype(b))
        return b
    end
    c = widened(eltype(b), λ)
    e = binade(c)
    m = shift(c, -e)
    p, q = m, e # λ^k = p 2^q with p of size one
    b[2] = scaled_product(a[2], p, q)
    for k in 2:(length(b) - 1)
        p *= m
        r = binade(p)
        p, q = shift(p, -r), q + r + e
        b[k + 1] = scaled_product(a[k + 1], p, q)
    end
    return b
end
@inline function scaled_product(x, p, q::Int)
    ea = binade(x)
    ea == NO_BINADE && return x * p
    ea == 0 && return shift(x * p, q)
    return shift(shift(x, -ea) * p, q + ea)
end
rescale!(a::AbstractVector, λ::Number) = rescale!(a, a, λ)

"""
    rescale(a, λ)

The series `a(λ t)`.

```jldoctest
julia> rescale(Series([1, 1, 1]), 3)
1 + 3t + 9t² + O(t³)
```
"""
function rescale(a::Series{T}, λ::Number) where {T}
    v = fresh_vector(promote_type(T, typeof(λ)), order(a))
    return Series(rescale!(v, a.coefficients, λ))
end

"""
    affine!(a, α, β)

`a(t) ← a(α t + β)` for the polynomial with coefficients `a`: `n` passes of
synthetic division by `t - β`, `n(n+1)/2` products and additions, then
[`rescale!`](@ref). Lean: `Series.ofList_shiftList`.
"""
function affine!(a::AbstractVector, α::Number, β::Number)
    n = length(a) - 1
    for i in 0:(n - 1), j in (n - 1):-1:i
        a[j + 1] = muladd(β, a[j + 2], a[j + 1])
    end
    return rescale!(a, α)
end

"""
    affine(a, α, β)

The truncated polynomial of `a`, reparametrised by `t ↦ α t + β`.

For `β ≠ 0` this is a statement about the polynomial, not about the function it
came from: the dropped terms would contribute to every coefficient. In floating
point, coefficient `k` has absolute error at most about `2n u Σ_j C(j,k) |a_j|
|β|^{j-k} |α|^k`, with `u` the unit roundoff. The sum divided by the result is
the condition number of the shift, so the method is as accurate as the data
allow, but a shift comparable to the radius of convergence loses digits. With
`β = 0` it is [`rescale`](@ref), which is always accurate.

```jldoctest
julia> affine(Series([0, 0, 1]), 2, 1)  # (2t + 1)²
1 + 4t + 4t² + O(t³)
```
"""
function affine(a::Series{T}, α::Number, β::Number) where {T}
    F = promote_type(T, typeof(α), typeof(β))
    return Series(affine!(convert(Vector{F}, copy(a.coefficients)), α, β))
end

"""
    compose(a, b)

`a(b(t))` for a series `b` without constant term, by Horner's rule on series.
Step `m` works to order `m` only, so the cost to order `n` is
`n(n+1)(n+2)/6` products of coefficients.

```jldoctest
julia> t = Series([0, 1, 0, 0] .// 1)
t + O(t⁴)

julia> compose(exp(t), 2t)
1 + 2t + 2t² + (4//3)t³ + O(t⁴)
```
"""
function compose(a::Series{S}, b::Series{T}) where {S, T}
    iszero(b[0]) || throw(
        SingularSeries(
            "compose", "the inner series has constant term $(b[0]), so every unknown coefficient of the outer one contributes",
            "Re-expand the outer function about $(b[0]) and subtract the constant from the inner series."
        )
    )
    F = promote_type(S, T)
    n = common_order(a, b)
    w = convert(Vector{F}, b.coefficients)
    u, v = fill(zero(F), n + 1), fill(zero(F), n + 1)
    u[1] = a[n]
    for m in 1:n # u is correct to order m - 1; u ← u b + a_{n-m}
        for k in m:-1:1
            v[k + 1] = conv(w, 2, u, k, k)
        end
        v[1] = a[n - m]
        u, v = v, u
    end
    return Series(u)
end

"""
    reversion(a)

The compositional inverse `b` with `a(b(t)) = t`, for `a_0 = 0`, `a_1 ≠ 0`, by
Lagrange's formula `b_k = [t^{k-1}] (a/t)^{-k} / k`. Each power is one Miller
recurrence, so the cost to order `n` is `n(n²-1)/6 + n` products of
coefficients, with no error passed from one coefficient to the next.

```jldoctest
julia> reversion(Series([0, 1, -1, 0, 0] .// 1))  # Catalan numbers
t + t² + 2t³ + 5t⁴ + O(t⁵)
```
"""
function reversion(a::Series{T}) where {T}
    (order(a) >= 1 && iszero(a[0]) && !iszero(a[1])) || throw(
        SingularSeries(
            "reversion", "a series has a compositional inverse only if a_0 = 0 and a_1 ≠ 0",
            "Subtract the constant term. If a_1 = 0 the inverse has a branch point."
        )
    )
    F = fieldtype_of(T)
    n = order(a)
    e = binade(convert(F, a[1]))
    h = Vector{F}(undef, n)
    if e != 0 && e != NO_BINADE
        for j in 1:n
            h[j] = shift(convert(F, a[j]), -j * e)
        end
    else
        for j in 1:n
            h[j] = a[j]
        end
    end
    p = similar(h)
    b = fresh_vector(F, n)
    b[1] = zero(F)
    r = inv(h[1])
    c = one(r)
    for k in 1:n
        c *= r
        p[1] = c
        for j in 1:(k - 1)
            p[j + 1] = powcoeff(h, p, -k, j)
        end
        bk = p[k] / k
        b[k + 1] = (e != 0 && e != NO_BINADE) ? shift(bk, -e) : bk
    end
    return Series(b)
end
