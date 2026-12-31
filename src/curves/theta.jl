import LinearAlgebra

export riemann_theta

"""
    riemann_theta(z, τ; characteristic=nothing, tol=eps(T), scaled=false,
                  maxterms=10_000_000, report=false)

The Riemann theta function on a symmetric period matrix with positive definite
imaginary part. The periods are the columns of `[I τ]`. With
`characteristic=(a, b)` the convention is

    Σ exp(πi ((n+a)ᵀτ(n+a) + 2(n+a)ᵀ(z+b))),   n ∈ ℤᵍ.

The default is `a = b = 0`. Supply vectors for `z`, `a` and `b`, or scalars
in genus one. Use `BigFloat` to increase the working precision.

With `Y = imag(τ)`, `y = imag(z)`, set `h = π yᵀY⁻¹y`. The keyword
`scaled=true` returns the value times `exp(-h)`, avoiding overflow far
from the real axis. The sum is truncated to **absolute** tolerance `tol`
on this scaled value. With `report=true` the result has fields `value`,
`terms` (number of summands evaluated), `tail` (truncation bound on the
returned value, excluding roundoff) and `logscale` (`h`). Near a zero,
increase precision and decrease `tol` for relative accuracy.

The evaluator changes basis and uses one-dimensional Poisson summation on
short periods, factors independent blocks and sums inside Cholesky ellipsoids.
Exceeding `maxterms` raises an error instead of returning a partial sum.

```jldoctest
julia> riemann_theta(0.0, 1im) ≈ 1.086434811213308
true

julia> abs(riemann_theta(0.0, 1im; characteristic=(1/2, 1/2))) < 1e-14
true
```
"""
function riemann_theta(z::Union{AbstractVector, Tuple}, τ::AbstractMatrix;
        characteristic = nothing, tol = nothing, scaled::Bool = false,
        maxterms::Integer = 10_000_000, report::Bool = false)
    g = length(z)
    size(τ) == (g, g) || throw(DimensionMismatch("Expected a $g × $g period matrix."))
    maxterms > 0 || throw(ArgumentError("maxterms must be positive."))
    S = g == 0 ? _theta_eltype(τ) : promote_type(_theta_eltype(z), _theta_eltype(τ))
    if !isnothing(characteristic)
        length(characteristic) == 2 || throw(ArgumentError("A characteristic is a pair (a, b)."))
        a, b = characteristic
        length(a) == length(b) == g || throw(DimensionMismatch("Expected a pair of length-$g characteristics."))
        all(isreal, a) && all(isreal, b) || throw(ArgumentError("Characteristics must be real."))
        S = promote_type(S, _theta_eltype(a), _theta_eltype(b))
    end
    T = float(real(S))
    δ = isnothing(tol) ? eps(T) : T(tol)
    0 < δ < 1 || throw(ArgumentError("tol must lie strictly between zero and one."))
    if g == 0
        value = one(Complex{T})
        return report ? (; value, terms = 0, tail = zero(T), logscale = zero(T)) : value
    end
    w = collect(Complex{T}, z)
    Ω = Matrix{Complex{T}}(τ)
    a, b = isnothing(characteristic) ? (zeros(T, g), zeros(T, g)) :
        (T[real(x) for x in a], T[real(x) for x in b])
    all(isfinite, w) && all(isfinite, Ω) && all(isfinite, a) && all(isfinite, b) ||
        throw(ArgumentError("The argument, periods and characteristics must be finite."))
    isapprox(Ω, transpose(Ω); rtol = sqrt(eps(T))) ||
        throw(ArgumentError("The period matrix must be symmetric."))
    Ω = (Ω + transpose(Ω)) / 2
    factor, growth, logscale, u, U = _theta_reduce!(w, Ω, a, b)
    value, terms, logweight = _theta_sum(w, Ω, u, U, factor, growth, scaled, δ, Int(maxterms))
    scale = exp(logweight)
    isfinite(scale) || throw(OverflowError("Theta growth overflows $T. Use scaled=true or BigFloat."))
    value *= scale
    return report ? (; value, terms, tail = max(nextfloat(zero(T)), δ * scale), logscale) : value
end

riemann_theta(z::Number, τ::Union{Number, AbstractMatrix}; kwargs...) = riemann_theta((z,), τ; kwargs...)
riemann_theta(z::Union{AbstractVector, Tuple}, τ::Number; kwargs...) = riemann_theta(z, fill(τ, 1, 1); kwargs...)

function _theta_eltype(A)
    isconcretetype(eltype(A)) && return eltype(A)
    return isempty(A) ? Float64 : mapreduce(typeof, promote_type, A)
end

function _theta_cholesky(Ω)
    F = LinearAlgebra.cholesky(LinearAlgebra.Symmetric(imag.(Ω)); check = false)
    LinearAlgebra.issuccess(F) || throw(ArgumentError("The period matrix needs a positive definite imaginary part."))
    return F
end

# Reindex by n ↦ n - round(a + Y⁻¹y). Track the unscaled multiplier
# separately to avoid cancelling large logarithms at half periods.
function _theta_shift!(w, Ω, a, b)
    F = _theta_cholesky(Ω)
    u = length(w) == 1 ? [imag(w[1]) / imag(Ω[1, 1])] : F \ imag.(w)
    h = eltype(u)(π) * sum(imag.(w) .* u)
    shift = a .- round.(a .+ u)
    m = round.(real.(w) .+ b)
    w .+= b .- m
    d = Ω * shift
    phase = sum(shift .* (2 .* w .+ d)) + 2sum(a .* m)
    w .+= d
    w .-= round.(real.(w))
    return cispi(real(phase)), -eltype(u)(π) * imag(phase), h, u .+ shift, Matrix(F.U)
end

# An integer shear nᵢ ↦ nᵢ - m nⱼ shortens the jth basis vector.
# An integral translate of Ω affects only the diagonal since n² ≡ n mod 2.
function _theta_shear!(w, Ω)
    g = length(w)
    for _ in 1:(2g)
        changed = false
        for i in 1:g, j in 1:g
            i == j && continue
            m = round(imag(Ω[i, j]) / imag(Ω[i, i]))
            iszero(m) && continue
            changed = true
            w[j] -= m * w[i]
            for k in 1:g
                Ω[k, j] -= m * Ω[k, i]
            end
            for k in 1:g
                Ω[j, k] -= m * Ω[i, k]
            end
        end
        changed || break
    end
    for j in 1:g, i in 1:g
        m = round(real(Ω[i, j]))
        Ω[i, j] -= m
        i == j && (w[i] += m / 2)
    end
end

# Jacobi's imaginary transformation in coordinate i only. The square root
# has a unique choice with positive real part since imag(a) > 0.
function _theta_invert!(w, Ω, i)
    a = Ω[i, i]
    phase = -w[i]^2 / a
    factor = cispi(real(phase)) / sqrt(-im * a)
    for j in eachindex(w)
        j == i && continue
        w[j] -= Ω[i, j] * w[i] / a
        for k in 1:j
            k == i && continue
            Ω[j, k] = Ω[k, j] = Ω[j, k] - Ω[i, j] * Ω[i, k] / a
        end
    end
    for j in eachindex(w)
        j == i && continue
        Ω[j, i] = Ω[i, j] = Ω[i, j] / a
    end
    w[i] /= a
    Ω[i, i] = -inv(a)
    return factor, -typeof(real(a))(π) * imag(phase)
end

function _theta_reduce!(w, Ω, a, b)
    factor, growth, h, u, U = _theta_shift!(w, Ω, a .- round.(a), b)
    # Each inversion multiplies det(Y) by 1/|Ωᵢᵢ|². The finite sweep budget
    # affects only the cost of the final sum, never its stopping criterion.
    fill!(a, 0)
    fill!(b, 0)
    limit = 4length(w) + 4
    for step in 1:limit
        _theta_shear!(w, Ω)
        phase, logmod, _, u, U = _theta_shift!(w, Ω, a, b)
        factor *= phase
        growth += logmod
        i = argmin(j -> abs(Ω[j, j]), eachindex(w))
        (abs(Ω[i, i]) >= 0.99 || step == limit) && break
        phase, logmod = _theta_invert!(w, Ω, i)
        factor *= phase
        growth += logmod
    end
    return factor, growth, h, u, U
end

function _theta_blocks(Ω)
    blocks = Vector{Int}[]
    remaining = trues(size(Ω, 1))
    for i in eachindex(remaining)
        remaining[i] || continue
        remaining[i] = false
        block = [i]
        for j in block, k in eachindex(remaining)
            if remaining[k] && !iszero(Ω[j, k])
                remaining[k] = false
                push!(block, k)
            end
        end
        # The Cholesky factor stays triangular in the original order.
        push!(blocks, sort!(block))
    end
    return blocks
end

# For q(n) = |U(n+u)|² and 0 < t < 1, the tail beyond q > R² is at most
#
#   exp(-π(1-t)R²) Σₙ exp(-πt q(n))
#       ≤ exp(-π(1-t)R²) ∏ⱼ (1 + 1/(√t Uⱼⱼ)).
#
# Sum in order n₁, n₂, … . On each translated line the Gaussian sum is
# bounded by its maximum plus its integral, uniformly in the remaining n.
function _theta_radius2(U::Matrix{T}, L) where {T}
    g = size(U, 1)
    t = min(inv(T(2)), g / (2L + g))
    B = sum(log1p(inv(sqrt(t) * U[j, j])) for j in 1:g)
    return (L + B) / (T(π) * (1 - t))
end

mutable struct _ThetaSum{T}
    U::Matrix{T}
    u::Vector{T}
    X::Matrix{T}
    x::Vector{T}
    n::Vector{Int}
    radius2::T
    terms::Int
    budget::Int
    total::Complex{T}
    correction::Complex{T}
end

# Assign n_g, …, n_1 in that order. Each partial assignment fixes another
# nonnegative row contribution to |U(n+u)|²; incompatible subtrees cost O(g).
function _theta_visit!(s::_ThetaSum{T}, k, q, phase) where {T}
    @inbounds begin
        c = s.U[k, k]
        d = c * s.u[k]
        v = s.x[k]
        for j in (k + 1):length(s.n)
            d += s.U[k, j] * (s.n[j] + s.u[j])
            v += s.X[k, j] * s.n[j]
        end
        width = sqrt(s.radius2 - q)
        lo, hi = ceil(Int, (-width - d) / c), floor(Int, (width - d) / c)
        for n in lo:hi
            weight = q + (c * n + d)^2
            weight <= s.radius2 || continue
            angle = phase + n * (s.X[k, k] * n + 2v)
            if k == 1
                s.terms < s.budget || throw(ArgumentError("Theta series exceeds maxterms. Increase maxterms or relax tol."))
                s.terms += 1
                term = exp(-T(π) * weight) * cispi(angle) - s.correction
                total = s.total + term
                s.correction = (total - s.total) - term
                s.total = total
            else
                s.n[k] = n
                _theta_visit!(s, k - 1, weight, angle)
            end
        end
    end
    return nothing
end

# In one dimension the nearest integer is known exactly. Keep its weight
# equal to 1 instead of dividing by exp(πy²/Y), which can overflow even for
# θ(iY/2, iY) ≈ 2. Since |y| ≤ Y/2, the terms with |n| ≥ k ≥ 1 sum in
# absolute value to at most (2 + 1/√Y) exp(-π k(kY-2|y|)). The same prefactor
# bounds the full sum by grouping 0,1,… and -1,-2,… (swapping signs if y < 0).
function _theta_line(w, τ, L::T, budget) where {T}
    y, Y = imag(w), imag(τ)
    a = abs(y) / Y
    N = floor(Int, nextfloat(a + sqrt(a^2 + L / (T(π) * Y))))
    2N + 1 <= budget || throw(ArgumentError("Theta series exceeds maxterms. Increase maxterms or relax tol."))
    s = zero(w)
    for k in N:-1:1
        for n in (-k, k)
            p = n * (n * τ + 2w)
            s += exp(-T(π) * imag(p)) * cispi(real(p))
        end
    end
    return 1 + s, 2N + 1
end

function _theta_sum(w, Ω, u, U, factor, growth, scaled, δ::T, budget) where {T}
    blocks = _theta_blocks(Ω)
    # The same Gaussian bound at t=1 controls both full and partial sums.
    # In a product of blocks, budget each tail against *all other* factors.
    bounds = [length(block) == 1 ? log(2 + inv(U[first(block), first(block)])) :
        sum(log1p(inv(U[j, j])) for j in block) for block in blocks]
    L = log(abs(factor)) - log(δ) + log(T(length(blocks))) + sum(bounds)
    value, terms = factor, 0
    logweight = scaled ? zero(T) : growth
    for (block, bound) in zip(blocks, bounds)
        if length(block) == 1
            j = only(block)
            v, count = _theta_line(w[j], Ω[j, j], L, budget - terms)
            value *= v
            terms += count
            scaled && (logweight -= T(π) * imag(w[j]) * (imag(w[j]) / imag(Ω[j, j])))
            continue
        end
        scaled || (logweight += T(π) * sum(imag.(w[block]) .* u[block]))
        V = U[block, block]
        radius2 = _theta_radius2(V, L - bound)
        s = _ThetaSum(V, u[block], real.(Ω[block, block]), real.(w[block]),
            zeros(Int, length(block)), radius2, 0, budget - terms,
            zero(Complex{T}), zero(Complex{T}))
        _theta_visit!(s, length(block), zero(T), zero(T))
        value *= s.total
        terms += s.terms
    end
    return value, terms, logweight
end
