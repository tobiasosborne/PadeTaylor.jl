# Coefficient recurrences.
#
# Every function here produces coefficient `k` of an operation from the
# coefficients up to `k` of the operands and up to `k - 1` of the result.
# Vectors hold coefficient `j` at index `j + 1`. The Lean theorem named in a
# docstring (`lean/PadeTaylor/Series/`) states the recurrence with the same
# index ranges and proves what it computes.
#
# Costs count `M` products of two coefficients, `S` products or quotients with a
# number that is not a coefficient (an integer, a real weight), `D` quotients of
# two coefficients, `A` additions and subtractions. The suite asserts equality.

const MachineNumber = Union{Base.IEEEFloat, Complex{<:Base.IEEEFloat}}

"""
    conv(a, i, b, j, n)

`a[i] b[j] + a[i+1] b[j-1] + ⋯`, `n ≥ 1` terms. Cost `n M + (n-1) A`.

The two end terms are added last. They hold the newest coefficients, so when
orders follow each other the processor can sum the rest ahead of time.
"""
@inline function conv(a, i::Int, b, j::Int, n::Int)
    @inbounds begin
        n == 1 && return a[i] * b[j]
        s = a[i + n - 1] * b[j - n + 1]
        n > 2 && (s = interior(s, a, i, b, j, n))
        return muladd(a[i], b[j], s)
    end
end
@inline function interior(s, a, i, b, j, n)
    @inbounds for l in 1:(n - 2)
        s = muladd(a[i + l], b[j - l], s)
    end
    return s
end

# In floating point the interior is summed before the ends are added.
@inline function conv(a::AbstractVector{T}, i::Int, b::AbstractVector{T}, j::Int, n::Int) where {T <: MachineNumber}
    @inbounds begin
        n == 1 && return a[i] * b[j]
        s = machine_sum(a, i + 1, b, j - 1, n - 2)
        return mac(a[i], b[j], mac(a[i + n - 1], b[j - n + 1], s))
    end
end

"""
`x y + s`, componentwise for complex numbers.

Machine numbers are always fused. `muladd` leaves the choice to the compiler,
which decides it anew wherever the function is inlined, and then the same jet
could differ in its last bit between two compiled forms. On a processor without
the instruction it is done in software: slower, with the same bits. That is why
this is `fma` and not the intrinsic of LLVM, which calls the C library there. Its
`fma` returns `s` for `s = 2^m` and a product just over a quarter ulp of the other sign.
"""
@inline mac(x, y, s) = muladd(x, y, s)
@inline mac(x::T, y::T, s::T) where {T <: Union{Float32, Float64}} = fma(x, y, s)
@inline mac(x::Float16, y::Float16, s::Float16) = Float16(mac(Float32(x), Float32(y), Float32(s)))
@inline function mac(x::Complex, y::Complex, s::Complex)
    p, q = reim(x)
    u, v = reim(y)
    return Complex(mac(p, u, mac(-q, v, real(s))), mac(p, v, mac(q, u, imag(s))))
end

# Most sums have fewer than 16 terms, where a loop spends more time on its
# control than on arithmetic. So the length is taken apart into powers of two,
# each a straight-line block.
@inline function machine_sum(a::AbstractVector{T}, i::Int, b::AbstractVector{T}, j::Int, n::Int) where {T <: Number}
    s = zero(T)
    @inbounds begin
        while n >= 16
            t = u = v = zero(T)
            Base.Cartesian.@nexprs 4 q -> begin
                s = mac(a[i + 4q - 4], b[j - 4q + 4], s)
                t = mac(a[i + 4q - 3], b[j - 4q + 3], t)
                u = mac(a[i + 4q - 2], b[j - 4q + 2], u)
                v = mac(a[i + 4q - 1], b[j - 4q + 1], v)
            end
            s = (s + t) + (u + v)
            i, j, n = i + 16, j - 16, n - 16
        end
        if n & 8 != 0
            t = zero(T)
            Base.Cartesian.@nexprs 4 q -> begin
                s = mac(a[i + q - 1], b[j - q + 1], s)
                t = mac(a[i + q + 3], b[j - q - 3], t)
            end
            s += t
            i, j = i + 8, j - 8
        end
        if n & 4 != 0
            Base.Cartesian.@nexprs 4 q -> (s = mac(a[i + q - 1], b[j - q + 1], s))
            i, j = i + 4, j - 4
        end
        if n & 2 != 0
            Base.Cartesian.@nexprs 2 q -> (s = mac(a[i + q - 1], b[j - q + 1], s))
            i, j = i + 2, j - 2
        end
        n & 1 != 0 && (s = mac(a[i], b[j], s))
    end
    return s
end

# `BigFloat` values live on the heap. The generic loop would allocate two per
# term. These accumulate in one fresh number with MPFR's fused multiply-add, so
# a coefficient costs a fixed number of allocations whatever its order. The
# exception is `powcoeff`, whose weights are new numbers: four per term.
function fma!(s::BigFloat, x::BigFloat, y::BigFloat) # s ← xy + s
    ccall(
        (:mpfr_fma, Base.MPFR.libmpfr), Int32,
        (Ref{BigFloat}, Ref{BigFloat}, Ref{BigFloat}, Ref{BigFloat}, Base.MPFR.MPFRRoundingMode),
        s, x, y, s, Base.MPFR.MPFRRoundNearest
    )
    return s
end

function neg!(out::BigFloat, x::BigFloat)
    ccall(
        (:mpfr_neg, Base.MPFR.libmpfr), Int32,
        (Ref{BigFloat}, Ref{BigFloat}, Base.MPFR.MPFRRoundingMode),
        out, x, Base.MPFR.MPFRRoundNearest
    )
    return out
end

@inline function conv(a::AbstractVector{BigFloat}, i::Int, b::AbstractVector{BigFloat}, j::Int, n::Int)
    s = a[i] * b[j] # a new number, safe to mutate
    @inbounds for l in 1:(n - 1)
        fma!(s, a[i + l], b[j - l])
    end
    return s
end
@inline function conv(a::AbstractVector{Complex{BigFloat}}, i::Int, b::AbstractVector{Complex{BigFloat}}, j::Int, n::Int)
    x, y, nq = BigFloat(0), BigFloat(0), BigFloat(0)
    @inbounds for l in 0:(n - 1)
        p, q = reim(a[i + l])
        u, v = reim(b[j - l])
        fma!(x, p, u)
        neg!(nq, q)
        fma!(x, nq, v)
        fma!(y, p, v)
        fma!(y, q, u)
    end
    return Complex(x, y)
end

"""
    mulcoeff(a, b, k)

`(a b)_k = Σ_{j=0}^{k} a_j b_{k-j}`. Cost `(k+1) M + k A`.
Lean: `Series.coeff_mul_range`.
"""
@inline mulcoeff(a, b, k::Int) = conv(a, 1, b, k + 1, k + 1)

"""
    sqrcoeff(a, k)

`(a²)_k`, folding the symmetric sum in half:
`2 a_0 a_k + 2 Σ_{j=1}^{⌊(k-1)/2⌋} a_j a_{k-j}`, plus `a_{k/2}²` for even `k`.
Cost `(⌊k/2⌋+1) M`, and for `k ≥ 1` also `(⌊k/2⌋+2) A`, one fewer for `k ≤ 2`.
Lean: `Series.coeff_sq_range`.
"""
@inline function sqrcoeff(a, k::Int)
    @inbounds begin
        k == 0 && return a[1] * a[1]
        twice = a[1] + a[1]
        k == 1 && return twice * a[2]
        m = a[k ÷ 2 + 1]
        k == 2 && return muladd(twice, a[3], m * m)
        n = (k - 1) ÷ 2
        s = conv(a, k - n + 1, a, n + 1, n)
        s += s
        iseven(k) && (s = muladd(m, m, s))
        return muladd(twice, a[k + 1], s) # the newest coefficient last
    end
end

"""
    divcoeff(a, b, q, k)

`(a/b)_k = (a_k - Σ_{j=1}^{k} b_j q_{k-j}) / b_0`. Cost `k M + 1 D + k A`.
Lean: `Series.div_iff`, `Series.div_eq`.
"""
@inline divcoeff(a, b, q, k::Int) = k == 0 ? a[1] / b[1] : @inbounds (a[k + 1] - conv(b, 2, q, k, k)) / b[1]

"""
    invcoeff(b, q, k)

`(1/b)_k = -(Σ_{j=1}^{k} b_j q_{k-j}) / b_0`, and `1/b_0` for `k = 0`.
Cost `k M + 1 D + k A` for `k ≥ 1` (the sign is an addition).
Lean: `Series.inv_iff`.
"""
@inline function invcoeff(b, q, k::Int)
    @inbounds begin
        k == 0 && return inv(b[1])
        return -conv(b, 2, q, k, k) / b[1]
    end
end

"""
    thetacoeff(a, k)

`(t a')_k = k a_k`. Cost `1 S`. Lean: `Series.coeff_theta`.
"""
@inline thetacoeff(a, k::Int) = @inbounds k * a[k + 1]

"""
    chaincoeff(θ, y, k)

`x_k` for `x' = y a'` and `θ = t a'`: `(1/k) Σ_{j=1}^{k} θ_j y_{k-j}`, `k ≥ 1`.
Reads `y` only below order `k`, so `y` may be `x` itself (`exp`) or a series that
is computed after `x_k` (`cos` for `sin`, `1 + x²` for `tan`).
Cost `k M + 1 S + (k-1) A`. Lean: `Series.chain_iff`.
"""
@inline chaincoeff(θ, y, k::Int) = conv(θ, 2, y, k, k) / k

"""
    logdivcoeff(a, d, k)

`d_k` for `d = t a' / a`: `(k a_k - Σ_{j=1}^{k-1} a_j d_{k-j}) / a_0`, `k ≥ 1`,
with `d_0 = 0`. This is [`divcoeff`](@ref) without the term that is zero.
`log a` is `d_k / k`. Cost `(k-1) M + 1 S + 1 D + (k-1) A`.
Lean: `Series.log_recurrence`.
"""
@inline function logdivcoeff(a, d, k::Int)
    x = @inbounds k * a[k + 1]
    k > 1 && (x -= conv(a, 2, d, k, k - 1))
    return @inbounds x / a[1]
end

"""
    powcoeff(a, p, r, k)

`p = a^r` by J.C.P. Miller's recurrence, `k ≥ 1`:
`p_k = (Σ_{j=1}^{k} ((r+1) j - k) a_j p_{k-j}) / (k a_0)`. The exponent may be an
integer, a rational, a real or a complex number.
Cost `k M + (k+1) S + 1 D + (k-1) A`, half the products of `exp(r log a)`.
Lean: `Series.miller_iff`, `Series.miller_recurrence`, `Series.miller_rational`.
"""
@inline function powcoeff(a, p, r, k::Int)
    r1 = r + 1
    @inbounds begin
        s = ((r1 * k - k) * a[k + 1]) * p[1]
        for j in (k - 1):-1:1 # the newest coefficient of p comes last
            s = mac((r1 * j - k) * a[j + 1], p[k - j + 1], s)
        end
        return s / (k * a[1])
    end
end

"""
    sqrtcoeff(a, s, k)

`s = √a`, `k ≥ 1`: `s_k = (a_k - Σ_{j=1}^{k-1} s_j s_{k-j}) / (2 s_0)`, the sum
folded in half. Cost `⌊k/2⌋ M + 1 D`, and `⌊k/2⌋ + 2` additions (one fewer for
`k ≤ 2`). Lean: `Series.sqrt_iff`.
"""
@inline function sqrtcoeff(a, s, k::Int)
    @inbounds begin
        x = a[k + 1]
        n = (k - 1) ÷ 2
        if n > 0
            t = conv(s, k - n + 1, s, n + 1, n)
            x -= t + t
        end
        if iseven(k)
            m = s[k ÷ 2 + 1]
            x -= m * m
        end
        return x / (s[1] + s[1])
    end
end
