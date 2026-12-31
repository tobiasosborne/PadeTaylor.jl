# What the recurrences need to know about a coefficient type.
#
# A coefficient type is a `Number` with `+ - * /`, `zero`, `one`, `iszero`, and
# products and quotients with `Int` (and with `r` itself for `a^r`). Nothing here
# assumes an order, a norm or a characteristic: the divisions by `k` in `exp`, `log`, ... need `k` invertible.

"""
    scalartype(T)

The type of real weights that multiply coefficients of type `T`.
"""
scalartype(::Type{T}) where {T <: Number} = T
scalartype(::Type{Complex{T}}) where {T <: Real} = T

"The field that quotients of `T` live in."
fieldtype_of(::Type{T}) where {T <: Number} = typeof(one(T) / one(T))

const Floating = Union{AbstractFloat, Complex{<:AbstractFloat}}
"Exact numbers of `Base`."
const Exactly = Union{Rational, Complex{<:Rational}}
"The numbers of `Base`. Mixed methods name them, so that they meet no other package's."
const Plain = Union{Real, Complex}

"""
    exponent_in(T, r)

The exponent `r` as a weight for coefficients of type `T`: integers and exact
types stay exact, floating-point coefficients get `r` rounded once.
"""
exponent_in(::Type{T}, r::Integer) where {T <: Number} = r
exponent_in(::Type{T}, r::Rational) where {T <: Number} = r
exponent_in(::Type{T}, r::Rational) where {T <: Exactly} = convert(scalartype(T), r)
exponent_in(::Type{T}, r::Real) where {T <: Number} = rationalize_exactly(r)
exponent_in(::Type{T}, r::Integer) where {T <: Floating} = r
exponent_in(::Type{T}, r::Real) where {T <: Floating} = convert(scalartype(T), r)
exponent_in(::Type{T}, r::Rational) where {T <: Floating} = convert(scalartype(T), r)
exponent_in(::Type{T}, r::AbstractIrrational) where {T <: Exactly} = throw(NotRepresentable("the exponent $r: the power", r, T))
exponent_in(::Type{T}, r::Complex) where {T <: Real} =
    isreal(r) ? exponent_in(T, real(r)) : throw(NotRepresentable("the power $r", r, T))
exponent_in(::Type{T}, r::Complex) where {T <: Number} = convert(T, r)

rationalize_exactly(r::AbstractFloat) = Rational{BigInt}(r)
rationalize_exactly(r::Real) = r

# --- Leading coefficients -------------------------------------------------

"""
    leading(f, x::T)::T

The value `f(x)` as an element of the coefficient type, or a typed error.
Floating-point types round. Every other type must represent the value exactly,
because a rounded leading coefficient would silently destroy exactness.
"""
function leading(f::F, x::T) where {F, T <: Floating}
    in_domain(f, x) || throw(NotRepresentable(string(f), x, T))
    return convert(T, f(x))
end

function leading(f::F, x::T) where {F, T <: Number}
    y = exact_value(f, x)
    y isa T || throw(NotRepresentable(string(f), x, T))
    return y
end

in_domain(f, x) = true
in_domain(::typeof(log), x::Real) = x > 0
in_domain(::typeof(sqrt), x::Real) = x >= 0
in_domain(::typeof(asin), x::Real) = abs(x) <= 1

const VanishAtZero = Union{typeof(sin), typeof(sinh), typeof(tan), typeof(tanh), typeof(atan), typeof(asin)}
const OneAtZero = Union{typeof(exp), typeof(cos), typeof(cosh)}

exact_value(::VanishAtZero, x) = iszero(x) ? zero(x) : nothing
exact_value(::OneAtZero, x) = iszero(x) ? one(x) : nothing
exact_value(::typeof(log), x) = isone(x) ? zero(x) : nothing
exact_value(::typeof(sqrt), x) = isone(x) ? x : applicable(sqrt, x) ? sqrt(x) : nothing
exact_value(::typeof(sqrt), x::Rational) = exact_root(x, 2)

function exact_value(::typeof(sqrt), z::Complex{<:Rational})
    # √(x + iy) = p + iq with p² = (|z| + x)/2 and 2pq = y.
    x, y = reim(z)
    if iszero(y)
        r = exact_root(abs(x), 2)
        r === nothing && return nothing
        return x >= 0 ? Complex(r, zero(r)) : Complex(zero(r), r)
    end
    modulus = exact_root(x * x + y * y, 2)
    modulus === nothing && return nothing
    p = exact_root((modulus + x) / 2, 2)
    return p === nothing ? nothing : Complex(p, y / (2p))
end

"The exact `q`-th root of a rational, or `nothing`."
function exact_root(x::Rational{T}, q::Integer) where {T}
    x < 0 && return iseven(q) ? nothing : (r = exact_root(-x, q); r === nothing ? r : -r)
    n, d = integer_root(numerator(x), q), integer_root(denominator(x), q)
    return (n === nothing || d === nothing) ? nothing : n // d
end

function integer_root(n::T, q::Integer) where {T <: Integer}
    n <= 1 && return n
    lo, hi = big(1), big(1) << (ndigits(n; base = 2) ÷ q + 1)
    while lo < hi # largest r with r^q <= n
        mid = (lo + hi + 1) >> 1
        mid^q <= n ? (lo = mid) : (hi = mid - 1)
    end
    return lo^q == n ? T(lo) : nothing
end

"The power `x^r` of a leading coefficient, with the same contract as [`leading`](@ref)."
function leading_power(x::T, r::Number) where {T <: Floating}
    (x isa Real && x < 0 && !isinteger(r)) && throw(NotRepresentable("the power $r", x, T))
    r isa Complex && T <: Real && throw(NotRepresentable("the power $r", x, T))
    return convert(T, x^r)
end

function leading_power(x::T, r::Number) where {T <: Number}
    isone(x) && return x
    y = exact_power(x, r)
    y isa T || throw(NotRepresentable("the power $r", x, T))
    return y
end

exact_power(x, r) = nothing
exact_power(x, r::Integer) = x^r
exact_power(x::Rational, r::Rational) = big_exponent(r) ? nothing : root_power(exact_root(x, denominator(r)), r)
function exact_power(x::Complex{<:Rational}, r::Rational)
    denominator(r) == 2 || return nothing
    return root_power(exact_value(sqrt, x), r)
end
root_power(root, r) = root === nothing ? nothing : root^Int(numerator(r))
big_exponent(r::Rational) = denominator(r) > 1024 || abs(numerator(r)) > 1 << 20

# --- Binary exponents -----------------------------------------------------

"""
    binade(x)

The exponent `e` with `2^(e-1) < |x| <= 2^e` for IEEE floating-point numbers
(largest component for complex ones), [`NO_BINADE`](@ref) for zero, and `0` for
types whose range is not a concern.
"""
binade(x::Number) = 0
@inline function binade(x::T) where {T <: Base.IEEEFloat}
    y = abs(x)
    bits = reinterpret(Unsigned, y)
    biased = Int(bits >> Base.significand_bits(T))
    biased == 0 && return subnormal_binade(y)
    # a power of two has significand zero and belongs to the binade below
    power = iszero(bits & Base.significand_mask(T))
    return biased - Base.exponent_bias(T) + !power
end
@noinline function subnormal_binade(y)
    iszero(y) && return NO_BINADE
    m, e = frexp(y)
    return m == 0.5 ? e - 1 : e
end
binade(z::Complex{<:Base.IEEEFloat}) = max(binade(real(z)), binade(imag(z)))

"The binade of zero: below everything, and far from the edge of `Int`."
const NO_BINADE = -(1 << 60)
"Largest finite unit exponent allowed before reporting overflow."
const MAX_UNIT = 1 << 58

"Exact multiplication by `2^e` (rounding only into the subnormal range)."
shift(x::Number, e::Int) = x
@inline function shift(x::T, e::Int) where {T <: Base.IEEEFloat}
    bias = Base.exponent_bias(T)
    ((e + (bias - 1)) % UInt) <= UInt(2 * bias - 1) || return shift_slow(x, e)
    return x * reinterpret(T, ((e + bias) % Base.uinttype(T)) << Base.significand_bits(T))
end
# Not `ldexp(x, e)`, which in Julia 1.10 loses results between a half and one unit
# of the smallest number. Here `2^q` is exact, and the last product rounds once.
@noinline function shift_slow(x::T, e::Int) where {T <: Base.IEEEFloat}
    (iszero(x) || !isfinite(x)) && return x
    m, p = frexp(x)
    q, bias = p + e, Base.exponent_bias(T)
    q < 1 - bias - Base.significand_bits(T) && return copysign(zero(T), x)
    q > bias && return 2m * ldexp(one(T), min(q - 1, bias + 1))
    return m * ldexp(one(T), q)
end
shift(z::Complex{<:Base.IEEEFloat}, e::Int) = Complex(shift(real(z), e), shift(imag(z), e))
