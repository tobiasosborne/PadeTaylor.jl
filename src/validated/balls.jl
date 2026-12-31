# Endpoint balls. Operations either give finite enclosing endpoints or fail.
# No change to a task's rounding mode, no reliance on libm's transcendental ulps.
const Endpoint = Union{Float64, BigFloat}

"""
    Ball{T}(lo, hi)
    Ball{T}(x)
    ComplexBall{T}

A closed real interval with finite endpoints, or a complex rectangle (a pair
of real balls). `T` is `Float64` or `BigFloat`. Conversions of scalar inputs,
including rationals, enclose the input. Arithmetic rounds outwards. An
unresolved division or branch cut throws `DomainError`. Use `ball(x, r)` for a
centre and radius, `x in b` for membership, and `midpoint(b)`, `ballradius(b)`
for a disc enclosing the rectangle.

As in any IEEE computation, run without fast-math and with gradual underflow.
"""
struct Ball{T <: Endpoint} <: Real
    lo::T
    hi::T
    function Ball{T}(lo::T, hi::T) where {T <: Endpoint}
        isfinite(lo) && isfinite(hi) && lo <= hi || throw(DomainError((lo, hi), "invalid or unbounded ball"))
        return new{T}(lo, hi)
    end
end
const ComplexBall{T} = Complex{Ball{T}}
const Enclosure = Union{Ball, ComplexBall}
const _mpfr = Base.MPFR.libmpfr

# The Julia BigFloat arithmetic operators round in the ambient mode. Pass the
# direction explicitly to each MPFR call, including on mixed precision inputs.
# MPFR_RNDU = 2, MPFR_RNDD = 3.
for (op, sym) in ((:+, :mpfr_add), (:-, :mpfr_sub), (:*, :mpfr_mul), (:/, :mpfr_div))
    @eval @inline function directed(::typeof($op), x::BigFloat, y::BigFloat, up::Bool)
        z = BigFloat()
        ccall(($(QuoteNode(sym)), _mpfr), Cint, (Ref{BigFloat}, Ref{BigFloat}, Ref{BigFloat}, Cint),
            z, x, y, up ? 2 : 3)
        return z
    end
end
for op in (:sqrt, :exp, :log, :sin, :cos, :sinh, :cosh, :atan, :asin)
    sym = Symbol(:mpfr_, op)
    @eval function directed(::typeof($op), x::BigFloat, up::Bool)
        z = BigFloat()
        ccall(($(QuoteNode(sym)), _mpfr), Cint, (Ref{BigFloat}, Ref{BigFloat}, Cint), z, x, up ? 2 : 3)
        return z
    end
end
@inline negate_exact(x::Float64) = -x
@inline function negate_exact(x::BigFloat)
    z = BigFloat(; precision = precision(x))
    ccall((:mpfr_neg, _mpfr), Cint, (Ref{BigFloat}, Ref{BigFloat}, Cint), z, x, 0)
    return z
end
@inline magnitude_exact(x) = x < 0 ? negate_exact(x) : x
@inline outward(a::Float64, up::Bool) = up ? nextfloat(a) : prevfloat(a)
@inline function directed(::typeof(+), x::Float64, y::Float64, up::Bool)
    # Error-free two-sum. Addition of subnormals is exact when the result
    # is subnormal. Preserve exact cancellations and exact powers of two.
    z = x + y
    v = z - x
    e = (x - (z - v)) + (y - v)
    return (up ? e > 0 : e < 0) ? outward(z, up) : z
end
@inline directed(::typeof(-), x::Float64, y::Float64, up::Bool) = directed(+, x, -y, up)
@inline function directed(::typeof(*), x::Float64, y::Float64, up::Bool)
    z = x * y
    (iszero(x) || iszero(y) || abs(x) == 1 || abs(y) == 1) && return z
    # A product with |z| > 2^-969 has bits down to at worst -970-104.
    # Otherwise its residual can itself underflow, so always widen.
    abs(z) <= 0x1p-969 && return outward(z, up)
    e = fma(x, y, -z)
    return (up ? e > 0 : e < 0) ? outward(z, up) : z
end
@inline function directed(::typeof(/), x::Float64, y::Float64, up::Bool)
    (iszero(x) || abs(y) == 1 || abs(x) == abs(y)) && return x / y
    return outward(x / y, up)
end
@inline directed(::typeof(sqrt), x::Float64, up::Bool) =
    iszero(x) || isone(x) ? x : outward(sqrt(x), up)
function directed(f, x::Float64, up::Bool)
    b = directed(f, BigFloat(x; precision = 53), up)
    return Float64(b, up ? RoundUp : RoundDown)
end

# Convert both integers exactly before dividing. Rounding them in fixed
# opposite directions would be wrong on negative rationals.
function endpoint(::Type{T}, x::Rational, up::Bool) where {T <: Endpoint}
    n, d = big(numerator(x)), big(denominator(x))
    a = BigFloat(n; precision = max(2, ndigits(n; base = 2)))
    b = BigFloat(d; precision = max(2, ndigits(d; base = 2)))
    return endpoint(T, directed(/, a, b, up), up)
end
endpoint(::Type{T}, x::T, up::Bool) where {T <: Endpoint} = x
endpoint(::Type{Float64}, x::BigFloat, up::Bool) = Float64(x, up ? RoundUp : RoundDown)
endpoint(::Type{Float64}, x::Union{Float16, Float32}, up::Bool) = Float64(x)
endpoint(::Type{Float64}, x::Integer, up::Bool) =
    -2^53 <= x <= 2^53 ? Float64(x) : Float64(big(x), up ? RoundUp : RoundDown)
endpoint(::Type{BigFloat}, x::Union{Float16, Float32, Float64, Integer}, up::Bool) =
    BigFloat(x, up ? RoundUp : RoundDown)
function endpoint(::Type{T}, ::Irrational{:π}, up::Bool) where {T <: Endpoint}
    z = BigFloat()
    ccall((:mpfr_const_pi, _mpfr), Cint, (Ref{BigFloat}, Cint), z, up ? 2 : 3)
    return endpoint(T, z, up)
end
endpoint(::Type{T}, ::Irrational{:ℯ}, up::Bool) where {T <: Endpoint} = directed(exp, one(T), up)

Ball{T}(x::Real) where {T <: Endpoint} = Ball{T}(endpoint(T, x, false), endpoint(T, x, true))
Ball{T}(x::Ball) where {T <: Endpoint} = Ball{T}(endpoint(T, x.lo, false), endpoint(T, x.hi, true))
Ball{T}(x::Ball{T}) where {T <: Endpoint} = x
Ball{T}(a::Real, b::Real) where {T <: Endpoint} = Ball{T}(endpoint(T, a, false), endpoint(T, b, true))
Ball(a::T, b::T) where {T <: Endpoint} = Ball{T}(a, b)
Ball(x::T) where {T <: Endpoint} = Ball{T}(x, x)
Ball(x::Real) = Ball{Float64}(x)
Ball(x::Ball) = x
Base.convert(::Type{Ball{T}}, x::Real) where {T <: Endpoint} = Ball{T}(x)
Base.promote_rule(::Type{Ball{T}}, ::Type{Ball{S}}) where {T, S} = Ball{promote_type(T, S)}
Base.promote_rule(::Type{Ball{T}}, ::Type{<:Union{Integer, Rational, AbstractIrrational, Base.IEEEFloat}}) where {T} = Ball{T}
Base.promote_rule(::Type{Ball{T}}, ::Type{BigFloat}) where {T} = Ball{BigFloat}
Base.promote_rule(::Type{BigFloat}, ::Type{Ball{T}}) where {T} = Ball{BigFloat}
Base.float(x::Ball) = x
Base.float(::Type{Ball{T}}) where {T} = Ball{T}
Base.big(x::Ball) = Ball{BigFloat}(x)
Base.isfinite(::Ball) = true
Base.isnan(::Ball) = false
Base.isinf(::Ball) = false
Base.iszero(x::Ball) = iszero(x.lo) && iszero(x.hi)
Base.isone(x::Ball) = isone(x.lo) && isone(x.hi)
Base.isinteger(x::Ball) = x.lo == x.hi && isinteger(x.lo)
Base.zero(::Type{Ball{T}}) where {T} = Ball(zero(T))
Base.one(::Type{Ball{T}}) where {T} = Ball(one(T))
Base.:(==)(x::Ball, y::Ball) = x.lo == y.lo && x.hi == y.hi
Base.hash(x::Ball, h::UInt) = x.lo == x.hi ? hash(x.lo, h) : hash((x.lo, x.hi), h)
function Base.:<(x::Ball, y::Ball)
    x.hi < y.lo && return true
    x.lo >= y.hi && return false
    throw(DomainError((x, y), "comparison unresolved on overlapping balls"))
end
function Base.:<=(x::Ball, y::Ball)
    x.hi <= y.lo && return true
    x.lo > y.hi && return false
    throw(DomainError((x, y), "comparison unresolved on overlapping balls"))
end
Base.in(x::Real, b::Ball) = b.lo <= x <= b.hi
Base.in(x::Ball, b::Ball) = b.lo <= x.lo && x.hi <= b.hi
Base.in(z::Number, b::ComplexBall) = real(z) in real(b) && imag(z) in imag(b)
Base.in(z::Complex, b::Ball) = iszero(imag(z)) && real(z) in b
Base.show(io::IO, x::Ball) = print(io, '[', x.lo, ", ", x.hi, ']')
Base.show(io::IO, z::ComplexBall) = print(io, real(z), " + ", imag(z), "im")

@inline Base.:-(x::Ball) = Ball(negate_exact(x.hi), negate_exact(x.lo))
@inline Base.:+(x::Ball{T}, y::Ball{T}) where {T} =
    Ball(directed(+, x.lo, y.lo, false), directed(+, x.hi, y.hi, true))
@inline Base.:-(x::Ball{T}, y::Ball{T}) where {T} =
    Ball(directed(-, x.lo, y.hi, false), directed(-, x.hi, y.lo, true))
@inline function Base.:*(x::Ball{T}, y::Ball{T}) where {T}
    iszero(x) && return x
    iszero(y) && return y
    isone(x) && return y
    isone(y) && return x
    a, b, c, d = x.lo, x.hi, y.lo, y.hi
    if a >= 0
        lo = directed(*, c < 0 ? b : a, c, false)
        hi = directed(*, d > 0 ? b : a, d, true)
    elseif b <= 0
        lo = directed(*, d > 0 ? a : b, d, false)
        hi = directed(*, c < 0 ? a : b, c, true)
    elseif c >= 0
        lo, hi = directed(*, a, d, false), directed(*, b, d, true)
    elseif d <= 0
        lo, hi = directed(*, b, c, false), directed(*, a, c, true)
    else
        lo = min(directed(*, a, d, false), directed(*, b, c, false))
        hi = max(directed(*, a, c, true), directed(*, b, d, true))
    end
    return Ball(lo, hi)
end
@inline function Base.inv(x::Ball{T}) where {T}
    0 in x && throw(DomainError(x, "divisor contains zero"))
    return Ball(directed(/, one(T), x.hi, false), directed(/, one(T), x.lo, true))
end
@inline Base.:/(x::Ball{T}, y::Ball{T}) where {T} = x * inv(y)
@inline Base.muladd(x::Ball, y::Ball, z::Ball) = x * y + z
@inline Base.fma(x::Ball, y::Ball, z::Ball) = x * y + z
@inline function Base.abs(x::Ball{T}) where {T}
    x.lo >= 0 && return x
    x.hi <= 0 && return -x
    return Ball(zero(T), max(negate_exact(x.lo), x.hi))
end
@inline function Base.abs2(x::Ball{T}) where {T}
    a, b = magnitude_exact(x.lo), magnitude_exact(x.hi)
    u, v = minmax(a, b)
    return Ball(0 in x ? zero(T) : max(zero(T), directed(*, u, u, false)), directed(*, v, v, true))
end
@inline Base.abs2(z::ComplexBall) = abs2(real(z)) + abs2(imag(z))
@inline Base.abs(z::ComplexBall) = sqrt(abs2(z))
@inline Base.inv(z::ComplexBall) = conj(z) / abs2(z)
@inline Base.:/(x::ComplexBall{T}, y::ComplexBall{T}) where {T} = x * inv(y)
function ball_power(x, n::Integer)
    n < 0 && return inv(ball_power(x, -widen(n)))
    n == 2 && x isa Ball && return abs2(x)
    return Base.power_by_squaring(x, n)
end
Base.:^(x::Ball, n::Integer) = ball_power(x, n)
Base.:^(x::ComplexBall, n::Integer) = ball_power(x, n)
Base.:^(x::ComplexBall, n::Bool) = n ? x : one(x)
Base.:^(x::Ball, n::Bool) = n ? x : one(x)
Base.literal_pow(::typeof(^), x::Ball, ::Val{2}) = abs2(x)

"Midpoint rounded to the working precision, clamped to the enclosure."
midpoint(x::Ball) = x.lo == x.hi ? x.lo : clamp(x.lo / 2 + x.hi / 2, x.lo, x.hi)
midpoint(z::ComplexBall) = complex(midpoint(real(z)), midpoint(imag(z)))
"Outward upper bound on the Euclidean radius about `midpoint(x)`."
ballradius(x::Ball) = abs(x - Ball(midpoint(x))).hi
ballradius(x::ComplexBall) = abs(x - ComplexBall{typeof(real(x).lo)}(midpoint(x))).hi
"Upper bound on the modulus of any point of an enclosure."
absbound(x::Enclosure) = abs(x).hi

function inflate(x::Ball{T}, r::Real) where {T}
    r >= 0 || throw(DomainError(r, "negative radius"))
    d = endpoint(T, r, true)
    return x + Ball(negate_exact(d), d)
end
inflate(z::ComplexBall, r::Real) = complex(inflate(real(z), r), inflate(imag(z), r))
"Enclose the closed disc of radius r about x by an interval or a rectangle."
ball(x::Real, r::Real = 0) = inflate(Ball(x), r)
ball(x::Complex, r::Real = 0) = complex(ball(real(x), r), ball(imag(x), r))

# Meet the series and jet contracts. Two interval evaluations of one formula
# may enclose different supersets (e.g. the tape combines constant factors).
leading(f::F, x::Enclosure) where {F} = f(x)
leading_power(x::Enclosure, r::Number) = isone(x) ? x : exp(log(x) * r)
in_field(::Type{Ball{T}}, x::Rational{BigInt}) where {T} = Ball{T}(x)
overlaps(x::Ball, y::Ball) = x.lo <= y.hi && y.lo <= x.hi
overlaps(x::ComplexBall, y::ComplexBall) = overlaps(real(x), real(y)) && overlaps(imag(x), imag(y))
agree(x::Enclosure, y::Number, ::Nothing) = overlaps(x, convert(typeof(x), y))
