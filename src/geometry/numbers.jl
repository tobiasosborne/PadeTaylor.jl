# Number systems of the geometric predicates.
#
# Every predicate is written once, over a ring with a sign. It runs first over
# `Approx` (a Float64 with a rigorous error bound, whose sign may be unknown)
# and, only when that is inconclusive, over exact numbers: rationals, their
# real quadratic extensions (`Surd`), and values of polynomials at a real
# algebraic number (`AtRoot`, in quartic.jl).
#
# Mixed operations take the larger ring on the left: `surd * rational`.

const Exact64 = Rational{BigInt}

# Three-valued logic: NO < MAYBE < YES, so `min` is "and" and `max` is "or".
const NO = Int8(0)
const MAYBE = Int8(1)
const YES = Int8(2)
const UNKNOWN = Int8(2) # a sign: -1, 0, 1 or UNKNOWN

@inline isneg(s::Int8) = s == UNKNOWN ? MAYBE : (s < 0 ? YES : NO)
@inline isnonneg(s::Int8) = s == UNKNOWN ? MAYBE : (s < 0 ? NO : YES)
@inline isnonpos(s::Int8) = s == UNKNOWN ? MAYBE : (s > 0 ? NO : YES)

"""
    Approx(v, e)

The real numbers within `e` of `v`. Each operation adds a bound for its own
rounding: `u|v|` with `u = 2⁻⁵³` for a correctly rounded result `v`, the
smallest normal number for underflow, and a factor `1 + 2⁻⁴⁹` that covers the
rounding of the bound itself (at most eight operations). Overflow gives an
infinite bound and hence an unknown sign.
"""
struct Approx
    v::Float64
    e::Float64
end

const HALF_ULP = 2.0^-53
const TINY = floatmin(Float64)
const INFLATE = 1.0 + 2.0^-49

@inline Approx(v::Float64) = Approx(v, 0.0)
@inline function rounded(v::Float64, e::Float64)
    return Approx(v, (e + HALF_ULP * abs(v) + TINY) * INFLATE)
end

@inline Base.:+(a::Approx, b::Approx) = rounded(a.v + b.v, a.e + b.e)
@inline Base.:-(a::Approx, b::Approx) = rounded(a.v - b.v, a.e + b.e)
@inline Base.:-(a::Approx) = Approx(-a.v, a.e)
@inline function Base.:*(a::Approx, b::Approx)
    return rounded(a.v * b.v, abs(a.v) * b.e + abs(b.v) * a.e + a.e * b.e)
end
@inline twice(a::Approx) = Approx(2 * a.v, 2 * a.e)
@inline square(a) = a * a

# The square root of a number known to be nonnegative.
@inline function Base.sqrt(a::Approx)
    if a.v > a.e
        s = sqrt(a.v)
        return rounded(s, a.e / s)
    end
    return Approx(0.0, (sqrt(max(a.v, 0.0) + a.e) + TINY) * INFLATE)
end

@inline function sgn(a::Approx)
    return a.v > a.e ? Int8(1) : (-a.v > a.e ? Int8(-1) : UNKNOWN)
end

# Multiplication by a power of two is exact apart from underflow. After an overflow the sign is
# still right, and the next operation gives an infinite bound.
@inline scaled(a::Approx, s::Float64) = Approx(a.v * s, a.e * s + TINY)

sgn(a::Rational) = Int8(sign(numerator(a)))
twice(a::Rational) = 2 * a

"""
    Surd(a, b, d)

The real number `a + b√d` with `a`, `b`, `d ≥ 0` in an ordered ring `R`, itself
possibly a ring of surds. The sign is found from signs in `R`
(Lean: `surd_neg_iff`, `surd_pos_iff`). No root is ever computed.
"""
struct Surd{R}
    a::R
    b::R
    d::R
end

const Scalar = Union{Rational, Surd}

Base.:+(p::Surd{R}, q::Surd{R}) where {R} = Surd{R}(p.a + q.a, p.b + q.b, p.d)
Base.:-(p::Surd{R}, q::Surd{R}) where {R} = Surd{R}(p.a - q.a, p.b - q.b, p.d)
Base.:-(p::Surd{R}) where {R} = Surd{R}(-p.a, -p.b, p.d)
function Base.:*(p::Surd{R}, q::Surd{R}) where {R}
    return Surd{R}(p.a * q.a + p.b * q.b * p.d, p.a * q.b + p.b * q.a, p.d)
end
Base.:+(p::Surd{R}, x::Scalar) where {R} = Surd{R}(p.a + x, p.b, p.d)
Base.:-(p::Surd{R}, x::Scalar) where {R} = Surd{R}(p.a - x, p.b, p.d)
Base.:*(p::Surd{R}, x::Scalar) where {R} = Surd{R}(p.a * x, p.b * x, p.d)
twice(p::Surd{R}) where {R} = Surd{R}(twice(p.a), twice(p.b), p.d)

function sgn(p::Surd)
    sd = sgn(p.d)
    sa = sgn(p.a)
    sb = sd == 0 ? Int8(0) : sgn(p.b)
    (sb == 0 || sa == sb) && return sa
    sa == 0 && return sb
    # Opposite signs: the larger of a² and b²d decides.
    return Int8(sa * sgn(square(p.a) - square(p.b) * p.d))
end

# `a + b√d`, where `b` may live in a smaller ring than `a` and `d`.
@inline surd(a::Approx, b::Approx, d::Approx) = a + b * sqrt(d)
surd(a::R, b::R, d::R) where {R <: Scalar} = Surd{R}(a, b, d)
surd(a::Surd{R}, b::R, d::Surd{R}) where {R} = Surd{Surd{R}}(a, embed(b, a), d)
embed(x::R, like::Surd{R}) where {R} = Surd{R}(x, zero(x), like.d)

"""
The Float64 nearest to `q` (for a subnormal result, within one unit). Julia converts through
`BigFloat`, at whatever precision is set: an error bound would hold or not depending on the caller.
"""
function tofloat(q::Exact64)
    iszero(q) && return 0.0
    k = 64 - binexp(q)
    n, d = numerator(q), denominator(q)
    m, rest = k >= 0 ? fldmod(n << k, d) : fldmod(n, d << -k)
    # 63 digits or more; the last one records whether anything follows, so rounding is right.
    return ldexp(Float64(iszero(rest) ? m : m | 1), -k)
end

# --- Enclosures ------------------------------------------------------------------------

"""
A rational interval around a number, its ends rounded outwards to `bits` binary digits.
`BigFloat` would take its precision from the caller, and before Julia 1.11 from whatever
another thread set last.
"""
struct Span
    lo::Exact64
    hi::Exact64
    bits::Int
end
Span(x::Exact64, bits::Int) = outwards(x, x, bits)
outwards(lo, hi, bits) = Span(chop(lo, bits, fld), chop(hi, bits, cld), bits)

"`q` with `bits` binary digits, rounded by `fld` or `cld`."
function chop(q::Exact64, bits::Int, divide::F) where {F}
    iszero(q) && return q
    k = bits - binexp(q)
    n, d = numerator(q), denominator(q)
    return k >= 0 ? divide(n << k, d) // (big(1) << k) : Exact64(divide(n, d << -k) << -k)
end

mid(a::Span) = (a.lo + a.hi) / 2
width(a::Span) = a.hi - a.lo
Base.in(x::Real, a::Span) = a.lo <= x <= a.hi
meet(a::Span, b::Span) = a.lo <= b.hi && b.lo <= a.hi

Base.:+(a::Span, b::Span) = outwards(a.lo + b.lo, a.hi + b.hi, a.bits)
Base.:+(a::Span, x::Exact64) = outwards(a.lo + x, a.hi + x, a.bits)
function Base.:*(a::Span, b::Span)
    c = (a.lo * b.lo, a.lo * b.hi, a.hi * b.lo, a.hi * b.hi)
    return outwards(minimum(c), maximum(c), a.bits)
end
# For a divisor that does not contain zero.
Base.inv(a::Span) = outwards(inv(a.hi), inv(a.lo), a.bits)
Base.:/(a::Span, b::Span) = a * inv(b)
"The root of a number that is known not to be negative."
Base.sqrt(a::Span) = outwards(rootbelow(max(a.lo, 0), a.bits), rootabove(max(a.hi, 0), a.bits), a.bits)
function rootbelow(q::Exact64, bits::Int)
    iszero(q) && return q
    k = max(bits - binexp(q) ÷ 2 + 1, 0)
    return isqrt(fld(numerator(q) << 2k, denominator(q))) // (big(1) << k)
end
function rootabove(q::Exact64, bits::Int)
    r = rootbelow(q, bits)
    return r^2 == q ? r : r + 1 // (big(1) << max(bits - binexp(q) ÷ 2 + 1, 0))
end

enclose(a::Exact64, bits::Int) = Span(a, bits)
enclose(p::Surd, bits::Int) = enclose(p.a, bits) + enclose(p.b, bits) * sqrt(enclose(p.d, bits))

"""
    Root(q)

The number `√q`, kept as `q`. Lets a disc or a neighbourhood have a radius
whose square is rational although the radius is not, such as the critical
radius `a/√3` of a hexagonal lattice with spacing `a`.

```jldoctest
julia> using PadeTaylor

julia> Disc(0 // 1, Root(1 // 3))
Disc(0//1 + 0//1*im, √(1//3))
```
"""
struct Root{T <: Real}
    square::T
    function Root(q::T) where {T <: Real}
        isfinite(q) && q > 0 || throw(
            InvalidDomain("Root needs a positive finite square, got $q.")
        )
        return new{T}(q)
    end
end

Base.show(io::IO, r::Root) = print(io, "√(", r.square, ")")
Base.:(==)(a::Root, b::Root) = a.square == b.square
Base.hash(r::Root, h::UInt) = hash(r.square, hash(:Root, h))
Base.float(r::Root) = sqrt(float(r.square))
Base.convert(::Type{Root{T}}, r::Root) where {T <: Real} = Root(convert(T, r.square))

const Radius{T} = Union{T, Root{T}}

exact(x::Rational) = Exact64(x)
exact(x::Integer) = Exact64(x)
exact(x::AbstractFloat) = Exact64(x)
# `Rational{BigInt}(x)` rounds to the precision that is set, which may be less than that of `x`.
function exact(x::BigFloat)
    isfinite(x) || throw(InvalidDomain("Expected a finite number, got $x."))
    s, e, d = Base.decompose(x) # x = s·2^e / d with d = ±1
    return e >= 0 ? Exact64((s << e) * sign(d)) : (s * sign(d)) // (big(1) << -e)
end
exactsquare(r::Real) = square(exact(r))
exactsquare(r::Root) = exact(r.square)

# An exponent `e` with `r ≈ 2^e`, exact for binary floats, within one otherwise.
binexp(r::Union{Float64, BigFloat}) = Int(exponent(r))
binexp(r::Real) = binexp(exact(r))
binexp(r::Exact64) = ndigits(numerator(r); base = 2) - ndigits(denominator(r); base = 2)
binexp(r::Root) = fld(binexp(r.square), 2)
