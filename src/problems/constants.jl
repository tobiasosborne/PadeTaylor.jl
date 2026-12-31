# Constants of a right-hand side.
#
# A tape is built once and evaluated in any coefficient type, so its constants
# are kept exact. Integers, rationals and finite floating-point numbers (which
# are dyadic rationals) fold exactly and are rounded once, when a workspace binds
# them to its coefficient type. Irrational numbers and values such as `exp(2)`
# stay symbolic until then.

abstract type Constant end

struct ExactConstant <: Constant
    value::Complex{Rational{BigInt}}
end
struct Literal{T <: Number} <: Constant
    value::T
end
struct Evaluated{F, A <: Tuple} <: Constant
    f::F
    args::A
end

Base.:(==)(a::ExactConstant, b::ExactConstant) = a.value == b.value
Base.:(==)(a::Literal, b::Literal) = a.value === b.value || (typeof(a.value) == typeof(b.value) && a.value == b.value)
Base.:(==)(a::Evaluated, b::Evaluated) = a.f === b.f && a.args == b.args
Base.:(==)(::Constant, ::Constant) = false
Base.hash(a::ExactConstant, h::UInt) = hash(a.value, hash(:Exact, h))
Base.hash(a::Literal, h::UInt) = hash(a.value, hash(:Literal, h))
Base.hash(a::Evaluated, h::UInt) = hash(a.args, hash(string(a.f), h))

const ExactReal = Union{Integer, Rational, AbstractFloat}
Constant(c::Constant) = c
Constant(x::Number) = Literal(x)
Constant(x::ExactReal) = Constant(complex(x))
function Constant(z::Complex{<:ExactReal})
    isfinite(z) || throw(ArgumentError("The right-hand side contains the constant $z. Rewrite it with finite constants."))
    return ExactConstant(Complex(Rational{BigInt}(real(z)), Rational{BigInt}(imag(z))))
end

isexactly(c::Constant, x) = false
isexactly(c::ExactConstant, x) = c.value == x

fold(f, a::Constant, b::Constant) = Evaluated(f, (a, b))
fold(::typeof(+), a::ExactConstant, b::ExactConstant) = ExactConstant(a.value + b.value)
fold(::typeof(*), a::ExactConstant, b::ExactConstant) = ExactConstant(a.value * b.value)
function fold(::typeof(+), a::Constant, b::Constant)
    return isexactly(a, 0) ? b : isexactly(b, 0) ? a : Evaluated(+, (a, b))
end
function fold(::typeof(*), a::Constant, b::Constant)
    (isexactly(a, 0) || isexactly(b, 1)) && return a
    (isexactly(b, 0) || isexactly(a, 1)) && return b
    return Evaluated(*, (a, b))
end
reciprocal(a::Constant) = Evaluated(inv, (a,))
function reciprocal(a::ExactConstant)
    iszero(a.value) && throw(DivideError())
    x, y = reim(a.value)
    m = x * x + y * y
    return ExactConstant(Complex(x / m, -y / m))
end

"""
    bind(T, c)

The constant `c` as `(m, e)` with `c = m 2^e`, `m::T`. The exponent is nonzero
only for IEEE types, where it keeps constants such as `1/(λ λ λ)` in range.
"""
bind(::Type{T}, c::Constant) where {T <: Number} = split_binade(evaluate(T, c))
function bind(::Type{T}, c::ExactConstant) where {T <: Union{Base.IEEEFloat, Complex{<:Base.IEEEFloat}}}
    x, y = reim(c.value)
    e = max(binade_exact(x), binade_exact(y))
    e == NO_BINADE && return zero(T), NO_BINADE
    return evaluate(T, ExactConstant(Complex(scale_exact(x, -e), scale_exact(y, -e)))), e
end
binade_exact(x::Rational) = iszero(x) ? NO_BINADE : ndigits(numerator(x); base = 2) - ndigits(denominator(x); base = 2)
scale_exact(x::Rational, e::Int) = e >= 0 ? x * (big(1) << e) : x / (big(1) << -e)
function split_binade(x::Number)
    e = binade(x)
    return e == NO_BINADE ? (x, e) : (shift(x, -e), e)
end

evaluate(::Type{T}, c::Literal) where {T} = convert(T, c.value)
evaluate(::Type{T}, c::Literal{<:AbstractIrrational}) where {T <: Exactly} =
    throw(NotRepresentable("the constant $(c.value) of the right-hand side: the value", c.value, T))
evaluate(::Type{T}, c::Evaluated) where {T} = evaluate_call(c.f, map(a -> evaluate(T, a), c.args)...)
evaluate_call(f, args...) = f(args...)
evaluate_call(f, x) = f === inv ? inv(x) : leading(f, x)
evaluate_call(::typeof(^), x, r) = isreal(r) ? leading_power(x, real(r)) : leading_power(x, r)
function evaluate(::Type{T}, c::ExactConstant) where {T}
    x, y = reim(c.value)
    if T <: Complex
        S = scalartype(T)
        return T(in_field(S, x), in_field(S, y))
    end
    iszero(y) || throw(NotRepresentable("the complex constant $(describe(c)) of the right-hand side: the value", describe(c), T))
    return in_field(T, x)
end
in_field(::Type{T}, x::Rational{BigInt}) where {T <: Union{AbstractFloat, Rational}} = convert(T, x)
in_field(::Type{T}, x::Rational{BigInt}) where {T <: Number} =
    convert(T, numerator(x)) / convert(T, denominator(x))

function describe(c::ExactConstant)
    x, y = reim(c.value)
    iszero(y) && return describe_real(x)
    iszero(x) && return isone(y) ? "im" : string(describe_real(y), "im")
    return string("(", describe_real(x), y < 0 ? " - " : " + ", describe_real(abs(y)), "im)")
end
describe_real(x::Rational) = isinteger(x) && abs(x) < big(10)^15 ? string(numerator(x)) :
    denominator(x) < 1000 && abs(x) < 10^6 ? string(numerator(x), "/", denominator(x)) : string(Float64(x))
describe(c::Literal) = string(c.value)
describe(c::Evaluated) = c.f isa Union{typeof(+), typeof(*)} ?
    string("(", join(map(describe, c.args), string(" ", c.f, " ")), ")") :
    string(c.f, "(", join(map(describe, c.args), ", "), ")")
