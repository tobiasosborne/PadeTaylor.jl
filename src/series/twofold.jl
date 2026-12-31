export Twofold

"""
    Twofold(hi, lo=0.0)

An unevaluated sum of two `Float64`, about 32 digits. Germs are carried along a
lineage in this type, so that charts read in `Float64` inherit nothing that a read can see.
The exponent range is that of `Float64`.
"""
struct Twofold <: AbstractFloat
    hi::Float64
    lo::Float64
    Twofold(hi::Float64, lo::Float64) = new(hi, lo)
end

@inline function _fast(a::Float64, b::Float64)
    s = a + b
    return Twofold(s, b - (s - a))
end
@inline function _sum2(a::Float64, b::Float64)
    s = a + b
    v = s - a
    return s, (a - (s - v)) + (b - v)
end

Twofold(x::Twofold) = x
Twofold(x::Float64) = Twofold(x, 0.0)
Twofold(x::Union{Float16, Float32, Int8, Int16, Int32, UInt8, UInt16, UInt32, Bool}) = Twofold(Float64(x), 0.0)
function Twofold(x::BigFloat)
    h = Float64(x)
    return isfinite(h) ? _fast(h, Float64(x - h)) : Twofold(h, 0.0)
end
Twofold(x::Integer) = Twofold(BigFloat(x; precision = 256))
function Twofold(x::Int64)
    h = Float64(x)
    # Below 2^62 the rounded value converts back.
    return abs(h) < 4.0e18 ? Twofold(h, Float64(x - Int64(h))) : Twofold(BigFloat(x; precision = 256))
end
Twofold(x::Rational) = Twofold(numerator(x)) / Twofold(denominator(x))
Twofold(x::AbstractIrrational) = Twofold(BigFloat(x; precision = 256))
Base.convert(::Type{Twofold}, x::Twofold) = x
Base.Float64(x::Twofold) = x.hi
Base.Float32(x::Twofold) = Float32(x.hi)
Base.BigFloat(x::Twofold; precision::Integer = precision(BigFloat)) =
    BigFloat(x.hi; precision) + BigFloat(x.lo; precision)
Base.Rational{BigInt}(x::Twofold) = Rational{BigInt}(x.hi) + Rational{BigInt}(x.lo)
Base.promote_rule(::Type{Twofold}, ::Type{<:Union{Base.IEEEFloat, Integer, Rational, AbstractIrrational}}) = Twofold
Base.promote_rule(::Type{BigFloat}, ::Type{Twofold}) = BigFloat

@inline Base.:-(x::Twofold) = Twofold(-x.hi, -x.lo)
@inline function Base.:+(x::Twofold, y::Twofold)
    s, e = _sum2(x.hi, y.hi)
    t, f = _sum2(x.lo, y.lo)
    z = _fast(s, e + t)
    return _fast(z.hi, z.lo + f)
end
@inline Base.:-(x::Twofold, y::Twofold) = x + (-y)
@inline function Base.:*(x::Twofold, y::Twofold)
    p = x.hi * y.hi
    return _fast(p, fma(x.hi, y.hi, -p) + (x.hi * y.lo + x.lo * y.hi))
end
@inline function Base.:*(x::Twofold, y::Float64)
    p = x.hi * y
    return _fast(p, fma(x.hi, y, -p) + x.lo * y)
end
@inline Base.:*(x::Float64, y::Twofold) = y * x
@inline function Base.:/(x::Twofold, y::Twofold)
    q = x.hi / y.hi
    r = x - y * q
    p = r.hi / y.hi
    s = r - y * p
    z = _fast(q, p)
    return z + Twofold(s.hi / y.hi)
end
@inline Base.muladd(x::Twofold, y::Twofold, z::Twofold) = x * y + z
Base.fma(x::Twofold, y::Twofold, z::Twofold) = x * y + z
Base.inv(x::Twofold) = one(Twofold) / x
function Base.sqrt(x::Twofold)
    iszero(x) && return x
    s = sqrt(x.hi)
    r = x - Twofold(s) * Twofold(s)
    return _fast(s, r.hi / 2s)
end
Base.abs(x::Twofold) = signbit(x) ? -x : x
Base.signbit(x::Twofold) = signbit(x.hi)
Base.iszero(x::Twofold) = iszero(x.hi)
Base.isfinite(x::Twofold) = isfinite(x.hi)
Base.isnan(x::Twofold) = isnan(x.hi)
Base.isinf(x::Twofold) = isinf(x.hi)
Base.:(==)(x::Twofold, y::Twofold) = x.hi == y.hi && x.lo == y.lo
Base.:<(x::Twofold, y::Twofold) = x.hi < y.hi || (x.hi == y.hi && x.lo < y.lo)
Base.:<=(x::Twofold, y::Twofold) = x.hi < y.hi || (x.hi == y.hi && x.lo <= y.lo)
Base.hash(x::Twofold, h::UInt) = iszero(x.lo) ? hash(x.hi, h) : hash(x.lo, hash(x.hi, h))
Base.zero(::Type{Twofold}) = Twofold(0.0, 0.0)
Base.one(::Type{Twofold}) = Twofold(1.0, 0.0)
Base.eps(::Type{Twofold}) = Twofold(2.0^-104)
Base.eps(x::Twofold) = Twofold(abs(x.hi) * 2.0^-104)
Base.precision(::Type{Twofold}; base::Integer = 2) = base == 2 ? 105 : floor(Int, 105 / log2(base))
Base.floatmax(::Type{Twofold}) = Twofold(floatmax(Float64), 0.0)
Base.floatmin(::Type{Twofold}) = Twofold(floatmin(Float64) * 2.0^53, 0.0)
Base.typemax(::Type{Twofold}) = Twofold(Inf, 0.0)
Base.exponent(x::Twofold) = exponent(x.hi)
Base.significand(x::Twofold) = (e = exponent(x.hi); Twofold(ldexp(x.hi, -e), ldexp(x.lo, -e)))
Base.ldexp(x::Twofold, e::Integer) = Twofold(ldexp(x.hi, e), ldexp(x.lo, e))
Base.round(x::Twofold, r::RoundingMode) = Twofold(round(BigFloat(x; precision = 256), r))
Base.show(io::IO, x::Twofold) = print(io, "Twofold(", x.hi, ", ", x.lo, ")")
# Functions the recurrences need only at order zero.
for f in (:exp, :log, :sin, :cos, :tan, :sinh, :cosh, :tanh, :asin, :atan)
    @eval Base.$f(x::Twofold) = Twofold($f(BigFloat(x; precision = 256)))
end
Base.atan(y::Twofold, x::Twofold) = Twofold(atan(BigFloat(y; precision = 256), BigFloat(x; precision = 256)))
Base.sincos(x::Twofold) = (sin(x), cos(x))
Base.hypot(x::Twofold, y::Twofold) = sqrt(x * x + y * y)
Base.abs(z::Complex{Twofold}) = hypot(real(z), imag(z))
Base.:^(x::Twofold, n::Integer) = Base.power_by_squaring(x, n)
Base.:^(x::Twofold, y::Twofold) = Twofold(BigFloat(x; precision = 256)^BigFloat(y; precision = 256))
@inline Base.:*(x::Complex{Twofold}, y::Complex{Twofold}) = Complex(
    real(x) * real(y) - imag(x) * imag(y), real(x) * imag(y) + imag(x) * real(y))
@inline Base.:*(x::Complex{Twofold}, y::Float64) = Complex(real(x) * y, imag(x) * y)
@inline Base.:*(y::Float64, x::Complex{Twofold}) = x * y
function Base.:/(x::Complex{Twofold}, y::Complex{Twofold})
    d = real(y) * real(y) + imag(y) * imag(y)
    z = x * conj(y)
    return Complex(real(z) / d, imag(z) / d)
end
Base.inv(y::Complex{Twofold}) = one(y) / y

# A sum of products with one error term for each of the four real sums (Ogita, Rump, Oishi).
# Its error is that of twofold arithmetic relative to the sum of the moduli.
@inline function conv(a::AbstractVector{Complex{Twofold}}, i::Int, b::AbstractVector{Complex{Twofold}}, j::Int, n::Int)
    Base.Cartesian.@nexprs 4 k -> (s_k = c_k = 0.0)
    @inbounds for l in 0:(n - 1)
        x, y = a[i + l], b[j - l]
        # The four real products are x_k y_k, high and low parts.
        x_1, x_2, f_1, f_2 = real(x).hi, imag(x).hi, real(x).lo, imag(x).lo
        y_1, y_2, g_1, g_2 = real(y).hi, imag(y).hi, real(y).lo, imag(y).lo
        x_3, x_4, f_3, f_4 = x_1, x_2, f_1, f_2
        y_3, y_4, g_3, g_4 = y_2, y_1, g_2, g_1
        Base.Cartesian.@nexprs 4 k -> begin
            m_k = x_k * y_k
            e_k = fma(f_k, y_k, fma(x_k, g_k, fma(x_k, y_k, -m_k)))
            t_k = s_k + m_k
            w_k = t_k - s_k
            c_k += e_k + ((s_k - (t_k - w_k)) + (m_k - w_k))
            s_k = t_k
        end
    end
    return Complex(_fast(s_1, c_1) - _fast(s_2, c_2), _fast(s_3, c_3) + _fast(s_4, c_4))
end
