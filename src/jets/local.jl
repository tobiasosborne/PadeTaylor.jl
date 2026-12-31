# Numbers that carry a truncated series and its partial derivatives, for
# right-hand sides that cannot be traced.

"A truncated series `2^e · s`, with the coefficients of `s` of size at most one."
struct Scaled{T}
    s::Series{T}
    e::Int
end

"Pull the common power of two out of the coefficients."
function normalised(s::Series{T}, e::Int = 0) where {T}
    m = maximum(binade, s.coefficients)
    m == NO_BINADE && return Scaled{T}(s, 0)
    return Scaled{T}(map(x -> entry(x, m), s), real_unit(e + m))
end
"""
`x 2^-m` as a coefficient of a [`Scaled`](@ref) series. A machine number with an
unusual exponent throws [`RangeLost`](@ref), and the jet is computed in `BigFloat`.
"""
@inline entry(x::Number, m::Int) = x
@inline function entry(x::T, m::Int) where {T <: MachineNumber}
    vanished(nothing, x) && range_lost()
    return kept(shift(x, -m), x, entry_range(T))
end
"The series itself; throws when it does not fit the number type."
function plain(x::Scaled, what = "a coefficient of the right-hand side")
    y = map(c -> entry(c, -x.e), x.s)
    all(is_finite, y) || throw(JetOverflow("$what is not representable"))
    return y
end

# A series of length one is a constant and adapts to the length of its partner.
extend(s::Series{T}, n) where {T} = order(s) == 0 && n > 0 ? constant(s[0], n) : s
function matched(a::Scaled, b::Scaled)
    n = max(order(a.s), order(b.s))
    return extend(a.s, n), extend(b.s, n)
end

function add(a::Scaled, b::Scaled)
    x, y = matched(a, b)
    e = max(a.e, b.e)
    return normalised(map(c -> shift_exactly(c, a.e - e), x) + map(c -> shift_exactly(c, b.e - e), y), e)
end
negate(a::Scaled) = Scaled(-a.s, a.e)
function multiply(a::Scaled, b::Scaled)
    order(a.s) == 0 && return normalised(a.s[0] * b.s, a.e + b.e)
    order(b.s) == 0 && return normalised(a.s * b.s[0], a.e + b.e)
    return normalised(a.s * b.s, a.e + b.e)
end
function divide(a::Scaled, b::Scaled)
    iszero(b.s[0]) && throw(SingularSeries("division", "the denominator vanishes at the germ", "Choose a germ away from the singularities of the right-hand side."))
    order(b.s) == 0 && return normalised(a.s / b.s[0], a.e - b.e)
    x, y = matched(a, b)
    return normalised(x / y, a.e - b.e)
end
function root(a::Scaled)
    e = cld(a.e, 2)
    return normalised(sqrt(map(c -> shift_exactly(c, a.e - 2e), a.s)), e)
end
function apply(f, a::Scaled)
    y = f(plain(a, "the argument of `$f`"))
    vanished(f, y[0]) && range_lost()
    return normalised(y)
end

"""
A number that varies analytically with `t`: a series and its derivatives with
respect to some parameters, none for a constant. Newton's iteration evaluates opaque right-hand sides
on these. Comparisons look at the value at the germ.
"""
struct Local{T} <: Number
    value::Scaled{T}
    partials::Vector{Scaled{T}}
end
nothing_yet(::Type{T}) where {T} = Scaled{T}(Series([zero(T)]), 0)
Local{T}(x::Local{T}) where {T} = x
function Local{T}(x::Number) where {T}
    return Local{T}(normalised(Series([coefficient_from(T, x)])), Scaled{T}[])
end
coefficient_from(::Type{T}, x::Number) where {T} = convert(T, x)
coefficient_from(::Type{T}, x::Complex) where {T <: Real} =
    isreal(x) ? convert(T, real(x)) : throw(NotRepresentable("the complex constant $x of the right-hand side: the value", x, T))

Base.convert(::Type{Local{T}}, x::Number) where {T} = Local{T}(x)
Base.convert(::Type{Local{T}}, x::Local{T}) where {T} = x
Base.promote_rule(::Type{Local{T}}, ::Type{<:Number}) where {T} = Local{T}
Base.zero(::Type{Local{T}}) where {T} = Local{T}(zero(T))
Base.one(::Type{Local{T}}) where {T} = Local{T}(one(T))
Base.zero(::Local{T}) where {T} = zero(Local{T})
Base.one(::Local{T}) where {T} = one(Local{T})
Base.float(x::Local) = x
Base.complex(x::Local) = x
Base.show(io::IO, x::Local) = print(io, "Local(", plain(x.value), ")")

isconstant(x::Local) = order(x.value.s) == 0
is_nothing(a::Scaled) = order(a.s) == 0 && iszero(a.s[0])
# Partials that are identically zero cost nothing.
times(a::Scaled, b::Scaled) = is_nothing(a) ? a : is_nothing(b) ? b : multiply(a, b)
plus(a::Scaled, b::Scaled) = is_nothing(a) ? b : is_nothing(b) ? a : add(a, b)

"Combine two lists of partials, either of which may be empty."
function combine(f, g, x::Local, y::Local)
    isempty(y.partials) && return map(f, x.partials)
    isempty(x.partials) && return map(g, y.partials)
    return map((p, q) -> plus(f(p), g(q)), x.partials, y.partials)
end

"The chain rule: `f(x)` from its value and its derivative at `x`."
through(x::Local{T}, value, slope) where {T} = Local{T}(value, map(p -> times(slope, p), x.partials))

Base.:+(x::Local) = x
Base.:-(x::L) where {L <: Local} = L(negate(x.value), map(negate, x.partials))
@noinline Base.:+(x::L, y::L) where {L <: Local} = L(add(x.value, y.value), combine(identity, identity, x, y))
Base.:-(x::L, y::L) where {L <: Local} = x + (-y)
@noinline function Base.:*(x::L, y::L) where {L <: Local}
    return L(multiply(x.value, y.value), combine(p -> times(p, y.value), q -> times(x.value, q), x, y))
end
function Base.inv(x::Local{T}) where {T}
    v = divide(Scaled(Series([one(T)]), 0), x.value)
    return through(x, v, negate(multiply(v, v)))
end
@noinline function Base.:/(x::L, y::L) where {L <: Local}
    q = divide(x.value, y.value)
    v = divide(Scaled(one(Series([x.value.s[0]])), 0), y.value)
    return L(q, combine(p -> times(p, v), r -> times(negate(times(q, r)), v), x, y))
end
Base.://(x::Local, y::Local) = x / y
Base.:^(x::Local, m::Integer) = m == 0 ? one(x) : m < 0 ? inv(x^(-widen(m))) : Base.power_by_squaring(x, m)
Base.literal_pow(::typeof(^), x::Local, ::Val{p}) where {p} = x^p
Base.:^(x::Local, r::Rational) = fractional(x, r)
Base.:^(x::Local, r::AbstractFloat) = fractional(x, r)
function fractional(x::Local{T}, r) where {T}
    isinteger(r) && return x^Integer(r)
    r == 1 // 2 && return sqrt(x)
    v = apply(a -> a^r, x.value)
    slope = multiply(Scaled(Series([convert(T, exponent_in(T, r))]), 0), divide(v, x.value))
    return through(x, v, slope)
end
Base.:^(x::Local{T}, r::Plain) where {T} = exp(Local{T}(r) * log(x))
Base.:^(x::L, y::L) where {L <: Local} = exp(y * log(x))
Base.:^(x::Plain, y::L) where {L <: Local} = L(x)^y
Base.:^(::Irrational{:ℯ}, y::Local) = exp(y)
Base.fma(x::L, y::L, z::L) where {L <: Local} = x * y + z
function Base.sqrt(x::Local{T}) where {T}
    v = root(x.value)
    return through(x, v, divide(Scaled(Series([one(T)]), 0), add(v, v)))
end
function Base.exp(x::Local)
    v = apply(exp, x.value)
    return through(x, v, v)
end
Base.log(x::Local{T}) where {T} = through(x, apply(log, x.value), divide(Scaled(Series([one(T)]), 0), x.value))
function Base.sincos(x::Local)
    s, c = apply(sin, x.value), apply(cos, x.value)
    return through(x, s, c), through(x, c, negate(s))
end
Base.sin(x::Local) = sincos(x)[1]
Base.cos(x::Local) = sincos(x)[2]
Base.sinh(x::Local) = through(x, apply(sinh, x.value), apply(cosh, x.value))
Base.cosh(x::Local) = through(x, apply(cosh, x.value), apply(sinh, x.value))
square_plus(a::Scaled{T}, σ, c) where {T} = add(Scaled(Series([T(c)]), 0), multiply(Scaled(Series([T(σ)]), 0), multiply(a, a)))
function Base.tan(x::Local)
    v = apply(tan, x.value)
    return through(x, v, square_plus(v, 1, 1))
end
function Base.tanh(x::Local)
    v = apply(tanh, x.value)
    return through(x, v, square_plus(v, -1, 1))
end
unit_over(a::Scaled{T}) where {T} = divide(Scaled(Series([one(T)]), 0), a)
Base.atan(x::Local) = through(x, apply(atan, x.value), unit_over(square_plus(x.value, 1, 1)))
function Base.asin(x::Local)
    v = apply(asin, x.value)
    return through(x, v, unit_over(apply(cos, v))) # not √(1 - x²), whose sign is wrong on a branch cut
end

# --- Control flow ----------------------------------------------------------

at_germ(x::Scaled) = shift(x.s[0], x.e)
at_germ(x::Local) = at_germ(x.value)

"The value of a function that is not analytic. It may steer a branch but not enter the result."
struct Observed{S <: Real} <: Real
    value::S
    origin::String
end
Observed(x::Observed) = x
Base.promote_rule(::Type{Observed{S}}, ::Type{R}) where {S, R <: Real} = Observed{promote_type(S, R)}
Base.convert(::Type{Observed{S}}, x::Real) where {S} = Observed{S}(convert(S, x), "")
Base.convert(::Type{Observed{S}}, x::Observed) where {S} = Observed{S}(convert(S, x.value), x.origin)
for f in (:+, :-, :*, :/)
    @eval Base.$f(x::Observed, y::Observed) = Observed($f(x.value, y.value), isempty(x.origin) ? y.origin : x.origin)
end
Base.:-(x::Observed) = Observed(-x.value, x.origin)
entered(x::Observed) = throw(
    UntraceableRHS(
        "`$(x.origin)`", "is not an analytic function, and its value enters the right-hand side",
        "Use it only to select a branch, or write the equation with analytic operations."
    )
)
Local{T}(x::Observed) where {T} = entered(x)

for f in (:real, :imag, :abs, :abs2, :angle)
    @eval Base.$f(x::Local) = Observed($f(at_germ(x)), $(string(f)))
end
Base.real(x::Local{<:Real}) = x
Base.abs(x::Local{<:Real}) = x < 0 ? -x : x
Base.sign(x::Local{<:Real}) = x < 0 ? -one(x) : one(x)
Base.reim(x::Local) = (real(x), imag(x))
Base.conj(::Local) = throw(UntraceableRHS("`conj`", "is not an analytic function", "Write the equation with analytic operations only."))

"Decide a comparison from values at the germ; `settled` when both sides are constant."
function decide(f, x, y, name, settled)
    x == y && !settled && throw(UndecidedBranch("$x $name $y"))
    return f(x, y)
end
for (f, name) in ((:<, "<"), (:<=, "<="), (:isless, "<"), (:(==), "=="))
    @eval begin
        Base.$f(x::L, y::L) where {L <: Local} = decide($f, at_germ(x), at_germ(y), $name, isconstant(x) && isconstant(y))
        Base.$f(x::Observed, y::Observed) = decide($f, x.value, y.value, $name, false)
    end
    f === :(==) || @eval begin
        Base.$f(x::Local, y::Plain) = $f(promote(x, y)...)
        Base.$f(x::Plain, y::Local) = $f(promote(x, y)...)
    end
end
Base.min(x::Local, y::Plain) = x < y ? x : oftype(x, y)
Base.max(x::Local, y::Plain) = x < y ? oftype(x, y) : x
Base.min(x::Plain, y::Local) = min(y, x)
Base.max(x::Plain, y::Local) = max(y, x)
Base.min(x::Local, y::Local) = x < y ? x : y
Base.max(x::Local, y::Local) = x < y ? y : x
Base.iszero(x::Union{Local, Observed}) = x == zero(x)
Base.isone(x::Union{Local, Observed}) = x == one(x)
Base.zero(x::Observed) = Observed(zero(x.value), "")
Base.one(x::Observed) = Observed(one(x.value), "")
Base.isfinite(x::Local) = is_finite(at_germ(x))
Base.isnan(x::Local) = false
Base.isinf(x::Local) = !isfinite(x)

# --- Functions defined by the others ---------------------------------------

for L in (:Tracer, :Local)
    @eval begin
        Base.exp2(x::$L) = 2^x
        Base.exp10(x::$L) = 10^x
        Base.expm1(x::$L) = exp(x) - 1
        Base.log1p(x::$L) = log(1 + x)
        Base.log2(x::$L) = log(x) / log(2 * one(x))
        Base.log10(x::$L) = log(x) / log(10 * one(x))
        Base.log(b::Plain, x::$L) = log(x) / log(b * one(x))
        Base.log(::Irrational{:ℯ}, x::$L) = log(x)
        Base.sec(x::$L) = inv(cos(x))
        Base.csc(x::$L) = inv(sin(x))
        Base.cot(x::$L) = inv(tan(x))
        Base.sech(x::$L) = inv(cosh(x))
        Base.csch(x::$L) = inv(sinh(x))
        Base.coth(x::$L) = inv(tanh(x))
        Base.acos(x::$L) = one(x) * π / 2 - asin(x)
    end
end
