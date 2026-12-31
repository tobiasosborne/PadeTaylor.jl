# Number types that only the tests know, to show that the package needs nothing
# but field operations.
module Types

using PadeTaylor

export GF, Counted, counting

"The field with `P` elements."
struct GF{P} <: Number
    n::Int
    GF{P}(n::Integer) where {P} = new{P}(Int(mod(n, P)))
end
GF{P}(x::GF{P}) where {P} = x
Base.:+(a::GF{P}, b::GF{P}) where {P} = GF{P}(a.n + b.n)
Base.:-(a::GF{P}, b::GF{P}) where {P} = GF{P}(a.n - b.n)
Base.:-(a::GF{P}) where {P} = GF{P}(-a.n)
Base.:*(a::GF{P}, b::GF{P}) where {P} = GF{P}(a.n * b.n)
Base.inv(a::GF{P}) where {P} = iszero(a) ? throw(DivideError()) : GF{P}(invmod(a.n, P))
Base.:/(a::GF{P}, b::GF{P}) where {P} = a * inv(b)
Base.zero(::Type{GF{P}}) where {P} = GF{P}(0)
Base.one(::Type{GF{P}}) where {P} = GF{P}(1)
Base.zero(::GF{P}) where {P} = GF{P}(0)
Base.one(::GF{P}) where {P} = GF{P}(1)
Base.iszero(a::GF) = a.n == 0
GF{P}(r::Rational) where {P} = GF{P}(numerator(r)) / GF{P}(denominator(r))
Base.promote_rule(::Type{GF{P}}, ::Type{<:Union{Integer, Rational}}) where {P} = GF{P}
Base.convert(::Type{GF{P}}, r::Union{Integer, Rational}) where {P} = GF{P}(r)

"Operations performed by [`Counted`](@ref) numbers: products, scalings, quotients, sums."
const TALLY = zeros(Int, 4)
tick(i, x) = (TALLY[i] += 1; Counted(x))

"""
An exact number that counts what is done to it. Weights that are not
coefficients are plain rationals, as they are real numbers for complex series.
"""
struct Counted <: Number
    x::Rational{BigInt}
end
const Weight = Union{Integer, Rational}
Counted(a::Counted) = a
Base.:*(a::Counted, b::Counted) = tick(1, a.x * b.x)
Base.:*(a::Weight, b::Counted) = tick(2, a * b.x)
Base.:*(a::Counted, b::Weight) = tick(2, a.x * b)
Base.:/(a::Counted, b::Weight) = tick(2, a.x / b)
Base.:/(a::Counted, b::Counted) = tick(3, a.x / b.x)
Base.inv(a::Counted) = tick(3, inv(a.x))
Base.:+(a::Counted, b::Counted) = tick(4, a.x + b.x)
Base.:-(a::Counted, b::Counted) = tick(4, a.x - b.x)
Base.:-(a::Counted) = tick(4, -a.x)
Base.muladd(a::Union{Weight, Counted}, b::Counted, c::Counted) = a * b + c
Base.iszero(a::Counted) = iszero(a.x)
Base.isone(a::Counted) = isone(a.x)
Base.:(==)(a::Counted, b::Counted) = a.x == b.x
Base.zero(::Type{Counted}) = Counted(0)
Base.one(::Type{Counted}) = Counted(1)
Base.zero(::Counted) = Counted(0)
Base.one(::Counted) = Counted(1)
Base.convert(::Type{Counted}, x::Weight) = Counted(x)
PadeTaylor.scalartype(::Type{Counted}) = Rational{BigInt}
Base.sqrt(a::Counted) = Counted(PadeTaylor.exact_root(a.x, 2)) # a leading value, not part of a recurrence

"The operations that `f` performs on vectors of counted numbers."
function counting(f, vectors::AbstractVector...)
    counted = map(v -> map(Counted, v), vectors)
    fill!(TALLY, 0)
    f(counted...)
    return (TALLY[1], TALLY[2], TALLY[3], TALLY[4]) # `Tuple(TALLY)` is folded to its first value by Julia 1.12 and 1.13
end

end
