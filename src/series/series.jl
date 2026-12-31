"""
    Series(coefficients)

A power series `a_0 + a_1 t + ⋯ + a_n t^n + O(t^{n+1})`, known to order `n`.
`a[k]` is the coefficient of `t^k`, for `k` in `0:order(a)`. Reading beyond the
order throws, because those coefficients are unknown, not zero.

Operations return every coefficient that the operands determine and no more.
Coefficients may be of any `Number` type with field operations: floating point,
exact rationals, complex versions of both, or your own type.

The elementary functions are `exp log sqrt sin cos sincos tan sinh cosh tanh
atan asin` and `^` with integer, rational, real and complex exponents. Others
are compositions of these (`1/tan(a)`, `log(a)/log(10)`), so they are not
defined separately.

```jldoctest
julia> a = Series([0, 1, 0, 0] .// 1)      # the variable t, to order 3
t + O(t⁴)

julia> exp(a)[3]
1//6

julia> (a / (1 - a - a^2))[3]  # Fibonacci numbers
2//1

julia> a(1 // 2)  # evaluation of the truncated polynomial
1//2
```
"""
struct Series{T <: Number}
    coefficients::Vector{T}
    function Series{T}(coefficients::Vector{T}) where {T <: Number}
        isempty(coefficients) && throw(ArgumentError("A series needs at least its constant term. Pass a nonempty vector."))
        return new{T}(coefficients)
    end
end
Series(coefficients::Vector{T}) where {T <: Number} = Series{T}(coefficients)
Series(coefficients::AbstractVector{T}) where {T <: Number} = Series{T}(collect(T, coefficients))
Series{T}(coefficients::AbstractVector) where {T <: Number} = Series{T}(collect(T, coefficients))
Series{T}(a::Series) where {T <: Number} = Series{T}(convert(Vector{T}, a.coefficients))
Base.convert(::Type{Series{T}}, a::Series) where {T <: Number} = Series{T}(a)
Base.convert(::Type{Series{T}}, a::Series{T}) where {T <: Number} = a

"""
    order(a)

The order of the last known coefficient.

```jldoctest
julia> order(Series([1.0, 2.0, 3.0]))
2
```
"""
order(a::Series) = length(a.coefficients) - 1

"""
    valuation(a)

The order of the first nonzero coefficient, or `order(a) + 1` if all known
coefficients vanish.

```jldoctest
julia> valuation(Series([0, 0, 5, 1]))
2
```
"""
valuation(a::Series) = valuation(a.coefficients)
valuation(a::AbstractVector) = something(findfirst(!iszero, a), length(a) + 1) - 1

Base.length(a::Series) = length(a.coefficients)
Base.size(a::Series) = (length(a),)
Base.eltype(::Type{Series{T}}) where {T} = T
Base.firstindex(::Series) = 0
Base.lastindex(a::Series) = order(a)
Base.eachindex(a::Series) = 0:order(a)
Base.iterate(a::Series, state...) = iterate(a.coefficients, state...)
Base.@propagate_inbounds function Base.getindex(a::Series, k::Integer)
    @boundscheck 0 <= k <= order(a) || throw(BoundsError(a, k))
    return @inbounds a.coefficients[k + 1]
end
Base.getindex(a::Series, r::AbstractUnitRange) = [a[k] for k in r]
Base.map(f::F, a::Series) where {F} = Series(map(f, a.coefficients))
Base.copy(a::Series) = Series(copy(a.coefficients))
Base.:(==)(a::Series, b::Series) = a.coefficients == b.coefficients
Base.isequal(a::Series, b::Series) = isequal(a.coefficients, b.coefficients)
Base.hash(a::Series, h::UInt) = hash(a.coefficients, hash(:Series, h))
Base.isapprox(a::Series, b::Series; kwargs...) = isapprox(a.coefficients, b.coefficients; kwargs...)
Base.zero(a::Series{T}) where {T} = Series(fill(zero(T), length(a)))
Base.one(a::Series{T}) where {T} = constant(one(T), order(a))

"The constant series `c` to order `n`."
function constant(c::T, n::Integer) where {T <: Number}
    v = fill(zero(T), n + 1)
    v[1] = c
    return Series{T}(v)
end

(a::Series)(t::Number) = evalpoly(t, a.coefficients)

function Base.show(io::IO, a::Series)
    empty = true
    for k in 0:order(a)
        c = a[k]
        iszero(c) && continue
        text = sprint(show, c; context = IOContext(io, :compact => true, :typeinfo => eltype(a)))
        negative = c isa Real && startswith(text, '-')
        negative && (text = text[nextind(text, 1):end])
        k > 0 && (c isa Complex || occursin("//", text)) && (text = "($text)")
        k > 0 && c isa Real && isone(abs(c)) && (text = "")
        print(io, empty ? (negative ? "-" : "") : (negative ? " - " : " + "), text)
        k > 0 && print(io, "t", k > 1 ? superscript(k) : "")
        empty = false
    end
    empty || print(io, " + ")
    return print(io, "O(t", superscript(order(a) + 1), ")")
end

superscript(k::Integer) = k == 1 ? "" : map(c -> c == '-' ? '⁻' : "⁰¹²³⁴⁵⁶⁷⁸⁹"[nextind("⁰¹²³⁴⁵⁶⁷⁸⁹", 0, c - '0' + 1)], string(k))
