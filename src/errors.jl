"""
    AnalysisError <: Exception

Supertype of every failure this package reports. Each concrete type says what
went wrong and what to do about it.

```jldoctest
julia> log(Series([0, 1]))
ERROR: SingularSeries in log: the constant coefficient is zero, a logarithmic branch point. Expand about another point, or write a = t^v b and treat log(t) separately.
```
"""
abstract type AnalysisError <: Exception end

"""
    SingularSeries(operation, reason, suggestion)

An operation on a power series has no power series as its result: a pole, a
branch point, or a leading coefficient that the truncation does not determine.

```jldoctest
julia> inv(Series([0, 1]))           # 1/t is not a power series
ERROR: SingularSeries in reciprocal: it has a pole of order 1 at t = 0. Divide a series that vanishes to the same order, or expand about another point.
```
"""
struct SingularSeries <: AnalysisError
    operation::String
    reason::String
    suggestion::String
end

function Base.showerror(io::IO, err::SingularSeries)
    return print(io, "SingularSeries in ", err.operation, ": ", err.reason, ". ", err.suggestion)
end

"""
    NotRepresentable(operation, value, type)

The leading coefficient of the result is not an element of the coefficient
type, for example `exp(1//2)` in `Rational{BigInt}` or `log(-1.0)` in `Float64`.

```jldoctest
julia> exp(Series([1 // 2, 1 // 1]))
ERROR: NotRepresentable: exp of the leading coefficient 1//2 is not a value of type Rational{Int64}. Convert the coefficients to a floating-point type, or split off the constant term and treat its factor separately.
```
"""
struct NotRepresentable <: AnalysisError
    operation::String
    value::Any
    type::Type
end

function Base.showerror(io::IO, err::NotRepresentable)
    print(
        io, "NotRepresentable: ", err.operation, " of the leading coefficient ", err.value,
        " is not a value of type ", err.type, ". "
    )
    return if err.type <: AbstractFloat
        print(io, "Use complex coefficients, for example `Series(complex.(a))`.")
    else
        print(
            io, "Convert the coefficients to a floating-point type, or split off the ",
            "constant term and treat its factor separately."
        )
    end
end
