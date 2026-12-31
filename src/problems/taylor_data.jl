export TaylorData, moment_problem

"""
    TaylorData(coefficients[, centre, scale])

A scalar interpolation problem specified by finitely many Taylor coefficients in
ascending powers of `(z - centre)/scale`. The data are copied. There is no
differential equation (differential order zero) and no rule for generating
further coefficients. `order(data)` is the highest supplied Taylor degree.

Use `build(kernel, data)` for the fitted approximant and
`makechart(FromTaylor(kernel), data; tol)` for a chart.
"""
struct TaylorData{T,C,S} <: Problem{1,0}
    coefficients::Vector{T}
    centre::C
    scale::S
    function TaylorData(v::AbstractVector{T}, c::Number=zero(T),
                        scale::Real=one(real(T))) where {T<:Number}
        !isempty(v) && all(isfinite, v) || throw(ArgumentError("Supply finite Taylor coefficients."))
        isfinite(c) && isfinite(scale) && scale > 0 ||
            throw(ArgumentError("Use a finite centre and a positive finite scale."))
        return new{T,typeof(c),typeof(scale)}(collect(v), c, scale)
    end
end
order(p::TaylorData) = length(p.coefficients) - 1
Base.show(io::IO, p::TaylorData) = print(io, "Taylor data through degree ", order(p),
                                        " at ", p.centre, " with scale ", p.scale)

"""
    moment_problem(moments)

Taylor data at zero for `d/dz log det(I + zΩ)`. Supply power sums
`[Tr Ω, Tr Ω², …]`, **starting at one**. No positivity or exactness is
assumed. Integer and rational power sums are promoted to big rationals.

For a positive trace-class operator the Stieltjes measure places mass
`gλ` at each positive eigenvalue `λ` of multiplicity `g`. The corresponding
pole is at `-1/λ` with residue `g`. A fit to a finite prefix does not
by itself certify a pole or its multiplicity.
"""
function moment_problem(moments::AbstractVector{<:Real})
    v = eltype(moments) <: Union{Integer,Rational} ?
        collect(Rational{BigInt}, moments) : collect(moments)
    for j in 2:2:length(v)
        v[j] = -v[j]
    end
    return TaylorData(v)
end
