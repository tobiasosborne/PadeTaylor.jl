# Units: every row of the workspace is stored divided by a power of two.
#
# With `t = (z - c)/R` the coefficients of `u″ = 6u²` near a pole at distance
# `R = 1e-150` are of size `1e300`, and `u²` alone would overflow although
# `R² u²` does not. So node `i` is stored as `x_i / 2^{e_i}`, where `2^{e_i}`
# bounds its size, and the powers of two move into the weights of the linear
# operations. Multiplying by them is exact. The table that is computed is the
# exact image of the unscaled one: Lean `Jets.Tape.table_inUnits`,
# `Jets.Tape.jet_inUnits`. `Op.inUnits` there lists the weights set below.
#
# Order 0 is computed in the same pass, because the size of `exp(a)` depends on
# the value of `a`.

struct Bound{T, S}
    weights::Vector{T}      # as used, in the units of the current germ
    constants::Vector{T}    # mantissas of the constants of the tape …
    binades::Vector{Int}    # … and their exponents
    exponents::Vector{S}    # of `Pow`
    units::Vector{Int}      # e_i
end

function Bound{T}(@nospecialize(tape::Tape)) where {T}
    S = scalartype(T)
    bound = map(c -> bind(T, c), tape.constants)
    exponents = S[bind_exponent(S, r) for r in tape.exponents]
    return Bound{T, S}(
        zeros(T, length(bound)), T[m for (m, _) in bound], Int[e for (_, e) in bound],
        exponents, zeros(Int, length(tape))
    )
end
bind_exponent(::Type{S}, r::Exact) where {S} = in_field(S, real(r.value))
bind_exponent(::Type{S}, r::Constant) where {S} = evaluate(S, r)

clamp_unit(e::Int) = clamp(e, NO_BINADE, -NO_BINADE)
"The size of a unit as a weight, `2^e`."
unit(::Type{T}, e::Int) where {T} = shift(one(T), e)

"""
The true value of `x 2^e`, which functions that are not homogeneous need at
order 0.
"""
function true_value(f::F, x, e::Int, a::Int, p) where {F}
    y = shift(x, e)
    lost = iszero(y) && !iszero(x) && !(f isa OneAtZero)
    (is_finite(y) && !lost) || out_of_range(p, f, a)
    return y
end
is_finite(x::Number) = true
is_finite(x::Floating) = isfinite(x)

leading_of(f::F, x, e, a, p) where {F} = leading(f, true_value(f, x, e, a, p))
function leading_of(::typeof(log), x::T, e, a, p) where {T <: Union{Base.IEEEFloat, Complex{<:Base.IEEEFloat}}}
    y = shift(x, e)
    binade(y) == binade(x) + e && return leading(log, y)
    return leading(log, x) + e * log(scalartype(T)(2)) # log(x 2^e) when x 2^e is out of range
end

"The centre and the scale `R = mantissa 2^exponent` of a germ, with its tape for error messages."
struct Point{T, S}
    centre::T
    mantissa::S
    exponent::Int
    tape::Tape # of any type, so that kernels are shared between equations
end

# `start!(op, i, x, b, p)` sets the unit and the weights of node `i` and returns
# its coefficient 0. A unit of `NO_BINADE` marks a row that is identically zero.

Base.@propagate_inbounds function start!(op::Var, i, x, b::Bound{T}, p) where {T}
    e = max(binade(p.centre), p.exponent)
    b.units[i] = e
    b.weights[op.w] = shift(p.centre, -e)
    b.weights[op.w + 1] = shift(convert(T, p.mantissa), p.exponent - e)
    return b.weights[op.w]
end
Base.@propagate_inbounds start!(op::Component, i, x, b, p) = x[1, i] # stored by the caller, with its unit
Base.@propagate_inbounds function start!(op::Derivative, i, x, b::Bound{T}, p) where {T}
    b.units[i] = clamp_unit(b.units[op.c] - op.j * p.exponent)
    b.weights[op.w] = convert(T, inv(p.mantissa^op.j))
    return derivcoeff(x, op, b, 0)
end
Base.@propagate_inbounds function start!(op::Lin{N}, i, x, b::Bound{T}, p) where {N, T}
    e = b.binades[op.w] # `NO_BINADE` for a zero constant
    for l in 1:N
        e = max(e, b.binades[op.w + l] + b.units[op.args[l]])
    end
    e = clamp_unit(e)
    b.units[i] = e
    b.weights[op.w] = shift(b.constants[op.w], b.binades[op.w] - e)
    for l in 1:N
        b.weights[op.w + l] = shift(b.constants[op.w + l], b.binades[op.w + l] + b.units[op.args[l]] - e)
    end
    return b.weights[op.w] + lincoeff(x, op, b, 0)
end
Base.@propagate_inbounds function start!(op::Mul, i, x, b, p)
    b.units[i] = clamp_unit(b.units[op.a] + b.units[op.b])
    return x[1, op.a] * x[1, op.b]
end
Base.@propagate_inbounds function start!(op::Sqr, i, x, b, p)
    b.units[i] = clamp_unit(2 * b.units[op.a])
    return x[1, op.a] * x[1, op.a]
end
Base.@propagate_inbounds function start!(op::Div, i, x, b, p)
    iszero(x[1, op.b]) && singular(p, "divides by", op.b)
    b.units[i] = clamp_unit(b.units[op.a] - b.units[op.b])
    return x[1, op.a] / x[1, op.b]
end
Base.@propagate_inbounds function start!(op::Inv, i, x, b, p)
    iszero(x[1, op.b]) && singular(p, "divides by", op.b)
    b.units[i] = clamp_unit(-b.units[op.b])
    return inv(x[1, op.b])
end
Base.@propagate_inbounds function start!(op::Theta, i, x::AbstractMatrix{T}, b, p) where {T}
    b.units[i] = b.units[op.a]
    return zero(T)
end
Base.@propagate_inbounds function start!(op::Chain, i, x, b, p)
    y = leading_of(op.f, x[1, op.a], b.units[op.a], op.a, p)
    is_finite(y) || out_of_range(p, op.f, op.a)
    e = max(binade(y), row_size(op.f, b.units[op.a]))
    b.units[i] = e
    return shift(y, -e)
end
# How large the later coefficients of f(a) are when f(a_0) is small, for `a` of size 2^e.
row_size(f::F, e) where {F} = NO_BINADE
row_size(::VanishAtZero, e) = min(e, 0)
row_size(::OneAtZero, e) = 0
row_size(::typeof(exp), e) = NO_BINADE

Base.@propagate_inbounds function start!(op::Integ, i, x, b::Bound{T}, p) where {T}
    if op.f === log && iszero(x[1, op.a])
        singular(p, "takes the logarithm of", op.a)
    end
    y = leading_of(op.f, x[1, op.a], b.units[op.a], op.a, p)
    e = max(binade(y), b.units[op.e])
    b.units[i] = e
    b.weights[op.w] = branch_sign(op.f, y, x[1, op.y]) * unit(T, b.units[op.e] - e)
    return shift(y, -e)
end
Base.@propagate_inbounds function start!(op::Pow, i, x, b, p)
    iszero(x[1, op.a]) && singular(p, "takes a fractional power of", op.a)
    r = b.exponents[op.r]
    y = leading_power(true_value(^, x[1, op.a], b.units[op.a], op.a, p), r)
    (is_finite(y) && !iszero(y)) || out_of_range(p, ^, op.a)
    e = binade(y)
    b.units[i] = e
    return shift(y, -e)
end
Base.@propagate_inbounds function start!(op::Sqrt, i, x, b::Bound{T}, p) where {T}
    iszero(x[1, op.a]) && singular(p, "takes the square root of", op.a)
    e = cld(b.units[op.a], 2)
    b.units[i] = e
    b.weights[op.w] = unit(T, b.units[op.a] - 2e)
    return leading(sqrt, b.weights[op.w] * x[1, op.a])
end

# The factor of a chain node may come later on the tape, so its unit is known
# only after the pass.
@inline finish!(op::Operation, i, b) = nothing
@inline function finish!(op::Chain, i, b::Bound{T}) where {T}
    σ = shift(b.constants[op.w], b.binades[op.w])
    b.weights[op.w] = shift(σ, b.units[op.e] + b.units[op.y] - b.units[i])
    return nothing
end

# --- Order k >= 1 ----------------------------------------------------------

@inline column(x, i::Int) = @inbounds view(x, :, i)

@inline function lincoeff(x, op::Lin{N}, b, k::Int) where {N}
    N == 0 && return zero(eltype(x))
    @inbounds begin
        s = b.weights[op.w + 1] * x[k + 1, op.args[1]]
        for l in 2:N
            s = muladd(b.weights[op.w + l], x[k + 1, op.args[l]], s)
        end
        return s
    end
end
@inline function derivcoeff(x, op::Derivative, b, k::Int)
    f = 1
    for l in 1:op.j
        f *= k + l
    end
    return @inbounds b.weights[op.w] * (f * x[k + op.j + 1, op.c])
end

@inline step(op::Var, i, x::AbstractMatrix{T}, b, k) where {T} = k == 1 ? (@inbounds b.weights[op.w + 1]) : zero(T)
@inline step(op::Component, i, x, b, k) = @inbounds x[k + 1, i]
@inline step(op::Derivative, i, x, b, k) = derivcoeff(x, op, b, k)
@inline step(op::Lin, i, x, b, k) = lincoeff(x, op, b, k)
@inline step(op::Mul, i, x, b, k) = mulcoeff(column(x, op.a), column(x, op.b), k)
@inline step(op::Sqr, i, x, b, k) = sqrcoeff(column(x, op.a), k)
@inline step(op::Div, i, x, b, k) = divcoeff(column(x, op.a), column(x, op.b), column(x, i), k)
@inline step(op::Inv, i, x, b, k) = invcoeff(column(x, op.b), column(x, i), k)
@inline step(op::Theta, i, x, b, k) = thetacoeff(column(x, op.a), k)
@inline step(op::Chain, i, x, b, k) = @inbounds b.weights[op.w] * chaincoeff(column(x, op.e), column(x, op.y), k)
@inline step(op::Integ, i, x, b, k) = @inbounds b.weights[op.w] * x[k + 1, op.e] / k
@inline step(op::Pow, i, x, b, k) = powcoeff(column(x, op.a), column(x, i), (@inbounds b.exponents[op.r]), k)
@inline function step(op::Sqrt, i, x, b, k)
    return @inbounds sqrtcoeff(Weighted(column(x, op.a), b.weights[op.w]), column(x, i), k)
end
"`ω a`, for the one coefficient `sqrtcoeff` reads."
struct Weighted{V, T}
    a::V
    ω::T
end
Base.@propagate_inbounds Base.getindex(v::Weighted, i::Int) = v.ω * v.a[i]
