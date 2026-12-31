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

table_pad(::Type{Float64}) = 4
table_pad(::Type) = 0

# Multiple-of-4 stride with 4 leading and at least 4 trailing zero padding slots
# for `Float64`, so 4-wide SIMD loads near boundaries stay strictly in bounds.
table_stride(::Type{Float64}, n::Int) = (n + 9 + 3) & ~3
table_stride(::Type, n::Int) = n + 1

struct Bound{T, S}
    weights::Vector{T}      # as used, in the units of the current germ
    constants::Vector{T}    # mantissas of the constants of the tape …
    binades::Vector{Int}    # … and their exponents
    exponents::Vector{S}    # of `Pow`
    units::Vector{Int}      # e_i
    inv_lead::Vector{T}     # precomputed reciprocal leading divisors for Div, Inv, Sqrt
end

function Bound{T}(@nospecialize(tape::Tape)) where {T}
    S = scalartype(T)
    bound = map(c -> bind(T, c), tape.constants)
    exponents = S[bind_exponent(S, r) for r in tape.exponents]
    return Bound{T, S}(
        zeros(T, length(bound)), T[m for (m, _) in bound], Int[e for (_, e) in bound],
        exponents, zeros(Int, length(tape)), zeros(T, length(tape))
    )
end
bind_exponent(::Type{S}, r::Exact) where {S} = in_field(S, real(r.value))
bind_exponent(::Type{S}, r::Constant) where {S} = evaluate(S, r)

# --- What the exponents of a machine number can hold ----------------------
#
# The image under units is exact only while no entry underflows or overflows.
# Overflow shows in the result. Underflow does not: it leaves a plausible zero.
# So a jet in machine numbers comes with a certificate. Every nonzero entry of
# the table that a later sum reads lies in 2^±E, every nonzero weight in 2^±W, and
# the gain of every component, with `1/((k+1)⋯(k+D))`, in 2^±G. A term of a sum is
# an entry times an entry. Before it is read again or becomes a coefficient, it is
# multiplied by at most two weights (of a `Chain` or `Integ`, then of a `Lin`), by
# `k` or `1/k`, and by a gain. So to order 1024 it lies in 2^±(2E + 2W + 10 + G). For
# `Float64` that is 2^±944 and for `Float32` 2^±124: every nonzero term is a normal
# number, and the only errors are roundings. `Float16` has no room for this.
#
# Without the certificate the jet is computed again in `BigFloat`, whose exponents
# reach 2^±(2^62). See `repeat_in_bigfloat`. No unit is ever clamped.
largest_binade(::Type{T}) where {T <: MachineNumber} = exponent(floatmax(scalartype(T)))
entry_range(::Type{T}) where {T <: MachineNumber} = 2 * largest_binade(T) ÷ 7
weight_range(::Type{T}) where {T <: MachineNumber} = largest_binade(T) ÷ 10
gain_range(::Type{T}) where {T <: MachineNumber} = largest_binade(T) ÷ 7

"An intermediate quantity leaves the range that keeps the arithmetic of a machine number honest. Never leaves the package."
struct RangeLost <: AnalysisError end
Base.showerror(io::IO, ::RangeLost) = print(io, "RangeLost: an intermediate quantity is outside the certified range of the number type.")
@noinline range_lost() = throw(RangeLost())

@inline within(y::T, r::Int) where {T <: Base.IEEEFloat} = unit(T, -r) <= abs(y) <= unit(T, r)
@inline within(z::Complex, r::Int) = (iszero(real(z)) || within(real(z), r)) & (iszero(imag(z)) || within(imag(z), r))
"The image `y` of a number `x`: a weight, unless another range is given. Zero only for zero."
@inline function kept(y::T, x, r::Int = weight_range(T)) where {T <: Base.IEEEFloat}
    iszero(x) || within(y, r) || range_lost()
    return y
end
@inline kept(y::Complex{T}, x::Number, r::Int = weight_range(T)) where {T <: Base.IEEEFloat} =
    Complex(kept(real(y), real(x), r), kept(imag(y), imag(x), r))
@inline kept(y::Number, x) = y

"`x 2^e`, exactly or not at all."
@inline shift_exactly(x::Number, e::Int) = shift(x, e)
@inline function shift_exactly(x::T, e::Int) where {T <: MachineNumber}
    y = shift(x, e)
    shift(y, -e) == x || range_lost()
    return y
end

# Units are far below this bound unless the equation has powers of astronomical
# degree. Two of them, or one and a `NO_BINADE`, add up without any doubt which
# of the two kinds the sum is.
const LARGEST_UNIT = 1 << 30
@inline function real_unit(e::Int)
    abs(e) <= LARGEST_UNIT && return e
    e < NO_BINADE ÷ 2 || range_lost()
    return NO_BINADE
end
"The size of a unit as a weight, `2^e`."
@inline unit(::Type{T}, e::Int) where {T} = shift(one(T), e)

"""
The true value of `x 2^e`, which functions that are not homogeneous need at
order 0.
"""
function true_value(f::F, x, e::Int, a::Int, p, tape::Tape) where {F}
    y = shift(x, e)
    (is_finite(y) && (f isa OneAtZero || shift(y, -e) == x)) || out_of_range(tape, p, f, a)
    return y
end
@inline is_finite(x::Number) = true
@inline is_finite(x::Floating) = isfinite(x)

function leading_of(f::F, x, e, a, p, tape::Tape) where {F}
    v = true_value(f, x, e, a, p, tape)
    y = leading(f, v)
    vanished(f, y) && out_of_range(tape, p, f, a)
    return y
end
# A value that lost digits or everything to underflow.
@inline vanished(f, y::Number) = false
@inline vanished(f, y::Base.IEEEFloat) = issubnormal(y) || (f === exp && iszero(y))
@inline vanished(f, y::Complex{<:Base.IEEEFloat}) = issubnormal(real(y)) || issubnormal(imag(y)) || (f === exp && iszero(y))
function leading_of(::typeof(log), x::T, e, a, p, tape::Tape) where {T <: Union{Base.IEEEFloat, Complex{<:Base.IEEEFloat}}}
    y = shift(x, e)
    binade(y) == binade(x) + e && return leading(log, y)
    return leading(log, x) + e * log(scalartype(T)(2)) # log(x 2^e) when x 2^e is out of range
end

"The centre and the scale `R = mantissa 2^exponent` of a germ."
struct Point{T, S}
    centre::T
    mantissa::S
    exponent::Int
end

# `start!(op, i, x, b, p, tape)` sets the unit and the weights of node `i` and
# returns its coefficient 0. A unit of `NO_BINADE` marks a row that is
# identically zero.

@inline function shift_const(c::T, e_c::Int, e::Int) where {T}
    return e_c == NO_BINADE ? zero(T) : shift(c, e_c - e)
end

Base.@propagate_inbounds function start!(op::Var, i, x, b::Bound{T}, p, tape) where {T}
    e = max(binade(p.centre), p.exponent)
    b.units[i] = e
    b.weights[op.w] = kept(shift(p.centre, -e), p.centre)
    b.weights[op.w + 1] = kept(shift(convert(T, p.mantissa), p.exponent - e), p.mantissa)
    return b.weights[op.w]
end
Base.@propagate_inbounds function start!(op::Component, i, x, b, p, tape)
    return x[table_pad(eltype(x)) + 1, i] # stored by the caller, with its unit
end
Base.@propagate_inbounds function start!(op::Derivative, i, x, b::Bound{T}, p, tape) where {T}
    b.units[i] = real_unit(b.units[op.c] - op.j * p.exponent)
    b.weights[op.w] = convert(T, inv(p.mantissa^op.j))
    return derivcoeff(x, op, b, 0)
end
Base.@propagate_inbounds function start!(op::Lin{N}, i, x, b::Bound{T}, p, tape) where {N, T}
    e0 = b.binades[op.w] # `NO_BINADE` for a zero constant
    e = e0
    for l in 1:N
        e = max(e, b.binades[op.w + l] + b.units[op.args[l]])
    end
    e = real_unit(e)
    b.units[i] = e
    w0 = kept(shift_const(b.constants[op.w], e0, e), b.constants[op.w])
    b.weights[op.w] = w0
    for l in 1:N
        c, u = b.constants[op.w + l], b.units[op.args[l]]
        b.weights[op.w + l] = u == NO_BINADE ? zero(T) : kept(shift_const(c, b.binades[op.w + l] + u, e), c)
    end
    return w0 + lincoeff(x, op, b, 0)
end
Base.@propagate_inbounds function start!(op::Mul, i, x, b, p, tape)
    pad = table_pad(eltype(x))
    b.units[i] = real_unit(b.units[op.a] + b.units[op.b])
    return x[pad + 1, op.a] * x[pad + 1, op.b]
end
Base.@propagate_inbounds function start!(op::Sqr, i, x, b, p, tape)
    pad = table_pad(eltype(x))
    b.units[i] = real_unit(2 * b.units[op.a])
    v = x[pad + 1, op.a]
    return v * v
end
Base.@propagate_inbounds function start!(op::Div, i, x, b::Bound{T}, p, tape) where {T}
    pad = table_pad(eltype(x))
    d = x[pad + 1, op.b]
    iszero(d) && singular(tape, p, "divides by", op.b)
    b.units[i] = real_unit(b.units[op.a] - b.units[op.b])
    b.inv_lead[i] = inv(d)
    return x[pad + 1, op.a] / d
end
Base.@propagate_inbounds function start!(op::Inv, i, x, b::Bound{T}, p, tape) where {T}
    pad = table_pad(eltype(x))
    d = x[pad + 1, op.b]
    iszero(d) && singular(tape, p, "divides by", op.b)
    b.units[i] = real_unit(-b.units[op.b])
    q0 = inv(d)
    b.inv_lead[i] = -q0
    return q0
end
Base.@propagate_inbounds function start!(op::Theta, i, x::AbstractMatrix{T}, b, p, tape) where {T}
    b.units[i] = b.units[op.a]
    return zero(T)
end
Base.@propagate_inbounds function start!(op::Chain, i, x, b, p, tape)
    pad = table_pad(eltype(x))
    y = leading_of(op.f, x[pad + 1, op.a], b.units[op.a], op.a, p, tape)
    is_finite(y) || out_of_range(tape, p, op.f, op.a)
    e = max(binade(y), row_size(op.f, b.units[op.a]))
    b.units[i] = e
    return shift(y, -e)
end
# How large the later coefficients of f(a) are when f(a_0) is small, for `a` of size 2^e.
row_size(f::F, e) where {F} = NO_BINADE
row_size(::VanishAtZero, e) = min(e, 0)
row_size(::OneAtZero, e) = 0
row_size(::typeof(exp), e) = NO_BINADE

Base.@propagate_inbounds function start!(op::Integ, i, x, b::Bound{T}, p, tape) where {T}
    pad = table_pad(eltype(x))
    a0 = x[pad + 1, op.a]
    if op.f === log && iszero(a0)
        singular(tape, p, "takes the logarithm of", op.a)
    end
    y = leading_of(op.f, a0, b.units[op.a], op.a, p, tape)
    e = max(binade(y), b.units[op.e])
    b.units[i] = e
    ratio = b.units[op.e] == NO_BINADE ? zero(T) : kept(unit(T, b.units[op.e] - e), one(T))
    b.weights[op.w] = branch_sign(op.f, y, x[pad + 1, op.y]) * ratio
    return shift(y, -e)
end
Base.@propagate_inbounds function start!(op::Pow, i, x, b, p, tape)
    pad = table_pad(eltype(x))
    a0 = x[pad + 1, op.a]
    iszero(a0) && singular(tape, p, "takes a fractional power of", op.a)
    r = b.exponents[op.r]
    y = leading_power(true_value(^, a0, b.units[op.a], op.a, p, tape), r)
    (is_finite(y) && !iszero(y) && !vanished(^, y)) || out_of_range(tape, p, ^, op.a)
    e = binade(y)
    b.units[i] = e
    return shift(y, -e)
end
Base.@propagate_inbounds function start!(op::Sqrt, i, x, b::Bound{T}, p, tape) where {T}
    pad = table_pad(eltype(x))
    a0 = x[pad + 1, op.a]
    iszero(a0) && singular(tape, p, "takes the square root of", op.a)
    e = cld(b.units[op.a], 2)
    b.units[i] = e
    b.weights[op.w] = unit(T, b.units[op.a] - 2e)
    s0 = leading(sqrt, b.weights[op.w] * a0)
    b.inv_lead[i] = inv(s0 + s0)
    return s0
end

# The factor of a chain node may come later on the tape, so its unit is known
# only after the pass.
@inline finish!(op::Operation, i, b) = nothing
@inline function finish!(op::Chain, i, b::Bound{T}) where {T}
    σ = shift(b.constants[op.w], b.binades[op.w])
    still = b.units[op.e] == NO_BINADE || b.units[op.y] == NO_BINADE
    b.weights[op.w] = still ? zero(T) : kept(shift(σ, b.units[op.e] + b.units[op.y] - b.units[i]), σ)
    return nothing
end

# --- Order k >= 1, for numbers that are not machine numbers (Lean `Tape.step`) ---

@inline column(x, i::Int) = @inbounds view(x, :, i)

@inline function lincoeff(x, op::Lin{N}, b, k::Int) where {N}
    N == 0 && return zero(eltype(x))
    pad = table_pad(eltype(x))
    @inbounds begin
        s = b.weights[op.w + 1] * x[pad + k + 1, op.args[1]]
        for l in 2:N
            s = mac(b.weights[op.w + l], x[pad + k + 1, op.args[l]], s)
        end
        return s
    end
end
@inline function derivcoeff(x, op::Derivative, b, k::Int)
    pad = table_pad(eltype(x))
    return @inbounds b.weights[op.w] * times_rising(x[pad + k + op.j + 1, op.c], k, op.j)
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
