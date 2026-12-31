"""
Binary exponents by which the unit of a component may be too small. A product of
`m` factors is off by `m` times as much, so this is a 64th of the range of the
type, enough for right-hand sides of degree 60.
"""
headroom(::Type{T}) where {T <: Base.IEEEFloat} = max(1, exponent(floatmax(T)) ÷ 64)
headroom(::Type{Complex{T}}) where {T} = headroom(T)
headroom(::Type{T}) where {T <: Number} = 0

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
bind_exponent(::Type{S}, r::ExactConstant) where {S} = in_field(S, real(r.value))
bind_exponent(::Type{S}, r::Constant) where {S} = evaluate(S, r)

@noinline unit_overflow(e) = throw(JetOverflow("intermediate scale 2^$e is outside the supported exponent range"))
@inline function check_unit(e::Int)
    abs(e) <= MAX_UNIT || unit_overflow(e)
    return e
end
@inline function unit_add(a::Int, b::Int)
    (a == NO_BINADE || b == NO_BINADE) && return NO_BINADE
    s, ov = Base.add_with_overflow(a, b)
    (ov || abs(s) > MAX_UNIT) && unit_overflow(s)
    return s
end
@inline function unit_sub(a::Int, b::Int)
    a == NO_BINADE && return NO_BINADE
    b == NO_BINADE && unit_overflow(b)
    s, ov = Base.sub_with_overflow(a, b)
    (ov || abs(s) > MAX_UNIT) && unit_overflow(s)
    return s
end
@inline function unit_double(a::Int)
    a == NO_BINADE && return NO_BINADE
    s, ov = Base.add_with_overflow(a, a)
    (ov || abs(s) > MAX_UNIT) && unit_overflow(s)
    return s
end
@inline function unit_neg(a::Int)
    a == NO_BINADE && return NO_BINADE
    return check_unit(-a)
end
"The size of a unit as a weight, `2^e`."
@inline unit(::Type{T}, e::Int) where {T} = shift(one(T), e)

"""
The true value of `x 2^e`, which functions that are not homogeneous need at
order 0.
"""
function true_value(f::F, x, e::Int, a::Int, p, tape::Tape) where {F}
    y = shift(x, e)
    lost = iszero(y) && !iszero(x) && !(f isa OneAtZero)
    (is_finite(y) && !lost) || out_of_range(tape, p, f, a)
    return y
end
@inline is_finite(x::Number) = true
@inline is_finite(x::Floating) = isfinite(x)

leading_of(f::F, x, e, a, p, tape::Tape) where {F} = leading(f, true_value(f, x, e, a, p, tape))
function leading_of(::typeof(log), x::T, e, a, p, tape::Tape) where {T <: Union{Base.IEEEFloat, Complex{<:Base.IEEEFloat}}}
    y = shift(x, e)
    binade(y) == binade(x) + e && return leading(log, y)
    return leading(log, x) + e * log(scalartype(T)(2)) # log(x 2^e) when x 2^e is out of range
end

"The centre and the scale `R = mantissa 2^exponent` of a germ."
struct JetPoint{T, S}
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
    b.weights[op.w] = shift(p.centre, -e)
    b.weights[op.w + 1] = shift(convert(T, p.mantissa), p.exponent - e)
    return b.weights[op.w]
end
Base.@propagate_inbounds function start!(op::Component, i, x, b, p, tape)
    return x[table_pad(eltype(x)) + 1, i] # stored by the caller, with its unit
end
Base.@propagate_inbounds function start!(op::Derivative, i, x, b::Bound{T}, p, tape) where {T}
    u_c = b.units[op.c]
    if u_c == NO_BINADE
        b.units[i] = NO_BINADE
        b.weights[op.w] = zero(T)
        return zero(T)
    end
    e_base = unit_sub(u_c, op.j * p.exponent)
    b.units[i] = e_base
    b.weights[op.w] = convert(T, inv(p.mantissa^op.j))
    v = derivcoeff(x, op, b, 0)
    if T <: MachineNumber && p.exponent < 0
        d0 = binade(v)
        if d0 != NO_BINADE && d0 < -headroom(T)
            max_sh = exponent(floatmax(scalartype(T))) - 16
            Δ = min(-d0, -op.j * p.exponent, max_sh)
            b.units[i] = unit_sub(e_base, Δ)
            b.weights[op.w] = shift(b.weights[op.w], Δ)
            v = shift(v, Δ)
        end
    end
    return v
end
Base.@propagate_inbounds function start!(op::Lin{N}, i, x, b::Bound{T}, p, tape) where {N, T}
    e0 = b.binades[op.w] # `NO_BINADE` for a zero constant
    e = e0
    for l in 1:N
        e = max(e, unit_add(b.binades[op.w + l], b.units[op.args[l]]))
    end
    b.units[i] = e
    w0 = shift_const(b.constants[op.w], e0, e)
    b.weights[op.w] = w0
    for l in 1:N
        el = unit_add(b.binades[op.w + l], b.units[op.args[l]])
        b.weights[op.w + l] = shift_const(b.constants[op.w + l], el, e)
    end
    return w0 + lincoeff(x, op, b, 0)
end
Base.@propagate_inbounds function start!(op::Mul, i, x, b, p, tape)
    pad = table_pad(eltype(x))
    b.units[i] = unit_add(b.units[op.a], b.units[op.b])
    return x[pad + 1, op.a] * x[pad + 1, op.b]
end
Base.@propagate_inbounds function start!(op::Sqr, i, x, b, p, tape)
    pad = table_pad(eltype(x))
    b.units[i] = unit_double(b.units[op.a])
    v = x[pad + 1, op.a]
    return v * v
end
Base.@propagate_inbounds function start!(op::Div, i, x, b::Bound{T}, p, tape) where {T}
    pad = table_pad(eltype(x))
    d = x[pad + 1, op.b]
    iszero(d) && singular(tape, p, "divides by", op.b)
    b.units[i] = unit_sub(b.units[op.a], b.units[op.b])
    b.inv_lead[i] = inv(d)
    return x[pad + 1, op.a] / d
end
Base.@propagate_inbounds function start!(op::Inv, i, x, b::Bound{T}, p, tape) where {T}
    pad = table_pad(eltype(x))
    d = x[pad + 1, op.b]
    iszero(d) && singular(tape, p, "divides by", op.b)
    b.units[i] = unit_neg(b.units[op.b])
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
    b.weights[op.w] = b.units[op.e] == NO_BINADE ? zero(T) :
        branch_sign(op.f, y, x[pad + 1, op.y]) * unit(T, b.units[op.e] - e)
    return shift(y, -e)
end
Base.@propagate_inbounds function start!(op::Pow, i, x, b, p, tape)
    pad = table_pad(eltype(x))
    a0 = x[pad + 1, op.a]
    iszero(a0) && singular(tape, p, "takes a fractional power of", op.a)
    r = b.exponents[op.r]
    y = leading_power(true_value(^, a0, b.units[op.a], op.a, p, tape), r)
    (is_finite(y) && !iszero(y)) || out_of_range(tape, p, ^, op.a)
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
    if b.units[op.e] == NO_BINADE || b.units[op.y] == NO_BINADE || b.units[i] == NO_BINADE
        b.weights[op.w] = zero(T)
        return nothing
    end
    σ = shift(b.constants[op.w], b.binades[op.w])
    b.weights[op.w] = shift(σ, b.units[op.e] + b.units[op.y] - b.units[i])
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
@inline function rising_weight(::Type{S}, k::Int, j::Int) where {S <: AbstractFloat}
    f = one(S)
    for l in 1:j
        f *= k + l
    end
    return f
end
@inline function rising_weight(::Type{S}, k::Int, j::Int) where {S}
    f = 1
    for l in 1:j
        f, ov = Base.mul_with_overflow(f, k + l)
        ov && return rising_weight_big(k, j)
    end
    return f
end
@noinline function rising_weight_big(k::Int, j::Int)
    f = big(1)
    for l in 1:j
        f *= k + l
    end
    return f
end
@inline function derivcoeff(x, op::Derivative, b, k::Int)
    pad = table_pad(eltype(x))
    f = rising_weight(scalartype(eltype(x)), k, op.j)
    return @inbounds b.weights[op.w] * (f * x[pad + k + op.j + 1, op.c])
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
