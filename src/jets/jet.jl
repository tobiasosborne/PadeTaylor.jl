"""
    JetWorkspace(problem, T, n)

Everything [`jet!`](@ref) needs to compute jets of `problem` to order `n` with
coefficients of type `T`. A workspace belongs to one task at a time.

```jldoctest
julia> ws = JetWorkspace(ODE((z, u) -> 1 + u^2; order = 1), Rational{BigInt}, 5)
JetWorkspace{Rational{BigInt}}(order 5) for ODE of order 1: u′ = u^2 + 1

julia> jet!(ws, 0, 0, 1)                # tan
t + (1//3)t³ + (2//15)t⁵ + O(t⁶)
```
"""
abstract type JetWorkspace{T} end

"""
    TaylorState(coefficients)

Initial data given as leading Taylor coefficients in the scaled parameter `t`,
`U_j = R^j u⁽ʲ⁾/j!`, instead of derivatives in `z`. For extreme scales and high
orders the derivatives leave the range of the number type and these do not. A
germ taken from another jet can be passed on in this form.

```jldoctest
julia> airy = ODE((z, u, du) -> z * u; order = 2)
ODE of order 2: u″ = u*z

julia> jet(airy, 0.0, TaylorState((1.0, 0.5)), 0.5, 4)
1.0 + 0.5t + 0.0208333t³ + 0.00520833t⁴ + O(t⁵)
```
"""
struct TaylorState{V}
    coefficients::V
end

entries(u::Number) = (u,)
entries(u) = u
entries(u::TaylorState) = entries(u.coefficients)

Base.show(io::IO, ws::JetWorkspace{T}) where {T} = print(io, "JetWorkspace{", T, "}(order ", order(ws), ") for ", ws.problem)

struct TapeWorkspace{T, S, P <: Problem, R} <: JetWorkspace{T}
    problem::P
    buffers::Buffers{T, S}
    listed::Listed
    checked::Base.RefValue{Bool}    # whether `audited` holds an audited germ
    audited::Neighbourhood{T, S}
    result::R
end

function JetWorkspace(problem::Problem{N, D}, ::Type{T}, n::Integer) where {N, D, T <: Number}
    return make_workspace(problem, problem.rhs, T, enough(n, D))
end
function enough(n, D)
    n >= D || throw(ArgumentError("A jet of an equation of order $D needs order at least $D, got $n."))
    return Int(n)
end

function make_workspace(problem::P, rhs::Traced, ::Type{T}, n::Int) where {N, D, P <: Problem{N, D}, T}
    S = scalartype(T)
    buf = Buffers{T, S}(rhs.tape, n)
    res = shaped(problem, buf.jets)
    return TapeWorkspace{T, S, P, typeof(res)}(problem, buf, Listed(rhs.tape), Ref(false), Neighbourhood{T, S}(max(N, D)), res)
end
function Buffers{T, S}(@nospecialize(tape::Tape), n::Int) where {T, S}
    N, D = Tuple(shape(tape))::NTuple{2, Int}
    m = length(tape)
    stride = table_stride(T, n)
    rising = S[inverse_rising(S, k, D) for k in 0:(n - D)]
    inv_k = S[inv(one(S) * k) for k in 1:max(1, n - D)]
    acc = T <: MachineNumber ? fill(zero(T), stride, m) : Matrix{T}(undef, 0, 0)
    live = T <: MachineNumber ? live_columns(tape, n) : NTuple{2, Int}[]
    return Buffers{T, S}(
        n, stride, fill(zero(T), stride, m), acc, Bound{T}(tape), rising, inv_k,
        zeros(T, D, N), zeros(Int, D, N), [zeros(T, n + 1) for _ in 1:N], live
    )
end
function live_columns(@nospecialize(tape::Tape), n::Int)
    N, D = Tuple(shape(tape))::NTuple{2, Int}
    plan = analyze_tape(tape_lists(operations(tape), outputs(tape))..., N)
    return [(i, i <= N ? n : min(plan.deg[i], n - D)) for i in 1:length(tape) if i <= N || plan.needs_col[i]]
end
order(ws::TapeWorkspace) = ws.buffers.order

# Straight-line code over the tape: one call per node, with its operands constant.
# Short/medium tapes inline `start!`; long tapes call shared kernels compiled
# once per operation and number type.
const INLINED_START_NODES = 16

Base.@constprop :none @noinline start_call!(op, i, x, b, p, tape) = @inbounds start!(op, i, x, b, p, tape)
Base.@constprop :none @noinline finish_call!(op, i, b) = finish!(op, i, b)
Base.@constprop :none @noinline step_call(op, i, x, b, k) = step(op, i, x, b, k)

@generated function start_all!(tape::Tape{N, D, Ops}, x, b, p) where {N, D, Ops}
    placed = eltype(x) === Float64 && D <= 2 && all(is_fast_start_op, Ops) # then this is the fallback of `place_and_start_fast!`
    f = !placed && length(Ops) <= INLINED_START_NODES && eltype(x) <: MachineNumber ? start! : start_call!
    pad = table_pad(eltype(x))
    calls = [
        op isa Component ? nothing : :(@inbounds x[$(pad + 1), $i] = $f($op, $i, x, b, p, tape))
            for (i, op) in enumerate(Ops)
    ]
    filter!(!isnothing, calls)
    return Expr(:block, Expr(:meta, :inline), calls..., nothing)
end
@generated function finish_all!(::Tape{N, D, Ops}, x, b) where {N, D, Ops}
    calls = [:(finish!($op, $i, b)) for (i, op) in enumerate(Ops) if op isa Chain]
    isempty(calls) && return Expr(:block, Expr(:meta, :inline), nothing)
    return Expr(:block, Expr(:meta, :inline), calls..., nothing)
end

function start_all!(tape::Listed, x, b, p)
    pad = table_pad(eltype(x))
    for (i, op) in enumerate(tape.ops)
        x[pad + 1, i] = start_call!(op, i, x, b, p, tape.tape)
    end
    return
end
function finish_all!(tape::Listed, x, b)
    foreach(((i, op),) -> finish_call!(op, i, b), enumerate(tape.ops))
    return
end
function step_all!(tape::Listed, x, b, k)
    for (i, op) in enumerate(tape.ops)
        op isa Component || (x[k + 1, i] = step_call(op, i, x, b, k))
    end
    return
end

"""
Binary exponents by which the unit of a component may be too small. A product of
`m` factors is off by `m` times as much, so this is a 64th of the range of the
type, enough for right-hand sides of degree 60.
"""
headroom(::Type{T}) where {T <: Base.IEEEFloat} = max(1, exponent(floatmax(T)) ÷ 64)
headroom(::Type{Complex{T}}) where {T} = headroom(T)
headroom(::Type{T}) where {T <: Number} = 0

"""
    jet!(ws, centre, state, scale)

The jet of the solution through a germ, computed in `ws`: the coefficients `U_k`
of `u(centre + scale t) = Σ U_k t^k` up to the order of the workspace. Returns a
`Series` for an [`ODE`](@ref) and an `SVector` of `Series` for a
[`System`](@ref). They live in the workspace and are overwritten by the next
call. [`jet`](@ref) returns fresh ones.

- `state` is `u` or `(u, u′, …, u⁽ᵈ⁻¹⁾)` for an ODE of order `d`, the vector
  `u⃗` for a system, or a [`TaylorState`](@ref).
- `scale` is a nonzero real number, best chosen near the distance to the nearest
  singularity.

Coefficient `k + d` follows from coefficient `k` of every operation of the
right-hand side, computed from lower ones, so a jet costs `O(n²)`. [`cost`](@ref)
gives the exact number of operations. For bits types nothing is allocated.

The result is the unique formal power series solution (Lean
`Jets.Tape.jet_solves`, `Jets.Tape.solves_unique`). It is computed in the
variable `t` from the start, with every intermediate series held at size one by
exact powers of two (Lean `Jets.Tape.jet_inUnits`), so it overflows only if a
coefficient `U_k` itself does, which throws [`JetOverflow`](@ref). Rescaling the
equation and the germ gives the same coefficients (Lean
`Jets.Tape.inVariable_covariant`), to the last bit for powers of two.

In machine numbers the sums of the recurrence are accumulated in another order,
by code compiled for the equation at the first call, which takes a second or
two. In exact arithmetic that gives the same result, and in floating point the
bits of [`jet`](@ref). `src/jets/push.jl` says what is proved and what is tested.

Seam: this layer knows nothing of germs and charts. A `Germ` supplies `centre`
and `state`, a `Chart` supplies `scale` and keeps the result.

```jldoctest
julia> ws = JetWorkspace(ODE((z, u, du) -> 6u^2; order = 2), Float64, 10)
JetWorkspace{Float64}(order 10) for ODE of order 2: u″ = 6*u^2

julia> U = jet!(ws, 0.0, (1.0, 2.0), 0.5)           # u = 1/(1 - z)²
1.0 + t + 0.75t² + 0.5t³ + 0.3125t⁴ + 0.1875t⁵ + 0.109375t⁶ + 0.0625t⁷ + 0.0351562t⁸ + 0.0195312t⁹ + 0.0107422t¹⁰ + O(t¹¹)

julia> U[3] ≈ 4 * 0.5^3
true
```
"""
function jet!(ws::TapeWorkspace{Float64, Float64}, centre::Float64, state, scale::Float64)
    w, tape, u = ws.buffers, ws.problem.rhs.tape, float_tuple(state)
    if !isnothing(u) && ws.checked[] && covers(ws.audited, centre, u, state isa TaylorState, scale) &&
            jet_try_fast!(w.table, w.bound, w.rising, w.stride, w.order, ws.result, tape, centre, u, state isa TaylorState, scale) &&
            entries_certified(w)
        return ws.result
    end
    return jet_general!(ws, centre, state, scale)
end
# The forms of a state that the fast path takes, as a tuple.
@inline float_tuple(u::Float64) = (u,)
@inline float_tuple(u::NTuple{M, Float64}) where {M} = u
@inline float_tuple(u::SVector{M, Float64}) where {M} = Tuple(u)
@inline float_tuple(u::TaylorState) = float_tuple(u.coefficients)
@inline float_tuple(u) = nothing

function jet!(ws::TapeWorkspace{T, S}, centre::Number, state, scale::Number) where {T <: MachineNumber, S}
    return jet_general!(ws, centre, state, scale)
end

@noinline function jet_general!(ws::TapeWorkspace{T, S}, centre::Number, state, scale::Number) where {T <: MachineNumber, S}
    w, tape = ws.buffers, ws.problem.rhs.tape
    p = locate(w, tape, centre, scale)
    u, scaled = initial_values(T, state, shape(tape)), state isa TaylorState
    failure = try
        place_and_balance!(w, tape, u, scaled, p)
        gains = rates(w, shape(tape), outputs(tape), p)
        run!(w, tape, gains)
        certified(w, outputs(tape), gains) && output_fast!(w, ws.result) ? nothing : RangeLost()
    catch err
        err isa AnalysisError ? err : rethrow()
    end
    failure === nothing || repeat_in_bigfloat!(w, tape, failure, p, u, scaled)
    ws.checked[] && covers(ws.audited, p.centre, u, scaled, shift(p.mantissa, p.exponent)) || audit!(ws, p, u, scaled)
    return ws.result
end

"Whether the sums of the last jet had only normal terms; see `entry_range`."
@inline function certified(w::Buffers{T}, outs, gains) where {T <: MachineNumber}
    units, least = w.bound.units, @inbounds w.rising[end]
    r = gain_range(T)
    for c in eachindex(gains)
        g = gains[c]
        @inbounds units[outs[c]] == NO_BINADE || (within(g, r) & within(g * least, r)) || return false
    end
    return entries_certified(w)
end
certified(::Buffers{T}, outs, gains) where {T <: Union{Float16, ComplexF16}} = false
@inline function entries_certified(w::Buffers{T}) where {T}
    x, pad, n = w.table, table_pad(T), entry_range(T)
    for (col, last) in w.live
        column_within(x, col, pad + 1, pad + 1 + last, n) || return false
    end
    return true
end
@inline function column_within(x::Matrix{T}, col::Int, from::Int, to::Int, r::Int) where {T}
    fine = true
    @inbounds @simd for k in from:to
        y = x[k, col]
        fine &= iszero(y) | within(y, r)
    end
    return fine
end

"""
The jet once more in `BigFloat`, by the recurrence as it is specified. Its
exponents hold `u^64 v^63` for `u = 1/v = 2`, and any other intermediate quantity up
to `2^(2^62)`. Beyond that MPFR raises a flag, which is an error here, so no zero
and no infinity goes unnoticed. The coefficients are rounded once, to `T`.

The precision is that of `BigFloat` in the calling task, 256 bits by default.
Error messages of the first attempt are kept, as they show numbers of type `T`.
"""
@noinline function repeat_in_bigfloat!(w::Buffers{T, S}, @nospecialize(tape::Tape), failure::AnalysisError, p::Point{T, S}, u, scaled::Bool) where {T, S}
    B = T <: Complex ? Complex{BigFloat} : BigFloat
    coefficients = in_bigfloat(T, failure) do
        x, ops = Buffers{B, BigFloat}(tape, w.order), Listed(tape)
        q = locate(x, tape, B(p.centre), ldexp(BigFloat(p.mantissa), p.exponent))
        set_lead!(x, shape(ops), B[v for v in u], scaled, q)
        balance!(x, ops, q)
        run!(x, ops, rates(x, shape(ops), outputs(ops), q))
        [x.table[k, c] for k in 1:(w.order + 1), c in eachindex(w.jets)]
    end
    for c in eachindex(w.jets)
        jet = w.jets[c]
        map!(T, jet, view(coefficients, :, c))
        all(is_finite, jet) || (failure isa JetOverflow ? throw(failure) : overflowed(jet, p))
    end
    return
end

"""
Run a computation in `BigFloat` that failed in `T`, and make sure that no exponent
left the range of `BigFloat` either.
"""
function in_bigfloat(compute, ::Type{T}, failure::AnalysisError) where {T}
    precision(BigFloat) >= 2 * precision(scalartype(T)) + 10 ||
        throw(JetOverflow("an intermediate quantity leaves the range of $T, and `BigFloat` is set to only $(precision(BigFloat)) bits: that range"))
    ccall((:mpfr_clear_flags, Base.MPFR.libmpfr), Cvoid, ())
    result = try
        compute()
    catch err
        err isa AnalysisError || rethrow()
        throw(failure isa RangeLost ? err : failure)
    end
    left = ccall((:mpfr_underflow_p, Base.MPFR.libmpfr), Cint, ()) != 0 || ccall((:mpfr_overflow_p, Base.MPFR.libmpfr), Cint, ()) != 0
    left && throw(failure isa JetOverflow ? failure : JetOverflow("an intermediate quantity"))
    return result
end

function jet!(ws::TapeWorkspace, centre::Number, state, scale::Number)
    w, tape = ws.buffers, ws.problem.rhs.tape
    p = locate(w, tape, centre, scale)
    follow!(w, ws.listed, ws.problem, p, initial_values(eltype(w.table), state, shape(tape)), state isa TaylorState)
    return ws.result
end

# The steps of `jet!`, with the operations walked one by one. That gives the same
# bits. Code for the equation itself takes a second to compile, and a single walk
# takes microseconds. So nothing here depends on the types of the tape and the
# problem.
@noinline function follow!(w::Buffers{T}, ops::Listed, @nospecialize(problem::Problem), p, u, scaled::Bool) where {T}
    failure = T <: MachineNumber ? attempt!(w, ops, p, u, scaled) : (walk!(w, ops, p, u, scaled) || overflowed(w, p); nothing)
    failure === nothing || repeat_in_bigfloat!(w, ops.tape, failure, p, u, scaled)
    audit(w, ops, problem, p, collect(T, u), scaled)
    return
end
function attempt!(w::Buffers, ops::Listed, p, u, scaled)
    return try
        walk!(w, ops, p, u, scaled) ? nothing : RangeLost()
    catch err
        err isa AnalysisError ? err : rethrow()
    end
end
"Whether all went well. The table keeps the values of order 0."
function walk!(w::Buffers{T}, ops::Listed, p, u, scaled) where {T}
    s = shape(ops)
    set_lead!(w, s, u, scaled, p)
    balance!(w, ops, p)
    gains = rates(w, s, outputs(ops), p)
    run!(w, ops, gains)
    return (!(T <: MachineNumber) || certified(w, outputs(ops), gains)) && output!(w, s)
end

@inline function locate(::Buffers{Float64, Float64}, @nospecialize(tape::Tape), centre::Float64, scale::Float64)
    check_germ(centre, scale)
    e, m, ok = split_normal(scale)
    ok || return locate_slow(centre, scale)
    return Point{Float64, Float64}(centre, m, e)
end
@noinline function locate_slow(c::Float64, R::Float64)
    e = binade(R)
    return Point{Float64, Float64}(c, shift(R, -e), e)
end
@inline function locate(::Buffers{T, S}, @nospecialize(tape::Tape), centre, scale) where {T, S}
    c, R = convert(T, centre), convert(S, scale)
    check_germ(c, R)
    e = binade(R)
    return Point{T, S}(c, shift(R, -e), e)
end
@inline function check_germ(c, R)
    (is_finite(c) & is_finite(R) & !iszero(R)) || bad_germ(c, R)
    return nothing
end
@noinline function bad_germ(c, R)
    is_finite(c) || throw(ArgumentError("The centre $c is not finite."))
    return throw(ArgumentError("The scale must be finite and nonzero, got $R."))
end

"""
The initial values in the number type `T`: a tuple where the compiler knows their
number, and otherwise a vector.
"""
@inline function initial_values(::Type{T}, state, s::Shape) where {T}
    u, M = entries(state), max(components(s), lowest(s)) # one of the two is 1
    length(u) == M || wrong_state(length(u), M)
    return all_finite(ntuple(i -> convert(T, (@inbounds u[i]))::T, Val(M)))
end
function initial_values(::Type{T}, state, s::NTuple{2, Int}) where {T}
    length(entries(state)) == max(s...) || wrong_state(length(entries(state)), max(s...))
    return all_finite(T[x for x in entries(state)])
end
@inline all_finite(u) = all(is_finite, u) ? u : not_finite(u)
@noinline not_finite(u) = throw(ArgumentError("The initial values $u are not finite."))
@noinline wrong_state(n, m) = throw(DimensionMismatch("The state has $n entries but the problem needs $m."))

# Fast register-based placement + first sweep of `balance!` for compiled machine
# tapes: avoids writing and reading back `w.lead` / `w.lead_binade` unless
# `raise_units!` actually triggers a second sweep (cold path).
@inline function place_and_balance!(w::Buffers{Float64, Float64}, tape::Tape{N, D}, u::NTuple{M, Float64}, scaled::Bool, p::Point{Float64, Float64}) where {N, D, M}
    place_and_start_fast!(w.table, w.bound, tape, u, scaled, p) || rebalance!(w, tape, u, scaled, p)
    return nothing
end
@inline function place_and_balance!(w::Buffers{T, S}, tape::Tape{N, D}, u::NTuple{M, T}, scaled::Bool, p::Point{T, S}) where {N, D, M, T <: MachineNumber, S}
    pad = table_pad(T)
    if N == 1 && D == 1
        v0 = @inbounds u[1]
        e0 = binade(v0)
        @inbounds w.bound.units[1] = e0
        @inbounds w.table[pad + 1, 1] = e0 == NO_BINADE ? v0 : shift(v0, -e0)
    elseif N == 1 && D == 2
        v0 = @inbounds u[1]
        e0 = binade(v0)
        m0 = e0 == NO_BINADE ? v0 : shift(v0, -e0)
        v1 = @inbounds u[2]
        e1 = binade(v1)
        m1 = e1 == NO_BINADE ? v1 : (scaled ? shift(v1, -e1) : shift(v1, -e1) * p.mantissa)
        e1s = (e1 == NO_BINADE || scaled) ? e1 : e1 + p.exponent
        eu = max(e0, e1s)
        @inbounds w.bound.units[1] = eu
        @inbounds w.table[pad + 1, 1] = shift_exactly(m0, e0 - eu)
        @inbounds w.table[pad + 2, 1] = shift_exactly(m1, e1s - eu)
    elseif N == 1
        s = shape(tape)
        set_lead!(w, s, u, scaled, p)
        first_units!(w, s)
        place_lead!(w, s)
    else
        # First-order system of N components (D == 1)
        @inbounds for c in 1:N
            v = u[c]
            e = binade(v)
            w.bound.units[c] = e
            w.table[pad + 1, c] = e == NO_BINADE ? v : shift(v, -e)
        end
    end
    start_all!(tape, w.table, w.bound, p)
    if needs_raise(w, shape(tape), outputs(tape), p)
        rebalance!(w, tape, u, scaled, p)
    else
        finish_all!(tape, w.table, w.bound)
    end
    return nothing
end

@inline function needs_raise(w::Buffers{T}, s::Shape{N, D}, outs, p::Point) where {N, D, T}
    units, slack = w.bound.units, headroom(T)
    slack == 0 && return false
    @inbounds for c in 1:N
        needs_unit(units[outs[c]], units[c], D * p.exponent, slack) && return true
    end
    return false
end

# Whether the next coefficients of a component are too large for its unit. Not if its right-hand side is zero.
@inline needs_unit(out::Int, own::Int, e::Int, slack::Int) = out != NO_BINADE && out + e > own + slack

@noinline function rebalance!(w::Buffers, tape::Tape, u, scaled::Bool, p::Point)
    s = shape(tape)
    set_lead!(w, s, u, scaled, p)
    return balance!(w, tape, p)
end

# Turn the initial values into mantissas and binades of Taylor coefficients.
function set_lead!(w::Buffers{T, S}, s, u, scaled::Bool, p::Point) where {T, S}
    factor = one(S) # R^{j-1} / (j-1)!, without its power of two
    @inbounds for j in 1:lowest(s)
        if j > 1 && !scaled
            factor *= p.mantissa
            j > 2 && (factor /= j - 1)
        end
        for c in 1:components(s)
            v = u[max(j, c)]
            e = binade(v)
            if e == NO_BINADE
                w.lead[j, c] = v
            else
                w.lead[j, c] = kept(shift(v, -e) * factor, v)
                scaled || (e += (j - 1) * p.exponent)
            end
            w.lead_binade[j, c] = e
        end
    end
    return
end

# Choose the unit of each component from its first D + 1 coefficients, and with it
# all other units. A component that starts at zero gets its unit from its
# derivative, which may take one sweep per component.
function balance!(w::Buffers, tape, p::Point)
    s = shape(tape)
    first_units!(w, s)
    for sweep in 0:components(s)
        place_lead!(w, s)
        start_all!(tape, w.table, w.bound, p)
        sweep == components(s) && break # the units must not change after the last sweep
        raise_units!(w, s, outputs(tape), p) || break
    end
    return finish_all!(tape, w.table, w.bound)
end
function first_units!(w::Buffers, s)
    @inbounds for c in 1:components(s)
        e = NO_BINADE
        for j in 1:lowest(s)
            e = max(e, w.lead_binade[j, c])
        end
        w.bound.units[c] = e
    end
    return
end
function place_lead!(w::Buffers{T}, s) where {T}
    pad = table_pad(T)
    @inbounds for c in 1:components(s), j in 1:lowest(s)
        w.table[pad + j, c] = shift_exactly(w.lead[j, c], w.lead_binade[j, c] - w.bound.units[c])
    end
    return
end
function raise_units!(w::Buffers{T}, s, outs, p::Point) where {T}
    units, slack, raised = w.bound.units, headroom(T), false
    slack == 0 && return false
    @inbounds for c in 1:components(s)
        if needs_unit(units[outs[c]], units[c], lowest(s) * p.exponent, slack)
            units[c] = units[outs[c]] + lowest(s) * p.exponent
            raised = true
        end
    end
    return raised
end

# --- Order sweep (`run!`) --------------------------------------------------

@inline function run!(w::Buffers{T}, tape::Tape, gains) where {T <: MachineNumber}
    return run_machine!(tape, w.table, w.acc, w.bound, gains, w.rising, w.inv_k, w.stride, w.order)
end

function run!(w::Buffers{T}, tape::Listed, gains) where {T <: MachineNumber}
    s, outs = shape(tape), outputs(tape)
    return run_listed_push!(
        tape.ops, outs, tape.plan, w.table, w.acc, w.bound,
        gains, w.rising, w.inv_k, w.stride, w.order, s[1], s[2]
    )
end

function run!(w::Buffers, tape::Listed, gains)
    b, x, rising = w.bound, w.table, w.rising
    s, outs = shape(tape), outputs(tape)
    advance!(x, outs, gains, rising, 0, s)
    for k in 1:(w.order - lowest(s))
        step_all!(tape, x, b, k)
        advance!(x, outs, gains, rising, k, s)
    end
    return
end

"`R^D` in the units of each component and of its right-hand side."
@inline function rates(w::Buffers, s, outs, p::Point)
    m, units = repeated_product(p.mantissa, lowest(s)), w.bound.units
    return for_each_component(c -> shift(m, lowest(s) * p.exponent + (@inbounds units[outs[c]]) - (@inbounds units[c])), s)
end
@inline for_each_component(f::F, ::Shape{N}) where {F, N} = ntuple(f, Val(N))
for_each_component(f::F, s::NTuple{2, Int}) where {F} = map(f, 1:components(s))
@inline function repeated_product(x, n)
    n == 1 && return x
    n == 2 && return x * x
    y = x
    for _ in 2:n
        y *= x
    end
    return y
end

# U_{k+D} = R^D F_k / ((k+1)⋯(k+D)). Lean: `Jets.Tape.stateCoeff`.
@inline function advance!(x, outs, gains, rising, k, s)
    D = lowest(s)
    @inbounds for c in 1:components(s)
        x[k + D + 1, c] = x[k + 1, outs[c]] * (gains[c] * rising[k + 1])
    end
    return
end

# --- Output restoration ----------------------------------------------------

# Both return whether every coefficient is finite.
@inline output_fast!(w::Buffers, res::Series) = restore_component!(res.coefficients, w, 1)
@inline output_fast!(w::Buffers, res::SVector{N}) where {N} = all(c -> restore_component!(res[c].coefficients, w, c), ntuple(identity, Val(N)))
output!(w::Buffers, s) = all(c -> restore_component!(w.jets[c], w, c), 1:components(s))
@inline restore_component!(u, w::Buffers{Float64}, c::Int) = restore_fast!(u, w.table, c, w.stride, w.order, (@inbounds w.bound.units[c]))
@inline restore_component!(u, w::Buffers{T}, c::Int) where {T} = restore!(u, padded_col(w.table, table_pad(T), c, w.order), (@inbounds w.bound.units[c]))

"`u ← x 2^e`. Returns whether every entry is finite."
@inline function restore!(u::AbstractVector{T}, x, e::Int) where {T <: MachineNumber}
    s = zero(scalartype(T)) # stays zero until something is not finite
    f = shift(one(scalartype(T)), e)
    if isfinite(f) && !issubnormal(f) && !iszero(f)
        @inbounds @simd for k in eachindex(u)
            y = x[k] * f
            u[k] = y
            s += zero_if_finite(y)
        end
    else
        for k in eachindex(u)
            u[k] = shift(x[k], e)
            s += zero_if_finite(u[k])
        end
    end
    return iszero(s)
end
@inline restore!(u, x, e::Int) = all(is_finite, copyto!(u, x))
@inline zero_if_finite(x::Real) = x - x
@inline zero_if_finite(z::Complex) = zero_if_finite(real(z)) + zero_if_finite(imag(z))
shaped(@nospecialize(problem::ODE), jets) = Series(jets[1])
shaped(@nospecialize(problem::System{N}), jets) where {N} = SVector(ntuple(c -> Series(jets[c]), Val(N)))

overflowed(w::Buffers, p) = foreach(u -> all(is_finite, u) || overflowed(u, p), w.jets)
@noinline function overflowed(u, p)
    k = findfirst(!is_finite, u) - 1
    return throw(JetOverflow("coefficient $k of the jet at z = $(p.centre) with scale $(p.mantissa * exp2(p.exponent)) is not representable"))
end

"""
    jet(problem, centre, state, scale, n)

The jet of order `n` as fresh `Series`; see [`jet!`](@ref). The coefficient type
is the promotion of the types of the arguments, made a field: integers become
`Float64`, rationals stay exact.

This is for a single jet: it starts fast, as no code is compiled for the
equation. For many jets of one equation in machine numbers, a
[`JetWorkspace`](@ref) and [`jet!`](@ref) are more than a hundred times faster.

```jldoctest
julia> tangent = ODE((z, u) -> 1 + u^2; order = 1)
ODE of order 1: u′ = u^2 + 1

julia> jet(tangent, 0 // 1, 0 // 1, 1 // 1, 5)
t + (1//3)t³ + (2//15)t⁵ + O(t⁶)
```
"""
function jet(@nospecialize(problem::Problem), centre::Number, state, scale::Number, n::Integer)
    T = fieldtype_of(promote_type(typeof(centre), typeof(scale), map(typeof, Tuple(entries(state)))...))
    return single_jet(problem, problem.rhs, T, centre, state, scale, enough(n, order(problem)))
end
single_jet(@nospecialize(problem), @nospecialize(rhs), ::Type{T}, centre, state, scale, n) where {T} =
    jet!(make_workspace(problem, rhs, T, n), centre, state, scale)
function single_jet(@nospecialize(problem), @nospecialize(rhs::Traced), ::Type{T}, centre, state, scale, n) where {T}
    S = scalartype(T)
    u, scaled = initial_values(T, state, Tuple(shape(rhs.tape))), state isa TaylorState
    w = Buffers{T, S}(rhs.tape, n)
    follow!(w, Listed(rhs.tape), problem, locate(w, rhs.tape, centre, scale), u, scaled)
    return shaped(problem, w.jets)
end
