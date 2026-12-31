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

# The part of a workspace that does not depend on the equation, so that the code
# that works on it is compiled once per number type.
struct Buffers{T, S}
    order::Int
    stride::Int
    table::Matrix{T}            # one column per node (padded for Float64); columns 1:N hold the solution
    acc::Matrix{T}              # PUSH accumulators for buffer-backed convolutions
    bound::Bound{T, S}
    rising::Vector{S}           # 1 / ((k+1)⋯(k+D)) at index k + 1
    inv_k::Vector{S}            # 1 / k at index k
    lead::Matrix{T}             # mantissas of the initial coefficients (j, component) …
    lead_binade::Matrix{Int}    # … and their binary exponents
    jets::Vector{Vector{T}}
end

struct TapeWorkspace{T, S, P <: Problem, R} <: JetWorkspace{T}
    problem::P
    buffers::Buffers{T, S}
    checked::Base.RefValue{Bool}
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
    return TapeWorkspace{T, S, P, typeof(res)}(problem, buf, Ref(false), res)
end
function inv_rising(::Type{S}, k::Int, D::Int) where {S}
    p = one(S)
    for l in 1:D
        p *= k + l
    end
    if S <: AbstractFloat && !isfinite(p)
        return inv_rising_exact(S, k, D)
    end
    return inv(p)
end
@noinline function inv_rising_exact(::Type{S}, k::Int, D::Int) where {S <: AbstractFloat}
    p = big(1)
    for l in 1:D
        p *= k + l
    end
    return convert(S, inv(Rational{BigInt}(p)))
end

function Buffers{T, S}(@nospecialize(tape::Tape), n::Int) where {T, S}
    N, D = Tuple(shape(tape))::NTuple{2, Int}
    m = length(tape)
    stride = table_stride(T, n)
    rising = S[inv_rising(S, k, D) for k in 0:(n - D)]
    inv_k = S[inv(one(S) * k) for k in 1:max(1, n - D)]
    acc = T <: MachineNumber ? fill(zero(T), stride, m) : Matrix{T}(undef, 0, 0)
    return Buffers{T, S}(
        n, stride, fill(zero(T), stride, m), acc, Bound{T}(tape), rising, inv_k,
        zeros(T, D, N), zeros(Int, D, N), [zeros(T, n + 1) for _ in 1:N]
    )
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

# For numbers that are slow by themselves, and for a single jet, the operations
# are walked as a list. Nothing is compiled anew for an equation then.
struct Listed
    ops::Vector{Operation}
    outputs::Vector{Int}
    shape::NTuple{2, Int}
    tape::Tape
    plan::TapePlan
end
function Listed(@nospecialize(tape::Tape))
    ops = collect(Operation, operations(tape))
    outs = collect(Int, outputs(tape))
    s = Tuple(shape(tape))::NTuple{2, Int}
    return Listed(ops, outs, s, tape, analyze_tape(ops, outs, s[1]))
end
shape(tape::Listed) = tape.shape
outputs(tape::Listed) = tape.outputs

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
# The type of `op` is known only at run time. Storing on the far side of the call saves a box for each coefficient.
@noinline step_store!(op, i, x, b::Ref, k) = (x[k + 1, i] = step_call(op, i, x, b[], k); nothing)
function step_all!(tape::Listed, x, b, k)
    bounds = Ref(b)
    for (i, op) in enumerate(tape.ops)
        op isa Component || step_store!(op, i, x, bounds, k)
    end
    return
end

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

This layer knows nothing of germs and charts: the caller supplies `centre`,
`state` and `scale`, and keeps the result.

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
    if !isnothing(u) && ws.checked[] &&
            jet_try_fast!(w.table, w.bound, w.rising, w.stride, w.order, ws.result, tape, centre, u, state isa TaylorState, scale)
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
    u = initial_values(T, state, shape(tape))
    place_and_balance!(w, tape, u, state isa TaylorState, p)
    ws.checked[] || check_first_germ!(ws, p, state)
    run!(w, tape, p)
    output_fast!(w, ws.result, p)
    return ws.result
end

function jet!(ws::TapeWorkspace, centre::Number, state, scale::Number)
    w, tape = ws.buffers, ws.problem.rhs.tape
    p = locate(w, tape, centre, scale)
    set_lead!(w, shape(tape), initial_values(eltype(w.table), state, shape(tape)), state isa TaylorState, p)
    follow!(w, tape, p, ws, state)
    output!(w, shape(tape), p)
    return ws.result
end

@noinline function follow!(w::Buffers, @nospecialize(tape::Tape), p, @nospecialize(ws), state)
    ops = Listed(tape)
    balance!(w, ops, p)
    ws.checked[] || check_first_germ!(ws, p, state)
    return run!(w, ops, p)
end

@noinline function check_first_germ!(ws, p, state)
    w, tape = ws.buffers, ws.problem.rhs.tape
    u = initial_values(eltype(w.table), state, Tuple(shape(tape)))
    ws.checked[] = check_trace!(w, Listed(tape), ws.problem, p, u, state isa TaylorState)
    return
end

@inline function locate(::Buffers{Float64, Float64}, @nospecialize(tape::Tape), centre::Float64, scale::Float64)
    check_germ(centre, scale)
    e, m, ok = split_normal(scale)
    ok || return locate_slow(centre, scale)
    return JetPoint{Float64, Float64}(centre, m, e)
end
@noinline function locate_slow(c::Float64, R::Float64)
    e = binade(R)
    return JetPoint{Float64, Float64}(c, shift(R, -e), e)
end
@inline function locate(::Buffers{T, S}, @nospecialize(tape::Tape), centre, scale) where {T, S}
    c, R = convert(T, centre), convert(S, scale)
    check_germ(c, R)
    e = binade(R)
    return JetPoint{T, S}(c, shift(R, -e), e)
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
@inline function place_and_balance!(w::Buffers{Float64, Float64}, tape::Tape{N, D}, u::NTuple{M, Float64}, scaled::Bool, p::JetPoint{Float64, Float64}) where {N, D, M}
    place_and_start_fast!(w.table, w.bound, tape, u, scaled, p) || rebalance!(w, tape, u, scaled, p)
    return nothing
end
@inline function place_and_balance!(w::Buffers{T, S}, tape::Tape{N, D}, u::NTuple{M, T}, scaled::Bool, p::JetPoint{T, S}) where {N, D, M, T <: MachineNumber, S}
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
        e1s = (e1 == NO_BINADE || scaled) ? e1 : unit_add(e1, p.exponent)
        eu = max(e0, e1s)
        @inbounds w.bound.units[1] = eu
        @inbounds w.table[pad + 1, 1] = e0 == NO_BINADE ? m0 : shift(m0, e0 - eu)
        @inbounds w.table[pad + 2, 1] = e1s == NO_BINADE ? m1 : shift(m1, e1s - eu)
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

@inline function target_unit(w::Buffers{T}, c::Int, out_c::Int, D::Int, p::JetPoint) where {T}
    pad = table_pad(T)
    u_out = @inbounds w.bound.units[out_c]
    u_out == NO_BINADE && return NO_BINADE
    f0 = @inbounds w.table[pad + 1, out_c]
    ef = binade(f0)
    if ef == NO_BINADE
        (@inbounds w.bound.units[c]) == NO_BINADE || return NO_BINADE
        return unit_add(u_out, D * p.exponent)
    end
    return unit_add(unit_add(u_out, ef), D * p.exponent)
end

@inline function needs_raise(w::Buffers{T}, s, outs, p::JetPoint) where {T}
    units, slack = w.bound.units, headroom(T)
    slack == 0 && return false
    D = lowest(s)
    @inbounds for c in 1:components(s)
        e = target_unit(w, c, outs[c], D, p)
        e != NO_BINADE && e > units[c] + slack && return true
    end
    return false
end

@noinline function rebalance!(w::Buffers, tape::Tape, u, scaled::Bool, p::JetPoint)
    s = shape(tape)
    set_lead!(w, s, u, scaled, p)
    return balance!(w, tape, p)
end

# Turn the initial values into mantissas and binades of Taylor coefficients.
function set_lead!(w::Buffers{T, S}, s, u, scaled::Bool, p::JetPoint) where {T, S}
    factor = one(S) # R^{j-1} / (j-1)!, with binary exponent `fe`
    fe = 0
    @inbounds for j in 1:lowest(s)
        if j > 1 && !scaled
            factor *= p.mantissa
            j > 2 && (factor /= j - 1)
            rf = binade(factor)
            if rf != 0 && rf != NO_BINADE
                factor = shift(factor, -rf)
                fe += rf
            end
        end
        for c in 1:components(s)
            v = u[max(j, c)]
            e = binade(v)
            if e == NO_BINADE
                w.lead[j, c] = v
            else
                w.lead[j, c] = shift(v, -e) * factor
                scaled || (e = unit_add(e, (j - 1) * p.exponent + fe))
            end
            w.lead_binade[j, c] = e
        end
    end
    return
end

@inline function unit_gap(units::Vector{Int}, out_c::Int, c::Int, D::Int, p::JetPoint)
    uo, uc = (@inbounds units[out_c]), (@inbounds units[c])
    (uo == NO_BINADE || uc == NO_BINADE) && return 0
    return uo + D * p.exponent - uc
end

# Choose the unit of each component from its first D + 1 coefficients, and with it
# all other units. A component that starts at zero gets its unit from its
# derivative, which may take one sweep per component.
function balance!(w::Buffers{T}, tape, p::JetPoint) where {T}
    s = shape(tape)
    N, D = components(s), lowest(s)
    outs = outputs(tape)
    first_units!(w, s)
    place_lead!(w, s)
    start_all!(tape, w.table, w.bound, p)
    if needs_raise(w, s, outs, p)
        balance_raise!(w, tape, s, outs, N, D, p)
    end
    return finish_all!(tape, w.table, w.bound)
end
@noinline function balance_raise!(w::Buffers{T}, tape, s, outs, N::Int, D::Int, p::JetPoint) where {T}
    units, slack = w.bound.units, headroom(T)
    pad = table_pad(T)
    max_exp = T <: MachineNumber ? exponent(floatmax(scalartype(T))) : 0
    max_drop = max(0, max_exp - 12)
    old_u = Vector{Int}(undef, N)
    old_gap = Vector{Int}(undef, N)
    old_nz = Vector{Bool}(undef, N)
    raised_mask = Vector{Bool}(undef, N)
    for sweep in 1:N
        any_raised = false
        @inbounds for c in 1:N
            old_u[c] = units[c]
            old_gap[c] = unit_gap(units, outs[c], c, D, p)
            old_nz[c] = !iszero(w.table[pad + 1, outs[c]])
            raised_mask[c] = false
            e = target_unit(w, c, outs[c], D, p)
            if e != NO_BINADE && e > units[c] + slack
                if units[c] != NO_BINADE
                    # Never flush any nonzero initial condition of component c into underflow.
                    min_lb = typemax(Int)
                    for j in 1:D
                        lb = w.lead_binade[j, c]
                        lb != NO_BINADE && (min_lb = min(min_lb, lb))
                    end
                    if min_lb != typemax(Int) && e - min_lb > max_drop
                        e = min_lb + max_drop
                    end
                end
                if e > units[c] + slack
                    units[c] = e
                    raised_mask[c] = true
                    any_raised = true
                end
            end
        end
        any_raised || break
        place_lead!(w, s)
        threw = false
        try
            start_all!(tape, w.table, w.bound, p)
        catch err
            if err isa SingularGerm
                threw = true
            else
                rethrow()
            end
        end
        rolled_back = false
        @inbounds for c in 1:N
            raised_mask[c] || continue
            if old_u[c] != NO_BINADE
                new_gap = unit_gap(units, outs[c], c, D, p)
                new_nz = !threw && !iszero(w.table[pad + 1, outs[c]])
                if threw || (old_nz[c] && !new_nz) || new_gap > old_gap[c]
                    units[c] = old_u[c]
                    rolled_back = true
                end
            else
                # Component started at zero (NO_BINADE); if raising it pushed `gains` out of range, use neutral unit 0.
                new_gap = unit_gap(units, outs[c], c, D, p)
                if threw || new_gap > max_exp - 16
                    units[c] = 0
                    rolled_back = true
                end
            end
        end
        if rolled_back
            place_lead!(w, s)
            start_all!(tape, w.table, w.bound, p)
            break
        end
    end
    return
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
        lb = w.lead_binade[j, c]
        w.table[pad + j, c] = lb == NO_BINADE ? w.lead[j, c] : shift(w.lead[j, c], lb - w.bound.units[c])
    end
    return
end

# --- Order sweep (`run!`) --------------------------------------------------

@inline function run!(w::Buffers{T, S}, tape::Tape, p::JetPoint{T, S}) where {T <: MachineNumber, S}
    s, outs = shape(tape), outputs(tape)
    gains = rates(w, s, outs, p)
    return run_machine!(tape, w.table, w.acc, w.bound, gains, w.rising, w.inv_k, w.stride, w.order)
end

function run!(w::Buffers{T, S}, tape::Listed, p::JetPoint{T, S}) where {T <: MachineNumber, S}
    s, outs = shape(tape), outputs(tape)
    gains = rates(w, s, outs, p)
    return run_listed_push!(
        tape.ops, outs, tape.plan, w.table, w.acc, w.bound,
        gains, w.rising, w.inv_k, w.stride, w.order, s[1], s[2]
    )
end

function run!(w::Buffers, tape::Listed, p::JetPoint)
    b, x, rising = w.bound, w.table, w.rising
    s, outs = shape(tape), outputs(tape)
    gains = rates(w, s, outs, p)
    advance!(x, outs, gains, rising, 0, s)
    for k in 1:(w.order - lowest(s))
        step_all!(tape, x, b, k)
        advance!(x, outs, gains, rising, k, s)
    end
    return
end

"`R^D` in the units of each component and of its right-hand side."
@inline function rates(w::Buffers{T, S}, s, outs, p::JetPoint) where {T, S}
    m, units = repeated_product(p.mantissa, lowest(s)), w.bound.units
    return for_each_component(s) do c
        uo = @inbounds units[outs[c]]
        uc = @inbounds units[c]
        (uo == NO_BINADE || uc == NO_BINADE) ? zero(S) : shift(m, lowest(s) * p.exponent + uo - uc)
    end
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

@inline function output_fast!(w::Buffers{Float64, Float64}, res::Series{Float64}, p::JetPoint)
    u = res.coefficients
    restore_fast!(u, w.table, 1, w.stride, w.order, (@inbounds w.bound.units[1])) || overflowed(u, p)
    return nothing
end
@inline function output_fast!(w::Buffers{Float64, Float64}, res::SVector{N, Series{Float64}}, p::JetPoint) where {N}
    @inbounds for c in 1:N
        u = res[c].coefficients
        restore_fast!(u, w.table, c, w.stride, w.order, w.bound.units[c]) || overflowed(u, p)
    end
    return nothing
end
@inline function output_fast!(w::Buffers{T}, res::Series{T}, p::JetPoint) where {T}
    u = res.coefficients
    restore!(u, padded_col(w.table, table_pad(T), 1, w.order), (@inbounds w.bound.units[1])) || overflowed(u, p)
    return nothing
end
@inline function output_fast!(w::Buffers{T}, res::SVector{N, Series{T}}, p::JetPoint) where {N, T}
    pad = table_pad(T)
    @inbounds for c in 1:N
        u = res[c].coefficients
        restore!(u, padded_col(w.table, pad, c, w.order), w.bound.units[c]) || overflowed(u, p)
    end
    return nothing
end

function output!(w::Buffers{Float64, Float64}, s, p::JetPoint)
    @inbounds for c in 1:components(s)
        u = w.jets[c]
        restore_fast!(u, w.table, c, w.stride, w.order, w.bound.units[c]) || overflowed(u, p)
    end
    return
end
function output!(w::Buffers, s, p::JetPoint)
    pad = table_pad(eltype(w.table))
    for c in 1:components(s)
        u = w.jets[c]
        restore!(u, padded_col(w.table, pad, c, w.order), w.bound.units[c]) || overflowed(u, p)
    end
    return
end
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

@noinline function overflowed(u, p)
    k = findfirst(!is_finite, u) - 1
    return throw(JetOverflow("coefficient $k of the jet at z = $(p.centre) with scale $(p.mantissa * exp2(p.exponent)) is not representable"))
end

"""
Compare the tape with the right-hand side itself at the first germ. The tracer
sees every operation on its arguments but not a dispatch on their type, and not
a captured variable that changed since the trace.

The germ alone does not suffice: at `z = 0` nothing is seen of the factor `a` in
`a z + u`. So the two are compared at a second point as well.

The author's formula has no units, so it may overflow or underflow where the
tape does not. Then there is nothing to compare, and the check is repeated at
the next germ.
"""
@noinline function check_trace!(w::Buffers{T}, ops::Listed, @nospecialize(problem::Problem), p::JetPoint, u::Vector{T}, scaled::Bool) where {T}
    in_range(T, w.bound.units) && in_range(T, w.bound.binades) || return false
    v, R = copy(u), shift(p.mantissa, p.exponent)
    if scaled
        for i in 2:size(w.lead, 1), l in 1:(i - 1)
            v[i] = v[i] * l / R
        end
    end
    values = evaluate_rhs(problem, problem.rhs.f, p.centre, Tuple(v))::Tuple
    comparable = all(is_finite, values)
    comparable && compare(w, ops, p, values)
    nearby_ok = compare_nearby!(w, ops, problem, p, v)
    set_lead!(w, shape(ops), u, scaled, p) # back to the germ
    balance!(w, ops, p)
    return comparable && nearby_ok
end

# The second point is off by a fraction of the scale in `z`, and of the unit of
# its component in every initial value. It may be singular or out of the domain
# of a function, which says nothing about the trace. Then another one is tried.
function compare_nearby!(w::Buffers{T, S}, ops::Listed, @nospecialize(problem::Problem), p::JetPoint, v::Vector{T}) where {T, S}
    units, D = w.bound.units[1:length(w.jets)], lowest(shape(ops))
    R = shift(p.mantissa, p.exponent)
    step_z = (S <: AbstractFloat && abs(R) < S(1e-3)) ? one(S) : R
    for θ in (one(S) * 3 / 8, -one(S) * 5 / 16, one(S) / 16, -one(S) / 32)
        dz = θ * (θ == one(S) * 3 / 8 ? step_z : R)
        q = JetPoint{T, S}(p.centre + dz, p.mantissa, p.exponent)
        x = map(eachindex(v)) do i
            c, j = D == 1 ? (i, 0) : (1, i - 1)
            v[i] + shift(one(T) * θ / i, units[c] == NO_BINADE ? 0 : units[c] - j * p.exponent)
        end
        values = try
            set_lead!(w, shape(ops), x, false, q)
            balance!(w, ops, q)
            in_range(T, w.bound.units) || continue
            evaluate_rhs(problem, problem.rhs.f, q.centre, Tuple(x))::Tuple
        catch err
            err isa OutsideDomain ? continue : rethrow()
        end
        all(is_finite, values) || continue
        compare(w, ops, q, values)
        return true
    end
    return false
end
"What a function throws where it has no value."
const OutsideDomain = Union{AnalysisError, DomainError, DivideError, OverflowError, InexactError, ArgumentError}

@noinline function compare(w::Buffers{T}, ops::Listed, p::JetPoint, values::Tuple) where {T}
    b, c, pad = w.bound, p.centre, table_pad(T)
    for l in eachindex(w.jets)
        i = outputs(ops)[l]
        recorded = shift(w.table[pad + 1, i], b.units[i])
        is_finite(recorded) || continue # the jet overflows, which is reported later
        agree(recorded, values[l], magnitude(w, i, recorded)) || throw(
            InconsistentRHS("at z = $c the right-hand side gives $(values[l]) for component $l, but its trace gives $recorded")
        )
    end
    return
end
# Half of the exponent range leaves room for one product of any two values.
in_range(::Type{T}, exponents) where {T <: MachineNumber} =
    all(e -> e == NO_BINADE || abs(e) <= exponent(floatmax(scalartype(T))) ÷ 2, exponents)
in_range(::Type{T}, exponents) where {T <: Number} = true

# The size of the terms that make up node `i`, which its own value may hide by
# cancellation. The value exceeds the unit after a division by a component that
# is small beside its derivative. Types without units have the node values.
magnitude(w::Buffers{T}, i, value) where {T <: MachineNumber} = max(unit(scalartype(T), w.bound.units[i]), abs(value))
magnitude(w::Buffers{T}, i, value) where {T <: Floating} = maximum(abs, view(w.table, 1, :))
magnitude(w::Buffers, i, value) = nothing

# Exact, unless a constant of the author made the right-hand side a float.
agree(x::Number, y::Number, ::Nothing) = y isa Floating ? isapprox(x, y; rtol = sqrt(eps())) : x == y
agree(x::T, y::Number, size::Real) where {T <: Floating} = abs(x - y) <= min(sqrt(eps(scalartype(T))), 4096 * eps(scalartype(T))) * size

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
    return shaped(problem, walk(Buffers{T, S}, rhs.tape, problem, convert(T, centre), u, scaled, convert(S, scale), n))
end

# The steps of `jet!`, with the operations walked one by one. That gives the same
# bits. Code for the equation itself takes tenths of a second to compile, and a
# single walk takes microseconds. So nothing here depends on the types of the
# tape and the problem.
@noinline function walk(::Type{B}, @nospecialize(tape::Tape), @nospecialize(problem::Problem), centre, u, scaled, scale, n) where {B <: Buffers}
    w, ops = B(tape, n), Listed(tape)
    p = locate(w, tape, centre, scale)
    set_lead!(w, shape(ops), u, scaled, p)
    balance!(w, ops, p)
    check_trace!(w, ops, problem, p, u, scaled)
    run!(w, ops, p)
    output!(w, shape(ops), p)
    return w.jets
end
