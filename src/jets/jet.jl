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
    table::Matrix{T}            # one column per node; columns 1:N hold the solution
    bound::Bound{T, S}
    rising::Vector{S}           # 1 / ((k+1)⋯(k+D)) at index k + 1
    lead::Matrix{T}             # mantissas of the initial coefficients (j, component) …
    lead_binade::Matrix{Int}    # … and their binary exponents
    jets::Vector{Vector{T}}
end

struct TapeWorkspace{T, S, P <: Problem} <: JetWorkspace{T}
    problem::P
    buffers::Buffers{T, S}
    checked::Base.RefValue{Bool}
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
    return TapeWorkspace{T, S, P}(problem, Buffers{T, S}(rhs.tape, n), Ref(false))
end
function Buffers{T, S}(@nospecialize(tape::Tape), n::Int) where {T, S}
    N, D = Tuple(shape(tape))::NTuple{2, Int}
    rising = S[inv(one(S) * prod(k + l for l in 1:D)) for k in 0:(n - D)]
    return Buffers{T, S}(
        n, fill(zero(T), n + 1, length(tape)), Bound{T}(tape), rising,
        zeros(T, D, N), zeros(Int, D, N), [zeros(T, n + 1) for _ in 1:N]
    )
end
order(ws::TapeWorkspace) = ws.buffers.order

# Straight-line code over the tape: one call per node, with its operands constant.
#
# Inlining the kernels saves a call per node and order, which is a quarter of
# the time for Painlevé I, but compiles all of them anew for every equation:
# seconds for Painlevé VI. So only the steps of short tapes over machine numbers
# are inlined.
# Longer ones call kernels that are compiled once per operation and number type.
const INLINED_NODES = 4
inlined(ops, x) = length(ops) <= INLINED_NODES && eltype(x) <: MachineNumber # `x` is a type here

Base.@constprop :none @noinline start_call!(op, i, x, b, p) = @inbounds start!(op, i, x, b, p)
Base.@constprop :none @noinline finish_call!(op, i, b) = finish!(op, i, b)
Base.@constprop :none @noinline step_call(op, i, x, b, k) = step(op, i, x, b, k)

@generated function start_all!(::Tape{N, D, Ops}, x, b, p) where {N, D, Ops}
    calls = [:(@inbounds x[1, $i] = start_call!($op, $i, x, b, p)) for (i, op) in enumerate(Ops)]
    return Expr(:block, Expr(:meta, :inline), calls..., nothing)
end
@generated function finish_all!(::Tape{N, D, Ops}, x, b) where {N, D, Ops}
    return Expr(:block, Expr(:meta, :inline), [:(finish_call!($op, $i, b)) for (i, op) in enumerate(Ops)]..., nothing)
end
@generated function step_all!(::Tape{N, D, Ops}, x, b, k) where {N, D, Ops}
    f = inlined(Ops, x) ? step : step_call
    calls = [
        :(y = $f($op, $i, x, b, k); @inbounds x[k + 1, $i] = y)
            for (i, op) in enumerate(Ops) if !(op isa Component)
    ]
    return Expr(:block, Expr(:meta, :inline), calls..., nothing)
end

# For numbers that are slow by themselves, and for a single jet, the operations
# are walked as a list. Nothing is compiled anew for an equation then.
struct Listed
    ops::Vector{Operation}
    outputs::Vector{Int}
    shape::NTuple{2, Int}
end
Listed(@nospecialize(tape::Tape)) = Listed(collect(Operation, operations(tape)), collect(Int, outputs(tape)), Tuple(shape(tape)))
shape(tape::Listed) = tape.shape
outputs(tape::Listed) = tape.outputs

function start_all!(tape::Listed, x, b, p)
    for (i, op) in enumerate(tape.ops)
        x[1, i] = start_call!(op, i, x, b, p)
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
function jet!(ws::TapeWorkspace, centre::Number, state, scale::Number)
    w, tape = ws.buffers, ws.problem.rhs.tape
    p = locate(w, tape, centre, scale)
    set_lead!(w, shape(tape), initial_values(eltype(w.table), state, shape(tape)), state isa TaylorState, p)
    follow!(w, tape, p, ws, state)
    output!(w, shape(tape), p)
    return shaped(ws.problem, w.jets)
end

function follow!(w::Buffers{<:MachineNumber}, tape::Tape, p, ws, state)
    balance!(w, tape, p)
    ws.checked[] || check_first_germ!(ws, p, state)
    return run!(w, tape, p)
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

@noinline function locate(::Buffers{T, S}, @nospecialize(tape::Tape), centre, scale) where {T, S}
    c, R = convert(T, centre), convert(S, scale)
    check_germ(c, R)
    e = binade(R)
    return Point{T, S}(c, shift(R, -e), e, tape)
end
function check_germ(c, R)
    is_finite(c) || throw(ArgumentError("The centre $c is not finite."))
    return (is_finite(R) && !iszero(R)) || throw(ArgumentError("The scale must be finite and nonzero, got $R."))
end

"""
The initial values in the number type `T`: a tuple where the compiler knows their
number, and otherwise a vector.
"""
@inline function initial_values(::Type{T}, state, s::Shape) where {T}
    u, M = entries(state), max(components(s), lowest(s)) # one of the two is 1
    length(u) == M || wrong_state(length(u), M)
    return all_finite(ntuple(i -> convert(T, u[i])::T, Val(M)))
end
function initial_values(::Type{T}, state, s::NTuple{2, Int}) where {T}
    length(entries(state)) == max(s...) || wrong_state(length(entries(state)), max(s...))
    return all_finite(T[x for x in entries(state)])
end
@inline all_finite(u) = all(is_finite, u) ? u : not_finite(u)
@noinline not_finite(u) = throw(ArgumentError("The initial values $u are not finite."))
@noinline wrong_state(n, m) = throw(DimensionMismatch("The state has $n entries but the problem needs $m."))

# Turn the initial values into mantissas and binades of Taylor coefficients.
@noinline function set_lead!(w::Buffers{T, S}, s, u, scaled::Bool, p::Point) where {T, S}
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
                w.lead[j, c] = shift(v, -e) * factor
                scaled || (e = clamp_unit(e + (j - 1) * p.exponent))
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
@noinline function first_units!(w::Buffers, s)
    @inbounds for c in 1:components(s)
        e = NO_BINADE
        for j in 1:lowest(s)
            e = max(e, w.lead_binade[j, c])
        end
        w.bound.units[c] = e
    end
    return
end
@noinline function place_lead!(w::Buffers, s)
    @inbounds for c in 1:components(s), j in 1:lowest(s)
        w.table[j, c] = shift(w.lead[j, c], w.lead_binade[j, c] - w.bound.units[c])
    end
    return
end
@noinline function raise_units!(w::Buffers{T}, s, outs, p::Point) where {T}
    units, slack, raised = w.bound.units, headroom(T), false
    slack == 0 && return false
    @inbounds for c in 1:components(s)
        e = clamp_unit(units[outs[c]] + lowest(s) * p.exponent)
        if e > units[c] + slack
            units[c] = e
            raised = true
        end
    end
    return raised
end

function run!(w::Buffers, tape, p::Point)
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
@noinline function rates(w::Buffers, s, outs, p::Point)
    m, units = repeated_product(p.mantissa, lowest(s)), w.bound.units
    return for_each_component(c -> shift(m, lowest(s) * p.exponent + units[outs[c]] - units[c]), s)
end
for_each_component(f::F, ::Shape{N}) where {F, N} = ntuple(f, Val(N))
for_each_component(f::F, s::NTuple{2, Int}) where {F} = map(f, 1:components(s))
function repeated_product(x, n)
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

@noinline function output!(w::Buffers, s, p::Point)
    for c in 1:components(s)
        u = w.jets[c]
        restore!(u, column(w.table, c), w.bound.units[c]) || overflowed(u, p)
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
tape does not. Then there is nothing to compare, and the check waits for the
next germ.
"""
@noinline function check_trace!(w::Buffers{T}, ops::Listed, @nospecialize(problem::Problem), p::Point, u::Vector{T}, scaled::Bool) where {T}
    in_range(T, w.bound.units) && in_range(T, w.bound.binades) || return false
    v, R = copy(u), shift(p.mantissa, p.exponent)
    if scaled
        for i in 2:size(w.lead, 1), l in 1:(i - 1)
            v[i] = v[i] * l / R
        end
    end
    compare(w, p, evaluate_rhs(problem, problem.rhs.f, p.centre, Tuple(v))::Tuple)
    compare_nearby!(w, ops, problem, p, v)
    set_lead!(w, shape(ops), u, scaled, p) # back to the germ
    balance!(w, ops, p)
    return true
end

# The second point is off by a fraction of the scale in `z`, and of the unit of
# its component in every initial value. It may be singular or out of the domain
# of a function, which says nothing about the trace. Then another one is tried.
function compare_nearby!(w::Buffers{T, S}, ops::Listed, @nospecialize(problem::Problem), p::Point, v::Vector{T}) where {T, S}
    units, D = w.bound.units[1:length(w.jets)], lowest(shape(ops))
    for θ in (one(S) * 3 / 8, -one(S) * 5 / 16)
        q = Point{T, S}(p.centre + θ * shift(p.mantissa, p.exponent), p.mantissa, p.exponent, p.tape)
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
        return compare(w, q, values)
    end
    return
end
"What a function throws where it has no value."
const OutsideDomain = Union{AnalysisError, DomainError, DivideError, OverflowError, InexactError, ArgumentError}

@noinline function compare(w::Buffers, p::Point, values::Tuple)
    b, c = w.bound, p.centre
    for l in eachindex(w.jets)
        i = outputs(p.tape)[l]::Int
        recorded = shift(w.table[1, i], b.units[i])
        agree(recorded, values[l], magnitude(w, i)) || throw(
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
# cancellation. Types without units have the node values themselves.
magnitude(w::Buffers{T}, i) where {T <: MachineNumber} = unit(scalartype(T), w.bound.units[i])
magnitude(w::Buffers{T}, i) where {T <: Floating} = maximum(abs, view(w.table, 1, :))
magnitude(w::Buffers, i) = nothing

# Exact, unless a constant of the author made the right-hand side a float.
agree(x::Number, y::Number, ::Nothing) = y isa Floating ? isapprox(x, y; rtol = sqrt(eps())) : x == y
agree(x::T, y::Number, size::Real) where {T <: Floating} = abs(x - y) <= sqrt(eps(scalartype(T))) * size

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
