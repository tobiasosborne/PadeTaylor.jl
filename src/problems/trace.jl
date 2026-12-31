"""
    UntraceableRHS(operation, reason, suggestion)

The right-hand side cannot be recorded as a list of analytic operations: it
branches on a value, uses a function that is not analytic, or calls one the
tracer does not know. `ODE(Opaque(f); order)` accepts right-hand sides that
branch, at a higher cost per jet.

```jldoctest
julia> ODE((z, u) -> real(u) > 0 ? u : -u; order = 1)
ERROR: UntraceableRHS: `real` is not an analytic function. Write the equation with analytic operations only. If `real` only selects a branch, use `Opaque(f)`.
```
"""
struct UntraceableRHS <: AnalysisError
    operation::String
    reason::String
    suggestion::String
end

function Base.showerror(io::IO, err::UntraceableRHS)
    return print(io, "UntraceableRHS: ", err.operation, " ", err.reason, ". ", err.suggestion)
end

"""
    InconsistentRHS(reason)

Two evaluations of the same right-hand side disagree. It depends on something
other than its arguments, or it behaves differently for different number types.

```jldoctest
julia> calls = Ref(0)
Base.RefValue{Int64}(0)

julia> ODE((z, u) -> (calls[] += 1) * u; order = 1)
ERROR: InconsistentRHS: two traces of the right-hand side recorded different operations. Make the right-hand side a function of its arguments alone, the same for every number type.
```
"""
struct InconsistentRHS <: AnalysisError
    reason::String
end
function Base.showerror(io::IO, err::InconsistentRHS)
    return print(
        io, "InconsistentRHS: ", err.reason,
        ". Make the right-hand side a function of its arguments alone, the same for every number type."
    )
end

# --- Recording ------------------------------------------------------------

"What has been recorded. `failure` survives a `try` inside the right-hand side."
mutable struct Recorder
    ops::Vector{Any}
    index::Dict{Any, Int}
    failure::Union{Nothing, Exception}
end
Recorder() = Recorder(Any[], Dict{Any, Int}(), nothing)

# Nodes under construction carry their constants, which makes structural
# equality the test for common subexpressions.
struct LinKey
    constant::Constant
    terms::Vector{Pair{Int, Constant}}
end
Base.:(==)(a::LinKey, b::LinKey) = a.constant == b.constant && a.terms == b.terms
Base.hash(a::LinKey, h::UInt) = hash(a.terms, hash(a.constant, h))
struct PowKey
    a::Int
    r::Constant
end
Base.:(==)(a::PowKey, b::PowKey) = a.a == b.a && a.r == b.r
Base.hash(a::PowKey, h::UInt) = hash(a.a, hash(a.r, h))

function record!(rec::Recorder, key)
    return get!(rec.index, key) do
        push!(rec.ops, key)
        length(rec.ops)
    end
end

"""
A number that records what is done to it: a constant plus a weighted sum of
nodes. Sums, differences and constant factors fold into the weights, so only
nonlinear operations create nodes.
"""
struct Tracer <: Number
    constant::Constant
    terms::Vector{Pair{Int, Constant}}
    recorder::Union{Nothing, Recorder}
end
const ZERO = ExactConstant(0)
const ONE = ExactConstant(1)
Tracer(c::Number) = Tracer(Constant(c), Pair{Int, Constant}[], nothing)
Tracer(c::Constant) = Tracer(c, Pair{Int, Constant}[], nothing)
Tracer(x::Tracer) = x
node(rec::Recorder, i::Int) = Tracer(ZERO, Pair{Int, Constant}[i => ONE], rec)

Base.convert(::Type{Tracer}, x::Number) = Tracer(x)
Base.convert(::Type{Tracer}, x::Tracer) = x
Base.promote_rule(::Type{Tracer}, ::Type{<:Number}) = Tracer
Base.zero(::Type{Tracer}) = Tracer(0)
Base.one(::Type{Tracer}) = Tracer(1)
Base.zero(::Tracer) = Tracer(0)
Base.one(::Tracer) = Tracer(1)
Base.float(x::Tracer) = x
Base.complex(x::Tracer) = x
Base.show(io::IO, ::Tracer) = print(io, "Tracer")

recorder(x::Tracer, y::Tracer) = x.recorder === nothing ? y.recorder : x.recorder
isconstant(x::Tracer) = isempty(x.terms)

"The node that holds `x`."
function materialise(x::Tracer)
    rec = x.recorder::Recorder
    if length(x.terms) == 1 && isexactly(x.constant, 0) && isexactly(x.terms[1].second, 1)
        return x.terms[1].first
    end
    return record!(rec, LinKey(x.constant, x.terms))
end

"`x = c n` with a node `n`; the factor moves into later weights."
function factored(x::Tracer)
    length(x.terms) == 1 && isexactly(x.constant, 0) && return x.terms[1].second, x.terms[1].first
    return ONE, materialise(x)
end

scaled(c::Constant, x::Tracer) = isexactly(c, 0) ? Tracer(0) :
    Tracer(fold(*, c, x.constant), Pair{Int, Constant}[i => fold(*, c, w) for (i, w) in x.terms], x.recorder)

@noinline function Base.:+(x::Tracer, y::Tracer)
    terms = copy(x.terms)
    for (i, w) in y.terms
        l = findfirst(t -> t.first == i, terms)
        if l === nothing
            push!(terms, i => w)
        else
            terms[l] = i => fold(+, terms[l].second, w)
        end
    end
    filter!(t -> !isexactly(t.second, 0), terms)
    sort!(terms; by = first)
    return Tracer(fold(+, x.constant, y.constant), terms, recorder(x, y))
end
const MINUS_ONE = ExactConstant(-1)
Base.:+(x::Tracer) = x
Base.:-(x::Tracer) = scaled(MINUS_ONE, x)
Base.:-(x::Tracer, y::Tracer) = x + (-y)

@noinline function Base.:*(x::Tracer, y::Tracer)
    isconstant(x) && return scaled(x.constant, y)
    isconstant(y) && return scaled(y.constant, x)
    (c, a), (d, b) = factored(x), factored(y)
    i = record!(recorder(x, y), a == b ? Sqr(a) : Mul(minmax(a, b)...))
    return scaled(fold(*, c, d), node(recorder(x, y), i))
end

function Base.inv(y::Tracer)
    if isconstant(y)
        isexactly(y.constant, 0) && fail(y, "a division", "has the constant denominator zero", "Correct the right-hand side.")
        return Tracer(reciprocal(y.constant))
    end
    d, b = factored(y)
    return scaled(reciprocal(d), node(y.recorder, record!(y.recorder, Inv(b))))
end
@noinline function Base.:/(x::Tracer, y::Tracer)
    (isconstant(x) || isconstant(y)) && return x * inv(y)
    (c, a), (d, b) = factored(x), factored(y)
    q = fold(*, c, reciprocal(d))
    a == b && return Tracer(q)
    return scaled(q, node(recorder(x, y), record!(recorder(x, y), Div(a, b))))
end

function Base.:^(x::Tracer, m::Integer)
    m == 0 && return one(x)
    m < 0 && return inv(x^(-widen(m)))
    result, base = nothing, x
    while true
        isodd(m) && (result = result === nothing ? base : result * base)
        m >>= 1
        m == 0 && return result
        base *= base
    end
    return
end
Base.:^(x::Tracer, r::Rational) = power(x, Constant(r))
Base.:^(x::Tracer, r::Plain) = power(x, Constant(r))
Base.:^(x::Tracer, y::Tracer) = isconstant(y) ? power(x, y.constant) : exp(y * log(x))
Base.:^(x::Plain, y::Tracer) = Tracer(x)^y
Base.:^(::Irrational{:ℯ}, y::Tracer) = exp(y)
Base.literal_pow(::typeof(^), x::Tracer, ::Val{p}) where {p} = x^p

function power(x::Tracer, r::Constant)
    if r isa ExactConstant
        isreal(r.value) || return exp(Tracer(r) * log(x))
        isinteger(r.value) && return x^Integer(real(r.value))
        r.value == 1 // 2 && return sqrt(x)
        r.value == -1 // 2 && return inv(sqrt(x))
    elseif !(r isa Literal{<:Real})
        return exp(Tracer(r) * log(x))
    end
    isconstant(x) && return Tracer(Evaluated(^, (x.constant, r)))
    return node(x.recorder, record!(x.recorder, PowKey(materialise(x), r)))
end

constant_call(f, x::Tracer) = Tracer(Evaluated(f, (x.constant,)))

function Base.sqrt(x::Tracer)
    isconstant(x) && return constant_call(sqrt, x)
    return node(x.recorder, record!(x.recorder, Sqrt(materialise(x), 0)))
end

# x = f(a) with t x' = σ θ(a) y. `partner(rec, i, a)` returns the node y,
# given the nodes of x and a.
function record_chain!(partner, f, a::Int, rec::Recorder)
    e = record!(rec, Theta(a))
    key = (Chain, f, a)
    return get!(rec.index, key) do
        push!(rec.ops, nothing)
        i = length(rec.ops)
        rec.index[key] = i
        rec.ops[i] = Chain(f, a, e, partner(rec, i, a), 0)
        i
    end
end
function chain(partner, f, x::Tracer)
    isconstant(x) && return constant_call(f, x)
    return node(x.recorder, record_chain!(partner, f, materialise(x), x.recorder))
end
Base.exp(x::Tracer) = chain((rec, i, a) -> i, exp, x)
for (f, g) in ((:sin, :cos), (:sinh, :cosh))
    @eval Base.$f(x::Tracer) = chain((rec, i, a) -> record_chain!((_...) -> i, $g, a, rec), $f, x)
    @eval Base.$g(x::Tracer) = isconstant(x) ? constant_call($g, x) : ($f(x); node(x.recorder, x.recorder.index[(Chain, $g, materialise(x))]))
end
Base.sincos(x::Tracer) = (sin(x), cos(x))
Base.fma(x::Tracer, y::Tracer, z::Tracer) = x * y + z
Base.tan(x::Tracer) = chain((rec, i, a) -> materialise(1 + node(rec, i)^2), tan, x)
Base.tanh(x::Tracer) = chain((rec, i, a) -> materialise(1 - node(rec, i)^2), tanh, x)

"The sign `σ` in `t x' = σ θ(a) y`."
chainsign(f) = 1
chainsign(::typeof(cos)) = -1

# x = f(a) with t x' = θ(a) / w.
function integrate_quotient(f, x::Tracer, w::Tracer)
    rec = x.recorder
    a = materialise(x)
    y = materialise(w)
    e = record!(rec, Div(record!(rec, Theta(a)), y))
    return node(rec, record!(rec, Integ(f, a, e, y, 0)))
end
Base.log(x::Tracer) = isconstant(x) ? constant_call(log, x) : integrate_quotient(log, x, x)
Base.atan(x::Tracer) = isconstant(x) ? constant_call(atan, x) : integrate_quotient(atan, x, 1 + x^2)
Base.asin(x::Tracer) = isconstant(x) ? constant_call(asin, x) : integrate_quotient(asin, x, sqrt(1 - x^2))

for f in (:+, :-, :*, :/)
    @eval Base.$f(x::Tracer, y::Plain) = $f(x, Tracer(y))
    @eval Base.$f(x::Plain, y::Tracer) = $f(Tracer(x), y)
end
Base.://(x::Tracer, y::Tracer) = x / y
for T in (:Real, :Complex) # separately, as `Base` has a method for each
    @eval Base.://(x::Tracer, y::$T) = x / y
    @eval Base.://(x::$T, y::Tracer) = x / y
end

# --- What cannot be recorded ----------------------------------------------

function fail(x::Tracer, operation, reason, suggestion)
    err = UntraceableRHS(operation, reason, suggestion)
    x.recorder === nothing || (x.recorder.failure = err)
    throw(err)
end
branches(x, f) = fail(
    x, "`$f`", "asks for the value of the solution, so the right-hand side has more than one branch",
    "Use `Opaque(f)`, which evaluates the branch that holds at the germ, or define one equation per branch."
)
not_analytic(x, f) = fail(
    x, "`$f`", "is not an analytic function",
    "Write the equation with analytic operations only. If `$f` only selects a branch, use `Opaque(f)`."
)

for f in (:isless, :<, :<=, :(==), :isequal, :min, :max, :isapprox, :rem, :mod, :div)
    @eval Base.$f(x::Tracer, y::Tracer) = branches(x.recorder === nothing ? y : x, $(string(f)))
    @eval Base.$f(x::Tracer, y::Plain) = branches(x, $(string(f)))
    @eval Base.$f(x::Plain, y::Tracer) = branches(y, $(string(f)))
end
for f in (:iszero, :isone, :isnan, :isinf, :isfinite, :isinteger, :isreal, :signbit, :floor, :ceil, :round, :trunc)
    @eval Base.$f(x::Tracer) = branches(x, $(string(f)))
end
for f in (:real, :imag, :reim, :conj, :abs, :abs2, :angle, :sign)
    @eval Base.$f(x::Tracer) = not_analytic(x, $(string(f)))
end
for T in (:AbstractFloat, :Integer, :Rational, :Complex)
    @eval (::Type{T})(x::Tracer) where {T <: $T} = branches(x, string(T))
end

# --- Building the tape ----------------------------------------------------

arguments(::Type{ODE}, rec::Recorder, ::Val, ::Val{D}) where {D} =
    ntuple(j -> node(rec, record!(rec, j == 1 ? Component(1) : Derivative(1, j - 1, 0))), Val(D))
arguments(::Type{System}, rec::Recorder, ::Val{N}, ::Val) where {N} =
    (SVector(ntuple(c -> node(rec, record!(rec, Component(c))), Val(N))),)

results(::Type{ODE}, y, ::Val) = (y,)
function results(::Type{System}, y, ::Val{N}) where {N}
    y isa Union{Tuple, AbstractVector} && length(y) == N && return ntuple(c -> y[c], Val(N))
    throw(UntraceableRHS("the return value", "is not a vector of $N components", "Return an `SVector`, a vector or a tuple with one entry per component."))
end

"Record one evaluation of `f`."
function record(kind, @nospecialize(f), n::Val, d::Val)
    rec = Recorder()
    args = arguments(kind, rec, n, d)
    z = node(rec, record!(rec, Var(0)))
    y = try
        results(kind, f(z, args...), n)
    catch err
        rec.failure === nothing || throw(rec.failure)
        if err isa MethodError
            throw(
                UntraceableRHS(
                    "`$(err.f)`", "has no method for the traced arguments $(Tuple(typeof.(err.args)))",
                    "Accept any `Number`, use the call signature `f(z, u, u′, …)` or `f(z, u⃗)`, and call only the functions listed in the docstring of `ODE`."
                )
            )
        end
        rethrow()
    end
    rec.failure === nothing || throw(rec.failure)
    outputs = map(y) do v
        v isa Number || throw(UntraceableRHS("the return value", "is a $(typeof(v)), not a number", "Return a number, or a vector with one number per component."))
        t = convert(Tracer, v)
        materialise(Tracer(t.constant, t.terms, rec))
    end
    return rec, outputs
end

function trace(kind, @nospecialize(f), n::Val, d::Val)
    tape = assemble(record(kind, f, n, d)..., n, d)
    again = assemble(record(kind, f, n, d)..., n, d)
    tape == again || throw(InconsistentRHS("two traces of the right-hand side recorded different operations"))
    return tape
end

"Drop unused nodes, number the rest, and lay out the weight table."
function assemble(rec::Recorder, results, ::Val{N}, ::Val{D}) where {N, D}
    used = falses(length(rec.ops))
    children(op::LinKey) = map(first, op.terms)
    children(op::PowKey) = (op.a,)
    children(op) = operands(op)
    stack = Int[results..., 1:N...] # the components are always kept
    while !isempty(stack)
        i = pop!(stack)
        used[i] && continue
        used[i] = true
        append!(stack, children(rec.ops[i]))
    end
    number = cumsum(used)
    constants, exponents = Constant[], Constant[]
    slots(cs...) = (w = length(constants) + 1; append!(constants, cs); w)
    renumber(op::Var) = Var(slots(ZERO, ONE))
    renumber(op::Component) = op
    renumber(op::Derivative) = Derivative(op.c, op.j, slots(ONE))
    renumber(op::LinKey) = Lin(Tuple(number[i] for (i, _) in op.terms), slots(op.constant, map(last, op.terms)...))
    renumber(op::Mul) = Mul(number[op.a], number[op.b])
    renumber(op::Sqr) = Sqr(number[op.a])
    renumber(op::Div) = Div(number[op.a], number[op.b])
    renumber(op::Inv) = Inv(number[op.b])
    renumber(op::Theta) = Theta(number[op.a])
    renumber(op::Chain) = Chain(op.f, number[op.a], number[op.e], number[op.y], slots(ExactConstant(chainsign(op.f))))
    renumber(op::Integ) = Integ(op.f, number[op.a], number[op.e], number[op.y], slots(ONE))
    renumber(op::PowKey) = (push!(exponents, op.r); Pow(number[op.a], length(exponents)))
    renumber(op::Sqrt) = Sqrt(number[op.a], slots(ONE))
    ops = Tuple(renumber(rec.ops[i]) for i in eachindex(rec.ops) if used[i])
    return Tape{N, D, ops, Tuple(number[i] for i in results)}(constants, exponents)
end
