# The tape: a right-hand side as a list of elementary operations.
#
# Node `i` occupies one row of the workspace. Operands are node numbers. An
# operand read at the current order precedes its node; only the factor `y` of
# `Chain` may come later, because it is read at lower orders. This is the
# structure `Jets.Tape` of the Lean development, operation for operation.
#
# `w` is the first of the operation's slots in the weight table. The weights
# hold the constants of `Lin` and the powers of two (and of the scale) that keep
# every row of size one; see `src/jets/units.jl`.

abstract type Operation end

"The independent variable `z = c + R t`. Weights: `c`, `R`."
struct Var <: Operation
    w::Int
end
"Component `c` itself. Its row is where the solution is stored."
struct Component <: Operation
    c::Int
end
"The derivative `u_c⁽ʲ⁾`, `j ≥ 1`. Weight: the factor from `R^{-j}`."
struct Derivative <: Operation
    c::Int
    j::Int
    w::Int
end
"A constant plus `N` weighted nodes."
struct Lin{N} <: Operation
    args::NTuple{N, Int}
    w::Int
end
struct Mul <: Operation
    a::Int
    b::Int
end
struct Sqr <: Operation
    a::Int
end
struct Div <: Operation
    a::Int
    b::Int
end
struct Inv <: Operation
    b::Int
end
"`t x_a'`."
struct Theta <: Operation
    a::Int
end
"`x = f(x_a)` through `t x' = σ x_e x_y`, where `e` is `Theta(a)`. Weight: `σ`."
struct Chain{F} <: Operation
    f::F
    a::Int
    e::Int
    y::Int
    w::Int
end
"""
`x = f(x_a)` through `t x' = x_e`, where `e` is `Theta(a)` divided by node `y`.
Weight: the ratio of the two units, with the sign of the branch of `y`.
"""
struct Integ{F} <: Operation
    f::F
    a::Int
    e::Int
    y::Int
    w::Int
end
"`x_a ^ r`, with `r` in the exponent table at `r`."
struct Pow <: Operation
    a::Int
    r::Int
end
"`√x_a`. Weight: `1` or `1/2`, absorbing an odd binary exponent."
struct Sqrt <: Operation
    a::Int
    w::Int
end

operands(::Union{Var, Component, Derivative}) = ()
operands(op::Lin) = op.args
operands(op::Union{Mul, Div}) = (op.a, op.b)
operands(op::Union{Sqr, Theta, Pow, Sqrt}) = (op.a,)
operands(op::Inv) = (op.b,)
operands(op::Chain) = (op.a, op.e, op.y)
operands(op::Integ) = (op.a, op.e, op.y)

weightslots(::Operation) = 0
weightslots(::Var) = 2
weightslots(op::Lin) = 1 + length(op.args)
weightslots(::Union{Derivative, Chain, Integ, Sqrt}) = 1

"""
    Tape{N, D, Ops, Outputs}

A traced right-hand side with `N` components of order `D`. `Ops` is the tuple of
operations and `Outputs` the nodes that hold the right-hand sides. Both live in
the type, so the loop over orders compiles to straight-line code with every
operand address known, and a value passes from one operation to the next in a
register. `constants` fills the weight table and `exponents` the exponent table.

The struct is mutable only to have an address: a [`JetPoint`](@ref) refers to any
tape for its error messages without an allocation. No field ever changes.
"""
mutable struct Tape{N, D, Ops, Outputs}
    const constants::Vector{Constant}
    const exponents::Vector{Constant}
end
operations(::Tape{N, D, Ops}) where {N, D, Ops} = Ops
outputs(::Tape{N, D, Ops, Outputs}) where {N, D, Ops, Outputs} = Outputs

"""
The number of components `N` and the order `D` of an equation. In the type for
code compiled for one equation, whose loops then have a fixed length. A plain
pair `(N, D)` does the same job for code that all equations share.
"""
struct Shape{N, D} end
shape(::Tape{N, D}) where {N, D} = Shape{N, D}()
components(::Shape{N}) where {N} = N
lowest(::Shape{N, D}) where {N, D} = D
components(s::NTuple{2, Int}) = s[1]
lowest(s::NTuple{2, Int}) = s[2]
Base.Tuple(s::Shape) = (components(s), lowest(s))

Base.length(tape::Tape) = length(operations(tape))
Base.:(==)(s::Tape, t::Tape) = typeof(s) === typeof(t) && s.constants == t.constants && s.exponents == t.exponents

function variable_name(tape::Tape{N, D}, c, j) where {N, D}
    name = N == 1 ? "u" : string("u", map(d -> '₀' + (d - '0'), string(c)))
    return string(name, j <= 3 ? ("", "′", "″", "‴")[j + 1] : string("⁽", superscript(j), "⁾"))
end

"The expression a node stands for, abbreviated below `depth` levels."
function expression(tape::Tape, i::Int, depth::Int = 8)
    depth < 0 && return "…"
    sub(j) = expression(tape, j, depth - 1)
    op = operations(tape)[i]
    op isa Var && return "z"
    op isa Component && return variable_name(tape, op.c, 0)
    op isa Derivative && return variable_name(tape, op.c, op.j)
    if op isa Lin
        parts = String[]
        c = tape.constants[op.w]
        for (l, a) in enumerate(op.args)
            w = tape.constants[op.w + l]
            x = operations(tape)[a] isa Lin ? "(" * sub(a) * ")" : sub(a)
            push!(parts, isexactly(w, 1) ? x : isexactly(w, -1) ? "-" * x : describe(w) * "*" * x)
        end
        (isempty(parts) || !isexactly(c, 0)) && push!(parts, describe(c))
        return replace(join(parts, " + "), "+ -" => "- ")
    end
    factor(j) = operations(tape)[j] isa Lin ? "(" * sub(j) * ")" : sub(j)
    op isa Mul && return factor(op.a) * "*" * factor(op.b)
    op isa Sqr && return factor(op.a) * "^2"
    denominator(j) = operations(tape)[j] isa Union{Lin, Mul, Div} ? "(" * sub(j) * ")" : sub(j)
    op isa Div && return factor(op.a) * "/" * denominator(op.b)
    op isa Inv && return "1/" * denominator(op.b)
    op isa Theta && return "θ(" * sub(op.a) * ")"
    op isa Union{Chain, Integ} && return string(op.f, "(", sub(op.a), ")")
    op isa Pow && return "(" * sub(op.a) * ")^" * describe(tape.exponents[op.r])
    return "sqrt(" * sub(op.a) * ")"
end

"Whether a node depends on the independent variable only."
function isfixed(tape::Tape, i::Int)
    seen = Set{Int}()
    function visit(j)
        j in seen && return true
        push!(seen, j)
        op = operations(tape)[j]
        return !(op isa Union{Component, Derivative}) && all(visit, operands(op))
    end
    return visit(i)
end

function Base.show(io::IO, tape::Tape{N, D}) where {N, D}
    for c in 1:N
        c > 1 && print(io, ", ")
        print(io, variable_name(tape, c, D), " = ", expression(tape, outputs(tape)[c]))
    end
    return
end
