# The code compiled for an equation in machine numbers, on every path it selects.
#
# `jet!` runs a kernel chosen by the tape, the order and the germ. `jet` walks the
# same tape as a list. The first test set ties the walk to the recurrence of the
# Lean specification, exactly. The others tie every kernel to the walk, to the bit.
module CompiledJets

# Glue code runs once, so it is interpreted and not compiled.
Base.Experimental.@compiler_options compile = min optimize = 0 infer = false

using PadeTaylor, Test
using ..Equations
using PadeTaylor: Buffers, Listed, balance!, locate, rates, run!, run_listed_push!, set_lead!, shape, tape

second(f) = ODE(f; order = 2)
first_order(f) = ODE(f; order = 1)
const start = (1.3, -0.4)

# Each entry: the equation, a state, and the kernel its tape selects: the width
# of its register tiles, or 0 for the buffers of a larger tape. Compiling one
# takes a second or two, so four are those that `workspace.jl` compiles as well.
shared(name) = (c = first(c for c in cases if c.name == name); (problem(c), map(Float64, Tuple(c.state))))
const equations = Dict(
    "Painlevé I" => (shared("Painlevé I")..., 32),
    "first order" => (first_order((z, u) -> z - u^2), (1.3,), 32),
    "root and logarithm" => (second((z, u, p) -> sqrt(u) + log(u) / (2 + z) + 1 / (3 + z^2)), start, 16),
    "Chazy" => (shared("Chazy")..., 16),
    "four components" => (shared("four components")..., 8),
    "six products" => (second((z, u, p) -> z^6 * u + p^2 / u + u^3 + 1 / (u - 5)), start, 4),
    "seven products" => (second((z, u, p) -> z^6 * u + p^2 / u + u^3 + 1 / (u - 5) + p * u), start, 0),
    "all functions" => (shared("all functions")..., 0),
)
plan(p) = Listed(tape(p)).plan
kernel(p) = plan(p).is_reg_push ? plan(p).tile_size : 0

# The kernels named above are reached, and no kind of node is left out.
@testset "The equations reach every kernel" begin
    @test Dict(name => kernel(p) for (name, (p, _, _)) in equations) == Dict(name => width for (name, (_, _, width)) in equations)
    pushed(name) = length(plan(equations[name][1]).push_nodes)
    @test (pushed("six products"), pushed("seven products")) == (6, 7) # either side of the limit
    modes = union((plan(p).mode for (p, _, _) in values(equations))...)
    needed = [
        :component, :var, :deriv, :theta, :integ, :lin, :sqr_deg, :sqr_push, :mul_deg_a, :mul_deg_b, :mul_push,
        :div_deg, :div_push, :inv_deg, :inv_push, :sqrt_push, :chain_push, :pow,
    ]
    @test isempty(setdiff(needed, modes))
end

"The table of the solution from the recurrence, node by node as in Lean `Tape.step`, or from the push runner."
function solution_table(problem, centre, state, scale, n, push)
    Q = Rational{BigInt}
    t = tape(problem)
    s, ops, w = Tuple(shape(t)), Listed(t), Buffers{Q, Q}(t, n)
    p = locate(w, t, centre, scale)
    set_lead!(w, s, Q[state...], false, p)
    balance!(w, ops, p)
    if push
        sums = fill(zero(Q), n + 1, length(ops.ops))
        run_listed_push!(ops.ops, ops.outputs, ops.plan, w.table, sums, w.bound, collect(Q, rates(w, s, ops.outputs, p)), w.rising, w.inv_k, w.stride, n, s...)
    else
        run!(w, ops, p)
    end
    return w.table[:, 1:s[1]]
end
# Checked in rational arithmetic against the recurrence `Tape.step`, which `Tape.jet_solves` is about.
@testset "Sums pushed forward are the recurrence" begin
    rational = [(problem(c), c.centre, Tuple(c.state)) for c in exact_cases]
    more = [
        (equations["six products"][1], 1 // 3, (3 // 2, -1 // 5)),
        # functions where their values are rational
        (second((z, u, p) -> exp(u) * p + sin(z * u) + sqrt(1 + u) + (1 + 2u)^(1 // 3) + log(1 + u) / (1 + z)), 1 // 3, (0, 1 // 2)),
    ]
    agree = side_by_side([rational; more]) do (p, z, u)
        solution_table(p, big(z), u, 1 // 2, 11, true) == solution_table(p, big(z), u, 1 // 2, 11, false)
    end
    @test all(agree)
end

outcome(f) = try
    map(s -> copy(s.coefficients), Tuple(rows(f())))
catch err
    typeof(err)
end
identical(a, b) = a == b
identical(a::Tuple, b::Tuple) = all(all(x .=== y) for (x, y) in zip(a, b))

# Initial values that are ordinary, negative scale, zero, minus zero, subnormal,
# and so large or small that the gains of the kernels leave their range.
function germs(::Type{T}, state) where {T}
    s, S = map(T, state), real(T)
    change(i, x) = ntuple(l -> l == i ? T(x) : s[l], length(s))
    far = S === Float32 ? S(1.0e10) : S(1.0e80)
    tiny = 12345 * nextfloat(zero(S))
    ordinary = [(T(0.3), s, S(0.5)), (T(-1.7), map(x -> -3x, s), S(-0.6)), (T(0.3), s, S(-1.5)), (zero(T), s, S(-1))]
    zeros = [(T(0.3), change(1, 0), S(0.5)), (T(0.3), change(length(s), -0.0), S(0.5))]
    extreme = [
        (T(0.3), change(1, far), S(0.5)), (T(0.3), change(1, inv(far)), S(0.5)), (T(0.3), s, far), (T(0.3), s, inv(far)),
        (T(0.3), change(1, tiny), S(0.5)), (T(tiny), s, S(0.5)), (T(0.3), s, tiny),
        (T(0.3), map(x -> x / far / far, s), S(1.0e10) / far), (T(0.3), map(x -> x / far / far, s), inv(far)),
    ]
    turned = T <: Complex ? [(T(0.3 + 0.4im), map(x -> x * T(0.6 - 0.8im), s), S(0.5))] : []
    return [ordinary; zeros; extreme; turned]
end
"The orders at which the jets of `jet!` and `jet` differ. The first germ of a workspace takes the general path."
function differences(problem, state, ::Type{T}, orders) where {T}
    return filter(filter(>=(PadeTaylor.order(problem)), orders)) do n
        ws = JetWorkspace(problem, T, n)
        jet!(ws, T(0.7), map(T, state), real(T)(0.25))
        !all(((z, u, R),) -> identical(outcome(() -> jet!(ws, z, u, R)), outcome(() -> jet(problem, z, u, R, n))), germs(T, state))
    end
end
# Every exit of every tile: the last order minus the order of the equation is
# 0, 1, around 4, 8, 16, 32, 64, and in between.
const exits = (2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 14, 17, 18, 19, 22, 25, 30, 31, 32, 33, 34, 35, 38, 41, 45, 49, 53, 57, 61, 65, 66, 67, 127)
const few = (2, 3, 5, 6, 10, 19, 34)

names = sort!(collect(keys(equations)))
compiled = side_by_side(names) do name
    p, state, _ = equations[name]
    return differences(p, state, Float64, exits)
end
# The bits of the walk, whose sums are tied to the recurrence above.
@testset "Compiled and walked jets are identical: $name" for (name, wrong) in zip(names, compiled)
    @test isempty(wrong)
end

const others = [("seven products", Float32), ("seven products", ComplexF64), ("all functions", ComplexF64)]
# The bits of the walk.
@testset "Compiled and walked jets are identical: $name in $T" for ((name, T), wrong) in
    zip(others, side_by_side(((name, T),) -> differences(equations[name][1], equations[name][2], T, few), others))
    @test isempty(wrong)
end
# Checked against double precision.
@testset "Single precision" begin
    p = equations["Painlevé I"][1]
    reference = jet(p, Float64(0.3f0), map(Float64 ∘ Float32, start), 0.5, 30)
    @test spread(jet(p, 0.3f0, map(Float32, start), 0.5f0, 30), reference) <= 1
    @test spread(jet(p, 0.3f0 + 0im, map(ComplexF32, start), 0.5f0, 30), reference) <= 1
end

# Checked against 256-bit arithmetic, at germs where a node is far larger than its unit.
@testset "A component that is small beside its derivative" begin
    p = problem(first(c for c in cases if c.name == "Painlevé IV"))
    # Order 2 only: in u‴ terms of size 1e160 cancel to 1e80, in any arithmetic.
    germs = ((1.5e-80, -0.2), (1.3e-80, -0.4), (1.7e-80, 0.3), (1.1e-80, 0.7))
    @test all(u -> spread(jet(p, 0.3, u, 0.5, 2), jet(p, big(0.3), map(big, u), big(0.5), 2)) <= 1, germs)
    @test outcome(() -> jet(second((z, u, p) -> 1 / u), 0.3, (6.0e-320, -0.4), 0.5, 6)) == JetOverflow
end

# With values near 2^900 the coefficients grow slowly enough for the fast path to
# accept the germ. The factor of `z` keeps that term in range.
# 256-bit arithmetic says which scale takes the last coefficient out of range.
@testset "Overflow of the last coefficient alone" begin
    large = second((z, u, p) -> 6u^2 + 2.0^900 * z)
    germs = ((equations["Painlevé I"][1], (1.3, -0.4), 0.5), (large, (ldexp(1.3, 900), ldexp(1.0, 800)), 2.0^-452))
    results = map(Iterators.product(germs, [10:2:18; 30:2:34; 40])) do ((p, u, R), n)
        c = jet(p, big(0.3), map(big, u), big(R), n)
        ws = JetWorkspace(p, Float64, n)
        ws.checked[] = true
        limit = Float64(R * (big(2.0)^1024 / abs(c[n]))^(1 // n))
        outcome(() -> jet!(ws, 0.3, u, 1.001limit)) == JetOverflow, outcome(() -> jet!(ws, 0.3, u, 0.999limit)) isa Tuple
    end
    @test all(all, results)
end

# The same numbers in another container.
@testset "Forms of a state" begin
    ws(name) = JetWorkspace(equations[name][1], Float64, 30)
    jets(w, states) = [outcome(() -> jet!(w, 0.3, u, 0.5)) for u in states]
    @test allequal(jets(ws("first order"), (1.3, (1.3,), [1.3], TaylorState(1.3), 13 // 10)))
    @test allequal(jets(ws("Painlevé I"), ((1.3, -0.5), [1.3, -0.5], TaylorState((1.3, -0.25)), TaylorState([1.3, -0.25]))))
end

# u′ = u, and one rounding of 2^e / k! to a subnormal number.
@testset "Subnormal results in $T: 2^$e" for (T, e) in ((Float64, -1059), (Float64, -1060), (ComplexF64, -1060), (Float32, -140))
    u = jet(first_order((z, u) -> u), zero(T), T(exp2(e)), one(real(T)), 8)
    @test all(u[k] == T(big(2.0)^e / factorial(k)) for k in 0:8)
end

# The fast path must wait for the comparison of the trace with the equation.
# The trace has another factor than the equation.
@testset "A changed equation on the fast path, order $n" for n in (10, 30)
    a = Ref(1.0)
    p = first_order((z, u) -> a[] * z - u^2)
    a[] = 2.0
    @test outcome(() -> jet!(JetWorkspace(p, Float64, n), 0.0, 1.3, 0.5)) == InconsistentRHS
end

# Register-resident Tile N with a bounded-degree Theta(Var) node (e.g. log(z)).
@testset "Bounded-degree Theta on register Tile N" begin
    p = first_order((z, u) -> log(z) + u^2)
    ws = JetWorkspace(p, Float64, 40)
    jc = jet!(ws, 1.0, 0.5, 0.25)
    jw = jet(p, 1.0, 0.5, 0.25, 40)
    @test all(jc[k] === jw[k] for k in 0:40)
end

end
