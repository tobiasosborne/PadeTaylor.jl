# Allocation, operation counts, reuse and display.

# Interpreted code allocates, so what is measured lives in a module of its own.
module JetMeasured

    using PadeTaylor
    bytes(ws, z, state, R) = @allocated jet!(ws, z, state, R)

end

module JetWorkspaces

    using PadeTaylor, Test
    using ..Equations, ..Types

    using ..JetMeasured: bytes

    # Glue code runs once, so it is interpreted and not compiled.
    Base.Experimental.@compiler_options compile = min optimize = 0 infer = false

    # Code compiled for the equation takes seconds each: one short tape, which has
    # its kernels inlined, a higher order, a system, and every operation. All
    # equations of the suite are in `research/evidence/c1c2/compiled.jl`.
    const compiled_cases = [c for c in cases if c.name in ("Painlevé I", "Chazy", "four components", "all functions")]
    @assert length(compiled_cases) == 4

    warm = map(compiled_cases) do c
        ws, germ = JetWorkspace(problem(c), Float64, 30), (Float64(c.centre), map(Float64, Tuple(c.state)))
        bytes(ws, germ..., 0.25)
        (ws, germ)
    end
    # oracle: exact zero bytes, once compiled
    @testset "No allocation: $(c.name)" for (c, (ws, germ)) in zip(compiled_cases, warm)
        @test bytes(ws, germ..., 0.25) == 0
    end
    # `jet` walks the operations, `jet!` runs code compiled for the equation.
    # oracle: exact the same operations in the same order, so the same bits
    @testset "Walked and compiled jets are identical: $(c.name)" for (c, (ws, germ)) in zip(compiled_cases, warm)
        walked, compiled = rows(jet(problem(c), germ..., 0.25, 30)), rows(jet!(ws, germ..., 0.25))
        @test all(map((a, b) -> all(a[k] === b[k] for k in 0:30), walked, compiled))
    end
    # oracle: exact zero bytes for complex numbers and for the scaled state
    @testset "No allocation in complex numbers" begin
        c = first(cases)
        ws = JetWorkspace(problem(c), ComplexF64, 30)
        bytes(ws, 0.5im, (1.0 + 0im, 2.0im), 0.25)
        @test bytes(ws, 0.5im, (1.0 + 0im, 2.0im), 0.25) == 0
        start = TaylorState((1.0 + 0im, 0.5im))
        bytes(ws, 0.5im, start, 0.25)
        @test bytes(ws, 0.5im, start, 0.25) == 0
    end

    # oracle: exact inferred types
    @testset "Type stability" begin
        ode, system = problem(cases[1]), problem(cases[end - 1])
        returned(p, u) = Base.promote_op(jet!, typeof(JetWorkspace(p, Float64, 8)), Float64, typeof(u), Float64)
        @test returned(ode, (1.0, 1.0)) == Series{Float64}
        @test isconcretetype(returned(system, (1.0, 1.0, 1.0, 1.0)))
    end

    "The operations of a jet of order `n`, without those of the audit."
    function operations(p, c, n)
        ws = JetWorkspace(p, Counted, n)
        w, ops = ws.buffers, ws.listed
        q = PadeTaylor.locate(w, ops.tape, Counted(c.centre), 1 // 1)
        return counting(state -> PadeTaylor.walk!(w, ops, q, map(Counted, state), false), [Rational{BigInt}(u) for u in Tuple(c.state)])
    end
    formula(p, k) = (count = PadeTaylor.cost(p, k); (count.products, count.scalings, count.quotients, count.sums))

    # Order 0 also chooses the units and is not in the formula, so the count of one
    # more order is the difference of two jets.
    # oracle: exact equality with a number type that counts
    @testset "Operation counts: $(c.name)" for c in filter(c -> c.name in ("Painlevé I", "Painlevé III", "Chazy", "four components"), exact_cases)
        p = problem(c)
        n = PadeTaylor.order(p) + 1
        for k in 1:7
            @test operations(p, c, n + k - 1) .- operations(p, c, n + k - 2) == formula(p, k)
        end
    end
    # oracle: exact sum over the orders
    @testset "The cost of a jet of Painlevé I" begin
        n = 30
        total = PadeTaylor.jet_cost(problem(cases[1]), n)
        @test total.products == sum(k ÷ 2 + 1 + 2 for k in 1:(n - 2)) && total.quotients == 0
    end

    # oracle: law a workspace has no memory
    @testset "Reuse of a workspace" begin
        c = cases[6]
        ws = JetWorkspace(problem(c), Float64, 20)
        germs = [(2 / 3, (1.5, -0.2)), (3.0, (-1.0e6, 40.0)), (1.0e-9, (0.5, 1.0e8)), (2 / 3, (1.5, -0.2))]
        @test all(copy(jet!(ws, z, u, 0.01z)) == jet(problem(c), z, u, 0.01z, 20) for (z, u) in germs)
    end

    # oracle: exact definition U_j = R^j u⁽ʲ⁾ / j!
    @testset "Taylor state" begin
        c = cases[11]
        @test c.name == "fourth order"
        R = 2 // 7
        U = TaylorState(ntuple(j -> c.state[j] * R^(j - 1) / factorial(j - 1), 4))
        @test jet(problem(c), c.centre, U, R, 9) == jet(problem(c), c.centre, c.state, R, 9) == jet(opaque(c), c.centre, U, R, 9)
    end

    # oracle: exact strings
    @testset "Display" begin
        @test sprint(show, ODE((z, u, p) -> 6u^2 + z; order = 2)) == "ODE of order 2: u″ = z + 6*u^2"
        @test sprint(show, System((z, u) -> (u[2], -u[1]), 2)) == "System of 2 equations: u₁′ = u₂, u₂′ = -u₁"
        @test occursin("opaque", sprint(show, ODE(Opaque((z, u) -> u); order = 1)))
    end

end
