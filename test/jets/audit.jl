# The contract of a traced right-hand side, and jets from a used workspace.
module JetAudit

# Glue code runs once, so it is interpreted and not compiled.
Base.Experimental.@compiler_options compile = min optimize = 0 infer = false

using PadeTaylor, Test
using ..Equations

# A right-hand side that treats `Float64` in its own way. `extra` vanishes at the germ.
struct Special{F, G} <: Function
    f::F
    extra::G
end
(s::Special)(z, u...) = s.f(z, u...)
(s::Special)(z::Float64, u::Float64...) = s.f(z, u...) + s.extra(z, u...)

# oracle: exact the jet of the function on `Float64` differs from that of its trace
@testset "Functions specialised to a number type" begin
    grows(z, u) = u
    # equal to the trace at the germ and at the point 3/8 of the scale from it
    two_roots = Special(grows, (z, u) -> (z + 1) * (z + 29 / 32))
    for n in (2, 5, 12, 30), R in (0.25, -0.25, 1.0e-3)
        @test_throws InconsistentRHS jet(ODE(two_roots; order = 1), -1.0, 1.0, R, n)
        @test_throws InconsistentRHS jet!(JetWorkspace(ODE(two_roots; order = 1), Float64, n), -1.0, 1.0, R)
    end
    # equal to the trace at every point of the solution u = e^z, so only the points off it tell
    @test_throws InconsistentRHS jet(ODE(Special(grows, (z, u) -> u - exp(z)); order = 1), 0.0, 1.0, 0.5, 20)
    # the same for functions that are not traced
    opaque = ODE(Opaque(Special(grows, (z, u) -> (z + 1) * (z + 29 / 32))); order = 1)
    @test_throws InconsistentRHS jet(opaque, -1.0, 1.0, 0.25, 12)
end

# oracle: exact u′ = -u for z > 0 and u′ = u for z <= 0
@testset "A germ far from the audited one" begin
    turns = ODE(Special((z, u) -> u, (z, u) -> z > 0 ? -2u : 0.0); order = 1)
    ws = JetWorkspace(turns, Float64, 2)
    @test jet!(ws, -1.0, 1.0, 0.25)[1] == 0.25
    @test_throws InconsistentRHS jet!(ws, 1.0, 1.0, 0.25)
    @test_throws InconsistentRHS jet!(ws, 1.0, 1.0, 0.25) # a rejected germ is not remembered
    @test jet!(ws, -1.0, 1.0, 0.25)[1] == 0.25
end

# oracle: exact these jets are those of the trace, and the function is another one.
# They mark what an audit at finitely many points cannot see. If one of them is
# rejected one day, the audit has become better.
@testset "What the audit cannot see" begin
    f(z, u) = u
    slightly = ODE(Special(f, (z, u) -> 1.0e-9u); order = 1)
    @test jet(slightly, 0.0, 1.0, 1.0, 20)[1] == 1.0
    # a change on a tiny disc that no point meets, first off the germ and then on it
    bump = ODE(Special(f, (z, u) -> abs(z - 0.3) < 1.0e-6 ? u : 0.0); order = 1)
    ws = JetWorkspace(bump, Float64, 20)
    @test jet!(ws, 0.0, 1.0, 1.0)[1] == 1.0
    @test jet!(ws, 0.3, 1.0, 1.0)[1] == 1.0 # not audited again so near the first germ
    @test_throws InconsistentRHS jet(bump, 0.3, 1.0, 1.0, 20)
end

# oracle: exact the bits of a fresh workspace, for every ordered pair of jets
@testset "Every order of use" begin
    chosen = [c for c in cases if c.name in ("Painlevé I", "Painlevé II", "Painlevé III", "Painlevé VI", "Chazy", "four components")]
    @assert length(chosen) == 6
    bits(U) = map(x -> x.coefficients, U isa Series ? (U,) : Tuple(U))
    same(a::Tuple, b::Tuple) = all(map((x, y) -> all(map(isequal, x, y)), a, b))
    same(a, b) = a == b
    result(f) = try
        deepcopy(bits(f()))
    catch err
        err isa AnalysisError ? typeof(err) : rethrow()
    end
    function germs(c, T)
        z, u = T(c.centre), map(T, Tuple(c.state))
        return [
            (z, u, 0.25), (z + T(0.01), u, -0.2), (2z, map(x -> x / 3, u), 1.0e-3),
            (z, map(x -> x * T(1.0e-60), u), 0.1), (z, u, 1.0e200), # the last one overflows
        ]
    end
    used = [(JetWorkspace(problem(c), T, n), germs(c, T), n) for c in chosen, n in (10, 30), T in (Float64, BigFloat)]
    fresh = [[result(() -> jet(ws.problem, g..., n)) for g in gs] for (ws, gs, n) in used]
    @test count(x -> x isa Tuple, reduce(vcat, vec(fresh))) >= 4 * length(used)
    # germs in one workspace
    @test all(eachindex(used)) do i
        ws, gs, _ = used[i]
        all(same(result(() -> jet!(ws, gs[b]...)), fresh[i][b]) for a in eachindex(gs) for b in (a, eachindex(gs)...))
    end
    # workspaces in turn
    @test all(eachindex(used)) do i
        all(eachindex(used)) do j
            all(((k, g),) -> same(result(() -> jet!(used[k][1], used[k][2][g]...)), fresh[k][g]), ((i, 1), (j, 2)))
        end
    end
end

end
