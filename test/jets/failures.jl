# Right-hand sides that cannot be traced, and germs that have no jet.
module JetFailures

# Glue code runs once, so it is interpreted and not compiled.
Base.Experimental.@compiler_options compile = min optimize = 0 infer = false

using PadeTaylor, Test
using ..Equations

"Whether `f` throws an `E` that is one of the package's errors and mentions all `words`."
function says(f, E, words...)
    try
        f()
    catch err
        message = sprint(showerror, err)
        passed = err isa E && err isa AnalysisError && all(w -> occursin(w, message), words)
        passed || @info "Wrong failure" message
        return passed
    end
    return false
end
first_order(f) = ODE(f; order = 1)
foreign(x::Float64) = 2x # a function from elsewhere that knows nothing of tracing

# The documented exception and its advice.
@testset "Untraceable right-hand sides" begin
    branches = [
        (z, u) -> real(u) > 0 ? u : -u, (z, u) -> u > 0 ? u : -u, (z, u) -> max(u, 0), (z, u) -> iszero(u) ? one(u) : u,
        (z, u) -> ifelse(z < 1, u, 2u), (z, u) -> foreign(Float64(u)),
    ]
    @test all(f -> says(() -> first_order(f), UntraceableRHS, "Opaque(f)"), branches)
    for (name, f) in (("abs2", abs2), ("conj", conj), ("real", real), ("imag", imag), ("abs", abs), ("angle", angle))
        @test says(() -> first_order((z, u) -> f(u) + z), UntraceableRHS, name, "not an analytic function")
    end
    @test says(() -> first_order((z, u) -> foreign(u)), UntraceableRHS, "foreign")
    # an error that the right-hand side swallows is still an error
    swallow(z, u) = try
        abs2(u)
    catch
        u
    end
    @test says(() -> first_order(swallow), UntraceableRHS, "abs2")
    @test says(() -> System((z, u) -> (u[1], u[2], u[1]), 2), Exception, "2")
end

# Two evaluations differ by construction.
@testset "Right-hand sides that are not functions" begin
    calls = Ref(0)
    counter(z, u) = (calls[] += 1; calls[] * u)
    @test says(() -> first_order(counter), InconsistentRHS)
    @test says(() -> jet(first_order(Opaque(counter)), 0.0, 1.0, 1.0, 10), InconsistentRHS)
    # a parameter that changes between the trace and the first jet
    a = Ref(1.0)
    eq = first_order((z, u) -> a[] * u)
    a[] = 2.0
    @test says(() -> jet(eq, 0.0, 1.0, 1.0, 5), InconsistentRHS, "its trace gives 1.0")
    # the same where the parameter does not matter at the germ itself
    a[] = 1.0
    eq = first_order((z, u) -> a[] * z + u)
    a[] = 2.0
    @test says(() -> jet(eq, 0.0, 1.0, 1.0, 5), InconsistentRHS)
    @test says(() -> jet(eq, big(0) // 1, big(1) // 1, 1 // 1, 5), InconsistentRHS)
    @test says(() -> jet!(JetWorkspace(eq, Float64, 5), 0.0, 1.0, 1.0), InconsistentRHS)
    # a branch on the type, which no tracer can see
    @test says(() -> jet(first_order((z, u) -> u isa Real ? 1 + u^2 : 1 + u), 0.0, 0.0, 1.0, 5), InconsistentRHS)
    @test says(() -> jet(first_order(Opaque((z, u) -> u isa Real ? 2u : u)), 0.0, 1.0, 1.0, 5), InconsistentRHS, "for series")
    eq = first_order((z, u) -> u isa Real ? 2u : u)
    @test says(() -> jet(eq, 0.0, 1.0, 1.0, 5), InconsistentRHS)
    @test says(() -> jet(eq, big(0) // 1, big(1) // 1, 1 // 1, 5), InconsistentRHS)
    # out of the range of Float64 there is nothing to compare; the next germ decides
    ws = JetWorkspace(eq, Float64, 5)
    @test jet!(ws, 0.0, 1.0e-200, 1.0)[1] == 1.0e-200
    @test says(() -> jet!(ws, 0.0, 1.0, 1.0), InconsistentRHS)
    # Float64 specialisations that agree at the germ, differ slightly, or hide behind a tiny scale
    f_spec_z(z, u) = u + z
    f_spec_z(z::Float64, u::Float64) = u + 2z
    @test says(() -> jet(first_order(f_spec_z), 0.0, 1.0, 1.0, 5), InconsistentRHS)
    @test says(() -> jet(first_order(Opaque(f_spec_z)), 0.0, 1.0, 1.0, 5), InconsistentRHS)
    f_spec_small(z, u) = u
    f_spec_small(z::Float64, u::Float64) = u + 1.0e-10
    @test says(() -> jet(first_order(f_spec_small), 0.0, 1.0, 1.0, 5), InconsistentRHS)
    f_spec_tinyR(z, u) = u + z^2
    f_spec_tinyR(z::Float64, u::Float64) = u + 2z^2
    @test says(() -> jet(first_order(f_spec_tinyR), 0.0, 1.0, 1.0e-10, 5), InconsistentRHS)
end

# `Tape.solves_unique`: on its branch the equation is an ordinary one.
@testset "Branches at a germ" begin
    kink = first_order(Opaque((z, u) -> real(u) > 0 ? u^2 : -u))
    @test jet(kink, big(0) // 1, big(1) // 1, 1 // 1, 12) == Series(fill(big(1) // 1, 13)) # 1/(1 - z)
    @test jet(kink, big(0) // 1, big(-1) // 1, 1 // 1, 6) == Series([-(-1)^k // factorial(big(k)) for k in 0:6])
    @test says(() -> jet(kink, 0.0, 0.0, 1.0, 5), UndecidedBranch, "both sides equal")
    @test jet(first_order(Opaque((z, u) -> abs(u))), 0.0, -1.0, 1.0, 3) ≈ Series([-1, 1, -1 / 2, 1 / 6])
    @test says(() -> jet(first_order(Opaque((z, u) -> abs2(u))), 0.0, 1.0im, 1.0, 5), UntraceableRHS, "abs2")
    @test says(() -> jet(first_order(Opaque((z, u) -> conj(u))), 0.0, 1.0im, 1.0, 5), UntraceableRHS, "conj")
    @test says(() -> jet(first_order(Opaque((z, u) -> 1 / u)), 0.0, 0.0, 1.0, 5), AnalysisError)
end

# The number type does not matter here, and BigFloat needs no code of its own per equation.
# The vanishing quantity is known.
@testset "Singular germs" begin
    fixed(f, z, name) = says(() -> jet(first_order(f), big(z), 1.0, 1.0, 5), SingularGerm, " $name, which is zero", "fixed singularity")
    movable(f, u, name) = says(() -> jet(first_order(f), 0.0, big(u), 1.0, 5), SingularGerm, " $name, which is zero", "at this state")
    @test fixed((z, u) -> u / z, 0.0, "z")
    @test fixed((z, u) -> u / (z - 1), 1.0, "z - 1")
    @test fixed((z, u) -> u * sqrt(z), 0.0, "z")
    @test fixed((z, u) -> u * log(z^2 - 4), 2.0, "z^2 - 4")
    @test fixed((z, u) -> u + (1 - z)^(1 // 3), 1.0, "-z + 1") || fixed((z, u) -> u + (1 - z)^(1 // 3), 1.0, "1 - z")
    @test movable((z, u) -> 1 / u, 0.0, "u")
    @test movable((z, u) -> log(u - 1), 1.0, "u - 1")
    p6 = problem(cases[6])
    for (z, u, name) in ((0.0, 2.0, "z"), (1.0, 2.0, "z - 1"), (0.5, 0.0, "u"), (0.5, 1.0, "u - 1"), (0.5, 0.5, "u - z"))
        @test says(() -> jet(p6, z, (u, 1.0), 0.1, 5), SingularGerm, name, u == 2 ? "fixed singularity" : "at this state")
    end
    @test says(() -> jet(p6, big(1) // 1, (big(2) // 1, 1 // 1), 1 // 1, 5), SingularGerm, "z - 1")
end

# Inputs outside the domain.
@testset "Range and arguments" begin
    square = first_order((z, u) -> u^2)
    @test says(() -> jet(square, 0.0, 1.0, 1.0e40, 20), JetOverflow, "coefficient 8")
    @test says(() -> jet(first_order(Opaque((z, u) -> u^2)), 0.0, 1.0, 1.0e40, 20), JetOverflow)
    # the unit itself is not representable at either end, and the values are
    for u₀ in (2.0^-1030, floatmax())
        @test jet(first_order((z, u) -> u), 0.0, u₀, 0.5, 1) == Series([u₀, u₀ / 2])
    end
    @test says(() -> jet(first_order((z, u) -> exp(u)), 0.0, 1.0e3, 1.0, 5), JetOverflow, "exp")
    @test says(() -> jet(first_order((z, u) -> exp(u)), big(0) // 1, big(1) // 1, 1 // 1, 5), PadeTaylor.NotRepresentable, "exp")
    # an exact type holds no irrational number, and must not round one
    for f in ((z, u) -> π * u, (z, u) -> u^π)
        @test says(() -> jet(first_order(f), big(0) // 1, big(1) // 1, 1 // 1, 1), PadeTaylor.NotRepresentable, "π")
    end
    @test says(() -> Series([1 // 1, 1 // 1] .* big(1))^π, PadeTaylor.NotRepresentable, "π")
    for (z, u, R) in ((NaN, 1.0, 1.0), (0.0, Inf, 1.0), (0.0, 1.0, 0.0), (0.0, 1.0, NaN))
        @test_throws ArgumentError jet(square, z, u, R, 5)
    end
    @test_throws DimensionMismatch jet(square, 0.0, (1.0, 2.0), 1.0, 5)
    @test_throws ArgumentError JetWorkspace(cases[1] |> problem, Float64, 1)
    @test_throws ArgumentError ODE((z, u) -> u; order = 0)
    @test_throws ArgumentError PadeTaylor.cost(ODE(Opaque((z, u) -> u); order = 1), 3)
end

end
