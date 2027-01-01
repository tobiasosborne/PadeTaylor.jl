# Picard's, Hitchin's and algebraic solutions of Painlevé VI by name. The oracles, and the larger cases, are those of examples/pvi_named.jl.
using PadeTaylor: chordal, chordal_error_at, homogeneous
module NamedPVI
include("../../../examples/pvi_named.jl")
end

@testset "The exact parametrisations solve the equation" begin
    for name in (:root, :tetrahedral, :octahedral, :dubrovin_mazzocco, :klein)
        @test iszero(pvi_residual(pvi_parametrisation(name)))
    end
    p = pvi_parametrisation(:klein)
    @test !iszero(pvi_residual((; p.u, p.z, parameters = (9 // 98, -2 // 49, 2 // 49, 46 // 98))))
    @test_throws ArgumentError pvi_algebraic(:nobody)
end

@testset "Branches from continuation alone" begin
    setprecision(BigFloat, 256) do
        @test NamedPVI.algebraic(:tetrahedral)
        @test NamedPVI.algebraic(:klein)
        @test NamedPVI.torsion(pvi_picard, 1 // 3, 0 // 1)
        @test NamedPVI.torsion(pvi_hitchin, 1 // 5, 2 // 5)
    end
    S = pvi_algebraic(:klein)
    @test length(S) == 7
    @test branching(S) == (; zero = [3, 2, 2], one = [3, 2, 2], infinity = [3, 2, 2], genus = 0)
    # Half-integers give no solution, and a solution with infinitely many branches does not close.
    @test_throws ArgumentError pvi_picard(1 // 2, 0 // 1)
    @test_throws "More than 3 branches" pvi_picard(1 // 5, 2 // 5; maxbranches = 3)
end

@testset "Hitchin's solution at a generic point" begin
    setprecision(BigFloat, 256) do
        a, b = 0.37 + 0.21im, 0.23 - 0.34im
        S = pvi_hitchin(a, b; turns = 1)
        @test length(S) == 5 && all(x -> x.defect <= x.error, seams(S))
        for z in NamedPVI.points(20), w in keys(S.sheets)
            τ = turn(Modular(), locate(Modular(), big(z)), w.letters)
            @test chordal(big.(homogeneous(S, z; sheet = w)), NamedPVI.closed(a, b, τ, true)) <= chordal_error_at(S, z; sheet = w) < 1e-11
        end
    end
end
