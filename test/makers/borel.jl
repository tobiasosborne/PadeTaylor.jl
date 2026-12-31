using Test, PadeTaylor
include(joinpath(@__DIR__, "../../examples/oracles/painleve_borel.jl"))

@testset "Borel atlas of the formal series of Painlevé I" begin
    setprecision(384) do
        e = zeros(BigInt, 80)
        e[2] = -392
        for k in 3:80
            e[k] = 100(k - 1)^2 * e[k-1] - sum(e[j] * e[k-j] for j in 2:k-2; init = big(0)) ÷ 2
        end
        c = [BigFloat(e[k]) / big(25)^k for k in 1:80]
        c[1] = -big(4) / 25
        B = borel_atlas(c; tol = big"1e-10")
        @test abs(B.problem.action - 1) < 1e-20
        @test abs(stokes_constant(B) / sqrt(PainleveBorelOracle.action()) / PainleveBorelOracle.stokes() - 1) < 1e-18
        @test all(d -> d.matches, defects(B))
        r = borel_monodromy(B, lasso(big"0.9", big"1.0"; turns = 2))
        @test unique(r.sheets) == [1, 2]
        @test abs(last(r.values) - first(r.values)) < 1e-20
    end
end
