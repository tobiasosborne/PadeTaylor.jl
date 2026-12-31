using PadeTaylor
using LinearAlgebra: det, tr
using Test

@testset "Monodromy by lifting paths into atlases" begin
    γ = lasso(1.0, 0)
    logeq = ODE((z, u) -> 1 / z; order = 1)
    p = liftpath(logeq, γ, 0.0; punctures = [0])
    @test only(p.state) ≈ 2π * im
    @test p.sheet == SheetWord([1])
    @test overlap_status(p.atlas, 1, length(p.atlas)) == :different_sheet
    q = liftpath(p.atlas, γ)
    @test only(q.state) ≈ 2π * im
    unfolded = pullback(inv(LogCoordinate()), q)
    @test maximum(abs(unfolded(t * im) - t * im) for t in range(0, 2π, length = 25)) < 1e-12

    power = ODE((z, u) -> 2u / (7z); order = 1)
    @test only(monodromy_matrix(power, γ; punctures = [0])) ≈ cispi(4 / 7)

    root = AlgebraicCurve((0, 2) => 1, (1, 0) => -1)
    r = liftpath(root, γ, 1.0)
    @test only(r.state) ≈ -1
    @test only(monodromy_action(root, lasso(1.0, 0; turns = 2))((1.0,))) ≈ 1
end

@testset "Painlevé VI characters" begin
    t = 0.5
    θ = (complex(13, 3) / 64, 21 / 64, 17 / 64, 13 / 16)
    state = (complex(53, 13) / 64, complex(35, -11) / 64)
    M = pvi_monodromy(t, state, θ)
    @test all(m -> isapprox(det(m), 1; atol = 1e-12), M)
    @test maximum(abs, tr.(M) .- 2 .* cospi.(θ[1:3])) < 1e-12
    χ = pvi_character(M, θ)
    @test abs(fricke(χ)) < 1e-12
    for k in (1, 2)
        back = pvi_braid(pvi_braid(χ, k), -k)
        @test maximum(abs, back.pairs .- χ.pairs) < 1e-12
        @test abs(fricke(pvi_braid(χ, k))) < 1e-12
    end
    σ, A = jimbo(χ)
    @test σ ≈ 0.6255244824573993 + 0.14192185191130674im
    @test A ≈ 1.4224223784695122 + 0.4525363183855026im
end
