module TestAtlasWeierstrass
using Test
include(joinpath(@__DIR__, "..", "..", "examples", "weierstrass_atlas.jl"))
using PadeTaylor: PadeKernel

# Target E1 on a smaller box: 39 double poles.
@testset "An atlas of ℘ over a pole field" begin
    setprecision(BigFloat, 256) do
        z₀ = 1.36
        seed = Germ(complex(z₀), ComplexF64.(central(laurent(big(2), 100), complex(big(z₀)))))
        w = Closed(z₀, seed.state)
        A = Atlas(ODE((z, u, p) -> 6u^2; order=2), seed; tol=1e-12, kernel=PadeKernel(18, 18))
        @test iscovered(cover!(A, Box(-8, 8, -8, 8); maxcharts=1000))
        @test length(A) < 8 * 39
        ps = filter(p -> abs(real(p.location)) <= 8 && abs(imag(p.location)) <= 8, poles(A))
        @test length(ps) == poles_in(w, 8) == 39
        @test all(p -> p.multiplicity == 2 && pole_error(w, p.location) <= p.error, ps)
        @test maximum(p -> pole_error(w, p.location), ps) < 1e-13
        zs = [complex(8(2mod(k * 0.7548776662466927, 1) - 1), 8(2mod(k * 0.5698402909980532, 1) - 1)) for k in 1:400]
        errors = [chordal(big.(homogeneous(A, z)), w(z)) for z in zs]
        @test all(errors .<= chordal_error_at.(Ref(A), zs) .<= 2e-12)
        @test maximum(errors) < 1e-12
        @test all(d -> d.matches, defects(A))
        # Neither the number of tasks nor that of threads changes anything.
        for tasks in (1, 3)
            C = Atlas(A.problem, seed; tol=1e-12, kernel=PadeKernel(18, 18))
            cover!(C, Box(-8, 8, -8, 8); tasks)
            @test [c.domain for c in A] == [c.domain for c in C]
            @test [p.location for p in poles(C; tasks)] == [p.location for p in poles(A)]
            @test isequal(defects(C; tasks), defects(A))
            @test read(C, zs; tasks) == A.(zs)
        end
        @test read(A, reshape(zs, 20, 20)) == reshape(A.(zs), 20, 20)
        @test_throws Exception read(A, [100.0 + 0im])
        @test isconcretetype(eltype(A.charts))
        # Two builds agree through the poles.
        B = Atlas(A.problem, seed; tol=1e-12)
        cover!(B, Box(-4, 4, -4, 4))
        @test all(d -> d.matches, compare(A, B))
    end
end
end
