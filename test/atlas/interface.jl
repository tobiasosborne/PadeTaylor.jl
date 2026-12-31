module TestAtlasInterface
using PadeTaylor
using Test

@testset "Germs, chart coordinates and ownership" begin
    eq = ODE((z, u, p) -> -u; order=2)
    g = Germ(0.0im, (0.0, 1.0); sheet=:sine)
    A = Atlas(eq, g; kernel=TaylorKernel(), order=26, tol=1e-10)
    @test length(A) == 1
    @test (A[1].germ.z, A[1].germ.state, A[1].germ.sheet) == (g.z, g.state, g.sheet) # in 32 digits
    @test A[1].sheet === :sine
    @test A[1].profile.germ_tol < A[1].profile.tol
    z = 0.1 + 0.2im
    @test z in germ_domain(A[1])
    @test to_local(A[1].coordinate, z) in germ_domain(errorprofile(A[1]))
    @test A(z) ≈ sin(z)
    @test last(derivatives(A, z, Val(2))) ≈ cos(z)
    @test germ_at(A, z).sheet == :sine
    @test_throws NotCoveredError A(z; sheet=:other)
    @test_throws NotCoveredError A(1e6)
    @test error_at(A, z) >= 0

    c = Chart(Affine(0, 2), ClosedForm((sin, cos)); sheet=:sine, profile=1e-15)
    B = Atlas(c)
    glue!(B, Chart(Affine(1, 2), sin; sheet=:sine, profile=1e-15))
    @test owner(B, 0.5) == 1
    @test owner(B, 1) == 2
    @test nerve(B) == [(1, 2)]
    @test_throws GlueMismatch glue!(B, Chart(Affine(1, 2), cos; sheet=:sine))
    @test length(B) == 2
    glue!(B, Chart(Affine(1, 2), cos; sheet=:cosine))
    @test B(1; sheet=:cosine) == cos(1)
    @test B(1; sheet=:sine) == sin(1)
    @test containing(B, 0.5) == [1, 2, 3]
    @test compare(B, B, 0.5) == 0
    @test all(d -> d.matches, compare(B,B))
    @test restrict(B, Disc(0, 1))(0.5) == sin(0.5)
    @test pullback(Inversion(), B)(2) == sin(0.5)
    @test map(x -> 2x, B; lipschitz=2)(0.5) == 2sin(0.5)
    @test length(merge(B, B)) == 6
end
end

module TestHomogeneousAtlas
using PadeTaylor
using Test

@testset "Homogeneous chart vectors" begin
    eq = ODE((z, u, p) -> -u; order = 2)
    A = Atlas(eq, Germ(0.0im, (0.0, 1.0)); homogeneous = true)
    @test isconcretetype(eltype(A.charts))
    @test A(0.1) ≈ sin(0.1)
    @test_throws ArgumentError glue!(A, Chart(Affine(0, 1), sin); check = false)
end
end
