module TestAtlasPoles
using PadeTaylor
using PadeTaylor: singularities, tryowner, Feature
using Test

# `u = 1/(z - 1)²` solves `u″ = 6u²`: one double pole, at `z = 1`.
@testset "An atlas owns the poles its charts see" begin
    eq = ODE((z, u, p) -> 6u^2; order=2)
    A = Atlas(eq, Germ(0.0im, (1.0 + 0im, 2.0 + 0im)))
    seen = [s for s in singularities(A[1]) if s isa Feature && !(s.spurious || s.extrapolated || s.uncertain)]
    # The first chart already locates the pole.
    @test length(seen) == 1
    @test abs(only(seen).location - 1) < 1e-12
    @test only(seen).multiplicity == 2
    # Its read disc stops short of the pole, as does every later one: a disc on
    # which the absolute error meets the tolerance cannot contain an infinite
    # value. So no chart owns the pole, `poles` reports only owned poles, and
    # the box is never covered.
    report = cover!(A, Box(-0.5, 1.5, -0.5, 0.5); maxcharts=600)
    @test_broken iscovered(report)
    @test_broken tryowner(A, 1.0 + 0im) !== nothing
    @test_broken length(poles(A)) == 1
end
end
