module TestAtlasPoles
using PadeTaylor
using PadeTaylor: singularities, tryowner, Feature
using Test

# `u = 1/(z - 1)²` solves `u″ = 6u²`: one double pole, at `z = 1`.
@testset "An atlas owns the poles its charts see" begin
    eq = ODE((z, u, p) -> 6u^2; order=2)
    A = Atlas(eq, Germ(0.0im, (1.0 + 0im, 2.0 + 0im)); kernel=PadeKernel(15, 15))
    seen = [s for s in singularities(A[1]) if s isa Feature && !(s.spurious || s.extrapolated || s.uncertain)]
    # The first chart already locates the pole. (At some other degrees the forecast from the rounding behind the exact pair
    # 0/2 ends the disc at 0.6, short of the pole.)
    @test length(seen) == 1
    @test abs(only(seen).location - 1) < 1e-12
    @test only(seen).multiplicity == 2
    # Its read disc is measured on the sphere and contains the pole.
    @test 1.0 + 0im in A[1]
    @test error_at(A[1], only(seen).location) > 1e10
    @test chordal_error_at(A[1], 1.0) < 1e-10
    @test chordal(homogeneous(A[1], 1.0), (1, 0)) < 1e-10
end

@testset "An atlas owns its poles, $(isnothing(kernel) ? "default kernel" : "[15/15]")" for kernel in (nothing, PadeKernel(15, 15))
    eq = ODE((z, u, p) -> 6u^2; order=2)
    A = Atlas(eq, Germ(0.0im, (1.0 + 0im, 2.0 + 0im)); kernel)
    report = cover!(A, Box(-0.5, 1.5, -0.5, 0.5); maxcharts=600)
    @test iscovered(report)
    @test length(A) < 20
    @test tryowner(A, 1.0 + 0im) !== nothing
    p = only(poles(A))
    @test abs(p.location - 1) <= p.error < 1e-9
    @test p.multiplicity == 2
    # Germs are taken at regular points, and the state meets the germ tolerance there.
    @test all(c -> abs(c.germ.z - 1) > 0.1, A)
    @test !(1.0 + 0im in germ_domain(A[1]))
    # Outside the reported disc the absolute error meets an absolute tolerance. A read at the rim of
    # a chart may be off by tol (1 + |u|²).
    r = pole_radius(A, p; tol=1e-8)
    @test 0 < r < 0.5
    for k in 0:11
        z = p.location + 1.05r * cispi(k / 6)
        z in A && @test abs(A(z) - 1 / (z - 1)^2) <= 1e-8
    end
    for x in -0.5:0.05:1.5, y in -0.5:0.05:0.5
        z = complex(x, y)
        @test chordal(homogeneous(A, z), (1, (z - 1)^2)) <= chordal_error_at(A, z)
    end
    @test all(d -> d.matches, defects(A))
end

# `lean/PadeTaylor/Atlas/PoleExamples.lean`: 1/(1 - z), a solution of u′ = u², read from two
# discs, one of which contains the pole. They match on the overlap and through the pole.
@testset "A simple pole read from two charts" begin
    eq = ODE((z, u) -> u^2; order=1)
    A = Atlas(eq, Germ(0.0im, (1.0 + 0im,)))
    @test 1 in A[1]
    g = germ_at(A, 0.8im)
    glue!(A, makechart(Continuation(), eq, g; tol=A.tol, germ_tol=A.germ_tol, value_scale=A.scale))
    @test all(d -> d.matches, defects(A))
    p = only(poles(A))
    @test abs(p.location - 1) <= p.error < 1e-10
    @test p.multiplicity == 1
    @test p.residue ≈ -1
    for z in (0.3, 0.999, 1 + 1e-9, 1.1 + 0.2im), c in A
        z in c && @test chordal(homogeneous(c, z), (1, 1 - z)) <= chordal_error_at(c, z)
    end
end

@testset "Several poles in the disc of one chart" begin
    # u = tan z has poles at the odd multiples of π/2. One chart holds those at ±π/2 and ±3π/2.
    A = Atlas(ODE((z, u) -> 1 + u^2; order=1), Germ(0.0im, (0.0im,)))
    r = abs(A[1].coordinate.scale)
    known = [x for x in (-3:2:3) .* (π / 2) if abs(x) < r]
    @test length(known) >= 2
    ps = sort(poles(A); by=p -> real(p.location))
    @test length(ps) == length(known)
    @test all(abs.(getfield.(ps, :location) .- known) .<= getfield.(ps, :error) .< 1e-9)
    @test all(p -> p.residue ≈ -1, ps)
end
end

@testset "Distance to a zero of what the equation divides by" begin
    # u = z² solves u″ = u′²/(2u), which divides by u.
    d = PadeTaylor._divisors(ODE((z, u, du) -> du^2 / (2u); order=2))
    @test PadeTaylor._divisor_distance(d, 0.3 + 0im, [(0.09 + 0im, 0.6 + 0im)], 1e-6) ≈ 0.15 rtol = 1e-4 # |u/u′|
    @test isnothing(PadeTaylor._divisors(ODE((z, u, du) -> 6u^2 + z; order=2)))
end

@testset "Zeros and a-points" begin
    eq = ODE((z, u, v) -> -u; order=2) # cos, by Padé charts: simple zeros, and double points where it is 1 or -1
    atlas(error) = (B = Atlas(eq, Germ(0.3 + 0.1im, (cos(0.3 + 0.1im), -sin(0.3 + 0.1im)); error); kernel=PadeKernel(10, 10), tol=1e-10, germ_tol=1e-15);
        cover!(B, Box(-5.0, 5.0, -3.0, 3.0)); B)
    A = atlas(1e-16)
    # Rounding of the seed moves the amplitude off 1. A germ that claims to be exact gives the two points that this makes of the double one.
    near = filter(f -> abs(f.location) < 1, zeros(atlas(0); value=1))
    @test [f.multiplicity for f in near] == [1, 1] && 1e-9 < abs(near[1].location) < 1e-7
    zs = sort!(zeros(A); by=f -> real(f.location))
    @test length(zs) >= 4 && all(f -> f.multiplicity == 1, zs)
    @test all(f -> abs(cos(f.location)) <= f.error + 1e-15, zs)
    @test count(f -> abs(real(f.location)) < 5 && abs(imag(f.location)) < 3, zs) == 4
    ones = filter(f -> abs(real(f.location)) < 5 && abs(imag(f.location)) < 3, zeros(A; value=1))
    @test [f.multiplicity for f in ones] == [2] && abs(only(ones).location) <= only(ones).error && only(ones).leading ≈ -0.5
    @test count(f -> f.multiplicity == 2, zeros(A; value=-1)) == 2
    w = zeros(A; value=2im)
    @test all(f -> abs(cos(f.location) - 2im) <= 10f.error, w) && !isempty(w)
    # The a-points of 1/(1-z) from one chart, and none where the value is not taken
    c = Atlas(ODE((z, u, v) -> 2u * v; order=2), Germ(0.0im, (1.0 + 0im, 1.0 + 0im)); kernel=PadeKernel(10, 10), tol=1e-10)
    cover!(c, Box(-0.5, 2.0, -0.5, 0.5))
    @test isempty(zeros(c)) && only(zeros(c; value=2)).location ≈ 0.5
end
