module TestAtlasGrowth
using PadeTaylor
using Test

@testset "A corner of a second component with only one disc" begin
    cover = Cover(UnionDomain([Point(0.0), Point(4.0)]), [Disc(0.0, 1.0)])
    v = PadeTaylor.Vertex(PadeTaylor.CORNER, 2; piece=1)
    @test PadeTaylor._location(cover, v) == 4.0
end

@testset "Cover-driven continuation" begin
    eq = ODE((z, u, v) -> -u; order=2)
    seed() = Atlas(eq, Germ(0.0im, (0.0, 1.0)); kernel=TaylorKernel(), order=26, tol=1e-10)
    A = seed()
    box = Box(-8, 8, -4, 4)
    @test cover!(A, box; maxcharts=0).reason === :limit
    @test iscovered(cover!(A, box))
    @test coverage(A, box) isa Covered
    @test cover!(A, box).added == 0
    @test all(d -> d.matches, defects(A))
    @test maximum(z -> abs(A(z)-sin(z)), (x+y*im for x in -8:0.5:8 for y in -4:0.5:4)) < A.tol
    # Target.gain_iff, Target.covered_iff. Replay the front independently.
    cover = Cover(box)
    for c in A
        @test extends(cover, c.domain)
        push!(cover, c.domain)
    end
    @test iscovered(cover)
    for target in (12.0, [-10.0, 10.0], Segment(-10, 10), Polyline([-8, 0, 8+im]))
        B = seed()
        @test iscovered(cover!(B, target))
        @test iscovered(B, target)
    end
    @test_throws InvalidDomain cover!(A, big"0.1")
    @test_throws ArgumentError cover!(A, box; step=1)
    @test_throws ArgumentError cover!(Atlas(), 3)
end
end
