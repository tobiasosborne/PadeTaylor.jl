# Domains: membership, distances, bounding boxes, depth and relations with discs, against
# distances computed another way and points of the boundary computed from angles.

module DomainTests

# Runs once: optimizing takes longer than it saves.
Base.Experimental.@compiler_options optimize = 0

using PadeTaylor, Random, Test
using PadeTaylor: Root
using ..Families: Families, Q, q, disc, exactly, gauss
using ..Oracles: excess, boundary

solid(T) = !(T isa Union{Point, Segment, Polyline})
"Kinds 1 to 7 are connected and simple; 3 is a segment."
function cases(kinds, n, seed)
    out = Domain{Float64}[]
    for k in kinds, i in 1:n
        push!(out, Families.generic(Xoshiro(seed + 100k + i), k)[1])
    end
    return out
end
size(T) = (b = boundingbox(T); max(b.x1 - b.x0, b.y1 - b.y0))
"Points around the domain, most of them near its boundary."
around(rng, T, n) = [z + size(T) * 10.0^(-3rand(rng)) * gauss(rng) for z in rand(rng, boundary(T, 50), n)]

@testset "Membership and distance" begin
    rng = Xoshiro(1)
    for T in cases(1:9, 4, 10)
        eps = 1.0e-13 * (1 + size(T))
        zs = T isa Union{Polyline, UnionDomain} ? [gauss(rng) for _ in 1:100] : around(rng, T, 100)
        # `excess` is positive exactly outside.
        @test all(z -> abs(excess(T, z)) < eps || (z in T) == (excess(T, z) < 0), zs)
        @test all(z -> (z in T) == (q(z) in exactly(T)), zs)
        solid(T) || continue
        @test all(z -> abs(signeddistance(T, z)) < eps || (signeddistance(T, z) < 0) == (z in T), zs)
    end
end

@testset "The size of the distance" begin
    rng = Xoshiro(2)
    for T in cases(1:7, 3, 20)
        n = 4000
        edge = boundary(T, n)
        step = 10 * size(T) / n
        for z in around(rng, T, 20)
            true_ = minimum(p -> abs(p - z), edge) # too large by at most step²/true_ or step
            d = abs(signeddistance(T, z))
            @test d <= true_ + 1.0e-12
            isexactdistance(T) && @test d >= true_ - min(step, step^2 / true_)
        end
        @test isexactdistance(T) == !(T isa BernsteinEllipse)
    end
    two = UnionDomain([ClosedDisc(0.0, 1.0), ClosedDisc(3.0, 1.0)])
    @test signeddistance(two, 1.5) == 0.5 && !isexactdistance(two)
end

@testset "Bounding boxes" begin
    for T in cases(1:7, 6, 30)
        edge = boundary(T, 4000)
        b = boundingbox(T)
        low, high = complex(b.x0, b.y0), complex(b.x1, b.y1)
        slack = 1.0e-5 * size(T) # the boundary is sampled
        for part in (real, imag)
            @test part(low) - 1.0e-14 <= minimum(part, edge) <= part(low) + slack
            @test part(high) - slack <= maximum(part, edge) <= part(high) + 1.0e-14
        end
    end
    @test boundingbox(Disc(1 // 1 + 1im, 2 // 1)) isa Box
    b = boundingbox(UnionDomain([Point(0.0), Point(3.0 + 4.0im)]))
    @test 3 + 4im in b && 0 in b
    huge = Box(-floatmax(Float64), floatmax(Float64), -1.0, 1.0)
    @test boundingbox(huge) == huge
end

# Lean: depth_convex_eq_one_iff, depth_convex_lt_one_iff, depth_convex_similarity, distGauge_eq_one_iff, distGauge_similarity, annulusDepth_eq_one_iff
@testset "Depth is a gauge" begin
    rng = Xoshiro(3)
    for T in cases((1, 2, 4, 5, 6, 7), 4, 40)
        c = center(T)
        @test c in T && depth(T, c) < 1.0e-12
        @test all(z -> abs(depth(T, z) - 1) < 1.0e-9, boundary(T, 40))
        zs = around(rng, T, 60)
        @test all(z -> abs(excess(T, z)) < 1.0e-12 || (depth(T, z) < 1) == (z in T), zs)
        # It grows in proportion along rays, for convex domains.
        T isa Union{Sector, Annulus} ||
            @test all(z -> isapprox(depth(T, c + 3 * (z - c)), 3 * depth(T, z); rtol = 1.0e-10), zs)
        # It moves with the domain.
        λ, μ = T isa Box ? 2.5 : gauss(rng), gauss(rng)
        S = Families.image(T, λ, μ)
        @test all(z -> isapprox(depth(S, λ * z + μ), depth(T, z); atol = 1.0e-8, rtol = 1.0e-8), zs)
        # It is continuous, also across the boundary.
        @test all(z -> abs(depth(T, z + 1.0e-9 * size(T)) - depth(T, z)) < 1.0e-5, zs)
    end
    # Closed forms.
    @test depth(Disc(1.0, 2.0), 2.0) == 0.5 && depth(Box(-1.0, 1.0, -2.0, 2.0), 0.5 + 1.5im) == 0.75
    @test depth(BernsteinEllipse(-1.0, 1.0, 2.0), 1.25) ≈ 1 && depth(BernsteinEllipse(-1.0, 1.0, 2.0), 0.75im) ≈ 1
    @test depth(Disc(0 // 1, Root(2 // 1)), 1 // 1 + 1im) == 1
    for T in (Point(0.0), Segment(0.0, 1.0), Polyline([0.0im, 1.0 + 0im]))
        @test_throws InvalidDomain depth(T, 0.0)
    end
    # Reflex sectors across all openings (especially (π, 3π/2)) keep center inside and depth positive outside.
    for θ in (180, 181, 225, 269, 270, 315), α in (0, 37, 123), r0 in (0.0, 0.5)
        s = Sector(1.0 - 2.0im, r0, 2.0, cis(deg2rad(α)), cis(deg2rad(α + θ)))
        c = center(s)
        @test c in s && depth(s, c) < 1.0e-12 && signeddistance(s, c) < 0
    end
    # Stadium depth does not overflow on extreme aspect ratios or large coordinates.
    @test isapprox(depth(Stadium(0.0, 2.0e160, 1.0), 1.5e160), 0.5; rtol = 1.0e-12)
    @test isapprox(depth(Stadium(0.0, 2.0, 1.0), 1.0e200), 5.0e199; rtol = 1.0e-12)
end

# Lean: bisector_eq_sphere, bisector_eq_line
@testset "Equal depth in two discs" begin
    # The circle of Apollonius of (0, 1) and (3, 2): |z| = |z - 3|/2, centre -1, radius 2.
    a, b = Disc(0 // 1, 1 // 1), Disc(3 // 1, 2 // 1)
    for w in (1 // 1 + 0im, (3 + 4im) // 5, (-4 + 3im) // 5, -1im // 1)
        z = -1 + 2 * w
        @test depth(a, z) == depth(b, z)
        index = DiscIndex([Disc(0 // 1, 10 // 1), Disc(3 // 1, 20 // 1)]) # the same bisector
        @test owner(index, z) == 1
        @test owner(index, -1 + 2 * w * 1001 // 1000) == (owner(index, -1 + 2 * w * 999 // 1000) == 1 ? 2 : 1)
    end
end

@testset "Disjoint from, inside of and around a disc" begin
    rng = Xoshiro(4)
    for i in 1:140
        T = Families.latticetarget(rng, mod1(i, 7))
        d = disc(Families.latticepoint(rng, 5), rand(rng, 1:20) // 2)
        c, r = ComplexF64(d.center), sqrt(Float64(d.radius.square))
        edge = boundary(T, 4000)
        inside = T isa Segment ? false : excess(T, c) < 0
        near, far = minimum(z -> abs(z - c), edge), maximum(z -> abs(z - c), edge)
        # Decided by the sampled boundary, unless too close to call.
        abs(near - r) > 0.02 && @test isdisjoint(T, d) == (!inside && near > r)
        abs(far - r) > 0.02 && @test issubset(T, d) == (far < r)
        abs(near - r) > 0.02 && @test issubset(d, T) == (inside && near > r)
    end
end

@testset "Discs that touch a domain" begin
    T = Box(q(0), q(4), q(0), q(4))
    @test isdisjoint(T, disc(-1 + 1im, 1)) && !isdisjoint(T, disc(-1 + 1im, 1 + 1 // big(10)^30))
    @test isdisjoint(disc(-1 - 1im, 2), T) && !isdisjoint(T, disc(-1 - 1im, 2 + 1 // big(10)^30))
    @test disc(1 + 1im, 1) ⊆ T && !(disc(1 + 1im, 1 + 1 // big(10)^30) ⊆ T)
    A = Annulus(q(0) + 0im, Root(q(1)), Root(q(9)))
    @test disc(2, 1) ⊆ A && !(disc(2, 1 + 1 // big(10)^30) ⊆ A) && !(disc(0, 9) ⊆ A)
    E = BernsteinEllipse(q(-1) + 0im, q(1) + 0im, q(2)) # half axes 5/4 and 3/4
    @test disc(0, 9 // 16) ⊆ E && !(disc(0, 9 // 16 + 1 // big(10)^30) ⊆ E)
    @test isdisjoint(E, disc(9 // 4, 1)) && !isdisjoint(E, disc(9 // 4, 1 + 1 // big(10)^30))
    @test !(E ⊆ disc(0, 25 // 16)) && E ⊆ disc(0, 25 // 16 + 1 // big(10)^30)
    @test_throws InvalidDomain disc(0, 1) ⊆ Polyline(complex.(q.([0, 1])))
end

@testset "Numbers of another type are not rounded across the boundary" begin
    ε = 1 // big(10)^30
    for one_ in (1 // big(1), big"1.0"), (T, open) in ((Disc(0.0, 1.0), true), (ClosedDisc(0.0, 1.0), false))
        @test (one_ - ε in T) && !(one_ + ε in T) && (1 in T) == !open
    end
    @test π in Disc(3, 1) && !(NaN in Disc(0 // 1, 1 // 1))
    # Ends that differ as given and agree in the common number type.
    @test_throws InvalidDomain Segment(1 // 3, 1 / 3)
    @test_throws InvalidDomain Stadium(1 // 3, 1 / 3, 1.0)
    @test_throws InvalidDomain Box(2^53, 2^53 + 1, 0, 1)
    @test_throws InvalidDomain BernsteinEllipse(-1.0, 1.0, 1 + 1 // 2^60)
    @test Polyline([2^53, 2^53 + 1]).vertices == [2.0^53]
    # The size of a box may overflow, its answers do not.
    @test !iscovered(Box(-1.5e308, 1.5e308, 0.0, 1.0), [Disc(0.0, 1.0)])
end

@testset "A small sector with a far apex is in its bounding box" begin
    for k in 0:3
        R, u = 1.0e10 + 1, 3.0 + 4.0im
        turn = 1.0im^k
        S = Sector(-6.0e9 * turn - 8.0e9im * turn, 1.0e10 - 1, R, u * turn, (u + 1.0e-6im) * turn)
        b, z = boundingbox(S), q(S.apex) + q(R) // 5 * q(u * turn) # a corner, exactly
        @test q(b.x0) <= real(z) <= q(b.x1) && q(b.y0) <= imag(z) <= q(b.y1)
    end
end

@testset "Data that describe no domain are refused" begin
    for make in (
            () -> Disc(0.0, 0.0), () -> Disc(0.0, -1.0), () -> Disc(NaN, 1.0), () -> Disc(0.0, Inf), () -> ClosedDisc(0.0, 0.0),
            () -> Box(1.0, 0.0, 0.0, 1.0), () -> Segment(1.0, 1.0), () -> Stadium(0.0, 0.0, 1.0), () -> Stadium(0.0, 1.0, 0.0),
            () -> Annulus(0.0, 2.0, 1.0), () -> Sector(0.0, 0.0, 1.0, 1.0, 2.0), () -> Sector(0.0, 0.0, 1.0, 0.0, 1.0),
            () -> sector(0.0, 0.0, 1.0, 1.0, 1.0), () -> sector(0.0, 0.0, 1.0, 0.0, 7.0), () -> BernsteinEllipse(-1.0, 1.0, 1.0),
            () -> BernsteinEllipse(1.0, 1.0, 2.0), () -> Root(-1.0), () -> Root(0 // 1),
        )
        @test_throws InvalidDomain make()
    end
end

end # module
