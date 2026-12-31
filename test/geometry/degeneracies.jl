# Every degenerate position, in exact arithmetic. The discs are open, the targets
# closed; all expected answers follow by hand from that convention.

module DegeneracyTests

using PadeTaylor, Random, Test
using PadeTaylor: Root, ispoint
using ..Families: Families, Q, RootDisc, q, disc, discs, veiled

"Both kernels and the incremental structure in reverse order must agree on the answer."
function covered(T, ds)
    a = iscovered(veiled(T), ds)
    # oracle: independent the other kernel, and the same discs inserted in another order
    @test iscovered(veiled(T), ds; kernel = Exact()) == a == iscovered(veiled(T), reverse(ds))
    return a
end
answer(T, ds) = coverage(veiled(T), ds)
witness(T, ds) = answer(T, ds).witness
isat(p::ExposedPoint, z) = p in Point(complex(q(z)))

box(x0, x1, y0, y1) = Box(q(x0), q(x1), q(y0), q(y1))
ball(c, s) = ClosedDisc(complex(q(c)), Root(q(s)))
segment(a, b) = Segment(complex(q(a)), complex(q(b)))
const NONE = RootDisc[]

# oracle: exact
@testset "Tangent discs" begin
    # From outside, at 1. The point of contact is in neither open disc.
    pair = [disc(0, 1), disc(2, 1)]
    for T in (segment(0, 2), segment(1, 1 + 1im), Point(q(1) + 0im))
        @test !covered(T, pair)
        @test isat(witness(T, pair), 1)
        @test covered(T, [pair; disc(1, 1 // 10^12)]) == !(T isa Segment && T.b == 1 + 1im)
    end
    # In the interior of a target with area, closed up by a third disc through or around 1.
    T = box(9 // 10, 11 // 10, 0, 1 // 100)
    @test !covered(T, [pair; disc(1 + 1im, 1)])        # 1 is on all three circles
    @test isat(witness(T, [pair; disc(1 + 1im, 1)]), 1)
    @test covered(T, [pair; disc(1 + 1im, 1 + 1 // 100)])
    # From inside, at 2: the small closed disc touches the circle of the large one.
    @test !covered(ball(1, 1), [disc(0, 4)])
    @test isat(witness(ball(1, 1), [disc(0, 4)]), 2)
    @test covered(ball(1, 1), [disc(0, 4), disc(2, 1 // 10^12)])
    @test covered(ball(1, 1), [disc(0, 4 + 1 // big(10)^30)])
    # The exposed arc is the single point of contact.
    arc = only(filter(a -> a.disc == 1, answer(ball(1, 1), [disc(0, 4), disc(1, 1)]).arcs))
    @test ispoint(arc) && isat(arc.from, 2)
    # Two open discs, one touching the other from inside.
    @test !covered(ball(1, 1), [disc(1, 1), disc(0, 4)])
    @test isat(witness(ball(1, 1), [disc(1, 1), disc(0, 4)]), 2)
end

# oracle: exact
@testset "Circles through one point" begin
    T, ds = Families.pinhole(0)
    @test !covered(T, ds)
    @test isat(witness(T, ds), 0)
    @test covered(T, [ds; disc(1 // 7, 1 // 49 + 1 // big(10)^40)])
    @test !covered(T, [ds; disc(1 // 7, 1 // 49)])     # a fourth circle through 0
    @test covered(Families.pinhole(-1 // big(10)^40)...)
    @test !covered(Families.pinhole(1 // big(10)^40)...)
    # The arcs left are the point 0 on each of the three circles.
    arcs = answer(T, ds).arcs
    @test sort([a.disc for a in arcs]) == [1, 2, 3]
    @test all(a -> ispoint(a) && isat(a.from, 0), arcs)
    # Two pairs of tangent circles, all through 0. Every one of them has 0 as an exposed
    # arc, whichever arithmetic finds it.
    four, small = [disc(1, 1), disc(-1, 1), disc(1im, 1), disc(-1im, 1)], ball(0, 1 // 100)
    @test isat(witness(small, four), 0)
    for (target, family) in ((T, ds), (small, four)), kernel in (Filtered(), Exact())
        arcs = coverage(Cover(veiled(target), family; kernel)).arcs
        @test sort([a.disc for a in arcs]) == eachindex(family)
        @test all(a -> ispoint(a) && isat(a.from, 0), arcs)
    end
end

# oracle: independent the same question at the default precision
@testset "The precision set for BigFloat does not matter" begin
    T, ds = ball(0, 1), [disc(complex(cos(k) |> Q ∘ Float32, sin(k) |> Q ∘ Float32), 1 // 2) for k in 1:9]
    ends(arcs) = [(a.disc, a.from.vertex, a.to.vertex, a.full) for a in arcs]
    @test ends(answer(T, ds).arcs) == setprecision(() -> ends(answer(T, ds).arcs), BigFloat, 12)
end

# oracle: exact
@testset "Coincident, nested and distant discs" begin
    T = ball(0, 1)
    once, twice = answer(T, [disc(0, 1)]), answer(T, [disc(0, 1), disc(0, 1)])
    @test !covered(T, [disc(0, 1)]) && !covered(T, [disc(0, 1), disc(0, 1)])
    @test [(a.disc, a.full) for a in once.arcs] == [(1, true)]
    @test [(a.disc, a.full) for a in twice.arcs] == [(1, true), (2, true)]
    @test covered(T, [disc(0, 1), disc(0, 1), disc(0, 1 + 1 // big(10)^20)])
    # A disc in another changes nothing, whichever comes first.
    @test covered(T, [disc(0, 4), disc(0, 1), disc(1, 1 // 4)])
    @test !covered(ball(0, 5), [disc(0, 4), disc(0, 1), disc(1, 1 // 4)])
    @test [a.disc for a in answer(ball(0, 5), [disc(0, 1), disc(0, 4)]).arcs] == [2]
    # One disc around the whole target.
    for T in (box(-1, 1, -1, 1), ball(0, 1), segment(-1, 1im), Annulus(q(0) + 0im, Root(q(1)), Root(q(2))))
        @test covered(T, [disc(0, 201 // 100)])
    end
    @test !covered(box(-1, 1, -1, 1), [disc(0, 2)])    # the corners are on the circle
    # Discs that miss the target, or only touch it.
    T = box(0, 1, 0, 1)
    @test !covered(T, [disc(5, 1), disc(-1, 1)])
    @test isempty(filter(a -> a.disc == 1, answer(T, [disc(5, 1), disc(-1, 1)]).arcs))
    @test length(answer(T, [disc(5, 1)]).corners) == 4
end

# oracle: exact
@testset "Holes that are single points" begin
    # Unit squares, discs through their corners: exactly the centres are left.
    grid(s) = discs([complex(i, j) for i in 0:3 for j in 0:3], s)
    T = box(0, 3, 0, 3)
    @test !covered(T, grid(1 // 2))
    @test covered(T, grid(1 // 2 + 1 // big(10)^30))
    a = answer(T, grid(1 // 2))
    @test isempty(a.corners)
    @test length(a.arcs) == 4 * 9 && all(ispoint, a.arcs)
    centres = [complex(i, j) + (1 + 1im) // 2 for i in 0:2 for j in 0:2]
    @test all(c -> count(x -> isat(x.from, c), a.arcs) == 4, centres)
    # A target that avoids those points is covered; one that ends at a hole is not.
    @test covered(box(0, 1 // 2 - 1 // 1000, 0, 3), grid(1 // 2))
    @test !covered(box(0, 1 // 2, 0, 3), grid(1 // 2))
    # The critical triangular lattice, its spacing a rational within 1e-23 of equilateral.
    for k in (12, 41)
        h = Families.halfroot3(k)
        R = Families.circumradius(h)
        @test !covered(Families.triangular(2, h, R^2)...)
        @test !covered(Families.triangular(2, h, R^2 * (1 - 1 // big(10)^12)^2)...)
        @test covered(Families.triangular(2, h, R^2 * (1 + 1 // big(10)^12)^2)...)
        # Radius exactly 1/√3: enough for triangles a little lower than equilateral only.
        @test covered(Families.triangular(2, h, 1 // 3)...) == iseven(k)
    end
end

const RIM = [complex(x, y) // 5 for (x, y) in ((5, 0), (4, 3), (3, 4), (0, 5), (-3, 4), (-4, 3), (-5, 0), (-4, -3), (-3, -4), (0, -5), (3, -4), (4, -3))]

# oracle: exact
@testset "Intersections and unions with holes" begin
    # A ring of discs covers an annulus and leaves the hole, which is not in the target.
    ring = discs(3 // 2 .* RIM, 9 // 16)
    T = Annulus(q(0) + 0im, Root(q(1)), Root(q(4)))
    @test covered(T, ring)
    @test !covered(ball(0, 4), ring)
    @test covered(ball(0, 4), [ring; disc(0, 1)])
    @test !covered(T, ring[2:end])
    # A disc across the hole of an annulus meets it in two pieces, of which one is covered.
    left, right = disc(-3 // 2, 9 // 16), disc(3 // 2, 9 // 16)
    bar = Annulus(q(0) + 0im, Root(q(9 // 4)), Root(q(9 // 4 + 1 // 1000)))
    c = Cover(veiled(bar), [left])
    @test extends(c, disc(0, 9)) && extends(c, right) && !extends(c, disc(-3 // 2, 1 // 2))
    # A sector of more than half a turn and a disc that meets only its two ends.
    pac = Sector(q(0) + 0im, Root(q(1)), Root(q(4)), q(2) + 1im, q(2) - 1im)
    mouth = disc(2, 5 // 4)
    c = Cover(veiled(pac), [disc(6 // 5 + 3im // 5, 1)])  # covers the piece at the upper end
    @test extends(c, mouth) && !extends(c, disc(6 // 5 + 3im // 5, 1 // 4))
    @test imag(gain(c, mouth).value) < 0
    @test !extends(Cover(veiled(pac), [disc(3 // 2, 4)]), mouth)
end

# oracle: exact
@testset "Empty families and targets without area" begin
    for T in (box(0, 1, 0, 1), ball(0, 1), segment(0, 1), Point(q(3) + 0im), Polyline(complex.(q.([0, 1, 2]))))
        @test !covered(T, NONE)
        w = witness(T, NONE)
        @test w in veiled(T) && isempty(w.discs)
    end
    p = Point(q(1) + 0im)
    @test !covered(p, [disc(0, 1)]) && covered(p, [disc(0, 1 + 1 // big(10)^50)])
    # A segment inside a circle's chord, along a tangent, and through a tangency.
    @test covered(segment(-3 // 5, 3 // 5), [disc(4im // 5, 1 + 1 // big(10)^50)])
    @test !covered(segment(-3 // 5, 3 // 5), [disc(4im // 5, 1)])
    @test !covered(segment(-1, 1), [disc(1im, 1), disc(-1im, 1)])
    # Two points: both have to be covered, and the witness is the other one.
    two = UnionDomain([Point(q(0) + 0im), Point(q(3) + 0im)])
    @test isat(answer(two, [disc(0, 1)]).witness, 3)
    @test covered(two, [disc(0, 1), disc(3, 1)])
    @test iscovered(veiled(Polyline(complex.(q.([0, 1, 1 + 1im])))), [disc(0, 1), disc(1 + 1im // 2, 1 // 2)])
end

# oracle: exact
@testset "One point of contact with every kind of boundary piece" begin
    rng = Xoshiro(1)
    for k in 1:13, _ in 1:3
        T, p, n = Families.piece(rng, k)
        T = Families.exactly(T)
        t = complex(-imag(n), real(n))
        # Four large circles through p. Whatever lies within 70 of p is in one of the discs, except p.
        around = [disc(p + 50 * w, 2500) for w in (n, -n, t, -t)]
        @test !covered(T, around) && isat(witness(T, around), p)
        @test covered(T, [around; disc(p, 1 // big(10)^40)])
        # Pieces that bulge: one circle that touches from inside, and nothing crosses anything.
        k in (1, 5, 7, 12, 13) || continue
        @test !covered(T, around[2:2]) && isat(witness(T, around[2:2]), p)
        @test isat(gain(Cover(veiled(T), around[2:2]), disc(p, 1 // 100)), p)
        @test covered(T, [disc(p - 50 * n, 2500 + 1 // big(10)^40)])
        @test !covered(T, [disc(p - 50 * n, 2500 - 1 // big(10)^40)])
    end
end

# oracle: pinned a point of contact on an arc was dropped when its existence was in doubt
@testset "A circle around a sector that touches its arc" begin
    T = Sector(q(3) - 2im, Root(q(3)), Root(q(4)), q(-2) + 1im, q(1) - 1im)
    @test !covered(T, [disc(3 - 1im, 9)]) && isat(witness(T, [disc(3 - 1im, 9)]), 3 - 4im)
    T = Sector(q(-4) - 1im, q(0), Root(q(4)), q(2) + 0im, q(-2) + 2im)
    @test !covered(T, [disc(-4 - 2im, 9)]) && isat(witness(T, [disc(-4 - 2im, 9)]), -4 + 1im)
end

# oracle: pinned an endless search for the root at infinity of the ellipse's parametrisation
@testset "A circle through the far vertex of an ellipse" begin
    T = BernsteinEllipse(0 // 1 - 2 // 1 * im, -3 // 1 + 4 // 1 * im, 3 // 1)
    centres = [1 + 3im, -4 - 3im, 1 - 5im, 1 + 4im, 3 - 1im, 3 + 3im, 4 + 5im, -2 - 3im, -2 - 3im]
    ds = [disc(c, s) for (c, s) in zip(centres, (7, 4, 1, 1 // 2, 9 // 2, 9 // 2, 1, 6, 7 // 2))]
    a = answer(Families.exactly(T), ds)
    @test a isa NotCovered && all(d -> !(a.witness in d), ds)
end

end # module
