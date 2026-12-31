# The spatial index against a search through all discs in exact arithmetic.

module IndexTests

using PadeTaylor, Random, Test
using PadeTaylor: Root
using ..Families: Families, Q, q, gauss

exactdepth(d, z) = abs2(q(z) - q(d.center)) / (d.radius isa Root ? q(d.radius.square) : q(d.radius)^2)

"Discs whose radii spread over `10^decades`, nested and scattered."
function scattered(rng, n, decades)
    return map(1:n) do _
        r = 10.0^(decades * (rand(rng) - 0.5))
        # Near 0 on the scale of the disc, or of a larger one: small discs sit in large ones.
        Disc(gauss(rng) * r * 10.0^(rand(rng) * 1.5), r)
    end
end
near(rng, d) = d.center + d.radius * 1.2 * sqrt(rand(rng)) * cis(2π * rand(rng))

"""
Compare all queries at `z` with the discs numbered in `alive`. The owner may differ from the
exact one only if the depths agree up to rounding.
"""
function complaint(index, discs, alive, z)
    inside = [i for i in alive if exactdepth(discs[i], z) < 1]
    containing(index, z) == inside || return "containing"
    o = tryowner(index, z)
    isempty(inside) && return o === nothing ? "" : "an owner that does not contain the point"
    o in inside || return "the owner does not contain the point"
    best = minimum(i -> exactdepth(discs[i], z), inside)
    return exactdepth(discs[o], z) <= best * (1 + Q(2)^-49) ? "" : "not the least depth"
end

function touchcomplaint(index, discs, alive, d::Disc)
    gap2(i) = abs2(q(discs[i].center) - q(d.center)) / (q(discs[i].radius) + q(d.radius))^2
    found = touching(index, d)
    issorted(found) && allunique(found) && issubset(found, alive) || return "touching: not a set of live discs"
    issubset([i for i in alive if gap2(i) <= 1], found) || return "touching: one is missing"
    return all(i -> gap2(i) < 1 + Q(2)^-40, found) ? "" : "touching: one is far away"
end
function touchcomplaint(index, discs, alive, b::Box)
    function gap2(i)
        c, r = q(discs[i].center), q(discs[i].radius)
        x = max(q(b.x0) - real(c), real(c) - q(b.x1), 0)
        y = max(q(b.y0) - imag(c), imag(c) - q(b.y1), 0)
        return (x^2 + y^2) / r^2
    end
    found = touching(index, b)
    issubset([i for i in alive if gap2(i) <= 1], found) && issubset(found, alive) || return "touching a box: one is missing"
    return all(i -> gap2(i) < 1 + Q(2)^-40, found) ? "" : "touching a box: one is far away"
end

"Insert, delete and ask in random order; the first complaint."
function exercise(rng, n, decades)
    discs = scattered(rng, n, decades)
    index = DiscIndex{Disc{Float64, Float64}}()
    alive = Int[]
    for (k, d) in enumerate(discs)
        push!(index, d)
        push!(alive, k)
        if rand(rng) < 0.25
            i = popat!(alive, rand(rng, eachindex(alive)))
            delete!(index, i)
        end
        length(index) == length(alive) || return "length"
        z = near(rng, discs[rand(rng, 1:k)])
        why = complaint(index, discs, alive, z)
        isempty(why) || return why
        e = discs[rand(rng, 1:k)]
        why = touchcomplaint(index, discs, alive, Disc(near(rng, e), e.radius * 4.0^randn(rng)))
        isempty(why) || return why
        w = e.radius * complex(rand(rng), rand(rng))
        why = touchcomplaint(index, discs, alive, Box(e.center - 2w, e.center + w))
        isempty(why) || return why
    end
    return ""
end

@testset "Insertions, deletions and queries interleaved" begin
    jobs = [(seed, n, decades) for seed in 1:4 for (n, decades) in ((120, 0.1), (120, 1), (160, 6), (80, 40))]
    out = Vector{String}(undef, length(jobs))
    Threads.@threads for j in eachindex(jobs)
        out[j] = exercise(Xoshiro(jobs[j][1]), jobs[j][2:3]...)
    end
    @test out == fill("", length(jobs))
end

@testset "Discs that touch the axes, and centres that are rounded" begin
    # The edge of the query disc is 0. Every level has to put it in the same cell.
    index = DiscIndex([[Disc(0.5 * 1.0im^k, 0.75) for k in 0:3]; Disc(100.0im, 20.0)])
    @test all(k -> touching(index, Disc(3 * 1.0im^k, 3.0)) == [1, 2, 3, 4], 0:3)
    rng = Xoshiro(11)
    side() = rand(rng, 1:12) / rand(rng, (1, 4, 16))
    function axial()
        r = side()
        return Disc(rand(rng, ((1 + 0im), 1im, 1 + 1im)) * rand(rng, (-1, 1)) * r + rand(rng, (0, 1, 1im)) * side(), r)
    end
    @test all(1:60) do _
        ds = [axial() for _ in 1:12]
        push!(ds, Disc(1000.0 + 0im, 200.0))
        index = DiscIndex(ds)
        all(d -> isempty(touchcomplaint(index, ds, eachindex(ds), d)), ds) &&
            all(z -> isempty(complaint(index, ds, eachindex(ds), z)), [complex(x, y) for x in (-5.0e-324, 0.0, 5.0e-324) for y in (-5.0e-324, 0.0, 0.25)])
    end
    # Discs in contact, far from the origin: rounding the centres must not part them.
    unit = (3 + 4im) // big(5)
    for F in (Rational{BigInt}, BigFloat), e in (0, 10, 40, 70)
        o = complex(big(2)^e + 1 // 3, big(2)^e + 1 // 7)
        chain = [Disc(complex(F(real(z)), F(imag(z))), F(2 // 1) / 2^3 + F(1 // big(2)^60)) for z in (o + unit * k // 2 for k in 0:9)]
        index = DiscIndex(chain)
        @test all(k -> issubset(max(k - 1, 1):min(k + 1, 10), touching(index, chain[k])), 1:10)
    end
    # Parent cells near -floatmax do not overflow ix * side when coarser levels exist.
    xc = -floatmax(Float64) + 2.0^999
    r6 = 2.0^996
    d1 = Disc(complex(xc - 0.5 * r6, 0.87 * r6), r6)
    d2 = Disc(complex(xc - 0.5 * r6, -0.87 * r6), r6)
    d3 = Disc(complex(xc + 2.0^999 - 0.5 * r6, 0.0), 2.0^999)
    ds = [Disc(0.0 + 0.0im, 2.0^999), Disc(0.0 + 0.0im, 2.0^1000), d1, d2, d3]
    index = DiscIndex(ds)
    @test issubset([3, 4, 5], touching(index, d3))
    T = Box(xc - 0.1 * r6, xc + 0.1 * r6, -0.1 * r6, 0.1 * r6)
    @test iscovered(T, ds) && iscovered(T, ds; kernel = Exact())
end

@testset "Points on the edges of discs and cells" begin
    # Unit discs on a grid whose cell walls, circles and ties all lie on integers.
    discs = [Disc(complex(float(i), float(j)), 1.0) for i in -3:3 for j in -3:3]
    index = DiscIndex(discs)
    grid = [complex(i, j) / 2 for i in -9:9 for j in -9:9]
    @test all(z -> containing(index, z) == [i for i in eachindex(discs) if abs2(z - discs[i].center) < 1], grid)
    # Equal depths, here exact in Float64 too: the first disc inserted owns the point.
    function first_of_least(discs, z)
        depths = [abs2(z - d.center) for d in discs]
        return minimum(depths) < 1 ? argmin(depths) : nothing
    end
    @test all(z -> tryowner(index, z) == first_of_least(discs, z), grid)
    @test all(z -> tryowner(DiscIndex(reverse(discs)), z) == first_of_least(reverse(discs), z), grid)
    # The same for discs of different size, which are in different grids: depth 1/2 in each.
    sizes = [Disc(1.5, 2.0), Disc(0.0, 1.0), Disc(4.5, 8.0), Disc(0.25, 0.5)]
    for (T, order) in Iterators.product((Float64, BigFloat, Rational{BigInt}), ([1, 2, 3, 4], [4, 3, 2, 1], [2, 4, 1, 3]))
        index = DiscIndex([Disc(complex(T(real(d.center))), T(d.radius)) for d in sizes[order]])
        @test owner(index, T(0.5)) == 1
    end
    # After a deletion the next in the order of insertion takes over.
    twins = DiscIndex([Disc(0.0, 1.0) for _ in 1:9])
    for i in (1, 2, 5, 3)
        delete!(twins, i)
    end
    @test owner(twins, 0.25) == 4 && containing(twins, 0.25) == [4, 6, 7, 8, 9]
    # A point one step inside or outside the circle, where the rounded depth is 1.
    d = Disc(0.1 + 0.7im, 0.3)
    index = DiscIndex([d])
    for z in (complex(x, 0.7) for x in (prevfloat(0.4), 0.4, nextfloat(0.4), nextfloat(0.4, 2)))
        @test (tryowner(index, z) == 1) == (exactdepth(d, z) < 1)
    end
end

@testset "The owner of a point one rounding away from an edge" begin
    rng = Xoshiro(5)
    wrong = count(1:3000) do _
        c, r = complex(rand(rng), rand(rng)), rand(rng) + 0.1
        z = c + r * cispi(2rand(rng))
        inside = abs2(q(z) - q(c)) < q(r)^2
        return inside != (tryowner(DiscIndex([Disc(c, r)]), z) == 1)
    end
    @test wrong == 0
end

# Lean: existsUnique_isOwner
@testset "The owner does not depend on the order of insertion" begin
    rng = Xoshiro(8)
    discs = [Families.disc(Families.latticepoint(rng, 6) // 3, rand(rng, 1:9) // 4) for _ in 1:60]
    order = shuffle(rng, eachindex(discs))
    a, b = DiscIndex(discs), DiscIndex(discs[order])
    @test all(1:300) do _
        z = Families.latticepoint(rng, 20) // 7
        inside = [i for i in eachindex(discs) if exactdepth(discs[i], z) < 1]
        i, j = tryowner(a, z), tryowner(b, z)
        isempty(inside) && return i === nothing && j === nothing
        best = minimum(k -> exactdepth(discs[k], z), inside)
        # The first of those of least depth, in either numbering.
        i == first(k for k in inside if exactdepth(discs[k], z) == best) &&
            j == first(m for m in eachindex(order) if order[m] in inside && exactdepth(discs[order[m]], z) == best)
    end
end

@testset "Threads" begin
    rng = Xoshiro(9)
    discs = scattered(rng, 2000, 6)
    index = DiscIndex(discs)
    zs = [near(rng, rand(rng, discs)) for _ in 1:20_000]
    serial = [something(tryowner(index, z), 0) for z in zs]
    parallel = zeros(Int, length(zs))
    Threads.@threads for i in eachindex(zs)
        parallel[i] = something(tryowner(index, zs[i]), 0)
    end
    @test parallel == serial
end

@testset "Queries allocate nothing and have one type" begin
    rng = Xoshiro(10)
    index = DiscIndex(scattered(rng, 3000, 6))
    z, out = index[17].center, Int[]
    ask(index, z) = @allocated owner(index, z)
    all_(out, index, z) = @allocated containing!(out, index, z)
    touch(out, index, d) = @allocated touching!(out, index, d)
    ask(index, z), all_(out, index, z), touch(out, index, index[17])
    @test ask(index, z) == 0
    @test all_(out, index, z) == 0
    @test touch(out, index, index[17]) == 0
    @test (@inferred owner(index, z)) isa Int
    @test (@inferred Union{Nothing, Int} tryowner(index, z)) isa Int
end

# The work of a query is bounded by the discs near the point, not by their number.
@testset "Records read do not grow with the number of discs" begin
    function reads(m)
        rng = Xoshiro(m)
        index = DiscIndex([Disc(complex(i + 0.1rand(rng), j + 0.1rand(rng)), 0.8) for i in 1:m for j in 1:m])
        zs = [complex(1 + (m - 1) * rand(rng), 1 + (m - 1) * rand(rng)) for _ in 1:2000]
        return sum(z -> PadeTaylor.foldnear((n, r) -> n + 1, 0, index, real(z), imag(z)), zs) / length(zs)
    end
    # A disc of radius r meets the cell of side s around a point only if its centre is in a square of side
    # s + 2r; here s = 1, r = 0.8, one disc per unit of area.
    @test reads(10) < 2.7^2 + 0.5 && reads(150) < 2.7^2 + 0.5
end

@testset "Other number types and refusals" begin
    for T in (Rational{BigInt}, BigFloat)
        index = DiscIndex([Disc(convert(Complex{T}, c), T(r)) for (c, r) in ((0, 1), (1.5, 1), (0.75, 0.001))])
        @test owner(index, T(0.1)) == 1 && containing(index, T(0.75)) == [1, 2, 3]
        @test owner(index, T(3) / 4) == 3 && tryowner(index, T(9)) === nothing
    end
    # Depths 0.4 and 0.4 + 1e-12 are told apart at any precision.
    near = DiscIndex([Disc(big"0.8" + big"1e-12", big"2.0"), Disc(big"-0.4", big"1.0")])
    @test owner(near, big"0.0") == 2 == setprecision(() -> owner(near, big"0.0"), BigFloat, 20)
    # Fixed-size rationals do not overflow.
    @test owner(DiscIndex([Disc(k // 3, 3 // 7) for k in 0:6]), 1_000_003 // 1_000_000 + 99_999 // 10^7 * im) == 4
    index = DiscIndex([Disc(0.0, 1.0)])
    @test_throws NotCoveredError owner(index, 3.0)
    @test_throws NotCoveredError owner(index, 1.0) # open discs
    @test_throws KeyError delete!(index, 2)
    delete!(index, 1)
    @test_throws KeyError delete!(index, 1)
    @test_throws KeyError index[1]
    @test tryowner(index, 0.0) === nothing
    # The edge of the disc overflows, though centre and radius do not.
    @test_throws InvalidDomain push!(index, Disc(floatmax(Float64), 2.0^1000))
    # A disc of another number type is taken if it stays the same disc.
    @test_throws InvalidDomain push!(index, Disc(1 // 3, 1 // 1))
    @test_throws InvalidDomain push!(index, Disc(0.0, Root(2.0)))
    @test push!(DiscIndex(), Disc(1 // 2, 1 // 4))[1] == Disc(0.5, 0.25)
    @test_throws InvalidDomain push!(index, Disc(0.0, 5.0e-324))
    @test_throws InvalidDomain push!(index, Disc(1.0e300, 1.0e-10))
    @test length(index) == 0
end

end # module
