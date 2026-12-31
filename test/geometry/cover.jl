# The cover test against independent oracles on random configurations. The runs of
# 10⁴ and 10⁶ configurations are in `research/evidence/c4`; this is a slice of them.

module CoverTests

# Runs once: optimizing takes longer than it saves.
Base.Experimental.@compiler_options optimize = 0

using PadeTaylor, Random, Test
using PadeTaylor: Root
using ..Families: Families, Q, RootDisc, disc, exactly, veiled
using ..Oracles: byangles, excess, subdivide, truly_uncovered

"""
The answer for one configuration and what is wrong with it, or "" if nothing is. It has to be the
answer found by angles in 1024-bit floating point. In addition a cover must not be refuted by
subdivision, and an exposed point has to be on the target and outside all discs, exactly and
numerically.
"""
function judged(@nospecialize(T), ds)
    V = veiled(T)
    a = coverage(V, ds)
    yes = a isa Covered
    yes == (byangles(T, ds) === :covered) || return yes, "by angles the answer is the opposite"
    yes == iscovered(V, ds) == iscovered(V, ds; kernel = Exact()) || return yes, "coverage, iscovered and the kernels differ"
    yes && return yes, subdivide(T, ds; budget = 4_000) === :uncovered ? "refuted by subdivision" : ""
    truly_uncovered(T, ds, a.witness) || return yes, "the witness is refuted numerically"
    shown = Iterators.flatten(((p for r in a.arcs for p in (r.from, r.to)), a.corners, (a.witness,)))
    all(p -> p in V && !any(d -> p in d, ds), shown) || return yes, "a point called exposed is covered or off the target"
    return yes, ""
end

"Complaints about `n` cases of a family, on all threads, and the share of covers."
function complaints(@nospecialize(family), seed, n)
    out = Vector{Tuple{Bool, String}}(undef, n)
    Threads.@threads for i in 1:n
        out[i] = judged(family(Xoshiro(seed + i), i)...)
    end
    return filter(!isempty, last.(out)), count(first, out) / n
end

# oracle: independent
@testset "Small integers: tangencies and triple points everywhere" begin
    bad, share = complaints((rng, i) -> Families.lattice(rng, mod1(i, 9)), 1000, 126)
    @test bad == String[]
    @test 0.05 < share < 0.5 # both answers have to occur for the test to mean something
end

# oracle: independent
@testset "Circles that touch a piece of the boundary" begin
    bad, share = complaints((rng, i) -> Families.touching(rng, mod1(i, 13)), 6000, 104)
    @test bad == String[]
    @test share > 0.02
end

# oracle: independent
@testset "Nearly concurrent circles, pinholes, critical lattices" begin
    bad, share = complaints((rng, i) -> Families.hard(rng), 2000, 60)
    @test bad == String[]
    @test 0.2 < share < 0.8
end

# oracle: exact
@testset "Float64 data are decided as the rationals they are" begin
    n = 90
    same = zeros(Bool, n)
    verdicts = zeros(Bool, n)
    Threads.@threads for i in 1:n
        T, ds = Families.generic(Xoshiro(3000 + i), mod1(i, 9))
        a = iscovered(veiled(T), ds)
        verdicts[i] = a
        same[i] = a == iscovered(veiled(exactly(T)), exactly.(ds))
    end
    @test all(same)
    @test 0.2 < count(verdicts) / n < 0.8
    # The distance 1 - 2^-54 rounds to 1, the radius. Exactly, the point is inside.
    @test iscovered(veiled(Point(2.0^-54)), [Disc(1.0, 1.0)]) && !(abs(2.0^-54 - 1.0) < 1.0)
    @test !iscovered(veiled(Point(-2.0^-54)), [Disc(1.0, 1.0)])
    # The stored 0.1 + 0.2 exceeds the stored 0.3, by 2^-54 + 2^-55 or so.
    @test iscovered(veiled(Segment(0.1, 0.3)), [Disc(0.1, 0.2)]) == (Q(0.1) + Q(0.2) > Q(0.3))
end

# oracle: law Lean: Target.exposed_insert, Target.gain_iff
@testset "Growing a cover" begin
    n = 54
    bad = fill("", n)
    values(c) = [p.value for p in exposed(c)]
    # A crossing found from either circle is the same point but may be rounded differently.
    within(a, b) = all(p -> any(z -> abs(p - z) < 1.0e-9, b), a)
    Threads.@threads for i in 1:n
        rng = Xoshiro(4000 + i)
        T, ds = Families.lattice(rng, mod1(i, 9))
        V = veiled(T)
        c = Cover(V, RootDisc[])
        for (k, d) in enumerate(ds)
            old = values(c)
            p = gain(c, d)
            p === nothing || (p in V && p in d && !any(e -> p in e, ds[1:(k - 1)])) || (bad[i] = "a gain that is none")
            push!(c, d)
            extends(c, d) && (bad[i] = "a disc extends a cover it is in")
            # A disc without gain uncovers and covers nothing: no exposed point goes.
            p === nothing && !within(old, values(c)) && (bad[i] = "a disc without gain covered something")
        end
        iscovered(c) == iscovered(V, ds; kernel = Exact()) || (bad[i] = "grown and built covers differ")
        other = values(Cover(V, shuffle(rng, ds)))
        within(other, values(c)) && within(values(c), other) || (bad[i] = "the order of insertion matters")
    end
    @test filter(!isempty, bad) == String[]
end

# oracle: independent
@testset "No missed gain" begin
    # If a disc is said to add nothing, no point of a grid in it may be a gain.
    n = 54
    refuted = zeros(Bool, n)
    silent = zeros(Bool, n)
    Threads.@threads for i in 1:n
        rng = Xoshiro(5000 + i)
        T, ds = Families.lattice(rng, mod1(i, 9))
        d = disc(Families.latticepoint(rng, 4), rand(rng, 1:4) // 4)
        extends(Cover(veiled(T), ds), d) && continue
        silent[i] = true
        r = sqrt(Float64(d.radius.square))
        for x in -20:20, y in -20:20
            z = ComplexF64(d.center) + r * complex(x, y) / 20
            z in d && z in exactly(T) && !any(e -> z in e, ds) && (refuted[i] = true)
        end
    end
    @test !any(refuted)
    @test count(silent) > 8
end

"Whether the angle `θ` lies on the way counterclockwise from `α` to `β`, all in turns."
onway(α, θ, β) = mod(θ - α, 1) < mod(β - α, 1)

# oracle: independent
@testset "The exposed arcs are all that is exposed" begin
    # Along every circle, a point is on a reported arc exactly when it is on the target and in no
    # disc. Points nearer than 1e-6 to a change are left out.
    n = 72
    wrong = zeros(Int, n)
    seen = zeros(Int, n)
    Threads.@threads for i in 1:n
        T, ds = Families.lattice(Xoshiro(7000 + i), mod1(i, 9))
        T isa Union{Segment, Polyline} && continue # circles meet them in points only
        a = coverage(veiled(T), ds)
        arcs = a isa Covered ? ExposedArc{Float64}[] : a.arcs
        for (j, d) in enumerate(ds)
            c, r = ComplexF64(d.center), sqrt(Float64(d.radius.square))
            turn(p) = angle(ComplexF64(p.value) - c) / 2π
            mine = [(turn(x.from), turn(x.to), x.full) for x in arcs if x.disc == j]
            for k in 0:240
                θ = (k + 0.123) / 241
                z = c + r * cis(2π * θ)
                e = excess(T, z)
                gap = minimum((abs(z - ComplexF64(o.center)) - sqrt(Float64(o.radius.square)) for o in ds if o != d); init = Inf)
                min(abs(e), abs(gap)) < 1.0e-6 && continue
                open = e < 0 && gap > 0
                seen[i] += open
                wrong[i] += open != any(m -> m[3] || onway(m[1], θ, m[2]), mine)
            end
        end
    end
    @test sum(wrong) == 0
    @test sum(seen) > 1000
end

# oracle: exact
@testset "Asking costs no memory, and the answer has one type" begin
    rng = Xoshiro(6)
    ds = [Disc(complex(4rand(rng), 4rand(rng)), 0.4) for _ in 1:200]
    c = Cover(Box(0.0, 4.0, 0.0, 4.0), ds)
    asked(c, d) = @allocated extends(c, d)
    d = Disc(2.0 + 2.0im, 0.3)
    asked(c, d)
    @test asked(c, d) == 0
    @test (@inferred iscovered(c)) isa Bool && (@inferred extends(c, d)) isa Bool
end

# oracle: exact
@testset "Mixed number types are refused" begin
    @test_throws InvalidDomain Cover(Box(0, 1, 0, 1), [Disc(0 // 1, 1 // 1)])
    @test_throws InvalidDomain Cover(Box(0 // 1, 1 // 1, 0 // 1, 1 // 1), [Disc(0.0, 1.0)])
end

end # module
