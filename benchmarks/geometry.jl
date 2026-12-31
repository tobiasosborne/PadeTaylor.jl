# Point location and cover maintenance at many sizes, against derived floors.
#
#     scripts/cap julia --project=. -t1 benchmarks/geometry.jl [index|cover]
#
# The cases that the gate runs are in cases/geometry/ and use the kernels and the counts
# of this file.

using PadeTaylor, Random, Printf
using PadeTaylor: owner_or_zero, foldnear

# --- Families ------------------------------------------------------------------------

"Jittered hexagonal lattice of discs of about equal size, in random order."
function uniform(n, rng)
    h = sqrt(3) / 2
    m = ceil(Int, sqrt(n / h))
    discs = [
        Disc(complex(i + (isodd(j) ? 0.5 : 0.0), h * j) + 0.05 * complex(rand(rng), rand(rng)), 0.7 * (1 + 0.1 * rand(rng)))
            for j in 1:round(Int, m * h) for i in 1:m
    ]
    shuffle!(rng, discs)
    return resize!(discs, min(n, length(discs)))
end

"Discs whose radius is proportional to the distance from 0, over `decades` powers of ten."
function graded(n, rng; decades = 6)
    q = 2π * sqrt(n / (2π * decades * log(10)))          # discs per turn
    turns = round(Int, q)
    step = 2π / turns
    rows = n ÷ turns
    discs = [
        Disc(cis(step * (k + (isodd(j) ? 0.5 : 0.0))) * exp(j * decades * log(10) / rows), 0.75 * step * exp(j * decades * log(10) / rows))
            for j in 0:(rows - 1) for k in 1:turns
    ]
    return shuffle!(rng, discs)
end

"A jittered triangular lattice of discs that covers `[0, side]²`, in random order."
function covering(side, rng; radius = 0.68)
    h = sqrt(3) / 2
    rows = -1:(ceil(Int, side / h) + 1)
    return shuffle!(rng, [Disc(complex(i + (isodd(j) ? 0.5 : 0.0), h * j) + 0.05 * complex(rand(rng), rand(rng)), radius) for j in rows for i in -1:(ceil(Int, side) + 1)])
end

# --- Point location -------------------------------------------------------------------

"""
Asks for the owner of one point after the other. The points fill a square evenly in
Cartesian (`scale = nothing`) or in logarithmic polar coordinates, and never repeat.
Each one waits for the answer before it.
"""
mutable struct OwnerQuery{I <: DiscIndex}
    const index::I
    const graded::Bool
    const low::Float64
    const width::Float64
    u::Float64
    v::Float64
end
@inline wrap(t) = t - floor(t)
function (q::OwnerQuery)(answer::Float64)
    u, v = wrap(q.u + 0.7548776662466927 + 0.01 * answer), wrap(q.v + 0.5698402909980532)
    q.u, q.v = u, v
    return Float64(owner_or_zero(q.index, place(q)) & 1)
end
place(q::OwnerQuery) =
    q.graded ? cis(2π * q.u) * exp(q.low + q.width * q.v) : complex(q.low + q.width * q.u, q.low + q.width * q.v)

function uniformquery(n)
    discs = uniform(n, Xoshiro(n))
    return OwnerQuery(DiscIndex(discs), false, 2.0, maximum(d -> imag(d.center), discs) - 3, 0.0, 0.0)
end
function gradedquery(n)
    discs = graded(n, Xoshiro(n))
    return OwnerQuery(DiscIndex(discs), true, 0.0, log(maximum(d -> abs(d.center), discs)), 0.0, 0.0)
end

# What every index needs for one answer, and no more. `loads` is 1 for the gate. With 2
# it is the floor of the indexes that keep a directory apart from the discs, as they do
# when any number of discs may meet a cell.
ownercounts(n; loads = 1) = (;
    derivation = """
    The place to look at depends on the point: a product and a rounding, which an addition
    does, for each coordinate. Then a disc has to be loaded. No table is smaller than the
    discs themselves, 24 bytes each. If one disc is a candidate, what is left is its depth
    compared with 1: a difference and a square for each coordinate, their sum, and a
    comparison with the square of the radius. Finding the level, a second candidate, comparing keys
    and the harness's choice of the next point are not counted.
    """,
    chain = (add = 3, mul = 2, fma = 1), total = (add = 5, mul = 3, fma = 1), loads, reach = 24n,
)

"""
The same for the layout of `DiscIndex`: a hash table of cells, with the discs copied into
the cells. The hash is two products one after the other, and with L levels the search for the
finest cell takes at least ⌈log₅(L + 1)⌉ rounds of a hash and a load. Every further disc
of the cell is compared with the best so far. Loads go through the bytes in use, the table's
and the records'.
Mispredicted branches and links to coarser cells are not counted.
"""
function layoutcounts(index, read)
    levels = length(index.levels)
    rounds = levels == 1 ? 1 : ceil(Int, log(5, levels + 1) - 1.0e-9)
    chain = (add = 1 + rounds + round(Int, read), mul = 1 + 3rounds, fma = 1)
    # Each load at the size of its own table: the smaller one is in a nearer cache.
    reaches = (64 * length(index.cells), 32 * sum(c -> Int(c.len), index.cells))
    return (; chain, loads = (rounds, 1), reaches)
end

# --- Growing a cover --------------------------------------------------------------------

"""
Asks whether a disc covers anything new, for discs in the half of a box that is
covered, so that every answer is no and has to be proved.
"""
mutable struct GainQuery{C <: Cover}
    const cover::C
    const side::Float64
    u::Float64
    v::Float64
end
function (q::GainQuery)(answer::Float64)
    u, v = wrap(q.u + 0.7548776662466927 + 0.01 * answer), wrap(q.v + 0.5698402909980532)
    q.u, q.v = u, v
    return Float64(extends(q.cover, Disc(complex(0.4 * q.side * u, q.side * v), 0.5)))
end
function gainquery(side)
    discs = filter(d -> real(d.center) < side / 2, covering(side, Xoshiro(1)))
    return GainQuery(Cover(Box(0.0, side, 0.0, side), discs), side, 0.0, 0.0)
end

gaincounts(q::GainQuery) = (;
    derivation = """
    No single disc around holds most of the discs asked about, so a proof of "no" has at
    least two arcs on the circle of the disc, from discs A and B, and shows at both ends
    that they overlap. The place to look at takes a product and a rounding for each
    coordinate, and a load finds A and B, no table being smaller than the discs. For A:
    the difference a of the centres, |a|², and the power p = |a|² + r² - R²; the same for
    B. An end of the arc of A is in B by the sign of u ± v√D with u = p·(a·b) - q·|a|²,
    v = a×b, D = 4r²|a|² - p². Without a root that is u² against v²D. The longest path is
    a, |a|², p, p², D, v²D and the comparison. Finding more than two neighbours, their own
    crossings, and all error bounds are not counted.
    """,
    chain = (add = 4, mul = 4, fma = 2), total = (add = 10, mul = 18, fma = 10),
    loads = 1, reach = 24 * length(q.cover.index),
)

# --- Tables -----------------------------------------------------------------------------

"Median over `reps` of the time per step of `f(n)`, in ns."
function pertime(f, n; reps = 7)
    f(n)
    ts = [(@elapsed f(n)) / n * 1.0e9 for _ in 1:reps]
    return sort!(ts)[(reps + 1) ÷ 2]
end
const SINK = Ref(0)

"""
The floor for queries that go on without a pause: the chain of `counts` at the latencies of
the primitives, and loads by a chase that goes on just as long. In the gate both are
short and follow a pause.
"""
function sustained(Primitives, counts, loads)
    return sum(counts.loads .* loads) + sum(n * minimum(_ -> Primitives.latency(op), 1:20) for (op, n) in pairs(counts.chain))
end

function benchindex(Primitives)
    println("Median ns per query, and per load, over runs of 100,000. Floors: one dependent load through")
    println("24 bytes per disc; two; and the layout of DiscIndex.")
    @printf("%-8s %8s %7s %6s %6s %9s %9s %14s %14s %14s %6s\n", "family", "discs", "levels", "MB", "read", "insert µs", "query", "floor, 1 load", "floor, 2 loads", "floor, layout", "bytes")
    for (name, make) in (("uniform", uniformquery), ("graded", gradedquery)), n in (10^3, 10^4, 10^5, 10^6)
        query = make(n)
        index = query.index
        fresh = DiscIndex(index.discs[1:10])
        GC.gc()
        insert = @elapsed foreach(k -> push!(fresh, index.discs[k]), 11:length(index.discs))
        function repeated(m)
            a = 0.0
            for _ in 1:m
                a = query(a)
            end
            return SINK[] = Int(a)
        end
        read = sum(_ -> (query(1.0); foldnear((c, r) -> c + 1, 0, index, real(place(query)), imag(place(query)))), 1:10_000) / 10_000
        strict, layout = ownercounts(length(index)), layoutcounts(index, read)
        all = ((; strict.chain, loads = (1,)), (; strict.chain, loads = (2,)), layout)
        chases = map(Primitives.Chase, (strict.reach, layout.reaches...))
        # In turn, so that each sees the same neighbours on the machine.
        rounds = [(pertime(repeated, 100_000; reps = 1), map(c -> Primitives.latency(c; steps = 100_000), chases)...) for _ in 1:9]
        median(v) = sort(v)[5]
        typical, load, table, records = (median(getindex.(rounds, i)) for i in 1:4)
        @printf("%-8s %8d %7d %6.1f %6.1f %9.2f %9.1f", name, length(index), length(index.levels), sum(layout.reaches) / 2^20, read, insert / length(index) * 1.0e6, typical)
        for (counts, loads) in zip(all, ((load,), (load,), (table, records)))
            floor = sustained(Primitives, counts, loads)
            @printf(" %7.1f ×%-5.2f", floor, typical / floor)
        end
        @printf(" %6d\n", allocated(query))
    end
    return
end
allocated(query) = (query(0.0); @allocated query(0.0))

# Floor of building a cover. MODEL: operation count. Any exact test has to look at the
# circles that cross: a crossing is outside a disc or not, and nothing but computing both
# sides tells. In a cover with P pairs of crossing circles there are 2P crossings,
# and to know that a crossing is covered takes at least one point-in-disc test besides
# the construction of the point. So the floor is P constructions of a pair of
# crossings and 2P tests, each measured as throughput with the arithmetic of the
# package (Float64 with error bounds), without the search for neighbours or
# the bookkeeping. A lucky first test is assumed at every crossing.

function constructions(n, a, discs)
    k = PadeTaylor.Filtered()
    s = 0
    for i in 1:n
        f, ρ = PadeTaylor.circleframe(k, a)
        d = @inbounds discs[(i & 63) + 1]
        st1, p = PadeTaylor.crossing(f, ρ, d.center, d.radius, Int8(1))
        st2, q = PadeTaylor.crossing(f, ρ, d.center, d.radius, Int8(-1))
        s += st1 + st2 + (p.x.v + p.y.v > q.x.v + q.y.v)
    end
    return s
end
function sidetests(n, f, p, discs)
    s = 0
    for i in 1:n
        s += PadeTaylor.side(f, p, @inbounds discs[(i & 63) + 1])
    end
    return s
end
function primitives()
    discs = [Disc(complex(0.01i, 0.5 + 0.003i), 0.7) for i in 1:64]
    a = Disc(0.0, 0.7)
    f, ρ = PadeTaylor.circleframe(PadeTaylor.Filtered(), a)
    _, p = PadeTaylor.crossing(f, ρ, discs[9].center, discs[9].radius, Int8(1))
    return pertime(n -> SINK[] = constructions(n, a, discs), 200_000),
        pertime(n -> SINK[] = sidetests(n, f, p, discs), 200_000)
end

crossingpairs(index, discs) = sum(
    k -> count(
        j -> j > k && let d = discs[j], e = discs[k]
            abs(d.radius - e.radius) < abs(d.center - e.center) < d.radius + e.radius
        end, touching(index, discs[k])
    ), eachindex(discs)
)

function benchcover(; discs = (10^3, 10^4, 10^5))
    construct, test = primitives()
    @printf("both crossings of two circles %.1f ns, point in disc %.1f ns\n", construct, test)
    @printf("%-22s %8s %8s %9s %9s %9s %7s %9s\n", "", "discs", "covered", "time ms", "µs/disc", "floor ms", "ratio", "gain µs")
    counts, times = Float64[], Float64[]
    # The box of the design: 60 × 60 with about 5,000 discs.
    cases = [("60 × 60 box", 60.0, 60 / 65); [("growth", sqrt(n * sqrt(3) / 2), 1.0) for n in discs]]
    for (name, side, spacing) in cases
        rng = Xoshiro(round(Int, side))
        ds = [Disc(d.center * spacing, d.radius * spacing) for d in covering(side / spacing, rng)]
        T = Box(0.0, side, 0.0, side)
        iscovered(T, ds[1:100])
        build = minimum(@elapsed(Cover(T, ds)) for _ in 1:(length(ds) < 2 * 10^4 ? 7 : 3))
        cover = Cover(T, ds)
        floor = crossingpairs(cover.index, ds) * (construct + 2 * test) * 1.0e-9
        asks = [Disc(complex(side * rand(rng), side * rand(rng)), 0.5) for _ in 1:2000]
        ask(n) = SINK[] = count(i -> extends(cover, asks[i]), 1:n)
        gain = pertime(ask, 2000) / 1000
        @printf("%-22s %8d %8s %9.2f %9.2f %9.2f %7.2f %9.2f\n", name, length(ds), iscovered(cover), build * 1000, build / length(ds) * 1.0e6, floor * 1000, build / floor, gain)
        name == "growth" && (push!(counts, length(ds)); push!(times, build))
    end
    x, y = log.(counts), log.(times)
    slope = sum((x .- sum(x) / length(x)) .* y) / sum((x .- sum(x) / length(x)) .^ 2)
    @printf("time grows as discs^%.2f\n", slope)
    return
end

if abspath(PROGRAM_FILE) == @__FILE__
    include("primitives.jl")
    wanted(name) = isempty(ARGS) || name in ARGS
    wanted("index") && benchindex(Primitives)
    wanted("cover") && benchcover()
end
