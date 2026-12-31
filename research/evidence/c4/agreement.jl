# The exact cover test against dense sampling and two independent decisions.
#
#     scripts/cap julia --project=. -t1 research/evidence/c4/agreement.jl FAMILY FIRST LAST [quick]
#
# FAMILY is lattice, generic or hard (test/geometry/families.jl); the configurations are
# those of the seeds FIRST to LAST. For each one:
#
# * The target is sampled with a grid of spacing h = size/48 and points on its boundary at most
#   h apart. Every point of the target has a sample within δ = 1.25 h.
# * The answer must be that of `Oracles.byangles`, which looks at every circle in 1024-bit
#   floating point and shares no code with the package.
# * For "covered", no sample may be uncovered, and proof by subdivision must not end in a
#   refutation. It proves most covers; where circles nearly touch it runs out of cells.
# * "Not covered" must have a witness that is on the target and outside all discs, exactly and at
#   512 bits. If sampling found nothing, the hole must be too small to see: with all
#   radii enlarged by δ the discs must cover the target.
# * Both kernels, and for Float64 data the rational copy, must give the same answer.
#
# `quick` leaves out the second kernel, the 512-bit check and the list of exposed arcs, and asks
# `byangles` only about covers that subdivision did not prove.

using PadeTaylor, Random, Printf
using PadeTaylor: Root
include(joinpath(@__DIR__, "..", "..", "..", "test", "geometry", "oracles.jl"))
include(joinpath(@__DIR__, "..", "..", "..", "test", "geometry", "families.jl"))
using .Families: Families, exactly, veiled
using .Oracles: excess, boundary, extent, subdivide, truly_uncovered, len

const NAMES = ("box", "disc", "segment", "stadium", "annulus", "ellipse", "sector", "polyline", "union of stadiums")

const KINDS = (Box, ClosedDisc, Segment, Stadium, Annulus, BernsteinEllipse, Sector, Polyline, UnionDomain)

rim(p::Point, h) = [ComplexF64(p.z)]
rim(p, h) = boundary(p, ceil(Int, 7 * Float64(extent(p)[2]) / h) + 1)

"Whether a sample of the target is outside all discs by more than `margin`; and δ."
function sampled(@nospecialize(T), ds)
    cs = [ComplexF64(d.center) for d in ds]
    rs = [len(Float64, d.radius) for d in ds]
    size = maximum(p -> Float64(extent(p)[2]), components(T); init = 1.0e-300)
    h = size / 48
    margin = 1.0e-12 * (size + maximum(abs, cs; init = 0.0))
    free(z) = all(i -> abs(z - cs[i]) > rs[i] + margin, eachindex(cs))
    for part in components(T)
        any(free, rim(part, h)) && return true, 1.25h
        part isa Union{Point, Segment} || grid(part, h, margin, free) && return true, 1.25h
    end
    return false, 1.25h
end
function grid(part, h, margin, free::F) where {F}
    c, w = ComplexF64(extent(part)[1]), Float64(extent(part)[2])
    n = ceil(Int, w / h)
    return any(z -> excess(part, z) < -margin && free(z), (c + h * complex(i, j) for i in -n:n for j in -n:n))
end

enlarged(d::Disc, δ) = Disc(ComplexF64(d.center), len(Float64, d.radius) + δ)

function run(family, seeds, quick)
    tally = zeros(Int, 9, 4) # by kind: covered, not covered and seen, not covered and missed, wrong
    complaints = String[]
    proofs = 0
    for seed in seeds
        k = mod1(seed, 9)
        T, ds = family === Families.hard ? family(Xoshiro(seed)) : family(Xoshiro(seed), k)
        k = findfirst(K -> T isa K, KINDS)
        V = veiled(T)
        cover = Cover(V, ds)
        answer = iscovered(cover)
        seen, δ = sampled(T, ds)
        wrong = String[]
        if family === Families.generic
            iscovered(veiled(exactly(T)), exactly.(ds)) == answer || push!(wrong, "the rational copy differs")
        end
        quick || iscovered(V, ds; kernel = Exact()) == answer || push!(wrong, "the kernels differ")
        proved = answer ? subdivide(T, ds; budget = 50_000) : :open
        proved === :covered && (proofs += 1)
        if !quick || (answer && proved !== :covered)
            (Oracles.byangles(T, ds) === :covered) == answer || push!(wrong, answer ? "FALSE COVERED by angles" : "covered by angles")
        end
        if answer
            seen && push!(wrong, "FALSE COVERED: a sample is uncovered")
            proved === :uncovered && push!(wrong, "FALSE COVERED by subdivision")
        else
            w = quick ? first(exposed(cover)) : coverage(cover).witness
            w in V && !any(d -> w in d, ds) || push!(wrong, "the witness is refuted exactly")
            quick || truly_uncovered(T, ds, w) || push!(wrong, "the witness is refuted at 512 bits")
            seen || iscovered(veiled(float64(T)), [enlarged(d, δ) for d in ds]) ||
                push!(wrong, "sampling missed a hole wider than the band")
        end
        tally[k, !isempty(wrong) ? 4 : answer ? 1 : seen ? 2 : 3] += 1
        isempty(wrong) || push!(complaints, "seed $seed: " * join(wrong, "; "))
    end
    return tally, complaints, proofs
end

# The target rounded to Float64, for the question about the band only.
float64(x::Real) = Float64(x)
float64(r::Root) = sqrt(Float64(r.square))
float64(z::Complex) = ComplexF64(z)
float64(d::ClosedDisc) = ClosedDisc(float64(d.center), float64(d.radius))
float64(d::Segment) = Segment(float64(d.a), float64(d.b))
float64(d::Box) = Box(float64.((d.x0, d.x1, d.y0, d.y1))...)
float64(d::Stadium) = Stadium(float64(d.a), float64(d.b), float64(d.width))
float64(d::Annulus) = Annulus(float64(d.center), float64(d.inner), float64(d.outer))
float64(d::Sector) = Sector(float64(d.apex), d.inner === nothing ? 0.0 : float64(d.inner), float64(d.outer), float64(d.u), float64(d.v))
float64(d::BernsteinEllipse) = BernsteinEllipse(float64(d.a), float64(d.b), float64(d.ρ))
float64(d::Polyline) = Polyline(float64.(d.vertices))
float64(d::UnionDomain) = UnionDomain([float64(p) for p in d.parts])

function main(args)
    family = getfield(Families, Symbol(args[1]))
    seeds = parse(Int, args[2]):parse(Int, args[3])
    seconds = @elapsed (tally, complaints, proofs) = run(family, seeds, "quick" in args)
    @printf("%-18s %9s %9s %9s %9s\n", args[1], "covered", "hole seen", "missed", "wrong")
    for k in 1:9
        any(>(0), tally[k, :]) && @printf("%-18s %9d %9d %9d %9d\n", NAMES[k], tally[k, :]...)
    end
    @printf("%-18s %9d %9d %9d %9d   %d configurations, %d proofs by subdivision, %.0f s\n", "total", sum(tally; dims = 1)..., length(seeds), proofs, seconds)
    foreach(println, complaints)
    return
end
main(ARGS)
