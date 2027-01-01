# The data behind the figures of the architecture document, in docs/architecture/data/ (git-ignored).
#
#     PT_CAP_THREADS=40 scripts/cap julia --project=lib/Painleve docs/architecture/data.jl atlas    # a few seconds
#     PT_CAP_THREADS=40 scripts/cap julia --project=lib/Painleve docs/architecture/data.jl airy     # about a minute
#
# The other figures read web/data/tritronquee.*, which web/export.jl writes.
using PadeTaylor, Painleve, Printf
using PadeTaylor: Model, AsymptoticSum
const OUT = mkpath(joinpath(@__DIR__, "data"))

# The tritronquée on 60 × 60: its charts in the format of web/export.jl, and for each chart its parent, its stated
# error at the centre, and whether the series made it. Then defect/stated for every overlap, in bins of 0.01
function atlas(half=30.0)
    equation = ODE((z, u, p) -> 6u^2 - z; order=2)
    m = Asymptotic(equation, -1 / sqrt(6), 1 // 2)
    A = Atlas(m; tol=1e-13)
    t = @elapsed report = cover!(A, Box(-half, half, -half, half))
    v, place = Float64[length(A.index.discs)], Dict(id => k for (k, id) in enumerate(A.ids))
    for (k, d) in enumerate(A.index.discs)
        a = A[A.ids[k]].approximant
        if a isa AsymptoticSum
            append!(v, (real(d.center), imag(d.center), Float64(d.radius), a.maker.a, a.maker.b, a.maker.q, a.order, -1))
            foreach(x -> push!(v, real(x), imag(x)), view(a.coefficients, 1:(a.order + 1)))
        else
            append!(v, (real(d.center), imag(d.center), Float64(d.radius), real(a.centre), imag(a.centre), a.scale, a.m, a.n))
            for c in (view(a.p, 1:(a.m + 1)), view(a.q, 1:(a.n + 1))), x in c
                push!(v, real(x), imag(x))
            end
        end
    end
    write(joinpath(OUT, "atlas.bin"), v)
    parent(c) = hasproperty(c.provenance, :parent) ? get(place, c.provenance.parent, 0) : 0
    ps = filter(p -> p.location in Box(-half, half, -half, half), poles(A))
    ds = defects(A)
    ratios = [Float64(d.defect / d.error) for d in ds]
    bins = [count(r -> 0.01(i - 1) <= r < 0.01i, ratios) for i in 1:100]
    open(joinpath(OUT, "atlas.json"), "w") do io
        print(io, "{\"half\":", half, ",\"charts\":", length(A.index.discs), ",\"rejected\":", report.rejected, ",\"overlaps\":", length(ds),
            ",\"above\":", count(d -> !d.matches, ds), ",\"largest\":", maximum(ratios), ",\"bins\":[", join(bins, ","), "]",
            ",\"logs\":[", join(m.logs, ","), "],\"powers\":[", join(m.powers, ","), "]", # where the series meets a tolerance: _read_margin
            ",\"parent\":[", join((parent(A[id]) - 1 for id in A.ids), ","), "]",
            ",\"poles\":[", join((@sprintf("[%.9g,%.9g]", reim(p.location)...) for p in ps), ","), "]}")
    end
    @printf("%d charts in %.1f s on %d threads, %d built and not used, %d poles, %d overlaps, defect/stated at most %.2f\n", length(A), t,
        Threads.nthreads(), report.rejected, length(ps), length(ds), maximum(ratios))
end

# The first 60 real poles of q″ = xq + 2q³, q ~ √(1 + e^E) Ai(x), for E from -8 to 8
function airy(n=60)
    setprecision(BigFloat, 320)
    Es = collect(-8:0.25:8)
    xs, worst = Vector{Vector{Float64}}(undef, length(Es)), zeros(length(Es))
    Threads.@threads for i in eachindex(Es)
        # In Float64 growth along the real axis stalls at a few E: those are done in 320 bits
        ps = try
            airy_edge_poles(Es[i], n; T=Float64)
        catch
            airy_edge_poles(Es[i], n)
        end
        xs[i], worst[i] = [Float64(real(p.location)) for p in ps], maximum(p -> Float64(p.error), ps)
    end
    open(joinpath(OUT, "airy.json"), "w") do io
        print(io, "{\"E\":[", join(Es, ","), "],\"x\":[", join(("[" * join((@sprintf("%.6f", x) for x in v), ",") * "]" for v in xs), ","), "]}")
    end
    @printf("%d values of E, %d poles each, stated errors at most %.1e\n", length(Es), n, maximum(worst))
end

for what in ARGS
    what == "atlas" ? atlas() : what == "airy" ? airy() : error("atlas or airy")
end
