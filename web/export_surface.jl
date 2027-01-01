# Write a solution with many branches as files a web page can read, over the coordinate in which it is single-valued.
#
#     PT_CAP_THREADS=24 scripts/cap julia --project=lib/Painleve web/export_surface.jl <case> [directory]
#
# Cases:
#   piii_turns, pv_turns   general solutions of Painlevé III and V in log z, over three turns about 0
#   pvi_disc               the general solution of Painlevé VI for (0, 0, 0, 1/2), in τ with z = λ(τ): one atlas for each sheet
#   pvi_sheets             the same on 177 sheets, for the film
#   pvi_octahedral, pvi_klein   algebraic solutions of Painlevé VI: one atlas for each branch, in τ as well
#
# The charts are those of export.jl, in Float32 (the algebraic solutions, which are small, in Float64): eight numbers and the coefficients of P and Q. Two more numbers follow
# the eight: what the rounding left of the centre, since a chart may be small and far from 0. The charts are built to 1e-6, which is
# far below what a screen shows. <case>.atlas.bin holds one list of charts after the other, each with its length in front.
# <case>.json has the list of the sheets (`words`), the poles, the measured numbers, and reads that the page repeats.
# Every number in `stats` is measured on the charts as they are written, after the rounding.
using Printf, PadeTaylor, Painleve
using PadeTaylor: homogeneous, chordal_error_at, chordal, Model
const surface_case = Symbol(ARGS[1])
const surface_out = length(ARGS) > 1 ? ARGS[2] : joinpath(@__DIR__, "data")
empty!(ARGS)
const surface_examples = Dict(:piii_turns => "piii_pv_surface.jl", :pv_turns => "piii_pv_surface.jl", :pvi_disc => "pvi_surface.jl", :pvi_sheets => "pvi_surface.jl",
    :pvi_octahedral => "pvi_named.jl", :pvi_klein => "pvi_named.jl")
include(joinpath(@__DIR__, "..", "examples", surface_examples[surface_case]))

# The charts as they are written, read as the page reads them
struct Written{A,T}
    atlas::A
    numbers::Vector{T}
    at::Vector{Int} # where each chart starts
end
function Written(A, T=Float32)
    v, at = T[length(A.index.discs)], Int[]
    for (k, d) in enumerate(A.index.discs)
        a = A[A.ids[k]].approximant
        a isa Model && a.scale isa Real || error("The page reads Padé pairs with a real scale.")
        push!(at, length(v) + 1)
        append!(v, (real(d.center), imag(d.center), d.radius, real(a.centre), imag(a.centre), a.scale, a.m, a.n,
            real(a.centre) - T(real(a.centre)), imag(a.centre) - T(imag(a.centre))))
        for c in (view(a.p, 1:(a.m + 1)), view(a.q, 1:(a.n + 1))), x in c
            push!(v, real(x), imag(x))
        end
    end
    return Written(A, v, at)
end
function owning(W::Written, z)
    best, id = Inf, 0
    for (k, o) in enumerate(W.at)
        d = (Float64(real(z)) - W.numbers[o])^2 + (Float64(imag(z)) - W.numbers[o + 1])^2
        d /= Float64(W.numbers[o + 2])^2
        d < best && ((best, id) = (d, k))
    end
    return best <= 1 ? id : 0
end
Base.in(z::Number, W::Written) = owning(W, z) > 0
Base.length(W::Written) = length(W.at)
function PadeTaylor.homogeneous(W::Written, z::Number)
    o, v = W.at[owning(W, z)], W.numbers
    t = (ComplexF64(z) - complex(Float64(v[o + 3]) + v[o + 8], Float64(v[o + 4]) + v[o + 9])) / Float64(v[o + 5])
    m, n = Int(v[o + 6]), Int(v[o + 7])
    sum_at(o, d) = evalpoly(t, ntuple(j -> complex(Float64(v[o + 2j - 2]), Float64(v[o + 2j - 1])), d + 1))
    return sum_at(o + 10, m), sum_at(o + 12 + 2m, n)
end
# Rounding P, Q and the scale can be amplified near a common small value.
# Measure the displacement in the chordal metric. This also accounts for
# a possible change of owner after rounding the discs. Both reads use Float64.
function PadeTaylor.chordal_error_at(W::Written, z::Number)
    shift = chordal(homogeneous(W, z), homogeneous(W.atlas, z))
    return chordal_error_at(W.atlas, z) + shift + 16eps(Float64)
end
PadeTaylor.poles(W::Written; kw...) = poles(W.atlas; kw...)

surface_json(s) = "\"" * s * "\""
surface_points(n) = [(mod(k * 0.7548776662466927, 1), mod(k * 0.5698402909980532, 1)) for k in 1:n]
settings = (; tol=1e-6, germ_tol=1e-20, kernel=PadeKernel(16, 16))
# For the disc a lower degree: it makes fewer bytes, and Float32 costs it less. Now and then the growth of a sheet stalls, and then the next is tried.
const ladder = [(; tol=1e-6, germ_tol=10.0^-g, kernel=PadeKernel(m, m)) for (m, g) in ((12, 14), (13, 15), (14, 17), (16, 20), (20, 23))]

function surface_write(case, atlases, fields, poles, reference, stats)
    mkpath(surface_out)
    numbers = reduce(vcat, [W.numbers for W in atlases])
    write(joinpath(surface_out, "$case.atlas.bin"), numbers)
    row(r; digits=9) = "[" * join((x isa Integer ? string(x) : isfinite(x) ? @sprintf("%.*g", digits, x) : "null" for x in r), ",") * "]"
    stats = (; charts=sum(length, atlases), stats...)
    open(joinpath(surface_out, "$case.json"), "w") do io
        print(io, "{\"id\":", surface_json(string(case)), ",\"format\":\"", eltype(first(atlases).numbers) === Float32 ? "f32" : "f64", "\",\"scale\":1,\"tol\":", settings.tol, ",\"degree\":16,")
        foreach(((k, v),) -> print(io, "\"", k, "\":", v, ","), pairs(fields))
        print(io, "\"poles\":[", join(row.(poles), ","), "],\n\"reference\":[", join(row.(reference; digits=17), ","), "],\n")
        print(io, "\"stats\":{", join(("\"$k\":$(v isa AbstractFloat ? @sprintf("%.3g", v) : v)" for (k, v) in pairs(stats)), ","), "}}")
    end
    @printf("%s: %d atlases, %.2f MB of charts, %.2f MB of json\n  %s\n", case, length(atlases), sizeof(numbers) / 1e6,
        filesize(joinpath(surface_out, "$case.json")) / 1e6, stats)
end
pair_row(h) = (real(h[1]), imag(h[1]), real(h[2]), imag(h[2]))

# Painlevé III and V in ζ = log z, against the oracle of examples/piii_pv_surface.jl
function surface_strip(case, N, X, turns)
    setprecision(BigFloat, 128) do
        q = incoordinate((N == 3 ? PIII : PV)(ComplexF64.(parameters[N])...), Exponential())
        A = Atlas(ODE(q), Germ(ComplexF64(seed[1]), ComplexF64.(seed[2])); scale=1.0, settings...)
        Y = nextfloat(Float64(π * turns))
        r = cover!(A, Box(-1.0, X, -Y, Y); maxcharts=10^5)
        iscovered(r) || error("Growth stopped: $r")
        W = Written(A)
        c = check(W, N, X, turns, Float64, 16turns + 1)
        found = [(real(p.location), imag(p.location), Float64(p.error), 0.0, p.multiplicity, Float64(real(p.residue)))
            for p in poles(A) if -1 <= real(p.location) <= X && abs(imag(p.location)) <= π * turns]
        reference = [(z = complex(-1 + s * (X + 1), Y * (2t - 1)); (real(z), imag(z), owning(W, z) - 1, pair_row(homogeneous(W, z))...)) for (s, t) in surface_points(200)]
        name = N == 3 ? "Painlevé III" : "Painlevé V"
        surface_write(case, [W], (; kind=surface_json("strip"), turns, x0=-1, x1=X, cx=(X - 1) / 2, cy=0, half=π * turns,
                title=surface_json("$name with generic parameters, a general solution over $turns turns about z = 0"),
                oracle=surface_json("an integrator that shares no code with the package")), found, reference,
            (; poles=length(found), poles_exact=round(Int, real(c.count)), read_err=c.d, ratio=c.h, reads=c.reads, pole_err=c.pd, located=c.some))
    end
end

# Painlevé VI on the disc w = (τ - i)/(τ + i), against Picard's closed form
on_disc(τ) = (τ - im) / (τ + im)
function check_sheet(W, p, w, height)
    inside(τ) = Painleve._in_sheet(τ, height)
    exact = filter(inside, PicardOracle.poles(PicardOracle.carried(p, matrix(w)), -1.0, 1.0, 1 / (height + 0.5), Float64(height)))
    found = filter(f -> inside(f.location), poles(W; tasks=1))
    d = h = pe = 0.0
    n = missed = 0
    for (s, t) in surface_points(300)
        τ = complex(2s - 1, 0.1 + (height - 0.1) * t^2)
        inside(τ) || continue
        x = Float64(chordal(homogeneous(W, τ), PicardOracle.pair(p, turn(M, big(τ), w.letters))))
        d, h, n = max(d, x), max(h, x / Float64(chordal_error_at(W, τ))), n + 1
    end
    for x in exact
        e = minimum(f -> Float64(abs(f.location - x)), found; init=Inf)
        e < 1e-4 ? (pe = max(pe, e)) : (missed += 1)
    end
    return (; d, h, n, pe, missed, exact=length(exact), found)
end
function surface_disc(case; a=big"0.37" + big"0.21" * im, b=big"0.23" - big"0.34" * im, ε=0.3, height=5, words=disc_sheets(ε))
    setprecision(BigFloat, 256) do
        p = Picard(a, b)
        z = big"0.4" + big"0.3" * im
        u, v = PicardOracle.state(p, locate(M, z))
        S = nothing
        for how in ladder
            S = try pvi_surface(PVI(0, 0, 0, 1 // 2), z, (u, v / speed_at(M, locate(M, z))); words, height, how...) catch e; e isa InterruptException && rethrow(); nothing end
            isnothing(S) || (println("degree ", how.kernel.m); break)
        end
        isnothing(S) && error("No setting covers all sheets.")
        words = sort!(collect(keys(S.sheets)); by=w -> (length(w.letters), w.letters))
        Ws = [Written(S.sheets[w]) for w in words]
        @printf("%d sheets, %d charts\n", length(words), sum(length, Ws))
        inside(τ) = Painleve._in_sheet(τ, height)
        rows = fetch.([Threads.@spawn(check_sheet(W, p, w, height)) for (w, W) in zip(words, Ws)])
        found = [(c = on_disc(turn(M, ComplexF64(f.location), w.letters)); (real(c), imag(c), Float64(f.error), 0.0, f.multiplicity, NaN, k - 1))
            for (k, (w, r)) in enumerate(zip(words, rows)) for f in r.found]
        reference = []
        number = Dict(w => k for (k, w) in enumerate(words))
        for (s, t) in surface_points(800)
            w = sqrt(s) * cispi(2t)
            τ, word = unturn(M, im * (1 + w) / (1 - w))
            k = get(number, SheetWord(word), 0)
            k > 0 && inside(τ) || continue
            push!(reference, (real(w), imag(w), owning(Ws[k], τ) - 1, pair_row(homogeneous(Ws[k], τ))..., k - 1))
        end
        surface_write(case, Ws, (; kind=surface_json("disc"), height, cx=0, cy=0, half=1, words="[" * join(("[" * join(w.letters, ",") * "]" for w in words), ",") * "]",
                title=surface_json("Painlevé VI, (α, β, γ, δ) = (0, 0, 0, ½): a general solution on $(length(words)) sheets"),
                oracle=surface_json("Picard's closed form")), found, reference,
            (; sheets=length(words), poles=length(found), poles_exact=sum(r -> r.exact, rows), missed=sum(r -> r.missed, rows), read_err=maximum(r -> r.d, rows),
                ratio=maximum(r -> r.h, rows), reads=sum(r -> r.n, rows), pole_err=maximum(r -> r.pe, rows)))
    end
end

# An algebraic solution of Painlevé VI, against its parametrisation (z(s), u(s))
function surface_stack(case, name, title)
    height = 3
    S = pvi_algebraic(name; height, settings...)
    Ws = [Written(S.surface.sheets[w], Float64) for w in S.branches]
    p, b = pvi_parametrisation(name), branching(S)
    zero, one, infinity = exact_cycles(p.z)
    (b.zero, b.one, b.infinity) == (zero, one, infinity) || error("The branches are not connected as in the parametrisation.")
    R, _ = Nemo.polynomial_ring(Nemo.AcbField(256), "s")
    d = h = 0.0
    zs = [complex(0.5) + 2.5sqrt(s) * cispi(2t) for (s, t) in surface_points(200)]
    for z in zs
        s = Nemo.roots(R(numerator(p.z)) - Nemo.AcbField(256)(real(z), imag(z)) * R(denominator(p.z)); target=200)
        exact = [(rounded(Nemo.evaluate(R(numerator(p.u)), x)), rounded(Nemo.evaluate(R(denominator(p.u)), x))) for x in s]
        for W in Ws
            τ = ComplexF64(locate(Modular(), z))
            x, i = findmin(e -> Float64(chordal(homogeneous(W, τ), e)), exact)
            d, h = max(d, x), max(h, x / Float64(chordal_error_at(W, τ)))
            deleteat!(exact, i)
        end
    end
    reference = [(k = mod1(j, length(Ws)); W = Ws[k]; τ = ComplexF64(locate(Modular(), z)); (real(z), imag(z), owning(W, τ) - 1, pair_row(homogeneous(W, τ))..., k - 1)) for (j, z) in enumerate(zs)]
    found = unique(round.(ComplexF64[position(Modular(), f.location) for W in Ws for f in poles(W)]; digits=6))
    list(v) = "[" * join(v, ",") * "]"
    surface_write(case, Ws, (; kind=surface_json("stack"), height, cx=0.5, cy=0, half=2.5, loops=list(list.(map(l -> l .- 1, S.loops))), cycles=list(list.((b.zero, b.one, b.infinity))),
            genus=b.genus, title=surface_json(title), oracle=surface_json("its parametrisation by rational functions")), [(real(z), imag(z), 0.0, 0.0, 1, NaN) for z in found], reference,
        (; branches=length(Ws), poles=length(found), read_err=d, ratio=h, reads=length(zs) * length(Ws)))
end

# 177 sheets, those of examples/pvi_surface.jl 4 5: words of at most 4 loops, and 5 turns either way about 0, 1 and ∞
film_sheets() = unique(w -> w.letters, [Painleve._words(4); [SheetWord(repeat(l, n)) for l in ([1], [-1], [2], [-2], [1, 2], [-2, -1]) for n in 1:5]])

surface_case === :piii_turns && surface_strip(surface_case, 3, 2.5, 3)
surface_case === :pv_turns && surface_strip(surface_case, 5, 3.0, 3)
surface_case === :pvi_disc && surface_disc(surface_case)
surface_case === :pvi_sheets && surface_disc(surface_case; words=film_sheets(), height=5) # for film/, not for a web page
surface_case === :pvi_octahedral && surface_stack(surface_case, :octahedral, "Painlevé VI, (α, β, γ, δ) = (1/72, −1/72, 1/8, 11/72): the octahedral solution, all branches")
surface_case === :pvi_klein && surface_stack(surface_case, :klein, "Painlevé VI, (α, β, γ, δ) = (9/98, −2/49, 2/49, 45/98): Klein’s solution, all branches")
