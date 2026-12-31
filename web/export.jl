# Write an atlas that one of the examples builds as files a web page can read. The files hold the
# charts themselves, so the page evaluates the same Padé pairs as Julia does and needs no sampled picture.
#
#     scripts/cap julia -t 12 --project=lib/Painleve web/export.jl <case> [directory]
#
# Cases: pii_airy, pii_rational, piv_okamoto, piv_hermite, and weierstrass and tritronquee (with --project=.).
# Files, by default in web/data/:
#
#   <case>.atlas.bin   Float64: the number of charts, then for each chart its disc (centre x, y and
#                      radius), the centre x, y and the scale of its local parameter, the degrees m and n,
#                      and the coefficients of P and of Q as (re, im), lowest order first. A chart from
#                      a series at infinity has n = -1: then the three numbers before m are the exponents
#                      a, b, q of u = ξ^a Σ c[k] ξ^(-bk), ξ = z^(1/q), and the m + 1 coefficients c follow
#   <case>.err.bin     UInt8: on an M × M grid over the box, the error the atlas states and then the true
#                      error against the oracle, as log10 of the distance on the sphere from -18 to -10
#   <case>.json        the box, the poles the atlas reports, the measured numbers, and reads of the atlas
#                      at some points, which the page repeats to check its own reads
#
# The names of this script start with web_, since the example's definitions land in the same module.
using Printf, PadeTaylor
using PadeTaylor: tryowner, Model, AsymptoticSum
const web_case = Symbol(ARGS[1])
const web_out = length(ARGS) > 1 ? ARGS[2] : joinpath(@__DIR__, "data")
const web_examples = Dict(:weierstrass => "weierstrass_atlas.jl", :pii_rational => "painleve_rational_atlas.jl",
    :piv_okamoto => "painleve_rational_atlas.jl", :piv_hermite => "painleve_rational_atlas.jl",
    :pii_airy => "painleve_classical_atlas.jl", :tritronquee => joinpath("oracles", "tritronquee.jl"))
include(joinpath(@__DIR__, "..", "examples", web_examples[web_case]))

const WEB_ERRLO, WEB_ERRHI = -18.0, -10.0
const WEB_READS = 400      # the errors are measured on a grid of this size
const WEB_MAP = 200        # and stored on one of this size
const WEB_REFERENCE = 200  # reads that the page repeats

function web_setup(::Val{:weierstrass})
    half = 10.0
    A, w = run(half, Float64; degree=20, tol=1e-13)
    ps = filter(p -> abs(real(p.location)) <= half && abs(imag(p.location)) <= half, poles(A))
    return (; A, cx=0.0, cy=0.0, half, ps, nexact=poles_in(w, half), pole_error=p -> Float64(pole_error(w, p.location)),
        value=z -> (w(z), one(BigFloat)), name="Weierstrass ℘", title="Weierstrass ℘, u″ = 6u²", oracle="the closed form")
end

# As `verify` of examples/painleve_rational_atlas.jl, on a square box
function web_rational(equation, solution, box, name, title, oracle)
    c = Direct()
    w = RationalOracle(solution, c)
    exact = poles_in(solution, c, box)
    z₀ = start(w, box)
    seed = Germ(z₀, twofold.(state(w, z₀)))
    A = Atlas(ODE(equation(solution.parameters...)), seed; kernel=PadeKernel(20, 20), tol=1e-13, germ_tol=1e-23, scale=1.0)
    t = @elapsed report = cover!(A, box; maxcharts=8000)
    @printf("%s: %s with %d charts in %.1f s\n", name, report.reason, length(A), t)
    ps = filter(p -> p.location in box, poles(A))
    return (; A, cx=(box.x0 + box.x1) / 2, cy=(box.y0 + box.y1) / 2, half=(box.x1 - box.x0) / 2, ps, nexact=length(exact),
        pole_error=p -> Float64(minimum(q -> abs(p.location - q.location), exact)), value=z -> pair(w, z), name, title, oracle)
end
web_setup(::Val{:pii_rational}) = web_rational(PII, rational_pii(10), Box(-10, 8, -9, 9), "Painlevé II, rational, n = 10",
    "Painlevé II, u″ = 2u³ + zu − 10: the rational solution", "the exact rational function (Yablonskii–Vorob'ev polynomials)")
web_setup(::Val{:piv_okamoto}) = web_rational(PIV, rational_piv_okamoto(4), Box(-5.5, 5.5, -5.5, 5.5), "Painlevé IV, rational, Okamoto n = 4",
    "Painlevé IV: the rational solution from the Okamoto polynomials, n = 4", "the exact rational function (Okamoto polynomials)")
web_setup(::Val{:piv_hermite}) = web_rational(PIV, rational_piv_hermite(5, 5), Box(-4, 4, -4, 4), "Painlevé IV, rational, Hermite (5, 5)",
    "Painlevé IV: the rational solution from the generalised Hermite polynomial H₅,₅", "the exact rational function (generalised Hermite polynomials)")

# As `verify` of examples/painleve_classical_atlas.jl
function web_classical(solution, box, name, title, oracle; z₀=0.3 + 0.2im)
    exact = taupoles(solution, box)
    seed = Germ(z₀, twofold.(derivatives(solution, z₀, Val(2))))
    A = Atlas(ODE(equation(solution)), seed; kernel=PadeKernel(20, 20), tol=1e-13, germ_tol=1e-23, scale=1.0)
    t = @elapsed report = cover!(A, box; maxcharts=8000)
    @printf("%s: %s with %d charts in %.1f s\n", name, report.reason, length(A), t)
    ps = filter(p -> p.location in box, poles(A))
    return (; A, cx=(box.x0 + box.x1) / 2, cy=(box.y0 + box.y1) / 2, half=(box.x1 - box.x0) / 2, ps, nexact=length(exact),
        pole_error=p -> Float64(minimum(q -> abs(p.location - q.location), exact)), value=z -> (u = solution(z); (u, one(u))), name, title, oracle)
end
web_setup(::Val{:pii_airy}) = web_classical(airy_solution(4; combination), Box(-6, 6, -6, 6), "Painlevé II, Airy solution, n = 3",
    "Painlevé II: the classical solution built from Airy functions, n = 3", "the Hankel determinant of Airy functions")

# The tritronquée, as examples/tritronquee_atlas.jl builds it: from the equation and u ~ -√(z/6) alone. The
# truth is the oracle's τ function. It counts the poles in the box by the argument of τ around the box.
function web_setup(::Val{:tritronquee})
    O = TritronqueeOracle
    box = Box(-21, 9, -15, 15)
    m = Asymptotic(ODE((z, u, p) -> 6u^2 - z; order=2), -1 / sqrt(6), 1 // 2; digits=40)
    A = Atlas(m; tol=1e-13, kernel=PadeKernel(20, 20))
    t = @elapsed report = cover!(A, box; maxcharts=20000)
    @printf("tritronquée: %s with %d charts in %.1f s\n", report.reason, length(A), t)
    ps = filter(p -> p.location in box, poles(A))
    t = @elapsed ref = O.reference(; bits=120, radius=26)
    bits = precision(ref.radius)
    τ(z) = setprecision(() -> first(O.tau(ref, O.wide(z), Val(1))), BigFloat, bits)
    n, corners = 60_000, (complex(box.x0, box.y0), complex(box.x1, box.y0), complex(box.x1, box.y1), complex(box.x0, box.y1))
    rim = [corners[k] + (corners[mod1(k + 1, 4)] - corners[k]) * (i / n) for k in 1:4 for i in 0:(n - 1)]
    v = Vector{Complex{BigFloat}}(undef, length(rim))
    tw = @elapsed Threads.@threads for i in eachindex(rim)
        v[i] = τ(rim[i])
    end
    turns = [Float64(angle(v[mod1(i + 1, end)] / v[i])) for i in eachindex(v)]
    maximum(abs, turns) < 1 || error("The rim of the box is sampled too coarsely to count the zeros of τ.")
    nexact = round(Int, sum(turns) / 2π)
    @printf("  the oracle's reference in %.1f s; τ turns %d times around the box (%.1f s)\n", t, nexact, tw)
    return (; A, cx=(box.x0 + box.x1) / 2, cy=(box.y0 + box.y1) / 2, half=(box.x1 - box.x0) / 2, ps, nexact,
        pole_error=p -> (z = big(ComplexF64(p.location)); Float64(abs(z - O.pole(ref, z)))),
        value=z -> (u = ref(big(z)); (u, one(u))), name="Painlevé I, tritronquée",
        title="Painlevé I, u″ = 6u² − z: the tritronquée solution, from u ~ −√(z/6) alone", oracle="an independent reference (its entire τ function, to 36 digits)")
end

# The disc that owns a point, and its chart. The page reads the discs: a chart with another domain, such as
# the one out to infinity, is left out, and the discs cover the box without it.
web_owner(A, z) = tryowner(A.index, z)
web_chart(A, k) = A[A.ids[k]]

# The charts, as the page reads them. It finds the owner of a point among the discs in their order, and
# evaluates P and Q by Horner's rule at t = (z - centre) / scale, or sums the series at infinity.
function web_charts(A)
    v = Float64[length(A.index.discs)]
    for (k, d) in enumerate(A.index.discs)
        a = web_chart(A, k).approximant
        if a isa AsymptoticSum
            isone(a.maker.direction) || error("The page reads a series about the positive ray.")
            append!(v, (real(d.center), imag(d.center), Float64(d.radius), a.maker.a, a.maker.b, a.maker.q, a.order, -1))
            for x in view(a.coefficients, 1:(a.order + 1))
                push!(v, real(x), imag(x))
            end
            continue
        end
        a isa Model && a.scale isa Real || error("The page reads Padé pairs with a real scale.")
        append!(v, (real(d.center), imag(d.center), Float64(d.radius), real(a.centre), imag(a.centre), a.scale, a.m, a.n))
        for coefficients in (view(a.p, 1:(a.m + 1)), view(a.q, 1:(a.n + 1))), x in coefficients
            push!(v, real(x), imag(x))
        end
    end
    return v
end

web_json(s) = "\"" * replace(s, "\\" => "\\\\", "\"" => "\\\"") * "\""
web_number(x) = isfinite(x) ? @sprintf("%.6g", x) : "null"
web_points(cx, cy, half, n) = [complex(cx + half * (2mod(k * 0.7548776662466927, 1) - 1), cy + half * (2mod(k * 0.5698402909980532, 1) - 1)) for k in 1:n]

function web_export(case, cfg, out)
    (; A, cx, cy, half, ps) = cfg
    s, tol = A.scale, Float64(A.tol)
    # The error the atlas states and the true error, on a grid over the box
    M = WEB_READS
    xs, ys = range(cx - half, cx + half; length=M), range(cy - half, cy + half; length=M)
    stated, truth, covered = zeros(M, M), zeros(M, M), falses(M, M)
    t = @elapsed Threads.@threads for j in 1:M
        for i in 1:M
            z = complex(xs[i], ys[j])
            k = web_owner(A, z)
            isnothing(k) && continue
            covered[i, j] = true
            stated[i, j] = chordal_error_at(web_chart(A, k), z)
            u = cfg.value(z)
            all(isfinite, u) || continue
            truth[i, j] = Float64(chordal(big.(homogeneous(web_chart(A, k), z)), u, big(s)))
        end
    end
    above = count(i -> truth[i] > stated[i] > 0, eachindex(truth))
    ratio = maximum(truth[i] / stated[i] for i in eachindex(truth) if stated[i] > 0)
    # Stored coarser: the largest of each block
    b = M ÷ WEB_MAP
    coarse(e) = [maximum(view(e, (b * (i - 1) + 1):(b * i), (b * (j - 1) + 1):(b * j))) for i in 1:WEB_MAP, j in 1:WEB_MAP]
    byte(e) = round(UInt8, 255 * clamp((log10(max(e, 1e-300)) - WEB_ERRLO) / (WEB_ERRHI - WEB_ERRLO), 0, 1))

    perr = [cfg.pole_error(p) for p in ps]
    residue = [p.multiplicity == 1 ? (try Float64(real(p.residue)) catch; NaN end) : NaN for p in ps]
    holds = count(d -> any(p -> abs(p.location - d.center) < Float64(d.radius), ps), A.index.discs)
    ds = defects(A)
    reference = filter(z -> !isnothing(web_owner(A, z)), web_points(cx, cy, half, WEB_REFERENCE))
    series = count(k -> web_chart(A, k).approximant isa AsymptoticSum, eachindex(A.index.discs))

    mkpath(out)
    charts = web_charts(A)
    write(joinpath(out, "$case.atlas.bin"), charts)
    write(joinpath(out, "$case.err.bin"), byte.(vec(coarse(stated))), byte.(vec(coarse(truth))))
    open(joinpath(out, "$case.json"), "w") do io
        print(io, "{\"id\":", web_json(string(case)), ",\"name\":", web_json(cfg.name), ",\"title\":", web_json(cfg.title), ",\"oracle\":", web_json(cfg.oracle), ",")
        @printf(io, "\"cx\":%.17g,\"cy\":%.17g,\"half\":%.17g,\"scale\":%.17g,\"tol\":%.3g,\"degree\":20,", cx, cy, half, s, tol)
        @printf(io, "\"errors\":{\"size\":%d,\"lo\":%g,\"hi\":%g},", WEB_MAP, WEB_ERRLO, WEB_ERRHI)
        print(io, "\"poles\":[", join((@sprintf("[%.17g,%.17g,%.3g,%.3g,%d,%s]", real(p.location), imag(p.location), Float64(p.error), e,
            p.multiplicity, web_number(r)) for (p, e, r) in zip(ps, perr, residue)), ","), "],")
        print(io, "\"reference\":[", join((begin
            k = web_owner(A, z)
            P, Q = homogeneous(web_chart(A, k), z)
            @sprintf("[%.17g,%.17g,%d,%.17g,%.17g,%.17g,%.17g]", real(z), imag(z), k - 1, real(P), imag(P), real(Q), imag(Q))
        end for z in reference), ","), "],")
        @printf(io, "\"stats\":{\"charts\":%d,\"series\":%d,\"poles\":%d,\"poles_exact\":%d,\"with_pole\":%d,\"pole_err\":%.3g,", length(A.index.discs), series, length(ps), cfg.nexact, holds,
            maximum(perr; init=0.0))
        @printf(io, "\"read_err\":%.3g,\"stated_max\":%.3g,\"ratio_max\":%.3g,\"above\":%d,\"reads\":%d,\"covered\":%.6f,\"overlaps\":%d,\"mismatches\":%d}}",
            maximum(truth), maximum(stated), ratio, above, M^2, count(covered) / M^2, length(ds), count(d -> !d.matches, ds))
    end
    @printf("%s\n  %d charts, %d of them from a series, %d hold a pole; %d poles of %d, position error at most %.2e\n", cfg.name, length(A.index.discs), series, holds, length(ps),
        cfg.nexact, maximum(perr; init=0.0))
    @printf("  %d reads in %.1f s, %.4f%% covered: true error at most %.2e, stated at most %.2e, true/stated at most %.2f, %d above\n",
        M^2, t, 100count(covered) / M^2, maximum(truth), maximum(stated), ratio, above)
    @printf("  %d overlaps, %d disagree beyond their stated errors\n", length(ds), count(d -> !d.matches, ds))
    @printf("  %s.atlas.bin %d bytes, %s.err.bin %d bytes, %s.json %d bytes\n", case, 8length(charts), case, 2WEB_MAP^2, case, filesize(joinpath(out, "$case.json")))
end

web_export(web_case, web_setup(Val(web_case)), web_out)
