# The lattice-remainder law of docs/adr/pade-period-cell.md, centre by centre, and the
# teeth of two forms of floor. The law is evaluated from the denominator of the exact
# [15/15] entry in 512-bit arithmetic, so it does not see the chart under test.
# Usage: scripts/cap julia --project=. research/evidence/c3/recheck/law.jl [BigFloat]
include("../review/common.jl")
metric(w, y) = abs(w - y) / max(1, min(abs(w), abs(y)))

function denominator(v)
    A = [v[15 + i - k + 1] for i in 1:15, k in 1:15]
    return [one(eltype(v)); -(A \ v[17:31])]
end
# Summands fall like |a|⁻³. The 49 nearest poles are summed at full precision, where a
# captured pole cancels q(a) and q′(a), and the 1,632 others in binary64.
function law(q, near, far, R, ts)
    L = 31
    ev(z, q) = evalpoly(z, q)
    dv(z, q) = evalpoly(z, [k * q[k + 1] for k in 1:15])
    weights(x, q) = (Q = ev(x, q); (x, Q^2 / x^(L + 2), 2Q * dv(x, q) / x^(L + 1)))
    part(w, t) = sum(((x, A, B),) -> A * ((L + 1) - L * t / x) / (1 - t / x)^2 - B / (1 - t / x), w)
    u, v = [weights(x, q) for x in near], [weights(ComplexF64(x), ComplexF64.(q)) for x in far]
    return [t^L * (part(u, t) + part(v, ComplexF64(t))) / (R^2 * ev(t, q)^2) for t in ts]
end
rankcorr(x, y) = (r(v) = invperm(sortperm(v)); n = length(x); 1 - 6sum(abs2, r(x) .- r(y)) / (n * (n^2 - 1)))

function run_study()
    ω = 2wp_half()
    corners = [a * ω + b * ω * cispi(big(1) / 3) for a in -20:20 for b in -20:20]
    rng = MersenneTwister(77)
    centres = [rand(rng) * ω + rand(rng) * ω * cispi(big(1) / 3) for _ in 1:60]
    names = ("sound", "[14/14]", "[15/14]", "last coefficient dropped", "last coefficient ×(1+1e-6)", "last coefficient ×(1+1e-3)")
    for T in (ARGS == ["BigFloat"] ? (BigFloat,) : (Float64,))
        S = complex(T)
        rows = map(centres) do c0
            R = round_to(T, minimum(abs.(corners .- c0)))
            c = S(round_to(T, real(c0)), round_to(T, imag(c0)))
            v = wp_jet(exact(c), big(R), 30, WP)
            q = denominator(v)
            a = [(x - exact(c)) / big(R) for x in corners]
            ts = [cispi(T(2l + 1) / 12) for l in 0:11]
            ys = [wp(exact(c) + big(R) * exact(t)) for t in ts]
            sort!(a, by = abs)
            pred = law(q, a[1:49], a[50:end], big(R), exact.(ts))
            u = S[S(round_to(T, real(x)), round_to(T, imag(x))) for x in v]
            pole = corners[argmin(abs.(corners .- c0))]
            errors = map(1:6) do i
                w = copy(u)
                i == 4 && (w[31] = 0)
                i == 5 && (w[31] *= 1 + T(1.0e-6))
                i == 6 && (w[31] *= 1 + T(1.0e-3))
                k = i == 2 ? PadeKernel(14, 14) : i == 3 ? PadeKernel(15, 14) : PadeKernel(15, 15)
                m = setprecision(() -> build(k, LocalJet(w[1:(k.m + k.n + 1)], zero(S), one(T))), 256)
                e = maximum(metric(setprecision(() -> m(t), 256), y) for (t, y) in zip(ts, ys))
                s = setprecision(() -> singularities(m), 256)
                d = isempty(s) ? Inf : Float64(R * minimum(abs(x.location - (pole - exact(c)) / R) for x in s))
                (Float64(e), d)
            end
            ideal = Float64(maximum(abs(p) / max(1, min(abs(y), abs(y - p))) for (p, y) in zip(pred, ys)))
            (ideal, errors)
        end
        l = first.(rows)
        x = [r[2][1][1] for r in rows]
        println(T, " law median ", fmt(quantile_sample(l, 0.5)), " p90 ", fmt(quantile_sample(l, 0.9)), " max ", fmt(maximum(l)), "; rank correlation with the measured error ", fmt(rankcorr(l, x)))
        for lo in (1.0e-10, 1.0e-12, 0.0)
            I = findall(>=(lo), l)
            println("  centres with law ≥ ", lo, ": ", length(I), ", measured/law from ", fmt(minimum(x[I] ./ l[I])), " to ", fmt(maximum(x[I] ./ l[I])))
        end
        println("  largest excess over 2·law ", fmt(maximum(max.(x .- 2 .* l, 0))))
        for i in 1:6
            e = [r[2][i][1] for r in rows]
            d = [r[2][i][2] for r in rows]
            q(v) = join((fmt(quantile_sample(v, p)) for p in (0.5, 0.9, 1.0)), " / ")
            quant = all(quantile_sample(e, p) <= b for (p, b) in ((0.5, 4.0e-10), (0.9, 3.0e-7), (1.0, 6.0e-6)))
            quantd = all(quantile_sample(d, p) <= b for (p, b) in ((0.5, 5.0e-11), (0.9, 8.0e-8), (1.0, 2.0e-5)))
            bound = count(e .> 2 .* l .+ (T === Float64 ? 1.0e-9 : 1.0e-20))
            println("  ", names[i], ": at R ", q(e), "; location ", q(d), "; quantile floors ", quant ? "pass" : "FAIL", " and ", quantd ? "pass" : "FAIL", "; centres above 2·law + allowance ", bound)
        end
        flush(stdout)
    end
    return
end
setprecision(run_study, 512)
