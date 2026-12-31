# The ℘ floors of C3 at 60 random centres of the period cell, instead of five real ones.
# Usage: scripts/cap julia --project=. research/evidence/c3/review/acceptance.jl
include("common.jl")
metric(w, y) = abs(w - y) / max(1, min(abs(w), abs(y)))

function floors(T, c, R, corners)
    S = complex(T)
    c, R = complex(round_to(T, real(c)), round_to(T, imag(c))), round_to(T, R)
    v = wp_jet(exact(c), big(R), 30, WP)
    j = LocalJet(S[complex(round_to(T, real(x)), round_to(T, imag(x))) for x in v], c, R)
    models = setprecision(() -> (build(PadeKernel(15, 15), j), build(TauKernel(DoublePole()), j)), 256)
    pole = corners[argmin(abs.(corners .- c))]
    worst = zeros(3)
    for l in 0:11, (i, ρ, m) in ((1, 1.0, 1), (2, 1.0, 2), (3, 1.25, 2))
        z = setprecision(() -> c + R * ρ * cispi(T(2l + 1) / 12), 256)
        worst[i] = max(worst[i], metric(setprecision(() -> models[m](z), 256), wp(exact(z))))
    end
    near = map(models) do a
        s = setprecision(() -> singularities(a), 256)
        p = s[argmin([abs(x.location - pole) for x in s])]
        d = Float64(abs(p.location - pole))
        (d, p.multiplicity, d > p.error, p.spurious || p.unresolved, Float64(p.error))
    end
    ratios = sort(abs.(corners .- c))
    return worst, near, Float64(ratios[1] / ratios[2]), Float64(ratios[1] / ratios[8])
end

function run_study()
    ω = 2wp_half()
    corners = [a * ω + b * ω * cispi(big(1) / 3) for a in -3:3 for b in -3:3]
    rng = MersenneTwister(77)
    centres = [rand(rng) * ω + rand(rng) * ω * cispi(big(1) / 3) for _ in 1:60]
    limits = (1.0e-11, 1.0e-13, 1.0e-11)
    for T in (Float64, BigFloat)
        r = [floors(T, c, minimum(abs.(corners .- c)), corners) for c in centres]
        for i in 1:3
            x = [a[1][i] for a in r]
            println(T, " ", ("Padé at R", "tau at R", "tau at 1.25R")[i], ": ", count(<=(limits[i]), x), "/60 within ", limits[i], ", median ", fmt(quantile_sample(x, 0.5)), ", p90 ", fmt(quantile_sample(x, 0.9)), ", max ", fmt(maximum(x)))
        end
        for (i, name, limit) in ((1, "Padé pole", 1.0e-10), (2, "tau pole", 1.0e-14))
            x = [a[2][i] for a in r]
            d = first.(x)
            println(
                T, " ", name, ": ", count(<=(limit), d), "/60 within ", limit, ", median ", fmt(quantile_sample(d, 0.5)), ", p90 ", fmt(quantile_sample(d, 0.9)), ", max ", fmt(maximum(d)),
                ", reported as simple ", count(y -> y[2] == 1, x), ", of which flagged ", count(y -> y[2] == 1 && y[4], x), ", error above its own uncertainty ", count(y -> y[3], x),
                ", underreported and unflagged ", count(y -> y[3] && !y[4], x), ", flagged ", count(y -> y[4], x), ", median uncertainty ", fmt(quantile_sample(last.(x), 0.5)),
            )
        end
        for index in (3, 4)
            ordered = sort(r, by = x -> x[index])
            for group in Iterators.partition(ordered, 15)
                errors = [x[1][1] for x in group]
                loc = [x[2][1][1] for x in group]
                println(T, " R1/R", index == 3 ? 2 : 8, " ", fmt(first(group)[index]), "–", fmt(last(group)[index]), " error median/max ", fmt(quantile_sample(errors, 0.5)), " ", fmt(maximum(errors)), " pole median/max ", fmt(quantile_sample(loc, 0.5)), " ", fmt(maximum(loc)))
            end
        end
        flush(stdout)
    end
    c = big(1.0)
    a = build(PadeKernel(15, 15), Float64.(wp_jet(c, c, 30, WP)))
    println(
        "c=1 48 directions ", fmt(
            maximum(
                i -> let t = cispi((2i + 1) / 48)
                    metric(a(t), wp(1 + exact(t)))
                end, 0:47
            )
        )
    )
    return
end
setprecision(run_study, 512)
