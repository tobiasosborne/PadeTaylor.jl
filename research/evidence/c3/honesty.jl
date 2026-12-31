include("cases.jl")

function probe(a, z)
    # Keep even rejected tau points in the study, so a failed density
    # cannot improve the coverage statistic by excluding difficult reads.
    a.suspect || return a(z)
    t = (z - a.centre) / a.scale
    return first(PadeTaylor._localjet(a, a.kernel, t, Val(1)))
end

function row(T, problem, angles, levels)
    name, f, c, R, oracle, density = problem
    j = LocalJet(T.(f), T(c), T(R))
    models = map(k -> build(k, j), (TaylorKernel(), PadeKernel(15, 15), TauKernel(density)))
    actual, est = ntuple(_ -> Float64[], 3), ntuple(_ -> Float64[], 3)
    for l in 1:levels,i in 0:(angles - 1)
        ρ = T(3) * l / (2levels)
        z = j.centre + j.scale * ρ * cispi(T(2i + 1) / angles)
        y = setprecision(384) do
            oracle(reference(z))
        end
        for (k, a) in pairs(models)
            w = probe(a, z)
            push!(actual[k], Float64(abs(w - y)))
            push!(est[k], Float64(errorprofile(a)((z - j.centre) / j.scale)))
        end
    end
    for (k, a) in pairs(models)
        x, e = actual[k], est[k]
        ok = count(x .<= 10e) / length(x)
        ratio = quantile_sample(e, 0.5) / quantile_sample(x, 0.5)
        @assert all(isfinite, x) && (a.suspect || all(isfinite, e))
        # Any monotone radial estimate has to reach this value by
        # the median depth, even spending every allowed miss in that half.
        lower = sort(x[1:(end ÷ 2)], rev = true)[1 + length(x) ÷ 100] / 10
        println(
            join(
                (
                    T, name, ("T", "P", "τ")[k], fmt(100ok), fmt(ratio),
                    fmt(quantile_sample(e ./ x, 0.5)), fmt(quantile_sample(x ./ e, 0.99)),
                    fmt(maximum(x ./ e)), fmt(quantile_sample(x, 0.5)), fmt(quantile_sample(e, 0.5)),
                    a.suspect ? "reject" : ok >= 0.99 && ratio <= 100 ? "pass" : "FAIL",
                    string(a.m, "/", a.n), fmt(lower / quantile_sample(x, 0.5)),
                ), " "
            )
        )
    end
    return
end
function honesty()
    problems = setprecision(384) do
        cases(wp_coefficients(), 30)
    end
    println("field case model %bounded medianE/medianX median(E/X) p99(X/E) max(X/E) medianX medianE status degrees requiredMedianRatio")
    for T in (Float64, BigFloat),problem in problems
        row(T, problem, 24, 30)
    end
    return
end
setprecision(honesty, 256)
