# Radial against directional profiles on branch points, at 1500 random points.
# The directional estimate is 4(base + branch |w(t)|^(m+n+1)), w = t/(1+√(1-t))², t relative
# to the fitted branch point. |w| < 1 off the cut and |w| = 1 on it.
# Usage: scripts/cap julia --project=. research/evidence/c3/review/cuts.jl
include("common.jl")

function row(T, name, f)
    v = round_to.(T, real.(cauchy_jet(f, big(0), big(1), 30)))
    a = setprecision(() -> build(PadeKernel(15, 15), v), 256)
    e = errorprofile(a)
    rng = MersenneTwister(4)
    x, radial, directional, depth = Float64[], Float64[], Float64[], Float64[]
    for _ in 1:1500
        ρ, θ = 1.5rand(rng), 2rand(rng)
        z = setprecision(() -> Complex{T}(ρ * cispi(θ)), 256)
        t = ComplexF64(z)
        push!(x, abs(setprecision(() -> a(z), 256) - f(exact(z))))
        push!(radial, e(ρ))
        push!(directional, 4 * (e.base + e.slope * ρ / e.h + e.branch * abs(t / (1 + sqrt(1 - t))^2)^(a.m + a.n + 1)))
        push!(depth, ρ)
    end
    middle = quantile_sample(x, 0.5)
    # Necessary for any monotone radial estimate, by the argument of the C3 README.
    needed = sort(x[depth .<= 0.75]; rev = true)[1 + 15] / 10 / middle
    summary(y) = fmt(100count(x .<= 10 .* y) / 1500) * "% " * fmt(quantile_sample(y, 0.5) / middle)
    return println(T, " ", name, " [", a.m, "/", a.n, "] radial ", summary(radial), " (any radial needs ", fmt(needed), ") directional ", summary(directional))
end

function run_study()
    println("coverage and median ratio per profile")
    for T in (Float64, BigFloat)
        row(T, "sqrt(1-z)", z -> sqrt(1 - z))
        row(T, "log(1-z)", z -> log(1 - z))
        row(T, "cbrt(1-z)", z -> (1 - z)^(big(1) / 3))
        row(T, "1/sqrt(1-z)", z -> 1 / sqrt(1 - z))
    end
    return
end
setprecision(run_study, 512)
