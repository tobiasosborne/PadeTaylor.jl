# Directional profiles and a necessary lower bound for any radial estimate.
# Usage: scripts/cap julia --project=. research/evidence/c3/review/cuts.jl
include("common.jl")

function row(T, name, f)
    v = round_to.(T, real.(cauchy_jet(f, big(0), big(1), 30)))
    a = setprecision(() -> build(PadeKernel(15, 15), v), 256)
    e = errorprofile(a)
    rng = MersenneTwister(4)
    x, directional, depth = Float64[], Float64[], Float64[]
    for _ in 1:1500
        ρ, θ = 1.5rand(rng), 2rand(rng)
        z = setprecision(() -> Complex{T}(ρ * cispi(θ)), 256)
        push!(x, abs(setprecision(() -> a(z), 256) - f(exact(z))))
        push!(directional, setprecision(() -> e(z), 256))
        push!(depth, ρ)
    end
    middle = quantile_sample(x, 0.5)
    # Necessary for any monotone radial estimate, by the argument of the C3 README.
    needed = sort(x[depth .<= 0.75]; rev = true)[1 + 15] / 10 / middle
    summary(y) = fmt(100count(x .<= 10 .* y) / 1500) * "% " * fmt(quantile_sample(y, 0.5) / middle)
    return println(T, " ", name, " [", a.m, "/", a.n, "] (any radial needs ", fmt(needed), ") directional ", summary(directional))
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
