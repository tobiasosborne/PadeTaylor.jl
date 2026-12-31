# Two neighbouring entries of the Padé table differ by exactly c t^(N+1)/(q q̃). This
# compares the production profile with |c t^(N+1)|/|q(t)|² plus the evaluation bound, where
# c is the amplitude the profile already stores. No constant is fitted.
# Usage: scripts/cap julia --project=. research/evidence/c3/review/directional.jl
include("common.jl")

function row(T, name, f, c, R)
    v = prepare(T, cauchy_jet(f, big(c), big(R), 30), :clean)
    S = complex(T)
    cast(x) = complex(round_to(T, real(x)), round_to(T, imag(x)))
    j = LocalJet(S[cast(x) for x in v], cast(big(c)), round_to(T, big(R)))
    a = setprecision(() -> build(PadeKernel(15, 15), j), 256)
    e = errorprofile(a)
    rng = MersenneTwister(12)
    x, radial, directional = Float64[], Float64[], Float64[]
    for _ in 1:1000
        ρ, w = T(3) / 2 * rand(rng), cispi(2 * T(rand(rng)))
        z = setprecision(() -> j.centre + j.scale * ρ * w, 256)
        push!(x, abs(setprecision(() -> a(z), 256) - f(exact(z))))
        push!(radial, setprecision(() -> e((z - j.centre) / j.scale), 256))
        rounding = try
            setprecision(() -> evaluation_error(a, z), 256)
        catch
            T(Inf)
        end
        q = evalpoly((z - j.centre) / j.scale, a.q[1:(a.n + 1)])
        push!(directional, Float64(e.base + rounding + e.tail * (ρ / e.h)^e.power / abs2(q)))
    end
    middle = quantile_sample(x, 0.5)
    summary(y) = fmt(count(x .<= 10 .* y) / 10) * "% " * fmt(quantile_sample(y, 0.5) / middle)
    return println(join((T, name, "[$(a.m)/$(a.n)]", "tail", fmt(e.tail), "production", summary(radial), "evaluation_bound", summary(directional)), " "))
end

function run_study()
    println("coverage and median ratio per profile")
    h = wp_half()
    for T in (Float64, BigFloat)
        row(T, "sqrt(1-z)", z -> sqrt(1 - z), 0, 1)
        row(T, "log(1-z)", z -> log(1 - z), 0, 1)
        row(T, "1/sqrt(1-z)", z -> 1 / sqrt(1 - z), 0, 1)
        row(T, "sqrt(1-z)+pole", z -> sqrt(1 - z) + 1 / (1.5im - z), 0, 1)
        row(T, "exp(10z)", z -> exp(10z), 0, 1)
        row(T, "tan_at_0.7", tan, 0.7, big(π) / 2 - 0.7)
        row(T, "wp_generic", wp, 1.1 + 0.5im, abs(1.1 + 0.5im))
        row(T, "wp_near_pole", wp, 0.4 + 0.3im, 0.5)
        row(T, "wp_at_half_period", wp, h, h)
        row(T, "exp(z^3)", z -> exp(z^3), 0, 1)
    end
    return
end
setprecision(run_study, 512)
