# DESIGN §3 on fresh functions, and the pointwise soundness of read_domain.
# Usage: scripts/cap julia --project=. research/evidence/c3/recheck/honesty.jl Float64|BigFloat clean|rounded [share shares]
include("cases.jl")
const T = ARGS[1] == "Float64" ? Float64 : BigFloat
const MODE = Symbol(ARGS[2])
# Run every shares-th case from share on, to use several processes.
const SHARE, SHARES = length(ARGS) == 4 ? parse.(Int, ARGS[3:4]) : (1, 1)
# Fewer rays at 256 bits, where a ray along a cut costs seconds.
const RAYS = T === Float64 ? 100 : 20
const TIGHT = T === Float64 ? 1.0e-13 : 1.0e-16

function row(c, k, seed)
    j = local_jet(T, c, MODE)
    a = setprecision(() -> build(k, j), 256)
    e = errorprofile(a)
    rng = MersenneTwister(seed)
    function sample(t)
        z = setprecision(() -> j.centre + j.scale * t, 256)
        s = setprecision(() -> (z - a.centre) / a.scale, 256)
        value = setprecision(() -> a.suspect ? first(PadeTaylor._localjet(a, k, s, Val(1))) : a(z), 256)
        return Float64(abs(value - c.f(exact(z)))), Float64(setprecision(() -> e(s), 256))
    end
    x, y = Float64[], Float64[]
    for _ in 1:1000
        ρ, w = T(c.depth * c.unit) * rand(rng), cispi(2 * T(rand(rng)))
        u, v = sample(ρ * w)
        push!(x, u)
        push!(y, v)
    end
    covered = count(x .<= 10 .* y) / 1000
    ratio = quantile_sample(y, 0.5) / quantile_sample(x, 0.5)
    verdict = a.suspect ? "reject" : covered >= 0.99 && ratio <= 100 ? "pass" : "FAIL"
    # Points inside the domain, uniform in direction and in area along each ray.
    reads = map((1.0e-10, TIGHT)) do tol
        limit = T(tol * c.size)
        e(zero(T)) <= limit || return "empty"
        bad, worst, reach = 0, 0.0, 0.0
        for _ in 1:RAYS
            w = cispi(2 * T(rand(rng)))
            r = setprecision(() -> radius_at(e, limit, w), 256)
            r = min(r, T(c.depth * c.unit))
            reach = max(reach, Float64(r) / c.unit)
            for _ in 1:(2000 ÷ RAYS)
                u, _ = sample(r * sqrt(rand(rng)) * w)
                bad += u > 10 * tol * c.size
                worst = max(worst, u / (tol * c.size))
            end
        end
        "$(bad)/2000 worst $(fmt(worst)) reach $(fmt(reach))"
    end
    return println(join((T, MODE, c.name, label(k), "$(a.m)/$(a.n)", fmt(100covered), fmt(ratio), verdict, "|", reads[1], "|", reads[2]), " "))
end

function run_study()
    println("field jet case kernel degrees %covered median(E)/median(X) verdict | points of read_domain(1e-10) off by >10 tol | same at $TIGHT")
    for (i, c) in enumerate(fresh_cases()), k in kernels(c)
        mod1(i, SHARES) == SHARE && row(c, k, 910_000 + 17i)
    end
    return
end
setprecision(run_study, 512)
