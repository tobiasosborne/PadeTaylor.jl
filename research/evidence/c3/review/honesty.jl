# The two criteria of DESIGN §3 at random depths in (0, 1.5] and random directions.
# Usage: scripts/cap julia --project=. research/evidence/c3/review/honesty.jl Float64|BigFloat clean|rounded
include("common.jl")
const T = ARGS[1] == "Float64" ? Float64 : BigFloat
const MODE = Symbol(ARGS[2])

function study(name, f, c, R, kernels; jet = cauchy_jet(f, big(c), big(R), 30), points = 1000)
    v = prepare(T, jet, MODE)
    real_jet = isreal(c) && all(x -> abs(imag(x)) <= 1.0e-60 * abs(x), v)
    cast(x) = real_jet ? round_to(T, real(x)) : complex(round_to(T, real(x)), round_to(T, imag(x)))
    j = LocalJet(cast.(v), cast(big(c)), round_to(T, big(R)))
    for k in kernels
        a = setprecision(() -> build(k, j), 256)
        e = errorprofile(a)
        rng = MersenneTwister(20261231)
        actual, estimate, depth = Float64[], Float64[], Float64[]
        for _ in 1:points
            ρ, w = T(3) / 2 * rand(rng), cispi(2 * T(rand(rng)))
            z = setprecision(() -> j.centre + j.scale * ρ * w, 256)
            value = setprecision(256) do
                a.suspect || return a(z)
                first(PadeTaylor._localjet(a, k, (z - a.centre) / a.scale, Val(1)))
            end
            push!(actual, abs(value - f(exact(z))))
            push!(estimate, e(ρ))
            push!(depth, ρ)
        end
        covered = count(actual .<= 10 .* estimate) / points
        ratio = quantile_sample(estimate, 0.5) / quantile_sample(actual, 0.5)
        read = try
            radius_at(e, 1.0e-10)
        catch
            0.0
        end
        inside = depth .<= read
        wrong = count(actual[inside] .> 1.0e-9) / max(1, count(inside))
        label = k isa TaylorKernel ? "T" : k isa PadeKernel ? "P" : "τ"
        verdict = a.suspect ? "reject" : covered >= 0.99 && ratio <= 100 ? "pass" : "FAIL"
        println(
            join(
                (
                    T, MODE, name, label, "$(a.m)/$(a.n)", fmt(100covered), fmt(ratio),
                    fmt(quantile_sample(actual ./ estimate, 0.99)), fmt(read), fmt(100wrong), verdict,
                ), " "
            )
        )
    end
    return
end

# u″ = 6u² + z, u(0) = u′(0) = 0. The solution is z³g(z⁵).
function painleve(R, N)
    u = zeros(BigFloat, N + 1)
    for k in 0:(N - 2)
        s = 6R^2 * sum(u[j + 1] * u[k - j + 1] for j in 0:k)
        u[k + 3] = (s + (k == 1 ? R^3 : 0)) / ((k + 1) * (k + 2))
    end
    return u
end

function run_study()
    println("field jet case kernel degrees %covered median(E)/median(X) p99(X/E) readdepth(1e-10) %read_points_off_by>1e-9 verdict")
    taylor, pade, double, simple = TaylorKernel(), PadeKernel(15, 15), TauKernel(DoublePole()), κ -> TauKernel(SimplePole(κ))
    z0, h = wp_zero(), wp_half()
    J = painleve(big(1.0), 240)
    R = 1 / maximum(k -> abs(J[k + 1])^(big(1) / k), 200:240)
    reference = setprecision(() -> build(PadeKernel(120, 120), J), 512)
    study("painleve1_zero_data", z -> reference(z), 0, R, (taylor, pade, double); jet = painleve(R, 30))
    study("wp_at_half_period", wp, h, h, (taylor, pade, double))
    study("wp_at_its_zero", wp, z0, abs(z0), (taylor, pade, double))
    study("wp_near_pole", wp, 0.4 + 0.3im, 0.5, (taylor, pade, double))
    study("wp_generic", wp, 1.1 + 0.5im, abs(1.1 + 0.5im), (taylor, pade, double))
    study("exp(z^3)", z -> exp(z^3), 0, 1, (taylor, pade, simple(1)))
    study("1/(2-exp(z^3))", z -> 1 / (2 - exp(z^3)), 0, cbrt(log(big(2))), (taylor, pade))
    study("exp(10z)", z -> exp(10z), 0, 1, (taylor, pade, simple(1)))
    study("exp(z)/(1-z)", z -> exp(z) / (1 - z), 0, 1, (taylor, pade))
    study("tan_at_0.7", tan, 0.7, big(π) / 2 - 0.7, (taylor, pade, simple(-1)))
    study("poles_at_1.05", z -> 1 / (z - 1.05)^2 + 1 / (z + 0.3 - 1.2im)^2, 0, 1, (taylor, pade, double))
    study("log(1-z)", z -> log(1 - z), 0, 1, (taylor, pade))
    study("cbrt(1-z)", z -> (1 - z)^(big(1) / 3), 0, 1, (taylor, pade))
    study("1/sqrt(1-z)", z -> 1 / sqrt(1 - z), 0, 1, (taylor, pade))
    return study("sqrt(1-z)+pole", z -> sqrt(1 - z) + 1 / (1.5im - z), 0, 1, (taylor, pade))
end
setprecision(run_study, 512)
