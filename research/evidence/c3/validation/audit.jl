# Blind audit chosen after 5c2a8d1. The generating functions and seeds
# are separate from both earlier validation rounds.
include("holdout.jl")
function audit()
    println("field jet case kernel degrees %covered median(E)/median(X) p99(X/E) readdepth(1e-10) %read_points_off_by>1e-9 verdict")
    common = (TaylorKernel(), PadeKernel(15, 15))
    double = (common..., TauKernel(DoublePole()))
    simple = (common..., TauKernel(SimplePole(1)))
    rng = MersenneTwister(51293)
    for second in (false, true)
        u = painleve_data(second, 384, Tuple(rand(rng, 2) .- 0.5), rand(rng) - 0.5)
        R = big(3) / 8
        @assert sum(abs(u[k + 1]) * (3R / 2)^k for k in 257:384) < big(2)^(-300)
        jet = [u[i + 1] * R^i for i in 0:30]
        study(second ? "PIIc" : "PIc", z -> evalpoly(z, u), 0, R, second ? common : double; jet = jet, seed = 5101 + second)
    end
    u = ones(BigFloat, 257)
    u[3] = 0
    for i in 3:256
        u[i + 1] = u[i - 2] / (i * (i - 1))
    end
    study("airy_sum", z -> evalpoly(z, u), 0, 1, simple; jet = u[1:31], seed = 5103)
    study("sin_cubic", z -> sin(z^3), 0, 1, simple; seed = 5104)
    study("cosh_quadratic", z -> cosh(3z^2), 0, 1, simple; seed = 5105)
    study("exp_linear_quad", z -> exp(5z - z^2), 0, 1, simple; seed = 5106)
    study("three_logs", z -> log(1 - im * z^3), 0, 1, common; seed = 5107)
    study("mixed_root_pole", z -> (1 - z)^(big(1) / 5) + 1 / (1 + z / big"1.2"), 0, 1, common; seed = 5108)
    study("rotated_double", z -> 1 / (z + 0.7 + 0.4im)^2 + sin(z), 0, 0.8, double; seed = 5109)
    study("exponential_ratio", z -> exp(-z) / (2 + z^2), 0, 1, common; seed = 5110)
    study("shifted_cot", z -> cos(z) / sin(z), big"0.86", big"0.86", simple; seed = 5111)
    return study(
        "lacunary4", z -> sum(z^(4^k) for k in 0:5), 0, 0.5, common;
        jet = [i in (1, 4, 16) ? big(2.0)^(-i) : big(0.0) for i in 0:30], seed = 5112
    )
end
setprecision(audit, 512)
