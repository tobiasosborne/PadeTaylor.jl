# New cases selected after freezing the estimator. Use a distinct seed
# for each case. The perturbation convention is the reviewer's.
include("../review/honesty.jl")

# These analytic data are away from the pole at the chosen scale.
# Use a much longer power series at higher precision for values.
function painleve_data(second, N, initial = second ? (1 // 4, -2 // 5) : (1 // 5, 2 // 5), α = 1 // 4)
    u = zeros(BigFloat, N + 1)
    u[1], u[2] = initial
    square = similar(u)
    for i in 0:(N - 2)
        square[i + 1] = sum(u[k + 1] * u[i - k + 1] for k in 0:i)
        rhs = if second
            2sum(square[k + 1] * u[i - k + 1] for k in 0:i) + (i == 0 ? BigFloat(α) : u[i])
        else
            6square[i + 1] + (i == 1)
        end
        u[i + 3] = rhs / ((i + 1) * (i + 2))
    end
    return u
end

function holdout()
    println("field jet case kernel degrees %covered median(E)/median(X) p99(X/E) readdepth(1e-10) %read_points_off_by>1e-9 verdict")
    common = (TaylorKernel(), PadeKernel(15, 15))
    double = (common..., TauKernel(DoublePole()))
    simple = (common..., TauKernel(SimplePole(1)))
    for second in (false, true)
        u = painleve_data(second, 384)
        R = big(3) / 8
        jet = [u[i + 1] * R^i for i in 0:30]
        # Check the tail against a shorter independent truncation on
        # the outer circle to beyond the precision under test.
        @assert sum(abs(u[k + 1]) * (3R / 2)^k for k in 257:384) < big(2)^(-300)
        study(
            second ? "PII" : "PI", z -> evalpoly(z, u), 0, R, second ? common : double;
            jet = jet, seed = 4210 + second
        )
    end
    study("exp(-z^4)", z -> exp(-z^4), 0, 1, simple; seed = 4212)
    study("sinh(2z)", z -> sinh(2z), 0, 1, simple; seed = 4213)
    study("four_double", z -> sum(inv((z - im^i)^2) for i in 0:3), 0, 1, double; seed = 4214)
    study("tanh_shift", tanh, big(1) * im / 3, big(π) / 2 - big(1) / 3, simple; seed = 4215)
    study("cosh_fast", z -> cosh(7z + z^2), 0, 1, simple; seed = 4216)
    study("complex_exp", z -> exp((2 + im) * z), 0.2im, 1, simple; seed = 4217)
    study("two_log_cuts", z -> log(1 + z^2), 0, 1, common; seed = 4218)
    study("negative_cut", z -> (1 + z)^(-big(3) / 4), 0, 1, common; seed = 4219)
    study("mixed_double_cut", z -> sqrt(1 - z) + 1 / (1.3im - z)^2, 0, 1, common; seed = 4220)
    study("triple_cos", z -> 1 / (1 - z / (0.7 + 0.8im))^3 + cos(z) / 20, 0, 1, common; seed = 4221)
    study(
        "lacunary", z -> sum(z^(2^k) for k in 0:10), 0, 0.5, common;
        jet = [ispow2(i) ? big(2.0)^(-i) : big(0.0) for i in 0:30], seed = 4222
    )
    return study("rational_five", z -> 1 / (1 - z^5), 0, 1, common; seed = 4223)
end
if abspath(PROGRAM_FILE) == @__FILE__
    setprecision(holdout, 512)
end
