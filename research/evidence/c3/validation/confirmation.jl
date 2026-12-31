# Disjoint confirmation after the second freeze. No cases here used
# in deciding the estimator or its constants.
include("holdout.jl")
function confirm()
    println("field jet case kernel degrees %covered median(E)/median(X) p99(X/E) readdepth(1e-10) %read_points_off_by>1e-9 verdict")
    common = (TaylorKernel(), PadeKernel(15, 15))
    double = (common..., TauKernel(DoublePole()))
    simple = (common..., TauKernel(SimplePole(1)))
    for second in (false, true)
        u = painleve_data(second, 384, second ? (13 // 20, -3 // 20) : (-11 // 50, 11 // 10), -1 // 5)
        R = big(1) / 3
        @assert sum(abs(u[k + 1]) * (3R / 2)^k for k in 257:384) < big(2)^(-300)
        jet = [u[i + 1] * R^i for i in 0:30]
        study(second ? "PIIb" : "PIb", z -> evalpoly(z, u), 0, R, second ? common : double; jet = jet, seed = 8601 + second)
    end
    study("cos(3z)", z -> cos(3z), 0, 1, simple; seed = 8603)
    study("z_exp5", z -> z * exp(z^5), 0, 1, simple; seed = 8604)
    study("exp_quad", z -> exp(3z^2), 0, 1, simple; seed = 8605)
    study("tanh_odd", z -> 2tanh(2z), 0, big(π) / 4, simple; seed = 8606)
    study("three_triples", z -> 1 / (1 - z^3)^3, 0, 1, common; seed = 8607)
    study("mixed_log", z -> 1 / (1 - z / big"1.1") + log(1 - z), 0, 1, common; seed = 8608)
    study("atan", atan, 0, 1, common; seed = 8609)
    study("imaginary_cut", z -> (1 - im * z)^(big(2) / 3), 0, 1, common; seed = 8610)
    study("two_rates", z -> cosh(8z) * exp(z), 0, 1, simple; seed = 8611)
    study("skew_double", z -> 1 / (z + 1)^2 + 1 / (z + 0.9im)^2, 0, 0.9, double; seed = 8612)
    return study(
        "lacunary3", z -> sum(z^(3^k) for k in 0:7), 0, 0.5, common;
        jet = [i in (1, 3, 9, 27) ? big(2.0)^(-i) : big(0.0) for i in 0:30], seed = 8613
    )
end
setprecision(confirm, 512)
