# Nearly symmetric jets. At ε = 0 each solution has a rotation symmetry about its centre, and
# most coefficients vanish. A small ε puts terms of size ε, ε², … between the large ones.
include("../recheck/cases.jl")

function near_cases()
    double = TauKernel(DoublePole())
    h = wp_half()
    L = Case[]
    for ε in ("1e-3", "1e-6", "1e-9", "1e-12")
        push!(L, odecase("PI_u0=$ε", () -> painleve1(parse(BigFloat, ε), big(0), 340); tau = double, n = 170))
    end
    for ε in ("1e-3", "1e-6", "1e-9")
        push!(L, odecase("PII_v0=$ε", () -> painleve2(big(0), parse(BigFloat, ε), big(1) / 3, 340); n = 170))
        push!(L, case("wp_half+$ε", wp, h + parse(BigFloat, ε), h - parse(BigFloat, ε); tau = double))
    end
    return L
end

# Written against a first version of the estimator. Two of its rows then showed false reads, which led to
# recording the genuine table entries. So it counts as a development set.
function unseen_cases()
    simple, double = TauKernel(SimplePole(1)), TauKernel(DoublePole())
    i, half = big(1.0) * im, big(π) / 2
    return [
        case("tan+exp", z -> tan(z) + exp(z), 0, half; tau = simple),
        case("1/(1+z^6)", z -> 1 / (1 + z^6), big"0.1", abs(cispi(big(1) / 6) - big"0.1")),
        case("log/pole", z -> log(1 + z) / (1 - z / big"1.5"), 0, 1),
        case("exp(sin2z)", z -> exp(sin(2z)), big"0.3", 1),
        case("sech2_offset", z -> 1 / cosh(z)^2, big"0.2", sqrt(half^2 + big"0.04"); tau = double),
        case("fourth_root*cos", z -> sqrt(sqrt(1 - z)) * cos(3z), 0, 1),
        case("bernoulli", z -> z / (exp(z) - 1), big"0.5", sqrt(4big(π)^2 + big"0.25")),
        case("tanh^3+1e-4", z -> tanh(z)^3, big"1e-4", sqrt(half^2 + big"1e-8")),
        case("1/(cosh+cos)+1e-5", z -> 1 / (cosh(z) + cos(z)), big"1e-5", abs(half * (1 + i) - big"1e-5")),
        case("exp(z^4)+weak", z -> exp(z^4) + big"1e-8" * z, 0, 1),
        case("logcos", z -> log(cos(z)), big"0.1", half - big"0.1"),
        case("sqrt(1+z^3)", z -> sqrt(1 + z^3), big"1e-4", 1),
        case("dipole", z -> 1 / (z - 1) - 1 / (z - big"1.001") + sin(z), 0, 1),
        case("three_poles", z -> 1 / (1 - z) + 1 / (big"1.1" * i - z)^2 + 1 / (z + big"1.2"), 0, 1),
        odecase("PI_u0=1e-5_v0=1e-8", () -> painleve1(big"1e-5", big"1e-8", 340); tau = double, n = 170),
        odecase("PI_v0=1e-4", () -> painleve1(big(0), big"1e-4", 340); tau = double, n = 170),
        odecase("PII_alpha=0", () -> painleve2(big"1e-4", big(1), big(0), 340); n = 170),
        odecase("PII_weak", () -> painleve2(big"1e-5", big"1e-5", big(1), 340); n = 170),
        odecase("PIV_weak", () -> painleve4(big"1.0", big"1e-6", big"0.0", big"-2.0", 340); n = 170),
    ]
end

# Written after the last change to the estimator, and run once.
function final_cases()
    simple, double = TauKernel(SimplePole(1)), TauKernel(DoublePole())
    i, half = big(1.0) * im, big(π) / 2
    return [
        case("tanh+exp", z -> tanh(z) + exp(-z), big"0.3", sqrt(half^2 + big"0.09"); tau = simple),
        case("z2/sinh2", z -> z^2 / sinh(z)^2, big"0.25", sqrt(big(π)^2 + big"0.0625")),
        case("cos/(1-z)^3", z -> cos(2z) / (1 - z)^3, 0, 1),
        case("log(2+cos)", z -> log(2 + cos(z)), 0, abs(acos(complex(big(-2.0))))),
        case("exp/(1+z^4)", z -> exp(z) / (1 + z^4), 0, 1),
        case("sqrt(1+z^2)*sin", z -> sqrt(1 + z^2) * sin(3z), 0, 1),
        case("unlike_cuts", z -> exp(log(1 - z) / 3) + sqrt(1 + z), 0, 1),
        case("tan(z^2)", z -> tan(z^2), 0, sqrt(half)),
        case("tan(z^2)+1e-7", z -> tan(z^2), big"1e-7", sqrt(half)),
        case("five_powers", z -> 1 / (1 - z^5 / 2) + big"1e-5" * exp(z), 0, big(2)^(big(1) / 5)),
        case("gauss*pole", z -> exp(-z^2) / (z - big"0.8" * i), 0, big"0.8"),
        case("wp_quarter", wp, wp_half() / 2, wp_half() / 2; tau = double),
        case("cubic_root", z -> 1 / (z^3 - 2z + 5), 0, big"1.5"),
        case("exp(-3z)", z -> exp(-3z), big"0.1", 1; tau = simple),
        odecase("PI_generic", () -> painleve1(big"0.3", big"-0.2", 340); tau = double, n = 170),
        odecase("PI_v0=1e-7", () -> painleve1(big(0), big"1e-7", 340); tau = double, n = 170),
        odecase("PII_generic", () -> painleve2(big"0.7", big"0.1", big(1) / 2, 340); n = 170),
        odecase("PII_u0=1e-8", () -> painleve2(big"1e-8", big(0), big(1), 340); n = 170),
        odecase("PIV_generic", () -> painleve4(big"0.8", big"-0.3", big"0.5", big"-1.0", 340); n = 170),
    ]
end
