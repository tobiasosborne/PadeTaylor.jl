# Functions that occur in no other file of the C3 evidence. Painlevé references are diagonal
# Padé approximants solved here with a dense linear solve at 1024 bits, not with the kernels.
include("../review/common.jl")
using LinearAlgebra

const Θ = big"0.17"  # nome
function thetas(v, terms = 24)
    s, c = zero(v), one(v)
    for n in 0:terms
        s += 2 * (-1)^n * Θ^(big(n) * (n + 1)) * sin((2n + 1) * v)
        n > 0 && (c += 2 * (-1)^n * Θ^(big(n)^2) * cos(2n * v))
    end
    return s, c
end
theta2() = 2sum(Θ^(big(n) * (n + 1)) for n in 0:24)
theta3() = 1 + 2sum(Θ^(big(n)^2) for n in 1:24)
modulus() = sqrt(sqrt(Θ))^2 * (theta2() / theta3())^2
function sn(z)
    s, c = thetas(z / theta3()^2)
    return theta3() / theta2() * s / c
end

function bessel0(z)
    x, s = one(z), one(z)
    for k in 1:120
        x *= -z^2 / 4 / big(k)^2
        s += x
    end
    return s
end

function reference(u, n)
    A = [u[n + i - j + 1] for i in 1:n, j in 1:n]
    q = [one(eltype(u)); -(A \ u[(n + 2):(2n + 1)])]
    p = [sum(q[l + 1] * u[i - l + 1] for l in 0:min(i, n)) for i in 0:n]
    return t -> evalpoly(t, p) / evalpoly(t, q)
end
root_radius(u) = 1 / maximum(k -> abs(u[k + 1])^(big(1) / k), (length(u) - 40):(length(u) - 1))

product(a, b, k) = sum(a[j + 1] * b[k - j + 1] for j in 0:k)
function painleve1(y, v, N)
    u = zeros(BigFloat, N + 1)
    u[1], u[2] = y, v
    for k in 0:(N - 2)
        u[k + 3] = (6product(u, u, k) + (k == 1)) / ((k + 1) * (k + 2))
    end
    return u
end
function painleve2(y, v, α, N)
    u, s = zeros(BigFloat, N + 1), zeros(BigFloat, N + 1)
    u[1], u[2] = y, v
    for k in 0:(N - 2)
        s[k + 1] = product(u, u, k)
        u[k + 3] = (2product(s, u, k) + (k > 0 ? u[k] : 0) + (k == 0 ? α : 0)) / ((k + 1) * (k + 2))
    end
    return u
end
# 2uu″ = u′² + 3u⁴ + 8zu³ + 4(z²-α)u² + 2β
function painleve4(y, v, α, β, N)
    u, d, s, c = (zeros(BigFloat, N + 1) for _ in 1:4)
    dd = zeros(BigFloat, N + 1)
    u[1], u[2] = y, v
    for k in 0:(N - 2)
        d[k + 1] = (k + 1) * u[k + 2]
        s[k + 1] = product(u, u, k)
        c[k + 1] = product(s, u, k)
        r = product(d, d, k) + 3product(s, s, k) + (k > 0 ? 8c[k] : 0) + (k > 1 ? 4s[k - 1] : 0) - 4α * s[k + 1] + (k == 0 ? 2β : 0)
        r -= 2sum((u[j + 1] * dd[k - j + 1] for j in 1:k); init = big(0.0))
        dd[k + 1] = r / (2u[1])
        u[k + 3] = dd[k + 1] / ((k + 1) * (k + 2))
    end
    return u
end

struct Case{F, K}
    name::String
    f::F
    centre::Complex{BigFloat}
    scale::BigFloat
    jet::Vector
    tau::K
    depth::Float64    # largest depth at which the function exists
    unit::Float64     # natural length in units of the scale
    size::Float64     # amplitude, for absolute tolerances
end
function case(name, f, c, R; tau = nothing, jet = cauchy_jet(f, big(c), big(R), 30), depth = 1.5, unit = 1.0, size = 1.0)
    return Case(name, f, Complex{BigFloat}(c), BigFloat(R), jet, tau, depth, unit, size)
end
# The recurrence lost no digits that matter at 1024 bits. Evaluation needs only 512.
function odecase(name, series; tau = nothing, n = 80)
    u = setprecision(series, 1024)
    R = root_radius(u)
    v = [u[k + 1] * R^k for k in 0:(length(u) - 1)]
    a, b = setprecision(() -> (reference(v, n), reference(v, n - 7)), 1024)
    for i in 1:40
        t = 3cispi(big(2i) / 41) / 2
        abs(a(t) - b(t)) < big"1e-40" * (1 + abs(a(t))) || error("Reference for $name disagrees with itself.")
    end
    return case(name, z -> a(z / R), 0, R; tau, jet = v[1:31])
end

function fresh_cases()
    simple, double = TauKernel(SimplePole(1)), TauKernel(DoublePole())
    K = theta3()^2 * big(π) / 2
    Kp = -log(Θ) * K / big(π)
    k2 = modulus()^2
    c = big(3) / 10 + im * big(2) / 10
    spread(z) = big"1e-195" * exp(big"1e13" * z) / (1 - big"1e13" * z)
    triangular = [any(j -> j * (j + 1) == 2k, 0:8) ? big(1.0) : big(0.0) for k in 0:30]
    return [
        odecase("painleve2", () -> painleve2(big"0.4", big"-0.3", big(1) / 3, 160)),
        odecase("painleve4", () -> painleve4(big"1.0", big"0.5", big"1.0", big"-2.0", 160)),
        odecase("painleve1_u0=1e-3", () -> painleve1(big"1e-3", big"0", 340); tau = double, n = 170),
        odecase("painleve1_u0=1e-6", () -> painleve1(big"1e-6", big"0", 340); tau = double, n = 170),
        odecase("painleve1_u0=1e-9", () -> painleve1(big"1e-9", big"0", 340); tau = double, n = 170),
        case("minus_sech_squared", z -> -1 / cosh(z)^2, 0, big(π) / 2; tau = double),
        case("sn_odd", sn, 0, Kp),
        case("k2sn2_generic", z -> k2 * sn(z)^2, c, abs(c - im * Kp); tau = double),
        case("exp(z^3+z)", z -> exp(z^3 + z), 0, 1; tau = simple),
        case("bessel0(5z)", z -> bessel0(5z), 0, 1; tau = simple),
        case("two_cuts", z -> sqrt(1 - z) + (1 + im * z / big"1.1")^(big(1) / 3), 0, 1),
        case("pole_in_and_out", z -> 1 / (big"0.97" - z) + 2 / (z + big"1.04" * im), 0, 1),
        case("offset_four_lattice", z -> z^2 / (exp(z^4) - 3), 0, log(big(3))^(big(1) / 4)),
        case("even_with_weak_odd", z -> cos(z) / (big"1.2" - z^2) + big"1e-9" / (big"1.3" - z), 0, sqrt(big"1.2")),
        case("essential", z -> exp(1 / (big"1.2" - z)), 0, big"1.2"),
        case("triangular_powers", z -> sum(z^(j * (j + 1) ÷ 2) for j in 0:200), 0, 1; jet = triangular, depth = 0.95),
        case("span_1e400", spread, 0, 1; jet = cauchy_jet(spread, big(0), big"1e-13", 30) .* [big"1e13"^k for k in 0:30], unit = 1.0e-13, size = 1.0e-195),
    ]
end

function local_jet(T, c, mode)
    # Undo the unit so the zero test and the perturbation see an equilibrated jet.
    w = [c.jet[k + 1] * big(c.unit)^k for k in 0:30]
    v = [x / big(c.unit)^(k - 1) for (k, x) in enumerate(prepare(T, w, mode))]
    real_jet = isreal(c.centre) && all(x -> abs(imag(x)) <= 1.0e-60 * abs(x), v)
    cast(x) = real_jet ? round_to(T, real(x)) : complex(round_to(T, real(x)), round_to(T, imag(x)))
    return LocalJet(cast.(v), cast(c.centre), round_to(T, c.scale))
end
kernels(c) = c.tau === nothing ? (TaylorKernel(), PadeKernel(15, 15)) : (TaylorKernel(), PadeKernel(15, 15), c.tau)
label(k) = k isa TaylorKernel ? "T" : k isa PadeKernel ? "P" : "τ"
