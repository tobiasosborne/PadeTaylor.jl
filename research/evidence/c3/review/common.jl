# Shared by the review studies. Jets come from trapezoidal Cauchy integrals of the
# reference function, so neither an ODE recurrence nor the kernels enter them.
using PadeTaylor, Random
include(joinpath(@__DIR__, "../../../../test/approximants/weierstrass.jl"))

const WP = setprecision(() -> wp_coefficients(60), 512)
wp(z) = first(wp_value(z, WP))
fmt(x) = string(round(Float64(x); sigdigits = 3))
quantile_sample(x, p) = sort(x)[ceil(Int, p * length(x))]
exact(z) = complex(BigFloat(real(z)), BigFloat(imag(z)))
round_to(::Type{BigFloat}, x) = BigFloat(x; precision = 256)
round_to(::Type{T}, x) where {T} = T(x)

function cauchy_jet(f, c, R, N; r = big(3) / 10, M = 256)
    v = [f(c + R * r * cispi(big(2j) / M)) for j in 0:(M - 1)]
    return [sum(v[j + 1] * cispi(-big(2) * mod(j * k, M) / M) for j in 0:(M - 1)) / M / r^k for k in 0:N]
end

# Aliasing leaves about 1e-130 where symmetry gives an exact zero. mode :clean restores
# the zero. mode :rounded perturbs every coefficient by one unit of the working precision
# relative to its neighbours, as a jet computed at a rounded centre would be.
function prepare(T, v, mode)
    N = length(v) - 1
    size = [maximum(abs, v[max(1, i - 3):min(end, i + 3)]) for i in 1:(N + 1)]
    u = [abs(v[i]) < 1.0e-55 * size[i] ? zero(v[i]) : v[i] for i in 1:(N + 1)]
    if mode === :rounded
        u = u .+ (T === BigFloat ? big(2.0)^-255 : big(2.0)^-52) .* size .* randn(MersenneTwister(9), N + 1)
    end
    return u
end

# A lattice zero and a half period of the equianharmonic ℘ with g₃ = 2.
function wp_zero()
    z = complex(big"1.5", big"0.9")
    for _ in 1:60
        u, v = wp_value(z, WP)
        z -= u / v
    end
    return z
end
function wp_half()
    z = big"1.5"
    for _ in 1:80
        u, v = wp_value(z, WP)
        z -= v / (6u^2)
    end
    return z
end
