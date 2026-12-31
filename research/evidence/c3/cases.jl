using PadeTaylor
include(joinpath(@__DIR__, "../../../test/approximants/weierstrass.jl"))

function tangent(N, R)
    a = zeros(typeof(R), N + 1)
    a[2] = R
    for i in 1:(N - 1)
        a[i + 2] = R * sum(a[j + 1] * a[i - j + 1] for j in 0:i) / (i + 1)
    end
    return a
end

function cases(C, N)
    c = BigFloat(1)
    v = BigFloat("1.3")
    R = big(π) / 2
    b = ones(BigFloat, N + 1)
    for k in 1:N
        b[k + 1] = (k - 1 - BigFloat(1) / 2) * b[k] / k
    end
    # sin(z)/z = 1/(Γ(1+z/π) Γ(1-z/π)) by reflection.
    sincjet = [isodd(k) ? BigFloat(0) : BigFloat((-1)^(k ÷ 2)) / factorial(big(k + 1)) for k in 0:N]
    return [
        ("wp", wp_jet(c, c, N, C), c, c, z -> first(wp_value(z, C)), DoublePole()),
        ("valley", wp_jet(v, v, N, C), v, v, z -> first(wp_value(z, C)), DoublePole()),
        ("tan", tangent(N, R), zero(c), R, tan, SimplePole(-1)),
        ("sinc", sincjet, zero(c), c, z -> sin(z) / z, SimplePole(1)),
        ("rational", BigFloat.(1:(N + 1)), zero(c), c, z -> inv((1 - z)^2), DoublePole()),
        ("sqrt", b, zero(c), c, z -> sqrt(1 - z), SimplePole(1)),
    ]
end

function quantile_sample(x, q)
    s = sort(x)
    q == 0.5 && iseven(length(s)) && return (s[end ÷ 2] + s[end ÷ 2 + 1]) / 2
    return s[ceil(Int, q * length(s))]
end
fmt(x) = round(Float64(x); sigdigits = 4)
function reference(z)
    return complex(BigFloat(real(z)), BigFloat(imag(z)))
end
metric(w, y) = abs(w - y) / max(1, min(abs(w), abs(y)))
