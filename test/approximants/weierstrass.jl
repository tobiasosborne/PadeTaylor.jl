# oracle: independent Laurent series at the pole, followed by duplication.
# Write u = z^-2 + c₁ z^4 + ... . Matching the constant in u′²=4u³-2
# gives -16c₁=12c₁-2. The remaining recurrence follows from u″=6u².
function wp_coefficients(L = 40)
    v = zeros(BigFloat, L)
    v[1] = BigFloat(1) / 14
    for i in 2:L
        v[i] = 6sum(v[j] * v[i - j] for j in 1:(i - 1)) / ((6i - 2) * (6i - 3) - 12)
    end
    return v
end

function wp_value(z, coeffs)
    w = z / 8
    t = w^6
    f, g = zero(t), zero(t)
    for i in reverse(eachindex(coeffs))
        f = t * (f + coeffs[i])
        g = t * (g + (6i - 2) * coeffs[i])
    end
    u, v = (1 + f) / w^2, (g - 2) / w^3
    for _ in 1:3
        D = 4u^3 - 2
        y = u * (u^3 + 4) / D
        v = (4u^3 + 4 - 12u^2 * y) * v / (2D)
        u = y
    end
    return u, v
end
function wp_jet(c, R, N, coeffs)
    y, v = wp_value(c, coeffs)
    u = zeros(typeof(y), N + 1)
    u[1], u[2] = y, v * R
    for k in 0:(N - 2)
        u[k + 3] = 6R^2 * sum(u[j + 1] * u[k + 1 - j] for j in 0:k) / ((k + 1) * (k + 2))
    end
    return u
end
