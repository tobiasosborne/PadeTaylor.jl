# An independent oracle for u″ = 6u²: Weierstrass' function with g₂ = 0.
#
# ℘(z) = 1/z² + Σ_j c_j z^{2j}, where only c_2 = g₃/28, c_5, c_8, … are nonzero
# and c_j = 3/((2j+3)(j-2)) Σ_{i=1}^{j-2} c_i c_{j-1-i}. The Taylor coefficients at
# a point z come from this one Laurent series about 0 by the binomial theorem, so
# nothing here steps through the recurrence that is being tested.
module Weierstrass

export germ, taylor

"The Laurent coefficients `c_1, …, c_J`."
function laurent(g₃, J)
    c = zeros(typeof(big(g₃) / 28), J)
    c[2] = g₃ / 28
    for j in 3:J
        c[j] = 3 * sum(c[i] * c[j - 1 - i] for i in 1:(j - 2); init = big(0.0)) / ((2j + 3) * (j - 2))
    end
    return c
end

"The first `n + 1` Taylor coefficients at `z`."
function taylor(z, c, n)
    return map(0:n) do k
        s = (-1)^k * (k + 1) / z^(k + 2)
        for j in cld(k, 2):length(c)
            j == 0 || iszero(c[j]) || (s += c[j] * binomial(big(2j), k) * z^(2j - k))
        end
        s
    end
end

"""
Start from ℘ near `z`, round `(℘, ℘′)` to `T`, and find the function and the
point that have exactly the rounded values: `g₃ = 4u³ - u′²`, and `z` by Newton's
method. So the germ has no input error.
"""
function germ(::Type{T}, z; J = 700) where {T}
    u, p = taylor(big(z), laurent(big(2), J), 1)
    u₀, p₀ = T(u), T(p)
    c = laurent(4big(u₀)^3 - big(p₀)^2, J)
    ζ = big(z)
    for _ in 1:6
        u, p = taylor(ζ, c, 1)
        ζ -= (u - u₀) / p
    end
    return (u₀, p₀), ζ, c
end

end
