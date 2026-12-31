# The normalization of Garoufalidis, Its, Kapaev and Mariño, eqs. (1.1)–(1.7)
# https://arxiv.org/abs/1002.3634. Here u″ = 6(u²-z), u ∼ √z.
module PainleveBorelOracle

action() = 8sqrt(big(3))/5
stokes() = -im * sqrt(sqrt(big(3))) / (2sqrt(big(π)))

# Independent large-order calculation. Use the Boutroux equation for the
# correction h in u/√z = 1 - 4/(25x²) + h, x = A z^(5/4),
#
#     h″ + h′/x - h = h²/2 + 392/(625x⁴).
#
# If h = ∑ e[k] x^(-2k), k ≥ 2, the e[k]*25^k are even integers.
# The linearized equation for exp(-x) x^(-1/2) ∑ d[j] x^(-j)
# gives the corrections to the factorial growth of e[n].
function large_order(n::Int; terms=n)
    n >= 2 && 0 <= terms <= n || throw(ArgumentError("Use n ≥ 2 and 0 ≤ terms ≤ n."))
    e = zeros(BigInt, n)
    e[2] = -392
    for k in 3:n
        v = 100(k-1)^2 * e[k-1]
        for j in 2:k-2
            v -= div(e[j]*e[k-j], 2)
        end
        e[k] = v
    end
    d = BigFloat[1]
    correction = f = one(BigFloat)
    h = [BigFloat(e[k]) / big(25)^k for k in 1:n]
    for j in 1:terms
        v = -(2j-1)^2 * d[j] / 4
        for k in 2:((j+1)÷2)
            v += h[k] * d[j+2-2k]
        end
        push!(d, v/(2j))
        f /= 2n - j - 1//2
        correction += d[end]*f
    end
    # Γ(2n-1/2) from its half-integer recurrence.
    Γ = sqrt(big(π))
    for j in 1:(2n-1)
        Γ *= j - 1//2
    end
    return im * BigFloat(π) * h[n] / (sqrt(action()) * Γ * correction)
end

end
