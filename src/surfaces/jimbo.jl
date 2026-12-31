"""
    jimbo(χ::PVICharacter; at = 0, side = :lower)

Return `(sigma, amplitude)` of Jimbo's leading asymptotic formula. At
`t → 0`, `q(t) ∼ amplitude * t^(1-sigma)`. With `at = 1` the formula is
`1 - q(t) ∼ amplitude * (1-t)^(1-sigma)`. For `at = Inf` it is
`q(t) ∼ amplitude * t^sigma`, approaching the positive real axis from
below (`side = :lower`) or above (`side = :upper`). Use principal powers
on the twice-slit plane of [`pvi_monodromy`](@ref). Only the generic
nonresonant case `0 < real(sigma) < 1` is supported.

The coefficient is `c[1,-1]/a` in equations (29), (36) of
[D. Guzzetti, *Tabulation of Painlevé 6 transcendents*](https://arxiv.org/abs/1108.3401),
with the corrected signs in the connection formula.
"""
function jimbo(χ::PVICharacter; at = 0, side = :lower)
    x, y, z = complex.(float.(χ.pairs))
    a, b, c, d = complex.(float.(χ.theta))
    A, B, C, _ = _fricke_coefficients(χ)
    if at == 1
        # t ↦ 1-t reverses the order of the stems, exchanging the two
        # roots for tr(M₀ M₁). The transformed dependent variable is 1-q.
        x, y, z = y, x, C - z - x * y
        a, c = c, a
        B = A
    elseif at == Inf
        # t ↦ 1/t, q ↦ q/t swaps the poles t and 1. The two possible
        # half-twists differ by the pure braid at 1.
        side in (:lower, :upper) || throw(ArgumentError("Use side = :lower or :upper at infinity."))
        x, z = side == :lower ? (z, A - x - y * z) : (C - z - x * y, x)
        b, c = c, b
        C = A
    elseif at != 0
        throw(ArgumentError("Use at = 0, 1 or Inf."))
    end
    σ = acos(x / 2) / π
    0 < real(σ) < 1 || throw(DomainError(σ, "Need 0 < Re σ < 1 for a leading power."))
    tol = 64 * eps(typeof(real(σ)))
    for r in (a + b, a - b, c + d, c - d)
        isapprox(x, 2cospi(r); atol = tol, rtol = tol) &&
            throw(DomainError(σ, "Resonant exponents need a limiting connection formula."))
    end
    w = cispi(σ)
    U = im * (z + y * w) * sinpi(σ) / 2 + (B - C * w) / 4
    V = 4 * prod(sinpi(t / 2) for t in (a + b - σ, a - b + σ, d + c - σ, d - c + σ))
    F = 2 * (loggamma(1 + σ) - loggamma(1 - σ))
    for p in (b + a, b - a, c + d, c - d)
        F += loggamma(1 + (p - σ) / 2) - loggamma(1 + (p + σ) / 2)
    end
    amplitude = ((b + σ)^2 - a^2) * (d + c + σ) / (4σ^2 * (d + c - σ)) * exp(F) * V / U
    isfinite(amplitude) && !iszero(amplitude) ||
        throw(DomainError(χ, "The generic Jimbo connection formula is singular."))
    return (sigma = σ, amplitude = amplitude)
end
