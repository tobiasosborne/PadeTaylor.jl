# A germ at the right end of the PII Airy sector. This file is also usable
# by itself, with no special-function library or initial data at finite x.

# https://dlmf.nist.gov/9.7 (2), (5), (6), and (iii). On x > 0 the first
# neglected terms bound the two remainders. Stop at the least term, or
# earlier if the omitted term already lies below working precision.
function _airy_sums(ζ)
    a = b = t = one(ζ)
    for n in 1:(2precision(ζ) + 32)
        t *= -((6n - 5) * (6n - 1)) / (72n * ζ)
        v = t * (6n + 1) / (1 - 6n)
        if abs(v) <= eps(one(ζ)) / 8 || (6n + 1) * (6n + 5) >= 72(n+1) * ζ
            return a, b, abs(t), abs(v), n
        end
        a += t
        b += v
    end
    error("Airy series did not reach its least term.")
end

"""
    pii_airy_tail(k; rtol, x=nothing)

Right-tail state for `q″ = x q + 2 q³`, `q(x) ~ k Ai(x)` as `x → +∞`.
Includes the pole-bearing family `k > 1`. With no `x`, select a positive
handover point for the requested relative accuracy in both components.
Pass a BigFloat amplitude for high precision. For example,

    g = pii_airy_tail(sqrt(big"2.0"); rtol = big"1e-55")
    # Start continuation at g.z with (q,q′) = g.state.

The field `error` estimates the maximum absolute state error. `truncation`
and `nonlinear` bound the componentwise errors in exact arithmetic from
truncating the Airy series and omitting the higher exponential sectors,
respectively. `rounding` is a floating-point estimate. With an explicit
`x`, inspect `relative_error` before using the result.
"""
function pii_airy_tail(k::Number; rtol = nothing, x = nothing)
    κ = float(k)
    R = typeof(real(κ))
    isfinite(κ) || throw(ArgumentError("Supply a finite Airy amplitude."))
    tol = isnothing(rtol) ? 16precision(R) * eps(R) : R(rtol)
    0 < tol < 1 || throw(ArgumentError("Use 0 < rtol < 1."))
    L = log(R(8)) - log(tol) + 2log(max(one(R), abs(κ)))
    z = isnothing(x) ? cbrt((3L / 4)^2) : R(x)
    isfinite(z) && z > 0 || throw(ArgumentError("The Airy tail needs finite x > 0."))
    r = sqrt(z)
    ζ = 2z * r / 3
    a, b, da, db, n = _airy_sums(ζ)
    scale = κ * exp(-ζ) / (2sqrt(R(π) * r))
    q, dq = scale * a, -scale * r * b
    all(isfinite, (q, dq)) && (iszero(κ) || min(abs(q), abs(dq)) >= floatmin(R)) ||
        throw(ArgumentError("Airy scale out of range. Increase precision or use a smaller x."))
    truncation = (abs(scale) * da, abs(scale) * r * db)

    # q = k Ai v, (Ai² v′)′ = 2 k² Ai⁴ v³. For t ≥ x > 0,
    # Ai(t)/Ai(x) ≤ exp(−√x (t−x)) by comparison with y″ = x y.
    # Integrating from ∞ gives |v′| ≤ |k Ai|² M³/(2√x), then
    # |v−1| ≤ d M³ with d = |k Ai|²/(4x) and M = sup |v|.
    # The integral map contracts the ball |v−1| ≤ 1 if 12d < 1.
    A, B = abs(q) + truncation[1], abs(dq) + truncation[2]
    d = A^2 / (4z)
    12d < 1 || throw(ArgumentError("The nonlinear Airy bound needs a larger x."))
    nonlinear = (8d * A, 8d * (B + 2r * A))
    rounding = (4ζ + 2n + 12) * eps(R) .* (A, B)
    errors = truncation .+ nonlinear .+ rounding
    relative_error = iszero(κ) ? zero(R) : maximum(errors ./ (abs(q), abs(dq)))
    isnothing(x) && relative_error > tol &&
        throw(ArgumentError("Increase working precision for this Airy handover tolerance."))
    return (; z, state = (q, dq), error = maximum(errors), relative_error,
            truncation, nonlinear, rounding, terms = n)
end
