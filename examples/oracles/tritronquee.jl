# An independent reference for u″ = 6u² − z, u ∼ −√(z/6) about the positive ray.
# Uses only Base. Run this file directly to check the reference against a
# higher precision build and the published poles.
module TritronqueeOracle

# The Boutroux variable t = (4/5) 24^(1/4) z^(5/4) puts u = −√(z/6) (1+h)
# into h″ + h′/t + h = 4(1+h)/(25t²) − h²/2. Write the n-term correction
# as p = Σ d[k] x^k, x = 1/(25t²). All d[k] for k ≥ 1 are even integers.
# Include d[0] = 1 in the table for the leading term of u.
function coefficients(n)
    d = Vector{BigInt}(undef, n + 1)
    d[1] = 1
    for k in 1:n
        c = (4 - 100(k - 1)^2) * d[k]
        for j in 1:k-1
            c -= div(d[j+1] * d[k+1-j], 2)
        end
        d[k+1] = c
    end
    return d
end

const Q = Rational{BigInt}
const CQ = Complex{Q}
norm1(z) = abs(real(z)) + abs(imag(z))

# All inputs to these conversions are nonnegative.
down(q::Q) = setrounding(BigFloat, RoundDown) do
    BigFloat(numerator(q)) / BigFloat(denominator(q), RoundUp)
end
up(q::Q) = setrounding(BigFloat, RoundUp) do
    BigFloat(numerator(q)) / BigFloat(denominator(q), RoundDown)
end

# r is a lower bound for the distance from zero to t + [0,∞).
# If Re t < 0 that distance is |Im t|, which can be much smaller than |t|.
function geometry(z::CQ)
    Z = abs2(z)
    Z > 0 || throw(DomainError(z, "the expansion needs a nonzero argument"))
    a, b = real(z), abs(imag(z))
    φ = setrounding(BigFloat, RoundUp) do
        if a > 0
            5atan(up(b / a)) / 4
        elseif a < 0
            acute = setrounding(BigFloat, RoundDown) do
                atan(down(b / -a))
            end
            5(BigFloat(π) - acute) / 4
        else
            5BigFloat(π) / 8
        end
    end
    πlo = BigFloat(π, RoundDown)
    φ < πlo || throw(DomainError(z, "outside |arg z| < 4π/5"))
    scale(R) = 4sqrt(sqrt(24R^5)) / 5
    R, T = setrounding(BigFloat, RoundUp) do
        R = sqrt(up(Z))
        R, scale(R)
    end
    r, speed, slope = setrounding(BigFloat, RoundDown) do
        Rlo = sqrt(down(Z))
        tlo = scale(Rlo)
        # |s+v| ≥ |s| + v cos(φ) on horizontal rays in the right half-plane.
        if φ <= πlo / 2
            tlo, cos(φ), sqrt(6Rlo)
        else
            tlo * sin(πlo - φ), zero(tlo), sqrt(6Rlo)
        end
    end
    return (; R, T, r, speed, slope)
end

# F = 4(1+p)/(25t²) − p²/2 − p″ − p′/t − p starts at x^(n+1).
# Return the absolute coefficient sum at x = 1/(25r²), rounded outwards.
function forcing(d, x)
    n = length(d) - 1
    f = zero(x)
    for k in max(2n, n + 1):-1:n+1
        c = k == n + 1 ? (4 - 100n^2) * d[n+1] : big(0)
        for j in k-n:n
            c -= div(d[j+1] * d[k+1-j], 2)
        end
        f = f * x + abs(c)
    end
    return f * x^(n+1)
end

# Proof of the remainder test. With v = √t (h−p),
#   v″ + v = √t F − (p + 9/(100t²))v − v²/(2√t) = G(t,v).
# On a horizontal ray s ∈ t + [0,∞), use the Volterra operator
#   Bv(s) = ∫₀^∞ sin(u) G(s+u, v(s+u)) du.
# Its derivative has kernel −cos(u), with the same bound. Set m = 2n+2.
# Use the sup norm with weight W(s) = √r (r/|s|)^(m−3/2) for Re s ≥ 0,
# and W(s) = √r on the rest. In a ball of radius M, on the right,
#   |G| ≤ √r (r/|s|)^(m−1/2) (f + L M + M²/2).
# The integral of (|s|/|s+u|)^(m−1/2) is at most |s| I where
# I = ∫₀^∞ (1+w²)^(-(m−1/2)/2) dw. For n ≥ 1 lower the power
# m−1/2 to 2n+1 to get (2n−2)!!/(2n−1)!! by integration by parts.
# At n = 0 split at 1 for I ≤ 3. For positive speed c there is also
# the bound |s|/(c(m−3/2)) from the linear lower bound in geometry.
# On the left the powers of r/|s| for the forcing, linear and quadratic
# terms are m−1/2, 2 and 1/2. Their integrals over length ≤ T are
# bounded by r I, πr/2 and 2√(rT) respectively, since |Im s| ≥ r.
# Collecting the three factors gives ||Bv|| ≤ C + a M + b M²/2.
# Take M ≥ 2C/(1−a) with Lip(B) ≤ a + b M < 1. On the distant right tail
# the tritronquée has the full asymptotic expansion, so v,v′ tend to
# zero and satisfy this equation in the ball. Uniqueness there, then
# ODE uniqueness back along the ray, identifies the fixed point.
# For the asymptotic characterization see Costin, Costin & Huang,
# https://arxiv.org/abs/1310.5330, §1 and Theorem 7 (rotated convention).
function remainder(g, d)
    n = length(d) - 1
    r = g.r
    denom = setrounding(BigFloat, RoundDown) do
        25 * r * r
    end
    setrounding(BigFloat, RoundUp) do
        x = inv(denom)
        l = zero(x)
        for j in n+1:-1:2
            l = (l + abs(d[j])) * x
        end
        L = l + 9x / 4
        I = BigFloat(n == 0 ? 3 : 1)
        for j in 1:n-1
            I = I * (2j) / (2j + 1)
        end
        λ = r * I
        if g.speed > 0
            λ = min(λ, 2r / g.speed / (4n + 1))
            C, a, b = λ * forcing(d, x), λ * L, λ
        else
            C = (λ + min(g.T, λ)) * forcing(d, x)
            a = (λ + min(g.T, BigFloat(π) * r / 2)) * L
            b = λ + min(g.T, 2sqrt(r * g.T))
        end
        slack = setrounding(BigFloat, RoundDown) do
            1 - a
        end
        M = 2C / slack
        slack > 0 && b * M < slack ||
            throw(DomainError((n, r), "Volterra bound inconclusive at this order and point"))
        # |h−p| ≤ M, |h′−p′| ≤ M (1 + 1/(2|t|)).
        return M * sqrt(g.R / 6), M * (9 + 10g.T) / (8g.slope)
    end
end

# Evaluate both parities of the finite sums exactly. Here x² = 1/(6144 z⁵)
# is a Gaussian rational. Clear its denominator once to avoid a GCD per term.
function parity(q::CQ, d, bit)
    b = lcm(denominator(real(q)), denominator(imag(q)))
    a = Complex{BigInt}(b * q)
    s = ds = zero(a)
    w = big(1)
    n = length(d) - 1
    for k in n-mod(n-bit, 2):-2:bit
        e = d[k+1] * w
        s = s * a + e
        ds = ds * a + (1 - 5k) * e
        w *= b
    end
    denom = max(big(1), div(w, b))
    return s // denom, ds // denom
end

# Only the even terms carry the factor √(z/6). For its rounded approximation
# w in the same quadrant as the exact square root, |w + √(z/6)| ≥ |w|.
# Use the exact residual to include all roundoff in the two returned bounds.
function finite_sum(z::CQ, d)
    q = inv(6144z^5)
    e, de = parity(q, d, 0)
    o, do_ = parity(q, d, 1)
    w = CQ(sqrt(Complex{BigFloat}(z) / 6))
    real(w) >= 0 && imag(w) * imag(z) >= 0 || error("wrong square-root branch")
    δ = norm1(w^2 - z / 6) / max(abs(real(w)), abs(imag(w)))
    y = -w * e - o / (192z^2)
    dy = (-w * de - do_ / (192z^2)) / (2z)
    u, du = Complex{BigFloat}(y), Complex{BigFloat}(dy)
    rounding = up(norm1(CQ(u) - y) + δ * norm1(e))
    drounding = up(norm1(CQ(du) - dy) + δ * norm1(de / (2z)))
    return u, du, rounding, drounding
end

"""
    asymptotic(z[, n])

Truncate the tritronquée expansion after `n` corrections. Return the value,
derivative and absolute error bounds including evaluation roundoff. By
default take about half the minimum Boutroux radius, capped at the working
precision in bits. Throws `DomainError` outside the open sector |arg z| < 4π/5
or if the contraction test does not give a bound.
"""
function asymptotic(z, n = nothing)
    isfinite(z) || throw(DomainError(z, "expected a finite point"))
    q = CQ(z)
    g = geometry(q)
    isnothing(n) && (n = floor(Int, min(g.r / 2, precision(BigFloat))))
    n isa Integer && n >= 0 || throw(ArgumentError("n must be a nonnegative integer"))
    d = coefficients(Int(n))
    δ, δp = remainder(g, d)
    u, du, e, de = finite_sum(q, d)
    setrounding(BigFloat, RoundUp) do
        value = z isa Real ? real(u) : u
        derivative = z isa Real ? real(du) : du
        (; value, derivative, error = δ + e, derivative_error = δp + de, n)
    end
end

# Integrate on the oscillatory positive ray. This is a plain Taylor method
# for u itself, using (k+2)(k+1)a[k+2] = 6Σ a[j]a[k-j] − [x+t]_k.
function origin(bits)
    setprecision(BigFloat, bits + 64) do
        t = (bits + 40) * log(BigFloat(2))
        x = ceil((5t / (4sqrt(sqrt(BigFloat(24)))))^(4 // 5))
        s = asymptotic(x)
        max(s.error, s.derivative_error) < exp2(-BigFloat(bits)) ||
            error("insufficient accuracy at the starting point")
        u, v = s.value, s.derivative
        n = ceil(Int, (bits + 32) / log2(5))
        a = Vector{BigFloat}(undef, n + 1)
        while x > 0
            h = -min(x, (x + 2) / 5, 4)
            a[1], a[2] = u, v
            a[3], a[4] = 3u^2 - x / 2, 2u * v - inv(BigFloat(6))
            for k in 2:n-2
                c = zero(x)
                for j in 0:div(k-1, 2)
                    c += a[j+1] * a[k+1-j]
                end
                iseven(k) && (c += a[div(k,2)+1]^2 / 2)
                a[k+3] = 12c / ((k+1) * (k+2))
            end
            u, v = a[end], zero(x)
            for k in n:-1:1
                u, v = h * u + a[k], h * v + u
            end
            x += h
        end
        return u, v
    end
end

# The rest of the plane uses one entire function. Set τ(0)=1, τ′(0)=0.
# Substituting u = −(log τ)″ gives
#   ττ⁽⁴⁾ − 4τ′τ‴ + 3τ″² = zτ².
# For j + l = k the symmetrised coefficient on the left is
# ((j−l)^4 − (6k−8)(j−l)^2 + 3k(k−2))/2.
function tau_coefficients(u, v, n)
    a = Vector{BigFloat}(undef, n + 1)
    a[1], a[2], a[3], a[4] = 1, 0, -u / 2, -v / 6
    for k in 4:n
        s = zero(BigFloat)
        for j in 0:fld(k-5, 2)
            s += a[j+1] * a[k-4-j] * (2j == k-5 ? 1 : 2)
        end
        for j in 1:div(k, 2)
            p = (k - 2j)^2
            c = p * (p - 6k + 8) + 3k * (k - 2)
            s -= a[j+1] * a[k+1-j] * (2j == k ? div(c, 2) : c)
        end
        a[k+1] = s / (k * (k-1) * (k-2) * (k-3))
    end
    return a
end

struct Reference
    bits::Int
    radius::BigFloat
    tau::NTuple{4,Vector{BigFloat}}
end

"""
    ref = reference(; bits=256, radius=8)

Build an independent numerical reference on `|z| ≤ radius`. Call `ref(z)` for u,
`state(ref, z)` for (u,u′), and `pole(ref, guess)` to refine a zero of τ.
The asymptotic starting values have proved bounds. Precision and degree for
the inward integration and the entire τ series are numerical choices, checked
by building twice. Near a pole, read its position instead of expecting
full accuracy in the divergent value.
"""
function reference(; bits = 256, radius = 8)
    bits isa Integer && bits >= 2 || throw(ArgumentError("bits must be at least 2"))
    radius > 0 && isfinite(radius) || throw(DomainError(radius, "expected finite positive radius"))
    R = Float64(radius)
    u, v = origin(bits + 48 + ceil(Int, 3R^1.25))
    # τ has order 5/2, so both the degree and cancellation grow on that
    # scale. Recursing through an entire series with a zero at distance >2
    # can amplify roundoff like (R/2)^n. Discard these guard bits after build.
    n = ceil(Int, bits + 48 + 1.1R^2.5)
    evalbits = bits + 64 + ceil(Int, 0.36R^2.5)
    setprecision(BigFloat, evalbits) do
        r = BigFloat(radius)
        tol = exp2(-BigFloat(bits + 32) - R^2.5 / 5)
        for _ in 1:8
            guard = 48 + ceil(Int, n * log2(max(1, R / 2)))
            a = setprecision(BigFloat, evalbits + guard) do
                tau_coefficients(u, v, n)
            end
            if all(j -> abs(a[j+1]) * r^j < tol, n-15:n)
                # Cache τ^(j)/j! for j = 0,1,2,3. Their coefficients are real,
                # so evalpoly can use the quadratic relation for complex z.
                jets = ntuple(4) do k
                    [a[i+1] * binomial(i, k-1) for i in k-1:n]
                end
                return Reference(bits, r, jets)
            end
            n += cld(n, 8)
        end
        error("τ series tail did not decay to the requested tolerance")
    end
end

function tau(ref::Reference, z, ::Val{N}) where N
    abs(z) <= ref.radius || throw(DomainError(z, "outside the reference disc"))
    return ntuple(i -> evalpoly(z, ref.tau[i]), Val(N))
end

wide(z::Real) = BigFloat(z)
wide(z::Complex) = complex(wide(real(z)), wide(imag(z)))
narrow(z::Real, bits) = BigFloat(z; precision = bits)
narrow(z::Complex, bits) = complex(narrow(real(z), bits), narrow(imag(z), bits))

function state(ref::Reference, z)
    setprecision(BigFloat, precision(ref.radius)) do
        t, d, d2, d3 = tau(ref, wide(z), Val(4))
        f = d / t
        u = f^2 - 2d2 / t
        v = (6f * d2 - 6d3) / t - 2f^3
        return narrow(u, ref.bits), narrow(v, ref.bits)
    end
end
(ref::Reference)(z) = first(state(ref, z))

function pole(ref::Reference, guess)
    setprecision(BigFloat, precision(ref.radius)) do
        z = wide(guess)
        tol = exp2(-BigFloat(ref.bits + 4))
        for _ in 1:24
            p, q = tau(ref, z, Val(2))
            h = p / q
            z -= h
            abs(h) < tol && abs(z) <= ref.radius && return narrow(z, ref.bits)
        end
        error("Newton iteration for τ did not converge")
    end
end

# Costin & Dunne, https://arxiv.org/pdf/1904.11593#page=19 Table I.
# For the first pole use their later https://arxiv.org/pdf/2009.01962#page=33 (64).
function published_poles()
    p = BigFloat("-2.38416876956881663929914585244876719041040881473785051267725")
    q = complex(BigFloat("-4.07105552317228805393"), BigFloat("1.33555121517567079952"))
    r = complex(BigFloat("-5.57356521477"), BigFloat("2.48916297098"))
    return (p, q, conj(q), r, conj(r), BigFloat("-5.664602914"))
end

end # module

if abspath(PROGRAM_FILE) == @__FILE__
    ref = TritronqueeOracle.reference()
    for published in TritronqueeOracle.published_poles()[1:4]
        z = TritronqueeOracle.pole(ref, published)
        println(ComplexF64(z), "   |pole − published| = ", Float64(abs(z - published)))
    end
end
