# The coordinate that opens all three fixed singularities of Painlevé VI at once.

"""
`z = λ(τ) = θ₂(τ)⁴/θ₃(τ)⁴` on the upper half-plane, the universal cover of the sphere without `0`, `1` and `∞`. Every
solution of Painlevé VI is meromorphic in `τ`. The sheets over `z` are the translates of one fundamental domain by the
group `Γ(2)`: a turn about `0` is `τ → τ + 2` and one about `1` is `τ → τ/(1 - 2τ)`. The three singularities lie at
the cusps `τ = i∞`, `0` and `1`.
"""
struct Modular <: Coordinate end

# With D = (1/iπ) d/dτ, A = θ₂⁴, B = θ₄⁴, W = A + B = θ₃⁴ and E = E₂ solve (Ramanujan, Halphen)
#   D A = A (E + W + B)/3,  D B = B (E - W - A)/3,  D E = (E² - E₄)/6,  E₄ = (A² + B² + W²)/2.
function modular_flow(τ, w)
    A, B, E = w
    W = A + B
    c(x) = im * (π * x) # keeps π exact
    return c(A * (E + W + B) / 3), c(B * (E - W - A) / 3), c((E^2 - (A^2 + B^2 + W^2) / 2) / 6)
end

"""
    modular_forms(τ) -> (θ₂⁴, θ₄⁴, E₂)

At a point of the upper half-plane, in the precision of `τ`. The point is first moved to the fundamental domain of the
modular group, where `|exp(iπτ)| < 0.07`.
"""
function modular_forms(τ::Number)
    t = complex(τ)
    R = typeof(real(t))
    imag(t) > 0 || throw(DomainError(τ, "The modular coordinate lives in the upper half-plane."))
    moves = Tuple{Bool, Int, typeof(t)}[] # undone in reverse order
    while true
        n = round(Int, Float64(real(t)))
        iszero(n) || (push!(moves, (false, n, t)); t -= n)
        Float64(abs2(t)) < 1 - 1e-9 || break
        push!(moves, (true, 0, t))
        t = -inv(t)
    end
    A, B, E = _modular_series(t)
    p = R(π)
    for (inversion, n, s) in Iterators.reverse(moves)
        if inversion # from -1/s to s
            r = inv(s)^2
            A, B, E = -r * B, -r * A, r * E - 6 / (im * p * s)
        elseif isodd(n) # from s - n to s
            A, B = -A, A + B
        end
    end
    return A, B, E
end
function _modular_series(t)
    R = typeof(real(t))
    q = exp(im * R(π) * t)
    a = b = one(q)
    e = zero(q)
    small = eps(R) / 64
    # θ₂ = 2 q^(1/4) Σ q^(n(n+1)), θ₄ = 1 + 2 Σ (-1)ⁿ q^(n²), E₂ = 1 - 24 Σ n Q^n/(1 - Q^n) with Q = q²
    q2, u, v, odd = q * q, q, one(q), q
    Q = one(q)
    for n in 1:1000
        v *= q2^n # q^(n(n+1))
        a += v
        b += isodd(n) ? -2u : 2u # q^(n²)
        odd *= q2
        u *= odd
        Q *= q2
        e += n * Q / (1 - Q)
        Float64(abs(Q)) * n < Float64(small) && break
    end
    return 16q * a^4, b^4, 1 - 24e
end

Base.position(::Modular, τ) = ((A, B, _) = modular_forms(τ); A / (A + B))
speed(c::Modular, z) = throw(ArgumentError("The speed of the modular coordinate depends on the sheet. Use speed_at."))
"`dz/dτ` at a point `τ`."
speed_at(::Modular, τ) = ((A, B, _) = modular_forms(τ); im * (π * A) * B / (A + B))
speed_at(c::Coordinate, ζ) = speed(c, position(c, ζ))
# K(1-z)/K(z) by the arithmetic-geometric mean, with the value in the domain |Re τ| ≤ 1, |τ ± 1/2| ≥ 1/2.
function locate(::Modular, z)
    w = complex(float(z))
    return im * _agm(sqrt(1 - w)) / _agm(sqrt(w))
end
function _agm(b)
    a = one(b)
    for _ in 1:200
        abs(a - b) <= 4eps(typeof(real(b))) * abs(a) && break
        a, c = (a + b) / 2, sqrt(a * b)
        b = abs(a - c) <= abs(a + c) ? c : -c
    end
    return a
end

"""
    turn(Modular(), τ, word)

The point over the same `z` after the loops of `word`, in the order in which they are run: `1` is a turn about `z = 0`
anticlockwise from the sheet at hand, `2` one about `z = 1`, and negative numbers are the turns back.
"""
function turn(::Modular, τ, word)
    # A word acts as a deck transformation: the first loop of a path is the outermost factor.
    for k in reverse(collect(word))
        k in (1, -1, 2, -2) || throw(ArgumentError("Use ±1 for turns about 0 and ±2 for turns about 1."))
        τ = abs(k) == 1 ? τ + 2sign(k) : τ / (1 - sign(k) * 2τ)
    end
    return τ
end

"""
    unturn(Modular(), τ) -> (τ₀, word)

The inverse of `turn`: the sheet on which a point of the upper half-plane lies. `τ₀` is in the domain `|Re τ| ≤ 1`,
`|τ ± 1/2| ≥ 1/2` and `turn(Modular(), τ₀, word)` is `τ`.
"""
function unturn(::Modular, τ)
    imag(τ) > 0 || throw(DomainError(τ, "The modular coordinate lives in the upper half-plane."))
    word, half = Int[], one(real(τ)) / 2
    while true
        k = real(τ) > 1 ? 1 : real(τ) < -1 ? -1 : abs(τ + half) < half ? 2 : abs(τ - half) < half ? -2 : 0
        # On a side, rounding can ask for the turn back
        (iszero(k) || !isempty(word) && last(word) == -k) && return τ, word
        push!(word, k)
        τ = turn(Modular(), τ, (-k,))
    end
end
