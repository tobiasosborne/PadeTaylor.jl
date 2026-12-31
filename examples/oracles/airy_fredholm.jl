# Independent of PadeTaylor and of any Painlevé integrator.
# Bornemann, https://arxiv.org/abs/0804.2543 (Nyström determinant)
# Tracy & Widom, https://arxiv.org/abs/hep-th/9211141 (endpoint identities)
using LinearAlgebra: lu!, det

# Gauss–Legendre nodes and square roots of weights on [0,1].
function _airy_rule(n)
    t = Vector{BigFloat}(undef, n)
    w = similar(t)
    for i in 1:cld(n, 2)
        x = cospi(BigFloat(4i - 1) / (4n + 2))
        for _ in 1:32
            p, q = one(x), zero(x)
            for k in 1:n
                p, q = ((2k - 1) * x * p - (k - 1) * q) / k, p
            end
            dp = n * (q - x * p) / (1 - x^2)
            step = p / dp
            if abs(step) < 4eps(BigFloat)
                t[i], t[n+1-i] = (1 - x) / 2, (1 + x) / 2
                w[i] = w[n+1-i] = inv(abs(dp) * sqrt(1 - x^2))
                break
            end
            x -= step
        end
        isassigned(t, i) || error("Legendre root did not converge")
    end
    return t, w
end

# Let f,g be the fundamental Airy solutions with initial data (1,0) and
# (0,1). At large positive x, f(x)/g(x) = -Ai′(0)/Ai(0) + O(exp(-4x^1.5/3)).
# Only positive terms occur here. The Airy Wronskian fixes the normalisation.
function _airy_initial()
    x3 = (3log(BigFloat(2)) * (precision(BigFloat) + 32) / 4)^2
    f = g = a = b = one(x3)
    k = 3
    while true
        a *= x3 / (k * (k - 1))
        b *= x3 / (k * (k + 1))
        f += a
        g += b
        a < eps(BigFloat) * f && break
        k += 3
    end
    r = f / (cbrt(x3) * g)
    ai = inv(sqrt(2 * BigFloat(π) * sqrt(BigFloat(3)) * r))
    return ai, -r * ai
end

# Ai(z) = A(z³) + z B(z³). On the positive axis exp(+2z^1.5/3)
# cancels down to exp(-2z^1.5/3), hence the extra precision.
function _airy_values(xs)
    bits = precision(BigFloat)
    r = maximum(abs, xs)
    guard = 32 + ceil(Int, 4r * sqrt(r) / (3log(BigFloat(2))))
    setprecision(bits + guard) do
        a, b = _airy_initial()
        A, B, C, D = BigFloat[], BigFloat[], BigFloat[], BigFloat[]
        k = 0
        bound = one(r)
        while true
            push!(A, a)
            push!(B, b)
            push!(C, a / (k + 2))
            push!(D, (k + 1) * b)
            k += 3
            a /= k * (k - 1)
            b /= k * (k + 1)
            bound *= r^3 / (k * (k - 1))
            bound < eps(BigFloat) && break
        end
        roundback(x::BigFloat) = BigFloat(x; precision = bits)
        roundback(x::Complex) = complex(roundback(real(x)), roundback(imag(x)))
        map(xs) do z
            z3 = z^3
            ai = evalpoly(z3, A) + z * evalpoly(z3, B)
            aip = z^2 * evalpoly(z3, C) + evalpoly(z3, D)
            roundback(ai), roundback(aip)
        end
    end
end

"""
    airy_fredholm(s; kappa=1, n=…, endpoint=…)

Independent Tracy–Widom check for the Painlevé II solution with right tail
`q(s) ∼ kappa Ai(s)`. Returns the determinant `F2`, its logarithmic derivative
`dlogF`, `q2 = -(log F2)″`, and the signed values `q` and `dq`. Uses the
current BigFloat precision for the Nyström matrix. Vary `n` (quadrature order),
`endpoint` (finite replacement for +∞), and precision to check convergence.
Complex arguments use ordinary transposes throughout.
"""
function airy_fredholm(s; kappa = 1, n = nothing, endpoint = nothing)
    s, κ = promote(float(big(s)), float(big(kappa)))
    isfinite(s) && isfinite(κ) || throw(ArgumentError("s and kappa must be finite"))
    bits = precision(BigFloat)
    if isnothing(endpoint)
        endpoint = max(real(s), 0) + cbrt((3log(BigFloat(2)) * (bits + 24) / 4)^2)
    end
    if isnothing(n)
        # The oscillatory interval on the left needs extra nodes as it grows.
        n = 16 + cld(bits, 3) + ceil(Int, 2abs(s) + 2max(0, -real(s)))
    end
    n isa Integer && n > 0 || throw(ArgumentError("n must be a positive integer"))
    endpoint isa Real && isfinite(endpoint) && endpoint > real(s) ||
        throw(ArgumentError("endpoint must be real and to the right of s"))
    Δ = endpoint - s
    t, w = _airy_rule(n)
    x = s .+ Δ .* t
    values = _airy_values([x; s])
    a0, b0 = κ .* values[end]
    a = κ .* w .* first.(values[1:n])
    b = κ .* w .* last.(values[1:n])
    M = Matrix{eltype(x)}(undef, n, n)
    for j in 1:n
        M[j,j] = 1 - Δ * (b[j]^2 - x[j] * a[j]^2)
        for i in 1:j-1
            M[i,j] = M[j,i] = -(a[i] * b[j] - b[i] * a[j]) / (t[i] - t[j])
        end
    end
    factors = lu!(M)
    F2 = det(factors)
    Q, P = factors \ a, factors \ b

    # Translating the whole integration contour gives M′ = Δ a aᵀ.
    # Jacobi's formula gives u = (log det M)′ and u′ = 2Δ bᵀ Q - u².
    u = Δ * sum(a .* Q)
    q2 = u^2 - 2Δ * sum(b .* Q)

    # Evaluate the two resolvents at the lower endpoint. This determines
    # the sign even across zeros, independently of taking a square root.
    row = (b0 .* a .- a0 .* b) ./ t
    q = a0 + sum(row .* Q)
    p = b0 + sum(row .* P)
    return (; F2, dlogF = u, q2, q, dq = p - u * q)
end
