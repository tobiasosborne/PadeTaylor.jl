# The classical solutions: Airy for P II, Bessel for P III, parabolic cylinder
# for P IV, Kummer for P V and Gauss for P VI, as closed forms in any precision.
#
# Every one has the same shape. A solution φ of a linear equation gives a
# sequence of moments m₀, m₁, … (its derivatives, or its contiguous functions),
# the moments give Hankel determinants
#
#     Δ_N[s] = det(m_{s+i+j}),  0 ≤ i, j < N,
#
# and u is the logarithmic derivative of a quotient of two of them plus an
# elementary term. So the poles of u are the zeros of the two determinants.
# Nothing here uses an atlas, a jet of the core or a Painlevé equation, which
# makes these forms independent oracles for all three.

export ClassicalSolution, airy_solution, bessel_solution, paraboliccylinder_solution, kummer_solution, gauss_solution
export equation, taupoles, TauPole, special

const Big = Complex{BigFloat}

# ── Γ and the hypergeometric series ─────────────────────────────────────────

"`1/Γ(z)` at the current precision, by Stirling's series after a shift."
function rgamma(z::Number)
    z = Big(z)
    isreal(z) && real(z) <= 0 && isinteger(real(z)) && return zero(z)
    real(z) < 1 // 2 && return sinpi(z) / big(π) / rgamma(1 - z)
    p = precision(BigFloat)
    return setprecision(BigFloat, p + 64) do
        w, prefix = Big(z), one(Big)
        while real(w) < p / 8 + 8
            prefix *= w
            w += 1
        end
        # On the right half plane the remainder is below the first omitted term
        # times sec(arg w / 2)^2k, and |arg w| ≤ π/2.
        s = (w - 1 // 2) * log(w) - w + log(2 * big(π)) / 2
        x = inv(w)
        for (k, b) in enumerate(bernoulli(p ÷ 8 + 8))
            t = BigFloat(b) / (2k * (2k - 1)) * x
            s += t
            abs(t) < ldexp(abs(s), -p - 16) && break
            x /= w^2
        end
        rounded(prefix * exp(-s), p)
    end
end
rounded(z::Number, precision) = complex(BigFloat(real(z); precision), BigFloat(imag(z); precision))

const BERNOULLI = Rational{BigInt}[]
const BERNOULLI_LOCK = ReentrantLock()
"The Bernoulli numbers `B₂, B₄, …, B₂ₙ`."
function bernoulli(n)
    return lock(BERNOULLI_LOCK) do
        if length(BERNOULLI) < n
            # From the tangent numbers, in integer arithmetic.
            T = zeros(BigInt, n)
            T[1] = 1
            for k in 2:n
                T[k] = (k - 1) * T[k - 1]
            end
            for k in 2:n, j in k:n
                T[j] = (j - k) * T[j - 1] + (j - k + 2) * T[j]
            end
            resize!(BERNOULLI, n)
            for k in 1:n
                q = big(4)^k
                BERNOULLI[k] = (-1)^(k - 1) * 2k * T[k] // (q * (q - 1))
            end
        end
        BERNOULLI[1:n]
    end
end

"""
    pfq(as, bs, x)

The hypergeometric series `Σ Π(a)ₖ/Π(b)ₖ xᵏ/k!` with at most as many upper as
lower parameters, or one more and `|x| < 1`. The sum stops when a bound for the
whole remainder is below the rounding of the largest term.
"""
function pfq(as::Tuple, bs::Tuple, x::Big)
    s = term = one(Big)
    largest = one(BigFloat)
    A, B = map(a -> Float64(abs(a)), as), map(b -> Float64(abs(b)), bs)
    X, cut = Float64(abs(x)) * (1 + 1e-12), ldexp(one(BigFloat), -precision(BigFloat) - 4)
    for k in 0:1_000_000
        q = x / (k + 1)
        for a in as
            q *= a + k
        end
        for b in bs
            iszero(b + k) && throw(DomainError(bs, "a lower parameter is a nonpositive integer"))
            q /= b + k
        end
        term *= q
        s += term
        size = abs(term)
        largest = max(largest, size)
        K = k + 1
        if size <= cut * largest * 256 && all(<(K), B)
            # Every later ratio is below ρ: each factor of this bound decreases in k.
            ρ = X / (K + 1) * prod(a -> K + a, A; init = 1.0) / prod(b -> K - b, B; init = 1.0)
            length(as) > length(bs) && (ρ = X * prod(a -> 1 + a / K, A; init = 1.0) / prod(b -> 1 - b / K, B; init = 1.0))
            ρ < 0.999 && size * ρ / (1 - ρ) <= cut * largest && return s
        end
        iszero(term) && return s
    end
    error("The hypergeometric series did not converge at |x| = $X.")
end
pfqprime(as, bs, x) = prod(as; init = one(Big)) / prod(bs; init = one(Big)) * pfq(as .+ 1, bs .+ 1, x)

# ── Linear equations p₂ φ″ + p₁ φ′ + p₀ φ = 0 with polynomial coefficients ──

struct Linear{A, B, C}
    p2::A
    p1::B
    p0::C
end
recentre(p, z) = ntuple(k -> sum(Big(p[j]) * binomial(j - 1, k - 1) * z^(j - k) for j in k:length(p)), length(p))

"Taylor coefficients at `z` of the solution with the given value and slope, to order `N`."
function taylor(eq::Linear, z, (f, g), N)
    p2, p1, p0 = recentre(eq.p2, z), recentre(eq.p1, z), recentre(eq.p0, z)
    a = Vector{Big}(undef, N + 1)
    a[1], a[2] = f, g
    lead = inv(p2[1])
    for k in 0:(N - 2)
        s = zero(Big)
        for j in 1:min(length(p2) - 1, k + 1)
            s += p2[j + 1] * ((k + 2 - j) * (k + 1 - j)) * a[k + 3 - j]
        end
        for j in 0:min(length(p1) - 1, k)
            s += p1[j + 1] * (k + 1 - j) * a[k + 2 - j]
        end
        for j in 0:min(length(p0) - 1, k)
            s += p0[j + 1] * a[k + 1 - j]
        end
        a[k + 3] = -s * lead / ((k + 2) * (k + 1))
    end
    return a
end

"""
Carry the value and the slope from `z` to `z + h` by the Taylor series, for an
equation with quadratic `p₂`, linear `p₁` and constant `p₀` (Gauss's). The
coefficients satisfy `|a_{k+1}| ≤ A|a_k| + B|a_{k-1}|` for all `k ≥ K`, so their
tail is below a geometric one, and the sum stops by that bound.
"""
function carry(eq::Linear, z, state, h)
    p2, p1, p0 = map(p -> Float64.(abs.(p)), (recentre(eq.p2, z), recentre(eq.p1, z), recentre(eq.p0, z)))
    H, p = Float64(abs(h)), precision(BigFloat)
    N = ceil(Int, 0.75p) + 32
    while true
        a, K = taylor(eq, z, state, N), N - 2
        A, B = H * (p2[2] + p1[1] / K) / p2[1], H^2 * (p2[3] + p1[2] / K + p0[1] / K^2) / p2[1]
        r = 1.0001 * (A + sqrt(A^2 + 4B)) / 2
        M = max(abs(a[N + 1]) * abs(h)^N, r * abs(a[N]) * abs(h)^(N - 1))
        size = maximum(k -> abs(a[k + 1]) * abs(h)^k, 0:8)
        # The bound for the slope: Σ_{j≥1} (N+j) r^j ≤ (N + 1/(1-r)) r/(1-r).
        if r < 0.99 && M * (N + 1 / (1 - r)) * r / (1 - r) <= ldexp(size, -p - 2)
            return evalpoly(h, a), evalpoly(h, [k * a[k + 1] for k in 1:N])
        end
        N *= 2
        N > 40p && error("The Taylor series at $(ComplexF64(z)) does not reach step $H.")
    end
end

# ── Jets of order three, and determinants of them ───────────────────────────

const Jet3 = NTuple{4, Big}
jet3(a::AbstractVector) = (a[1], a[2], a[3], a[4])
const ONE = (one(BigFloat), 0, 0, 0)
times(a, b) = ntuple(k -> sum(i -> a[i] * b[k + 1 - i], 1:k), Val(4))
function over(a, b)
    v = inv(b[1])
    q1 = a[1] * v
    q2 = (a[2] - q1 * b[2]) * v
    q3 = (a[3] - q1 * b[3] - q2 * b[2]) * v
    return (q1, q2, q3, (a[4] - q1 * b[4] - q2 * b[3] - q3 * b[2]) * v)
end

"The jet of `det(m_{s+i+j})` of size `N`, by elimination with pivoting."
function hankel(m::Vector{Jet3}, s, N)
    A = Jet3[m[s + i + j - 1] for i in 1:N, j in 1:N]
    d = Big.(ONE)
    for k in 1:N
        p = argmax(i -> abs(A[i, k][1]), k:N)
        if p != k
            for j in k:N
                A[k, j], A[p, j] = A[p, j], A[k, j]
            end
            d = .-d
        end
        d = times(d, A[k, k])
        k == N && break
        iszero(A[k, k][1]) && return Big.((0, 0, 0, 0))
        for i in (k + 1):N
            l = over(A[i, k], A[k, k])
            for j in (k + 1):N
                A[i, j] = A[i, j] .- times(l, A[k, j])
            end
        end
    end
    return d
end

"The Taylor coefficients of `d′/d` to order two."
function logslope(d::Jet3)
    v = inv(d[1])
    a = d[2] * v
    b = (2d[3] - a * d[2]) * v
    return a, b, (3d[4] - a * d[3] - b * d[2]) * v
end

# ── The solutions ───────────────────────────────────────────────────────────

"""
    ClassicalSolution

A closed-form solution of a Painlevé equation, built by [`airy_solution`](@ref),
[`bessel_solution`](@ref), [`paraboliccylinder_solution`](@ref), [`kummer_solution`](@ref) or
[`gauss_solution`](@ref). With `s` one of them,

- `equation(s)` is the equation it solves, in the coordinate it was built with;
- `s(ζ)` is its value and `derivatives(s, ζ, Val(d))` the first `d ≤ 3` of
  `(u, u′, u″)`, to the precision `s.bits`, as `Complex{BigFloat}`;
- `taupoles(s, box)` is the list of all its poles in a box.

Values are computed twice, the second time with more bits, until the two agree
to `s.bits`.
"""
struct ClassicalSolution{K, E <: Equation{K}, P <: NamedTuple}
    equation::E
    n::Int
    data::P
    bits::Int
end
equation(s::ClassicalSolution) = s.equation
Base.show(io::IO, s::ClassicalSolution) = print(io, "ClassicalSolution of size ", s.n, " of ", s.equation)

checksize(n) = n >= 0 || throw(ArgumentError("The size of the determinants must be at least 0, got $n."))
function solution(K, n, bits, c, coordinate, data, parameters)
    checksize(n)
    length(c) == 2 && !all(iszero, c) || throw(ArgumentError("Give the two coefficients of the combination, not both zero."))
    e = setprecision(() -> Equation{K}(map(simplify, parameters()), coordinate), BigFloat, bits + 64)
    return ClassicalSolution(e, Int(n), (; data..., c), bits)
end
simplify(x) = iszero(imag(x)) ? real(x) : x

"""
    airy_solution(n; combination = (1, 0), ε = 1, bits = 256)

The solution of P II with `α = ε(n - 1/2)`, `n ≥ 1`,
`u = ε d/dz log(τ_{n-1}/τ_n)`, where `τ_n` is the Wronskian of
`φ, φ′, …, φ⁽ⁿ⁻¹⁾` and `φ(z) = c₁ Ai(x) + c₂ Bi(x)`, `x = -2^{-1/3} z`.
"""
function airy_solution(n; combination = (1, 0), ε = 1, bits = 256)
    n >= 1 || throw(ArgumentError("The Airy solutions start at n = 1."))
    return solution(2, n - 1, bits, combination, Direct(), (; ε), () -> (Big(ε * (2n - 1)) / 2,))
end

"""
    bessel_solution(n, ν; combination = (1, 0), coordinate = Exponential(), bits = 256)

The solution of P III with `(α, β, γ, δ) = (2(n-ν), 2(n+ν+1), 1, -1)`,
`u = d/dz log(τ_n[ν+1]/τ_{n+1}[ν]) + (n+ν)/z`, where `τ_n[ν]` is the determinant
of `(z d/dz)^{i+j} C_ν` and `C_ν = c₁ J_ν + c₂ Y_ν`. For `n = 0` it is
`C_{ν+1}/C_ν`.
"""
function bessel_solution(n, ν; combination = (1, 0), coordinate = Exponential(), bits = 256)
    return solution(3, n, bits, combination, coordinate, (; ν), () -> (2 * (n - Big(ν)), 2 * (n + 1 + Big(ν)), Big(1), Big(-1)))
end

"""
    paraboliccylinder_solution(n, ν; combination = (1, 0), ε = 1, family = 1, bits = 256)

The solutions of P IV from `φ″ - 2εz φ′ + 2εν φ = 0`, with
`φ = exp(z²/2) (c₁ D_ν(√2 z) + c₂ D_ν(-√2 z))` for `ε = 1` and
`φ = exp(-z²/2) (c₁ D_{-ν-1}(√2 z) + c₂ D_{-ν-1}(-√2 z))` for `ε = -1`. With
`Δ_N[s] = det φ^{(s+i+j)}`,

| `family` | `u` | `α` | `β` |
|---|---|---|---|
| 1 | `ε d/dz log(Δ_n[1]/Δ_{n+1}[0])` | `-ε(n+1+ν)` | `-2(n-ν)²` |
| 2 | `ε d/dz log(Δ_{n+1}[0]/Δ_n[0]) - 2z` | `ε(2n-ν)` | `-2(1+ν)²` |
| 3 | `ε d/dz log(Δ_n[0]/Δ_n[1])` | `ε(2ν+1-n)` | `-2n²` |
"""
function paraboliccylinder_solution(n, ν; combination = (1, 0), ε = 1, family = 1, bits = 256)
    family in 1:3 && ε in (1, -1) || throw(ArgumentError("Use family 1, 2 or 3 and ε = ±1."))
    family == 3 && n < 1 && throw(ArgumentError("Family 3 starts at n = 1."))
    return solution(4, n, bits, combination, Direct(), (; ν, ε, family), function ()
        x = Big(ν)
        family == 1 && return (-ε * (n + 1 + x), -2 * (n - x)^2)
        family == 2 && return (ε * (2n - x), -2 * (1 + x)^2)
        return (ε * (2x + 1 - n), Big(-2n^2))
    end)
end

"""
    kummer_solution(n, a, b; combination = (1, 0), coordinate = Exponential(), bits = 256)

The solution of P V with `(α, β, γ, δ) = (a²/2, -b²/2, 2n+1-a-b, -1/2)`,
`u = 1 + z/a d/dz log(Δ_n[2]/Δ_{n+1}[0])`, where `Δ_N[s] = det φ^{(s+i+j)}` and
`φ = c₁ M(-a, 1-a-b, z) + c₂ U(-a, 1-a-b, z)`.
"""
function kummer_solution(n, a, b; combination = (1, 0), coordinate = Exponential(), bits = 256)
    iszero(a) && throw(ArgumentError("The Kummer solutions need a ≠ 0."))
    return solution(5, n, bits, combination, coordinate, (; a, b), () -> (Big(a)^2 / 2, -Big(b)^2 / 2, 2n + 1 - Big(a) - Big(b), Big(-1) / 2))
end

"""
    gauss_solution(n, a₀, a₃, a₄; combination = (1, 0), coordinate = Exponential(), bits = 256)

The solution of P VI with `(α, β, γ, δ) = (a₁²/2, -a₄²/2, a₃²/2, (1-a₀²)/2)`,
`a₁ = 2n+1-a₀-a₃-a₄`,
`u = (z(z-1) d/dz log(Δ_n[2]/Δ_{n+1}[0]) - a₄ z)/a₁`, where
`Δ_N[s] = det m_{s+i+j}` and `m_k` is `∫ x^{b-1} (1-x)^{c+k-b-1} (1-zx)^{-a} dx`
over a cycle, with `a = a₄`, `b = 1-a₃`, `c = a₀+a₄-2n`, normalised by
`m₀ = c₁ F(a, b; c; z) + c₂ z^{1-c} F(a-c+1, b-c+1; 2-c; z)`.

In the coordinates `Direct()` and `Exponential()` the solution is continued from
`0` along rays, and in `Logistic()` along lines of constant `Im ζ`.
"""
function gauss_solution(n, a0, a3, a4; combination = (1, 0), coordinate = Exponential(), bits = 256)
    a1 = 2n + 1 - (a0 + a3 + a4)
    iszero(a1) && throw(ArgumentError("The Gauss solutions need a₁ = 2n+1-a₀-a₃-a₄ ≠ 0."))
    return solution(6, n, bits, combination, coordinate, (; a0, a3, a4), function ()
        x0, x3, x4 = Big(a0), Big(a3), Big(a4)
        (2n + 1 - x0 - x3 - x4)^2 / 2, -x4^2 / 2, x3^2 / 2, (1 - x0^2) / 2
    end)
end

# ── φ and φ′ for each ───────────────────────────────────────────────────────

mix(c, f, g) = (Big(c[1]) * f[1] + Big(c[2]) * g[1], Big(c[1]) * f[2] + Big(c[2]) * g[2])
# An integer where the second solution degenerates is approached from a distance
# below the precision that is asked for. The digits this costs are found missing
# by the comparison of two precisions, and are put back.
generic(x::Big, bits) = isinteger(x) ? x + ldexp(big(1.0), -bits - 32) : x

"""
    special(s, ζ)

`(φ, φ′)`, the special function under the solution `s` and its derivative in `z`,
at the current precision of `BigFloat`.
"""
special(s::ClassicalSolution, ζ) = last(base(s, Big(ζ)))

function base(s::ClassicalSolution{2}, z)
    k = -inv(cbrt(big(2.0)))
    x, y = k * z, (k * z)^3 / 9
    third = Big(1) / 3
    f = pfq((), (2third,), y), x^2 / 2 * pfq((), (5third,), y)
    g = x * pfq((), (4third,), y), pfq((), (third,), y)
    a, b = cbrt(big(3.0))^-2 * rgamma(2third), inv(cbrt(big(3.0))) * rgamma(third)
    r = sqrt(big(3.0))
    c1, c2 = Big.(s.data.c)
    φ = mix((a * (c1 + r * c2), b * (r * c2 - c1)), f, g)
    return z, Linear((1,), (0,), (0, 1 // 2)), (φ[1], k * φ[2])
end

function besselbase(ν, ζ, z)
    q, e = -z^2 / 4, exp(ν * (ζ - log(big(2.0)))) * rgamma(ν + 1)
    f = pfq((), (ν + 1,), q)
    return e * f, e * (ν / z * f - z / 2 / (ν + 1) * pfq((), (ν + 2,), q))
end
function base(s::ClassicalSolution{3}, ζ)
    ζ, z = opened(s.equation.coordinate, ζ)
    ν = Big(s.data.ν)
    c1, c2 = Big.(s.data.c)
    if !iszero(c2)
        ν = generic(ν, s.bits)
        # Y_ν = cot(πν) J_ν - csc(πν) J_{-ν}
        d = inv(sinpi(ν))
        c1, c2 = c1 + c2 * cospi(ν) * d, -c2 * d
    elseif isreal(ν) && isinteger(real(ν)) && real(ν) < 0
        ν, c1 = -ν, isodd(Int(real(ν))) ? -c1 : c1
    end
    f = besselbase(ν, ζ, z)
    return z, Linear((0, 0, 1), (0, 1), (-ν^2, 0, 1)), iszero(c2) ? c1 .* f : mix((c1, c2), f, besselbase(-ν, ζ, z))
end

function base(s::ClassicalSolution{4}, z)
    ν, ε = Big(s.data.ν), s.data.ε
    y, half = ε * z^2, Big(1) / 2
    f = pfq((-ν / 2,), (half,), y), 2ε * z * pfqprime((-ν / 2,), (half,), y)
    A, B = ((1 - ν) / 2,), (3half,)
    h = pfq(A, B, y)
    g = z * h, h + 2y * pfqprime(A, B, y)
    # D_μ(±√2 z) exp(±z²/2), with μ = ν or, for ε = -1, μ = -ν-1
    p = sqrt(big(π))
    a, b = ε == 1 ? (exp(ν / 2 * log(big(2.0))) .* (p * rgamma((1 - ν) / 2), -2p * rgamma(-ν / 2))) :
           (exp(-(ν + 1) / 2 * log(big(2.0))) .* (p * rgamma(1 + ν / 2), -2p * rgamma((1 + ν) / 2)))
    c1, c2 = Big.(s.data.c)
    return z, Linear((1,), (0, -2ε), (2ε * ν,)), mix((a * (c1 + c2), b * (c1 - c2)), f, g)
end

# Both solutions at 0 of an equation with the exponents 0 and 1-c.
function frobenius(as, c, ζ, z, (c1, c2))
    f = iszero(c1) ? (zero(Big), zero(Big)) : (pfq(as, (c,), z), pfqprime(as, (c,), z))
    iszero(c2) && return c1 .* f
    As, C, e = as .+ (1 - c), 2 - c, exp((1 - c) * ζ)
    h = pfq(As, (C,), z)
    return mix((c1, c2), f, (e * h, e * ((1 - c) / z * h + pfqprime(As, (C,), z))))
end

function base(s::ClassicalSolution{5}, ζ)
    ζ, z = opened(s.equation.coordinate, ζ)
    a, b = -Big(s.data.a), 1 - Big(s.data.a) - Big(s.data.b)
    c1, c2 = Big.(s.data.c)
    if !iszero(c2)
        b = generic(b, s.bits)
        c1, c2 = c1 + c2 * rgamma(a - b + 1) / rgamma(1 - b), c2 * rgamma(a) / rgamma(b - 1)
    end
    return z, Linear((0, 1), (b, -1), (-a,)), frobenius((a,), b, ζ, z, (c1, c2))
end

gaussparameters(s) = (Big(s.data.a4), 1 - Big(s.data.a3), Big(s.data.a0) + Big(s.data.a4) - 2s.n)
function base(s::ClassicalSolution{6}, ζ)
    a, b, c = gaussparameters(s)
    k = s.equation.coordinate isa Logistic ? s.equation.coordinate : Exponential()
    s.equation.coordinate isa Direct && (ζ = log(ζ))
    # The Frobenius solutions where |z| ≤ 1/2, then along the line of constant Im ζ.
    edge = k isa Logistic ? -log(big(3.0)) : -log(big(2.0))
    at = real(ζ) <= edge ? ζ : complex(edge, imag(ζ))
    z = position(k, at)
    lz = k isa Logistic ? at - log(1 + exp(at)) : at
    eq = Linear((0, 1, -1), (c, -(a + b + 1)), (-a * b,))
    φ = frobenius((a, b), c, lz, z, Big.(s.data.c))
    while at != ζ
        reach = min(abs(z), abs(1 - z)) / 3
        next, h = ζ, position(k, ζ) - z
        # Halve in ζ until the step fits, so that the path keeps its homotopy class.
        while abs(h) > reach || abs(next - at) > 1
            next = (at + next) / 2
            h = position(k, next) - z
        end
        φ = carry(eq, z, φ, h)
        at, z = next, z + h
    end
    return z, eq, φ
end

# (log z, z) of a point in the coordinate of an equation with one branch point.
opened(::Direct, z) = (log(z), z)
opened(::Exponential, ζ) = (ζ, exp(ζ))

# ── Moments, τ functions and the solution ───────────────────────────────────

"The highest moment that the determinants need."
top(s::ClassicalSolution) = 2s.n

slope(a) = [k * a[k + 1] for k in 1:(length(a) - 1)]
# From the jet of m_k at z to the jet of m_{k+1}, one order shorter.
raise(::ClassicalSolution, a, k, z) = slope(a)
function raise(::ClassicalSolution{3}, a, k, z)
    return [z * j * a[j + 1] + (j - 1) * a[j] for j in 1:(length(a) - 1)]
end
function raise(s::ClassicalSolution{6}, a, k, z)
    A, B, c = gaussparameters(s)
    iszero(c + k - A) && throw(DomainError(s.data.a0, "a₀ is one of 1, …, 2n, where the moments of Gauss's function degenerate"))
    d, v = c + k - A - B, inv(c + k - A)
    return [((1 - z) * j * a[j + 1] - (j - 1) * a[j] + d * a[j]) * v for j in 1:(length(a) - 1)]
end

function moments(s, z, eq, φ, N = top(s))
    a = taylor(eq, z, φ, N + 3)
    m = Vector{Jet3}(undef, N + 1)
    m[1] = jet3(a)
    for k in 1:N
        a = raise(s, a, k - 1, z)
        m[k + 1] = jet3(a)
    end
    return m
end

"""
The jets in `z` of the two `τ` functions, and `z`. Their zeros are the poles of
the solution, and at both of them the residue has the sign of `signs(s)`.
"""
function taus(s::ClassicalSolution, ζ)
    z, eq, φ = base(s, ζ)
    m = moments(s, z, eq, φ)
    return z, pair(s, m, z)
end
pair(s::ClassicalSolution, m, z) = hankel(m, 2, s.n), hankel(m, 0, s.n + 1)
pair(s::ClassicalSolution{2}, m, z) = hankel(m, 0, s.n), hankel(m, 0, s.n + 1)
function pair(s::ClassicalSolution{4}, m, z)
    n, f = s.n, s.data.family
    return f == 1 ? (hankel(m, 1, n), hankel(m, 0, n + 1)) : f == 2 ? (hankel(m, 0, n + 1), hankel(m, 0, n)) : (hankel(m, 0, n), hankel(m, 1, n))
end
function pair(s::ClassicalSolution{3}, m, z)
    # C_{ν+1} = (ν C_ν - ϑ C_ν)/z. The factor 1/z shifts ϑ by one, and is put
    # back into the logarithmic derivative by the elementary term in `assemble`.
    ν = Big(s.data.ν)
    N = 2s.n - 1
    k = Jet3[]
    for i in 0:(N - 1)
        # ϑⁱ(f/z) = ((ϑ-1)ⁱ f)/z with f = νC - ϑC
        g = Big.((0, 0, 0, 0))
        for j in 0:i
            g = g .+ (binomial(i, j) * (-1)^(i - j)) .* (ν .* m[j + 1] .- m[j + 2])
        end
        push!(k, g)
    end
    return hankel(k, 0, s.n), hankel(m, 0, s.n + 1)
end

# (u, u_z, u_zz) from the Taylor coefficients l of the logarithmic derivative of
# the quotient of the two τ functions.
assemble(s::ClassicalSolution{2}, z, l) = (s.data.ε * l[1], s.data.ε * l[2], 2 * s.data.ε * l[3])
function assemble(s::ClassicalSolution{3}, z, l)
    # The n factors 1/z taken out of the rows contribute -n/z.
    e = Big(s.data.ν)
    return l[1] + e / z, l[2] - e / z^2, 2 * (l[3] + e / z^3)
end
function assemble(s::ClassicalSolution{4}, z, l)
    ε, k = s.data.ε, s.data.family == 2 ? 2 : 0
    return ε * l[1] - k * z, ε * l[2] - k, 2ε * l[3]
end
function assemble(s::ClassicalSolution{5}, z, l)
    a = Big(s.data.a)
    return 1 + z * l[1] / a, (l[1] + z * l[2]) / a, 2 * (l[2] + z * l[3]) / a
end
function assemble(s::ClassicalSolution{6}, z, l)
    a0, a3, a4 = Big(s.data.a0), Big(s.data.a3), Big(s.data.a4)
    v = inv(2s.n + 1 - a0 - a3 - a4)
    p, q = z * (z - 1), 2z - 1
    return (p * l[1] - a4 * z) * v, (p * l[2] + q * l[1] - a4) * v, 2 * (p * l[3] + q * l[2] + l[1]) * v
end

# (dz/dζ, d²z/dζ²) in the coordinate of the equation.
rates(::Direct, z) = (one(z), zero(z))
rates(::Exponential, z) = (z, z)
rates(::Logistic, z) = (z * (1 - z), z * (1 - z) * (1 - 2z))

function evaluate(s::ClassicalSolution, ζ)
    z, (f, g) = taus(s, ζ)
    u, v, w = assemble(s, z, logslope(f) .- logslope(g))
    r, q = rates(s.equation.coordinate, z)
    return u, v * r, w * r^2 + v * q
end

# Bits lost in summing the series and in the elimination, as a first guess.
growth(s::ClassicalSolution{2}, ζ) = abs(ζ)^1.5
growth(s::ClassicalSolution{4}, ζ) = 3abs2(ζ)
growth(s::ClassicalSolution, ζ) = s.equation.coordinate isa Direct ? 3abs(ζ) : 3exp(min(real(ζ), 8))
growth(s::ClassicalSolution{6}, ζ) = 0.0
guard(s, ζ) = 48 + 14s.n + ceil(Int, growth(s, ComplexF64(ζ)))

"Raise the working precision until two evaluations agree to `bits`."
function settled(f, s, ζ, bits)
    p = bits + guard(s, ζ)
    old = setprecision(() -> f(Big(ζ)), BigFloat, p)
    for _ in 1:8
        q = p + 64 + (p - bits) ÷ 2
        new = setprecision(() -> f(Big(ζ)), BigFloat, q)
        all(((x, y),) -> abs(x - y) <= ldexp(abs(y), -bits), zip(old, new)) && return new
        old, p = new, q
    end
    error("No agreement to $bits bits at $(ComplexF64(ζ)): the point may be a pole or a zero of the solution.")
end

function PadeTaylor.derivatives(s::ClassicalSolution, ζ::Number, ::Val{D}) where {D}
    1 <= D <= 3 || throw(ArgumentError("The closed forms give one to three of (u, u′, u″)."))
    v = settled(x -> evaluate(s, x)[1:D], s, ζ, s.bits)
    return map(x -> rounded(x, s.bits), v)
end
(s::ClassicalSolution)(ζ::Number) = first(derivatives(s, ζ, Val(1)))

"""
    residual(s, ζ)

`|u″ - f(ζ, u, u′)|` relative to the largest of `|u″|` and the terms that make it.
"""
function residual(s::ClassicalSolution, ζ::Number)
    u, v, w = derivatives(s, ζ, Val(3))
    return setprecision(() -> abs(w - s.equation(Big(ζ), u, v)) / max(abs(w), abs(v^2 / u), abs(u)), BigFloat, s.bits)
end

# ── Poles ───────────────────────────────────────────────────────────────────

"""
A pole of a [`ClassicalSolution`](@ref): its `location` in the coordinate of the
equation, the `residue` there, and which of the two determinants vanishes.
"""
struct TauPole
    location::Big
    residue::Big
    determinant::Int
end

# (τ, dτ/dζ) of determinant k. With `bits` for the result, not for the work.
function tauslope(s, k, ζ)
    z, t = taus(s, ζ)
    return t[k][1], t[k][2] * first(rates(s.equation.coordinate, z))
end

"The number of zeros of determinant `k` in the box, by the argument principle."
function zerocount(s, k, box, bits)
    x0, x1, y0, y1 = Float64.((box.x0, box.x1, box.y0, box.y1))
    corners = (complex(x0, y0), complex(x1, y0), complex(x1, y1), complex(x0, y1), complex(x0, y0))
    value(ζ) = setprecision(() -> tauslope(s, k, Big(ζ)), BigFloat, bits + guard(s, ζ))
    turns = map(1:4) do i
        Threads.@spawn begin
            a, b = corners[i], corners[i + 1]
            L, at, total = abs(b - a), 0.0, 0.0
            here = value(a)
            while at < L
                rate = Float64(abs(here[2] / here[1]))
                h = min(0.5 / rate, 0.25, L - at)
                h > 1e-9 * L || at + 2h >= L || error("A zero of a determinant lies on the edge of the box near $(a + (b - a) / L * at).")
                while true
                    there = value(a + (b - a) / L * (at + h))
                    turn = Float64(angle(there[1] / here[1]))
                    # Accept if the slopes at both ends predict the turn that was found.
                    guess = Float64(imag((here[2] / here[1] + there[2] / there[1]) * h / 2 * (b - a) / L))
                    if abs(turn - guess) < 0.3 && abs(turn) < 2
                        total += turn
                        at, here = at + h, there
                        break
                    end
                    h /= 2
                    h > 1e-12 * L || error("The argument does not settle on the edge of the box.")
                end
            end
            total
        end
    end
    N = sum(fetch, turns) / 2π
    abs(N - round(N)) < 1e-3 || error("The argument principle gave $N zeros.")
    return round(Int, N)
end

"""
    taupoles(s, box; digits = 50)

All poles of the solution in the box, to `digits` decimals. The argument principle
counts the zeros of each determinant, and Newton's iteration, with the zeros
already found divided out, runs until it has them all.
"""
function taupoles(s::ClassicalSolution, box; digits = 50)
    out = TauPole[]
    low, high = 64, ceil(Int, digits * log2(10)) + 32
    for k in 1:2
        N = zerocount(s, k, box, low)
        roots = ComplexF64[]
        x0, x1, y0, y1 = Float64.((box.x0, box.x1, box.y0, box.y1))
        inside(ζ) = x0 <= real(ζ) <= x1 && y0 <= imag(ζ) <= y1
        reach = hypot(x1 - x0, y1 - y0) / 4
        round = 0
        while length(roots) < N
            round += 1
            round > 60 && error("Newton's iteration found $(length(roots)) of $N zeros.")
            known = copy(roots)
            m = 24
            # A Kronecker sequence fills the box evenly.
            seeds = [complex(x0 + (x1 - x0) * mod(0.7548776662466927 * j, 1), y0 + (y1 - y0) * mod(0.5698402909980532 * j, 1)) for j in (m * (round - 1) + 1):(m * round)]
            found = map(seeds) do ζ
                Threads.@spawn newton(s, k, ζ, known, low, reach, complex(x0 + x1, y0 + y1) / 2, inside)
            end
            for t in found
                r = fetch(t)
                isnothing(r) || any(q -> abs(q - r) < 1e-9, roots) || push!(roots, r)
            end
        end
        length(roots) == N || error("Newton's iteration found $(length(roots)) zeros where the argument principle counts $N.")
        append!(out, fetch.([Threads.@spawn polish(s, k, r, high) for r in roots]))
    end
    return sort!(out; by = p -> (Float64(real(p.location)), Float64(imag(p.location))))
end

function newton(s, k, ζ, known, bits, reach, middle, inside)
    for _ in 1:60
        f, g = setprecision(() -> tauslope(s, k, Big(ζ)), BigFloat, bits + guard(s, ζ))
        iszero(f) && return ζ
        q = ComplexF64(g / f)
        d = q - sum(r -> inv(ζ - r), known; init = 0.0im)
        h = -inv(d)
        abs(h) > reach && (h *= reach / abs(h))
        ζ += h
        isfinite(ζ) && abs(ζ - middle) < 3reach || return nothing
        abs(h) < 1e-11 * (1 + abs(ζ)) && return inside(ζ) && abs(q) * 1e-9 * (1 + abs(ζ)) > 1 ? ζ : nothing
    end
    return nothing
end

function polish(s, k, r, bits)
    ζ = Big(r)
    for p in (128, bits, bits)
        ζ = setprecision(BigFloat, p + guard(s, r)) do
            f, g = tauslope(s, k, Big(ζ))
            Big(ζ) - f / g
        end
    end
    return TauPole(rounded(ζ, bits), setprecision(() -> residue(s, k, Big(ζ)), BigFloat, bits), k)
end

# u ~ residue/(ζ - ζ₀): the factor in front of the logarithmic derivative, over z′.
residue(s::ClassicalSolution{2}, k, ζ) = Big(k == 1 ? s.data.ε : -s.data.ε)
residue(s::ClassicalSolution{4}, k, ζ) = Big(k == 1 ? s.data.ε : -s.data.ε)
function residue(s::ClassicalSolution, k, ζ)
    c = s.equation.coordinate
    z = position(c, ζ)
    r = s isa ClassicalSolution{3} ? one(z) : s isa ClassicalSolution{5} ? z / Big(s.data.a) :
        z * (z - 1) / (2s.n + 1 - Big(s.data.a0) - Big(s.data.a3) - Big(s.data.a4))
    return (k == 1 ? r : -r) / first(rates(c, z))
end
