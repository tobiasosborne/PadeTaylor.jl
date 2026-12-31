# Closed forms in rational arithmetic. Nothing is rounded, so equality is the test.
module SeriesClosedForms

# Glue code runs once, so it is interpreted and not compiled.
Base.Experimental.@compiler_options compile = min optimize = 0 infer = false

using PadeTaylor, Test
using ..Numbers

const N = 34
const x = Series([k == 1 ? big(1) // 1 : big(0) // 1 for k in 0:N])
series(f) = Series([Rational{BigInt}(f(k)) for k in 0:N])
fact(k) = factorial(big(k))

# oracle: exact closed-form coefficients
@testset "Closed forms" begin
    B, A = bernoulli(N + 1), zigzag(N)
    @test A[1:8] == [1, 1, 1, 2, 5, 16, 61, 272]
    @test exp(x) == series(k -> 1 // fact(k))
    @test x / (exp(x) - 1) == Series([B[k + 1] / fact(k) for k in 0:(N - 1)])
    @test 1 / cos(x) + tan(x) == series(k -> A[k + 1] // fact(k))
    @test log(1 + x) == series(k -> k == 0 ? 0 : (-1)^(k + 1) // k)
    @test sin(x) == series(k -> iseven(k) ? 0 : (-1)^(k ÷ 2) // fact(k))
    @test cos(x) == series(k -> isodd(k) ? 0 : (-1)^(k ÷ 2) // fact(k))
    @test sinh(x) == series(k -> iseven(k) ? 0 : 1 // fact(k))
    @test cosh(x) == series(k -> isodd(k) ? 0 : 1 // fact(k))
    @test atan(x) == series(k -> iseven(k) ? 0 : (-1)^(k ÷ 2) // k)
    @test asin(x) == series(k -> iseven(k) ? 0 : double_factorial(k - 2) // (double_factorial(k - 1) * k))
    # tanh has the tangent numbers with alternating signs
    @test tanh(x) == series(k -> iseven(k) ? 0 : (-1)^(k ÷ 2) * A[k + 1] // fact(k))
    for r in (1 // 2, -1 // 2, 2 // 3, -5 // 3, 7 // 1, -3 // 1, 0.5, 0.25)
        @test (1 + x)^r == series(k -> binom(Rational{BigInt}(r), k))
    end
    # Catalan numbers three ways
    catalan(k) = binomial(big(2k), k) // (k + 1)
    @test (1 - sqrt(1 - 4x)) / (2x) == Series([catalan(k) for k in 0:(N - 1)])
    @test reversion(x - x^2) == series(k -> k == 0 ? 0 : catalan(k - 1))
    @test (x / (1 - x - x^2))[20] == 6765
end

# A series with no symmetry, so that index errors cannot cancel.
const a = series(k -> (3k^2 - 7k + 2) // (k + 1))
const b = series(k -> (-1)^k * (k + 5) // (2k + 1))

"The product from its definition."
function schoolbook(p, q)
    c = zeros(Rational{BigInt}, N + 1)
    for i in 0:N, j in 0:(N - i)
        c[i + j + 1] += p[i] * q[j]
    end
    return Series(c)
end

# oracle: law defining equations of the operations, Lean `Series.*_iff`
@testset "Defining equations on a generic series" begin
    b₁ = b - b[0] + 1 # leading coefficient 1, for the functions that need it
    b₀ = b - b[0]
    @test a * b == schoolbook(a, b)
    @test a^2 == schoolbook(a, a)
    @test schoolbook(a / b, b) == a
    @test schoolbook(inv(b), b) == one(b)
    @test a^5 == schoolbook(a, schoolbook(a^2, a^2))
    @test schoolbook(sqrt(b₁), sqrt(b₁)) == b₁
    @test (b₁^(2 // 3))^3 == schoolbook(b₁, b₁)
    @test (4b₁)^(-3 // 2) == inv(8 * schoolbook(b₁, sqrt(b₁)))
    d(f) = derivative(f)
    low(f) = Series(f[0:(N - 1)])
    @test d(exp(b₀)) == low(exp(b₀)) * d(b₀)
    @test low(b₁) * d(log(b₁)) == d(b₁)
    s, c = sincos(b₀)
    @test schoolbook(s, s) + schoolbook(c, c) == one(s)
    @test d(s) == low(c) * d(b₀)
    @test tan(b₀) * c == s
    @test tanh(b₀) * cosh(b₀) == sinh(b₀)
    @test tan(atan(b₀)) == b₀
    @test sin(asin(b₀)) == b₀
    @test derivative(integral(a, 7)) == a && integral(a, 7)[0] == 7
end

# oracle: exact polynomial identities
@testset "Reparametrisation, composition, reversion" begin
    α, β = big(3) // 7, big(-5) // 11
    p = affine(a, α, β)
    @test all(p(t) == a(α * t + β) for t in (0 // 1, 2 // 3, -4 // 1, 9 // 5))
    @test p[N] == a[N] * α^N && order(p) == N
    @test affine(a, α, 0) == rescale(a, α)
    @test affine(a, 0, β) == a(β) * one(a)
    @test affine(a, α, 1) == rescale(affine(a, 1, 1), α)
    @test rescale(a, α) == series(k -> a[k] * α^k)
    @test rescale(rescale(a, α), β) == rescale(a, α * β)
    b₀ = b - b[0]
    @test compose(a, b₀) == sum(a[k] * b₀^k for k in 0:N)
    @test compose(b₀, reversion(b₀)) == x && compose(reversion(b₀), b₀) == x
end

# oracle: exact number of coefficients that the operands determine
@testset "Vanishing leading coefficients" begin
    @test (x^2 * a) / x^2 == Series(a[0:(N - 2)])
    @test order(x^3 / x^2) == N - 2
    r = sqrt(x^4 * (1 + x)) # known to order N - 4 + 2
    @test order(r) == N - 2 && r[0:2] == [0, 0, 1] && r[2:(N - 2)] == [binom(big(1) // 2, k) for k in 0:(N - 4)]
    @test (x^3 * (1 + x))^(1 // 3) == Series([k == 0 ? big(0) // 1 : binom(big(1) // 3, k - 1) for k in 0:(N - 2)])
    @test (x + x^2)^3 == x^3 + 3x^4 + 3x^5 + x^6 # no division, any leading coefficient
end

end
