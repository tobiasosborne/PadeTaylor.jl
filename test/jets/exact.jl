# Jets in rational arithmetic against closed forms and known identities.
module JetClosedForms

# Glue code runs once, so it is interpreted and not compiled.
Base.Experimental.@compiler_options compile = min optimize = 0 infer = false

using PadeTaylor, Test
using ..Equations
using ..Numbers

exact_jet(p, c::Case, scale, n) = jet(p, c.centre, c.state, scale, n)

# Closed forms of the solutions.
@testset "Closed-form solutions" begin
    A = zigzag(31)
    tangent = jet(ODE((z, u) -> 1 + u^2; order = 1), big(0) // 1, 0 // 1, 1 // 1, 31)
    @test tangent == Series([iseven(k) ? big(0) // 1 : A[k + 1] // factorial(big(k)) for k in 0:31])
    # -6/(z - 2) about 0 with z = 3t/5
    @test exact_jet(problem(chazy), chazy, 3 // 5, 30) == Series([3 * (big(3) // 10)^k for k in 0:30])
    @test exact_jet(opaque(chazy), chazy, 3 // 5, 30) == Series([3 * (big(3) // 10)^k for k in 0:30])
    # u″ = 6u² has u = 1/(1 - z)²
    @test jet(ODE((z, u, p) -> 6u^2; order = 2), big(0) // 1, (1, 2), -2 // 1, 25) == Series([(k + 1) * big(-2)^k // 1 for k in 0:25])
    # Airy: u = a Σ z^{3m} / Π (3l-1)(3l) + b Σ z^{3m+1} / Π (3l)(3l+1)
    a, b = big(2) // 3, big(-5) // 7
    rising(m, j) = prod((3l + j - 1) * (3l + j) for l in 1:m; init = big(1))
    @test jet(ODE((z, u, p) -> z * u; order = 2), big(0) // 1, (a, b), 1, 32) ==
        Series([(a, b, 0a)[k % 3 + 1] // rising(k ÷ 3, k % 3) for k in 0:32])
    # variable exponents and quotients: u = (1 + z)^3 solves u′ = 3u / (1 + z)
    @test jet(ODE((z, u) -> 3u / (1 + z); order = 1), big(0) // 1, 1, 1, 6) == Series([1, 3, 3, 1, 0, 0, 0] .// big(1))
    # u = √(1 + z) solves u′ = 1/(2u) and u″ = -u′/(2(1+z))
    half = Series([binom(big(1) // 2, k) for k in 0:20])
    @test jet(ODE((z, u) -> 1 / (2u); order = 1), big(0) // 1, 1, 1, 20) == half
    @test jet(ODE((z, u, p) -> -(1 + z)^(-3 // 2) / 4; order = 2), big(0) // 1, (1, 1 // 2), 1, 20) == half
end

# Binomial coefficients and u″(0) = m for u′ = (1 + z)^m.
@testset "Smallest machine integer as an exponent" begin
    m = typemin(Int)
    a = Series([1, 1, 0] .// big(1))
    @test a^m == Series([1, big(m), big(m) * (big(m) - 1) ÷ 2] .// big(1))
    f(z, u) = (1 + z)^m
    r = 0x1.0p-64
    expected = Series([1.0, r, (r * m) * r / 2])
    for rhs in (f, Opaque(f))
        @test jet(ODE(rhs; order = 1), 0.0, 1.0, r, 2) == expected
    end
end

# Shared subexpressions are found by comparing nodes with their constants.
# Checked against the same right-hand side written without the pair of similar nodes.
@testset "Nodes that differ only in a constant" begin
    from(f, u) = jet(ODE(f; order = 1), big(0) // 1, u, 1 // 2, 12)
    @test from((z, u) -> (1 + u) * (2 + u), 1 // 3) == from((z, u) -> u^2 + 3u + 2, 1 // 3)
    @test from((z, u) -> (z + 2u) * (z + 3u), 1 // 3) == from((z, u) -> z^2 + 5z * u + 6u^2, 1 // 3)
    @test from((z, u) -> u^(1 // 3) * u^(2 // 3), 1 // 1) == from((z, u) -> u, 1 // 1)
end

# Quotients of Gaussian integers.
@testset "Complex constants" begin
    i = Complex(big(0) // 1, big(1) // 1)
    u = jet(ODE((z, u) -> (u + 1) / (3 + 4im) + 2im * z; order = 1), 0i, i, 1, 2)
    @test u[1] == (1 + i) * (3 - 4i) / 25 && u[2] == (u[1] * (3 - 4i) / 25 + 2i) / 2
end

# Partial sums of the matrix exponential.
@testset "Linear systems" begin
    M = [1 2 0 -1; 0 -1 3 1; 2 0 1 0; -3 1 1 2] .// big(3)
    v = [1, -2, 0, 5] .// big(1)
    u = jet(System((z, u) -> ntuple(i -> sum(M[i, j] * u[j] for j in 1:4), 4), 4), 0, v, 1, 16)
    w = v
    for k in 0:16
        @test [u[i][k] for i in 1:4] == w
        w = M * w // (k + 1)
    end
end

# First integrals: |M|² type quadratics are constant along Euler's top.
@testset "Euler's top" begin
    c = only(filter(c -> c.name == "Euler top", exact_cases))
    x, y, w = exact_jet(problem(c), c, 2 // 3, 25)
    constant(s) = all(iszero, s[1:order(s)])
    @test constant(x^2 + y^2) && constant(x^2 + 3w^2) && !constant(x)
end

# Orders above 20 exceed typemax(Int64) in D! and falling factorials.
@testset "High-order integer weights do not overflow" begin
    z0, r1 = Rational{BigInt}(0), Rational{BigInt}(1)
    st21 = ntuple(_ -> z0, 21)
    for rhs in ((z, args...) -> one(z), Opaque((z, args...) -> one(z)))
        u = jet(ODE(rhs; order = 21), z0, st21, r1, 22)
        @test u[21] == 1 // factorial(big(21)) && u[22] == 0
    end
    st22 = ntuple(i -> i == 22 ? r1 : z0, 22)
    u22 = jet(ODE((z, args...) -> args[22]; order = 22), z0, st22, r1, 23)
    @test u22[22] == 1 // factorial(big(22)) && u22[23] == 1 // factorial(big(23))
end

end
