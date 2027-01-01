using Painleve: sigmaresidual
include("fixtures.jl")

@testset "Roots" for T in (Q, CQ), r in samples(T)
    e = Equation(r)
    @test Equation(Roots(e)) == e || T <: Complex # a complex square root is rounded
    @test Equation(Roots(e)) ≈ e
end
@testset "Signs of the square roots" begin
    e = PVI(1 // 8, -2 // 1, 9 // 2, 3 // 8)
    @test all(Equation(Roots(e; signs = s)) == e for s in Iterators.product(fill((1, -1), 4)...))
    @test Roots(e; signs = (-1, 1, 1, 1)).a[2] == -1 // 2
    @test_throws ArgumentError Roots(PIII(0, 0, 0, 1))
    @test_throws ArgumentError Roots(PV(1, 1, 1, 0))
end

# Hamilton's equations, with the partial derivatives of the polynomial Hamiltonian
# taken by a series in q or p, and the σ-form.
@testset "Canonical flow of $r" for T in (Q, CQ), r in samples(T)
    ζ, u, v = solution(r, T)
    q, p = canonical(r, ζ, (u, v))
    x, y = physical(r, ζ, (q, p))
    @test vanishes(x - u) && vanishes(y - v)
    z = position(coordinate(r), ζ)
    t = Painleve.time(r, z)
    # Hamilton's equations in the coordinate: q̇ = c ∂H/∂p, ṗ = -c ∂H/∂q
    ham(a, b) = Painleve.hamiltonian(r, t[0], a, b)
    c = (Painleve.kind(r) in (:III, :IIID7, :IIID8) ? 2 : 1) / Painleve.clearing(r, coordinate(r), ζ, z)[0]
    ε = Series([zero(T), one(T)])
    @test derivative(q)[0] / ζ[1] ≈ c * ham(q[0] + 0ε, p[0] + ε)[1]
    @test derivative(p)[0] / ζ[1] ≈ -c * ham(q[0] + ε, p[0] + 0ε)[1]
    h = density(r, ζ, (u, v))
    @test vanishes(sigmaresidual(r, h, ζ))
    @test !vanishes(sigmaresidual(r, h + ζ^2, ζ))
end

@testset "τ as an atlas" begin
    # P II, α = 3: τ is Q₃ exp(-z³/24) up to a constant, with Q₃ = z⁶ + 20z³ - 80 for zeros of one sign and Q₂ = z³ + 4 for the other.
    A = pii_rational(3)
    cover!(A, Box(-4.0, 4.0, -4.0, 4.0))
    T = tau(A; at = 1.0 + 0im)
    P(z) = evalpoly(z, (-80, 0, 0, 20, 0, 0, 1))
    zs = zeros(T)
    R = all(f -> abs(P(f.location)) < 1e-10, zs) ? P : (z -> z^3 + 4)
    @test length(zs) == (R === P ? 6 : 3)
    want(z) = R(z) / R(1) * exp((1 - z^3) / 24)
    for z in (0.3 + 0.4im, -2.1 + 1im, 3.5 - 3im, -1.5 + 0im)
        @test abs(T(z) - want(z)) <= error_at(T, z) < 1e-9 * (1 + abs(want(z)))
        @test exp(logtau(T, z)) ≈ T(z)
    end
    @test all(d -> d.matches, defects(T))
    H = hamiltonian(T)
    @test length(poles(H)) == length(zs)
    h = 1e-4
    @test abs(H(1.0 + 1im) - (logtau(T, 1.0 + h + 1im) - logtau(T, 1.0 - h + 1im)) / 2h) < 1e-6
    # A P VI chart with a fixed singularity next to it, and zeros of τ where u = z
    B = atlas(pvi_rational(3, 1 // 3, 1 // 5))
    cover!(B, Box(-2.0, 2.0, -3.0, 3.0))
    S = tau(B; at = 1.0 + 0im)
    @test length(zeros(S)) == 2 && all(d -> d.matches, defects(S))
    for f in zeros(S)
        @test abs(B(f.location) - 1 / (1 + exp(-f.location))) < 1e-12
    end
end
@testset "Tracy and Widom" begin
    F, G = tracy_widom(2), tracy_widom(1)
    @test abs(F(-2.0) - 0.4132241425051226) < 1e-14 # from the determinant of the Airy kernel, `examples/oracles/airy_fredholm.jl`
    @test abs(G(0.0) - 0.8319080662029521) < 1e-14
    @test length(zeros(F)) == 2 # the first complex pair, at the edge of the charts
end
