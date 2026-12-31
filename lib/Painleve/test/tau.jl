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
    w = Painleve.weight(r, coordinate(r), z)
    t = Painleve.time(r, z)
    # w H dζ = d log τ is Hamiltonian in ζ, so q̇ = w ∂H/∂p up to the factor of T in z
    ham(a, b) = Painleve.hamiltonian(r, t[0], a, b)
    c = w isa Series ? w[0] : w
    ε = Series([zero(T), one(T)])
    c /= Painleve.kind(r) in (:III, :IIID7, :IIID8) ? 1 : 1
    @test derivative(q)[0] / ζ[1] == c * ham(q[0] + 0ε, p[0] + ε)[1]
    @test derivative(p)[0] / ζ[1] == -c * ham(q[0] + ε, p[0] + 0ε)[1]
    h = density(r, ζ, (u, v))
    @test vanishes(sigmaresidual(r, h, ζ))
    @test !vanishes(sigmaresidual(r, h + ζ^2, ζ))
end
