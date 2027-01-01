# Tests of src/backlund.jl.
include("fixtures.jl")
using Painleve: act

# A generator maps the series of a solution to one of the equation with the new roots.
@testset "Generators of $(Painleve.kind(r)) in $(Painleve.coordinate(r)), $T" for T in (Q, CQ), r in samples(T)
    ζ, u, v = solution(r, T)
    for g in generators(r)
        Φ = Backlund(r, g)
        x, y = Φ(ζ, (u, v))
        R = 1 // 2
        @test all(k -> derivative(x)[k] / R == y[k], 0:6) # y is the derivative of x
        w = jet(ODE(target(Φ)), ζ[0], (x[0], y[0]), R, 10)
        @test all(k -> w[k] == x[k], 0:6)
        @test sum(target(Φ).a; init = 0) == sum(r.a; init = 0) || Painleve.kind(r) === :VI
        # Its inverse
        Ψ = inv(Φ)
        @test target(Ψ) == r
        a, b = Ψ(ζ[0], (x[0], y[0]))
        @test a ≈ u[0] && b ≈ v[0] # exp(0) is a Float64
    end
end
@testset "Relations of the affine Weyl groups" begin
    for r in samples(Q)
        K = Painleve.kind(r)
        K in (:II, :IV, :V, :VI) || continue
        ζ, u, v = solution(r, Q)
        state = (u[0], v[0])
        s = reflections(K)
        bond(i, j) = K === :II ? 0 : K === :IV ? 3 : K === :V ? (abs(i - j) == 2 ? 2 : 3) : (3 in (i, j) ? 3 : 2)
        for i in eachindex(s), j in 1:(i - 1)
            m = bond(i, j)
            m == 0 && continue
            Φ = Backlund(r, repeat([s[i], s[j]], m))
            @test target(Φ) == r && all(Φ(ζ[0], state) .≈ state)
        end
    end
end
@testset "Translations" begin
    for (K, n) in ((:II, (1, -1)), (:IV, (2, -2, 0)), (:IV, (0, 2, -2)), (:V, (1, 0, -1, 0)), (:V, (0, 1, 0, -1)), (:VI, (1, 1, -1, 0, 0)), (:III, (1, -1, 1, -1)))
        r = first(filter(r -> Painleve.kind(r) === K, samples(Q)))
        Φ = translation(r, n)
        @test target(Φ).a == r.a .+ n
    end
    @test_throws ArgumentError translation(Roots(PII(0)), (1, 0))
end
@testset "Atlases" begin
    # A default isapprox comparison admitted this wrong word. Different
    # charts at 1 then gave nonreal values for a real rational solution.
    near = translation(Roots(PII(1.000000001)), (-1, 1))
    @test_throws ArgumentError atlas(map(near, pii_rational(1)))
    @test_throws ArgumentError near ∘ Backlund(PII(1))
    e = PVI(0.13, -0.07, 0.12, 0.31)
    @test Painleve._matches_source(Roots(e; signs = (-1, 1, -1, 1)), e)
    # The next rational solution of P II. Two zeros of P in the transformation become poles and others cease to be.
    A = pii_rational(2)
    cover!(A, Box(-4.0, 4.0, -4.0, 4.0))
    Φ = translation(Roots(Painleve._equation_of(A)), (-1, 1))
    B, C = map(Φ, A), pii_rational(3)
    cover!(C, Box(-4.0, 4.0, -4.0, 4.0))
    @test Equation(target(Φ)) == PII(3)
    ds = compare(B, C)
    @test length(ds) > 100 && all(d -> d.matches, ds)
    @test all(z -> z in B, [complex(x, y) for x in -3.9:0.3:3.9, y in -3.9:0.3:3.9])
    inside(f) = f.location in Box(-3.9, 3.9, -3.9, 3.9)
    p, q = filter(inside, poles(B)), filter(inside, poles(C))
    @test length(p) == length(q) && all(f -> minimum(g -> abs(f.location - g.location), q) < 1e-11, p)
    @test all(d -> d.matches, defects(B))
    @test_throws ArgumentError atlas(map(Φ, C))
    @test Backlund(PII(2), PII(3)).word == [:s1, :π] && generators(PII(2)) == (:s0, :s1, :π)
end
@testset "Sheets of Painlevé VI" begin
    S = pvi_algebraic(:tetrahedral).surface
    T = map(Backlund(Roots(S.equation), :s2), S)
    @test keys(T.sheets) == keys(S.sheets)
    @test all(d -> d.defect <= d.error, seams(T))
end
