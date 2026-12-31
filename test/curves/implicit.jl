using PadeTaylor
using Test

@testset "Implicit jets" begin
    C = AlgebraicCurve((0, 2) => 1, (0, 0) => -1, (1, 0) => 2, (1, 0) => -1)
    @test C.coefficients == [-1 0 1; 1 0 0]
    @test C(3, 5) == 27
    @test partial_y(C, 3, 5) == 10
    @test (xdegree(C), ydegree(C)) == (1, 2)
    @test jet(C, 0//1, 1//1, 1//1, 3) == Series([1//1, -1//2, -1//8, -1//16])
    @test_throws SingularGerm jet(C, 1.0, 0.0, 1.0, 4)
    @test_throws ArgumentError jet(C, 0.0, 3.0, 1.0, 4)
    @test_throws ArgumentError jet(C, 0, 1, 0, 4)
    @test_throws DimensionMismatch jet(C, 0, (1, 2), 1, 4)
    @test_throws ArgumentError AlgebraicCurve((1, 0) => 1)
    @test_throws ArgumentError AlgebraicCurve((-1, 1) => 1)
    @test_throws ArgumentError AlgebraicCurve((1, 1) => NaN)
    @test_throws ArgumentError AlgebraicCurve((2, 1) => -1, (2, 1) => 1)
    # P = (1+x)y² + y - x, including its non-constant leading coefficient.
    # The roots are x/(1+x) and -1.
    D = AlgebraicCurve([0 1 1 0; -1 0 1 0; 0 0 0 0])
    @test (xdegree(D), ydegree(D)) == (1, 2)
    Q = Rational{BigInt}
    w = JetWorkspace(D, Q, 17)
    for (x, y, R) in ((Q(0), Q(0), Q(2)), (Q(1), Q(-1), Q(-2)), (Q(1), Q(1//2), Q(1//3)))
        X = Series([x, R, zeros(Q, 16)...])
        Y = jet!(w, x, (y,), R)
        @test Y == jet(D, x, TaylorState((y,)), R, 17)
        @test Y == (y == -1 ? -one(X) : X / (1 + X))
        @test D(X, Y) == zero(X)
    end
    # Compare both recurrences to exact binomial coefficients.
    for m in (2, 5, 7, 11)
        F = AlgebraicCurve((0, m) => 1, (0, 0) => -1, (1, 0) => 1)
        G = AlgebraicCurve((0, m) => 1, (1, m) => 1, (0, 0) => -1, (2, 0) => 1)
        v = jet(F, Q(0), Q(1), Q(1), 25)
        @test v == jet(G, Q(0), Q(1), Q(1), 25)
        @test all(k -> v[k] == (-1)^k * prod(j -> (Q(1//m) - j + 1) / j, 1:k; init=Q(1)), 0:25)
    end
end

@testset "Fibres and projection" begin
    C = AlgebraicCurve((0, 3) => 1, (0, 1) => -3, (1, 0) => 2)
    # 2x = 3y - y³, dx/dy = 3(1-y²)/2.
    for T in (Float64, BigFloat)
        vals = criticalvalues(C, T)
        @test eltype(vals) == Complex{T}
        @test sort(real.(vals)) ≈ T[-1, 1] rtol=30eps(T)
        @test maximum(abs, imag.(vals)) < 30eps(T)
        roots = fibre(C, T(1))
        @test length(roots) == 3
        @test sort(real.(roots)) ≈ T[-2, 1, 1] rtol=30eps(T)
        x = T(1)/3 + im
        @test maximum(y -> abs(C(x, y)), fibre(C, x)) < 200eps(T)
        L = AlgebraicCurve((0, 2) => 1, (1, 0) => -1, (2, 0) => 3//2, (3, 0) => -1//2)
        @test sort(real.(criticalvalues(L, T))) ≈ T[0, 1, 2] rtol=30eps(T)
        K = AlgebraicCurve((0, 7) => 1, (1, 0) => -1, (2, 0) => 2, (3, 0) => -1)
        @test sort(real.(criticalvalues(K, T))) ≈ T[0, 1] rtol=30eps(T)
        F = AlgebraicCurve((0, 11) => 1, (11, 0) => 1, (0, 0) => -1)
        @test length(criticalvalues(F, T)) == 11
        @test maximum(z -> abs(z^11 - 1), criticalvalues(F, T)) < 100eps(T)
        @test maximum(y -> abs(F(x, y)), fibre(F, x)) < 500eps(T)
        @test length(fibre(F, one(T))) == 11
    end
    @test isempty(criticalvalues(AlgebraicCurve([1 1; -1 0])))
    @test_throws ArgumentError criticalvalues(AlgebraicCurve((0, 2) => 1, (1, 1) => -2, (2, 0) => 1))
    @test_throws ArgumentError fibre(AlgebraicCurve((1, 1) => 1), 0)
    @test isempty(fibre(AlgebraicCurve((1, 1) => 1, (0, 0) => -1), 0))
end

@testset "Uniformisers and Puiseux charts" begin
    for a in (2, Inf), e in (1, 2, 5), k in -1:2
        φ = Uniformiser(a, e; branch = k)
        x = isfinite(a) ? 2 + 0.2im : 5im
        t = φ(x)
        @test from_local(φ, t) ≈ x
        @test t ≈ Uniformiser(a, e)(x) * cispi(2k / e)
        @test x in natural_domain(φ)
        dxdt = isfinite(a) ? e * t^(e - 1) : -e / t^(e + 1)
        @test local_derivative(φ, x) * dxdt ≈ 1
        @test iszero(to_local(φ, a))
        @test from_local(φ, 0) == a
    end
    @test_throws InvalidDomain Uniformiser(0, 0)
    @test_throws CoordinateSingularity local_derivative(Uniformiser(2, 3), 2)
    @test_throws CoordinateSingularity to_local(Uniformiser(Inf, 3), 0)

    crossing = AlgebraicCurve((0, 2) => 1, (2, 0) => -1)
    @test criticalvalues(crossing) == [0]
    @test isempty(branchpoints(crossing; include_infinity = true))
    @test sort([real(h.series[1]) for h in puiseux(crossing, 0)]) ≈ [-1, 1]

    # Repeated characteristic roots require more than the first edge.
    # (y² - x³)² = x⁵ y gives x=t⁴ and y=t⁶ + t⁷/2 + ...
    tangent = AlgebraicCurve((0, 4) => 1, (3, 2) => -2, (6, 0) => 1, (5, 1) => -1)
    h = only(puiseux(tangent, 0; order = 32))
    @test ramification(h) == 4
    @test valuation(h.series) == 6
    @test abs(h.series[7]) ≈ 1/2
    for k in 0:3
        y = h(1/10000; branch = k)
        @test abs((y^2 - 1e-12)^2 - 1e-20 * y) < 1e-38
    end
    @test_throws ArgumentError puiseux(AlgebraicCurve((0, 2) => 1, (1, 1) => -2, (2, 0) => 1), 0)

    # Above x=1 the root goes to infinity. Above infinity both roots are finite.
    pole = AlgebraicCurve((1, 2) => 1, (0, 2) => -1, (1, 0) => -1)
    @test sort(real.(branchpoints(pole; include_infinity = true))) ≈ [0, 1]
    h = only(puiseux(pole, 1; order = 9))
    @test (h.shift, ramification(h), order(h)) == (-1, 2, 9)
    @test localvalue(h, 0.01) ≈ sqrt(1.0001) / 0.01
    @test_throws DomainError localvalue(h, 0)
    @test length(puiseux(pole, Inf)) == 2

    # Seven-fold cyclic model of the Klein quartic.
    K = AlgebraicCurve((0, 7) => 1, (1, 0) => -1, (2, 0) => 2, (3, 0) => -1)
    @test branchpoints(K; include_infinity = true) == [0, 1, Inf]
    t = (2 + im) / BigFloat(64)
    for (a, v) in ((0, 1), (1, 2), (Inf, -3))
        h = only(puiseux(K, a, BigFloat; order = 64))
        @test ramification(h) == 7
        @test valuation(h.series) + h.shift == v
        oracle = a == 1 ? t^2 * (1 + t^7)^(1//7) : t^v * (1 - t^7)^(2//7)
        @test localvalue(h, t) ≈ oracle rtol=100eps(BigFloat)
    end

    # Smooth plane model x³y + y³ + x. The finite discriminant is
    # -x²(4x⁷+27), and the Riemann-Hurwitz sum for degree 3, genus 3 is 10.
    Q = AlgebraicCurve((3, 1) => 1, (0, 3) => 1, (1, 0) => 1)
    pts = branchpoints(Q, BigFloat; include_infinity = true)
    @test length(pts) == 9
    @test maximum(x -> abs(x^7 + 27//4), filter(x -> isfinite(x) && !iszero(x), pts)) < 1000eps(BigFloat)
    ram = 0
    for x in pts
        hs = puiseux(Q, x; order = 12)
        @test sum(ramification, hs) == 3
        ram += sum(h -> ramification(h) - 1, hs)
    end
    @test ram == 10
end
