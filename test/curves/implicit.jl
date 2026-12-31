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
