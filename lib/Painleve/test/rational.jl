import Nemo

@testset "Recurrences and determinants agree exactly" begin
    x = Painleve._rational_x()
    @test yablonskii_vorobev(2) == x^3 + 4
    @test generalized_hermite(2, 1) == x^2 - 1//2
    @test okamoto(1) == x^2 + 3//2
    @test umemura_iii(2, 3//7) == x + 13//28
    @test umemura_v(2, 3//7) == x + 16//7
    @test jacobi_vi(2) == x^2 - x + 1//6

    for n in 0:7
        @test yablonskii_vorobev(n) == yablonskii_vorobev(n; method = :determinant)
        @test okamoto(n) == okamoto(n; method = :determinant)
        @test umemura_iii(n, 3//7) == umemura_iii(n, 3//7; method = :determinant)
        @test umemura_v(n, 3//7) == umemura_v(n, 3//7; method = :determinant)
        @test umemura_vi(n, 2//3, 3//7) == umemura_vi(n, 2//3, 3//7; method = :determinant)
        @test jacobi_vi(n, 2//3, 5//2) == jacobi_vi(n, 2//3, 5//2; method = :determinant)
    end
    for m in 0:5, n in 0:5
        @test generalized_hermite(m, n) == generalized_hermite(m, n; method = :determinant)
    end
end

@testset "Exact Painlevé identities" begin
    cases = ((rational_pii, (-5,), PII),
             (rational_pii, (6,), PII),
             (rational_piii, (5, 3//7), PIII),
             (rational_piv_hermite, (4, 5), PIV),
             (rational_piv_okamoto, (5,), PIV),
             (rational_pv, (5, 3//7), PV),
             (rational_pvi, (6, 2//3, 5//2), PVI))
    for (solve, args, equation) in cases
        solution = solve(args...)
        @test solution.value == solve(args...; method = :determinant).value
        @test iszero(rational_residual(solution))
        # Also compare against the production RHS at an ordinary exact state.
        f = solution.value
        df = Nemo.derivative(f)
        z = Nemo.QQ(3//7)
        evaluate(f) = Nemo.evaluate(numerator(f), z) / Nemo.evaluate(denominator(f), z)
        @test evaluate(Nemo.derivative(df)) ==
              equation(solution.parameters...)(z, evaluate(f), evaluate(df))
    end
end

@testset "Certified pole separation and residues" begin
    x = Painleve._rational_x()
    @test isempty(isolate_roots(one(x)))
    @test_throws ArgumentError isolate_roots(zero(x))
    @test_throws ArgumentError isolate_roots(x^2)
    @test_throws ArgumentError isolate_roots(x; digits = 0)
    solution = rational_pii(6)
    ps = rational_poles(solution)
    @test length(ps) == 36
    @test count(p -> Nemo.contains(p.residue, 1), ps) == 15
    @test count(p -> Nemo.contains(p.residue, -1), ps) == 21
    @test all(p -> Nemo.radius(real(p.residue)) < parent(real(p.residue))("1e-60"), ps)
end
