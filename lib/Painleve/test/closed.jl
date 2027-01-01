# Tests of src/closed.jl: atlases by name against the exact solutions, at points and at all poles of a box.
let q = (1, 0.6 + 0.8im), a = 0.37 + 0.21im, b = 0.52 - 0.33im
    cases = (
        ("P II, rational", () -> pii_rational(5), rational_pii(5), Box(-6.0, 6.0, -6.0, 6.0), 25),
        ("P III, rational", () -> piii_rational(3, 3 // 7), rational_piii(3, 3 // 7), Box(-2.0, 2.0, -3.0, 3.0), nothing),
        ("P IV, Hermite", () -> piv_hermite(2, 3), rational_piv_hermite(2, 3), Box(-3.0, 3.0, -3.0, 3.0), nothing),
        ("P VI, rational", () -> pvi_rational(4), rational_pvi(4), Box(-3.0, 3.0, -2.0, 2.0), nothing),
        ("P II, Airy", () -> pii_classical(2; combination = q), airy_solution(2; combination = q), Box(-4.0, 4.0, -4.0, 4.0), nothing),
        ("P V, Kummer", () -> pv_classical(1, a, b), kummer_solution(1, a, b), Box(-1.0, 1.0, -1.0, 1.0), nothing))
    # Most of the time is compilation, which runs side by side.
    grown = [Threads.@spawn(begin A = atlas(f()); (A, cover!(A, box)) end) for (_, f, _, box, _) in cases]
    @testset "$name by name" for ((name, _, s, box, n), g) in zip(cases, grown)
        A, report = fetch(g)
        @test iscovered(report)
        isnothing(n) || @test count(p -> p.location in box, poles(A)) == n
        zs = [complex(box.x0 + (box.x1 - box.x0) * mod(k * 0.7548776662466927, 1), box.y0 + (box.y1 - box.y0) * mod(k * 0.5698402909980532, 1)) for k in 1:30]
        exact(ζ) = s isa ClassicalSolution ? s(ζ) : s(position(coordinate(equation(s)), big(ζ)))
        @test all(z -> (u = exact(z); chordal(big.(homogeneous(A, z)), (u, one(u))) <= chordal_error_at(A, z) < 1e-9), zs)
    end
end

@testset "No pole that is not there, in 256 bits" begin
    # The jet of a rational function has room for pairs of poles and zeros that cancel, and Newton's iteration does not settle at a cluster of them.
    u = pii_rational(3; T = BigFloat)
    cover!(u, Box(-big(5), 5, -big(5), 5))
    @test length(poles(u)) == 9 && sum(f -> f.multiplicity, zeros(u)) == 8
    @test all(p -> abs(abs(p.residue) - 1) < 1e-60 && p.error < 1e-60, poles(u))
end
