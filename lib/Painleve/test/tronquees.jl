# Tests of src/tronquee.jl: the Stokes multipliers of the atlases, computed from germs in the pole field, against those that the conditions imply.
import Nemo

let a = 1 / 3, big_number(x) = complex(big(real(x)), big(imag(x))), number(x) = ComplexF64(BigFloat(Nemo.midpoint(real(x))), BigFloat(Nemo.midpoint(imag(x))))
    K = 2^(7 / 4 - 5a / 2) * π / 5.566316001780235 # Γ(1/6)
    cases = (
        ("P I", () -> pi_tronquee(0.3 + 0.5im), PI(), 8.0, 2π / 5, 1, (0, 0.3 + 0.5im), d -> (d[1], d[5])),
        ("P II, right", () -> pii_tronquee(a, 0.7), PII(a), 7.0, π / 3, 1, (-0.7 + im * sinpi(a), 0.7 + im * sinpi(a), 0), identity),
        ("P II, left", () -> pii_tronquee_left(a, 0.2), PII(a), 7.0, π / 3, -1, (-cispi(-a), cispi(a), im * (sinpi(a) + 0.2K)), identity),
        ("P IV, u ~ -2z", () -> piv_tronquee(a, -2 / 9, 0.2), PIV(a, -2 / 9), 4.0, π / 4, 1, (0, 0), d -> d.products[2:3]),
        ("P IV, u ~ -2z/3", () -> piv_tronquee(a, -2 / 9, 0.2; c = -2 / 3), PIV(a, -2 / 9), 4.0, π / 4, cispi(1 / 4), (-1,), d -> d.products[3:3]))
    # Most of the time is compilation, which runs side by side.
    runs = [Threads.@spawn(begin
        A = f()
        report = cover!(A, Box(-L, L, -L, L))
        found = map((L / 2 * cispi(0.9), L / 2 * cispi(-0.55))) do z
            # At the centre of a chart, which is a regular point. The Stokes basis does not resolve next to a pole.
            c = argmin(c -> c.domain isa Disc ? abs(center(c) - z) : Inf, A.charts)
            g = germ_at(A.problem, c, center(c))
            w, (u, v) = big_number(g.z), big_number.(Tuple(g.state))
            number.(pick(e isa Painleve.Equation{1} ? stokes(e, -w, (u, -v); bits = 192) : stokes(e, w, (u, v); bits = 192)))
        end
        (A, report, found)
    end) for (_, f, e, L, _, _, _, pick) in cases]
    @testset "$name" for ((name, _, _, _, opening, ray, law, _), t) in zip(cases, runs)
        A, report, found = fetch(t)
        @test iscovered(report) && all(d -> d.matches, defects(A))
        @test all(d -> maximum(abs.(d .- law)) < 1e-13, found)
        ps = poles(A)
        @test length(ps) > 10 && all(p -> abs(angle(p.location / ray)) > opening, ps)
    end
    # The family on the left contains Hastings–McLeod, and the one on the right ends with its Airy tail.
    for (_, state, _, _) in (Painleve._tronquee_germ(Painleve._PII, -im / sqrt(2), 1 // 2, -1, 0, 20), Painleve._tronquee_germ(Painleve._PII, 0, 0, 1, inv(2sqrt(big(π))), 20))
        @test abs(state[1] - big"0.367061551548078427747792113175610961512") < 1e-20
    end
    @test_throws ArgumentError piv_tronquee(a, -2 / 9, 0.2; c = 1)
end
@testset "A pole on the way in" begin
    # The solution has a pole on the positive axis, into which the path from infinity would creep.
    @test abs(pii_tronquee(4 // 3, -0.5)(30.0) * 30 + 4 / 3) < 1e-2
end
