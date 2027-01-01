using Test, PadeTaylor
include(joinpath(@__DIR__, "../../examples/oracles/tritronquee.jl"))

@testset "Asymptotic maker" begin
    eq = ODE((z, u, p) -> 6u^2 - z; order = 2)
    m = Asymptotic(eq, -1 / sqrt(6), 1 // 2)
    @testset "The series comes from the equation" begin
        d = TritronqueeOracle.coefficients(10)
        # In the oracle's variable x = 1/(25t²), and t² = (16/25) √24 z^(5/2)
        scale = 16sqrt(big(24))
        got = [m.coefficients[k + 1] / m.coefficients[1] * scale^k for k in 0:10]
        @test all(k -> abs(got[k] - d[k]) <= 1e-60 * abs(d[k]), 1:11)
        # P II, u ~ i√(z/2): u = i√(z/2) (1 + z^-3/8 + …) without the constant term of the equation
        p = Asymptotic(ODE((z, u, p) -> 2u^3 + z * u; order = 2), im / sqrt(2), 1 // 2)
        @test abs(p.coefficients[2] / p.coefficients[1] - 1 / 8) < 1e-60 && p.b == 6
        # Along the negative axis the neighbours of -√(z/6) do not oscillate, and √z does not balance at all.
        @test_throws ArgumentError Asymptotic(eq, 1 / sqrt(6), 1 // 2)
        @test_throws ArgumentError Asymptotic(eq, 1, 1 // 2)
    end
    @testset "The stated remainder" begin
        ref = TritronqueeOracle.reference(bits = 120, radius = 7)
        ratios = Float64[]
        for θ in -0.75:0.1:0.75, ρ in (4.0, 5.5, 6.9)
            z = ComplexF64(ρ * cispi(θ))
            b = PadeTaylor._boutroux(m, z)
            b.r > 3 || continue
            for n in 1:PadeTaylor._truncation(m, b.r)
                u = first(PadeTaylor._sum(m, m.coefficients, n, Complex{BigFloat}(z), Val(1)))
                push!(ratios, abs(u - ref(z)) / PadeTaylor._leading(m, z) / PadeTaylor._omitted(m, n, b.r))
            end
        end
        @test length(ratios) > 50 && maximum(ratios) < 1
    end
    @testset "A sector out to infinity" begin
        A = Atlas(m; tol = 1e-12)
        d = Outwards(3, -2.2, 2.2)
        @test iscovered(cover!(A, d)) && cover!(A, d).added == 0
        @test 1e9cis(2.1) in d && !(1e9cis(2.3) in d) && !(2.0 + 0im in d)
        zs = [3 * 10.0^k * cis(θ) for k in 0:0.25:12 for θ in range(-2.2, 2.2; length = 41)]
        @test all(z -> z in A, zs)
        for z in filter(z -> abs(z) > 1000, zs)
            s = TritronqueeOracle.asymptotic(Rational{BigInt}(real(z)) + im * Rational{BigInt}(imag(z)), 4)
            @test abs(A(z) - s.value) <= error_at(A, z) < 1e-11 * abs(A(z))
        end
        # The poles begin at arg z = 4π/5, and no chart at infinity reaches past it.
        @test_throws ArgumentError cover!(A, Outwards(3, 2, 3.5))
        @test_throws PadeTaylor.InvalidDomain Outwards(0, -1, 1)
        @test_throws PadeTaylor.InvalidDomain Outwards(1, 1, 1)
    end
    @testset "The tritronquée with no values given" begin
        A = Atlas(m; tol = 1e-12)
        box = Box(-12, 12, -12, 12)
        @test iscovered(cover!(A, box))
        @test all(d -> d.matches, defects(A))
        ref = TritronqueeOracle.reference(bits = 120, radius = 7)
        zs = [complex(x, y) for x in -4.8:0.6:4.8 for y in -4.8:0.6:4.8]
        @test all(z -> chordal(big.(homogeneous(A, z)), ref(z)) <= chordal_error_at(A, z), zs)
        ps = poles(A)
        for q in TritronqueeOracle.published_poles()[1:3]
            p = argmin(p -> abs(p.location - q), ps)
            @test abs(p.location - q) <= p.error < 1e-13 && p.multiplicity == 2
        end
        # A large disc keeps out of the strips about arg t = ±π, however narrow.
        for w in (300cispi(0.7), 300cispi(-0.72), 3000cispi(0.78), 40.0 + 0im)
            c = PadeTaylor.makechart(m, eq, w; tol = 1e-12)
            d = c.domain
            @test w in d && all(k -> chordal_error_at(c, d.center + 0.999d.radius * cispi(k / 1000)) <= 1.05e-12, 0:1999)
        end
        c = setprecision(() -> PadeTaylor.makechart(m, eq, 40; tol = 1e-20, T = BigFloat), BigFloat, 128)
        @test setprecision(() -> error_at(c, 40), BigFloat, 512) > 1e-38
        # Far out the chart at infinity answers.
        z = 1e6 * cispi(0.7)
        s = TritronqueeOracle.asymptotic(Rational{BigInt}(real(z)) + im * Rational{BigInt}(imag(z)), 4)
        @test abs(A(z) - s.value) <= error_at(A, z) < 1e-11
        @test !(-100.0 + 0im in A)
        B = Atlas(m; tol = 1e-12)
        cover!(B, box; tasks = 1)
        @test [c.domain for c in A if c.domain isa Disc] == [c.domain for c in B if c.domain isa Disc]
    end
    @testset "A series shared by a family of solutions" begin
        # u″ = zu + 2u³ with u ~ k Ai(z): the series is zero, and its error is the size of k Ai.
        p2 = ODE((z, u, p) -> 2u^3 + z * u; order = 2)
        m = Asymptotic(p2, 0, 0; amplitude = 0.3)
        @test_throws ArgumentError Atlas(m)
        c = PadeTaylor.makechart(m, p2, 20.0 + 3im; tol = 1e-12)
        ai(z) = exp(-2z^(3 / 2) / 3) / (2sqrt(π) * z^(1 / 4)) # up to 5/48 z^(-3/2)
        d = c.domain
        for z in (d.center + 0.99d.radius * cispi(k / 8) for k in 0:15)
            @test iszero(c(z)) && 0.99abs(ai(ComplexF64(z))) <= error_at(c, z) <= 1.05e-12
        end
    end
    @testset "A solution known by other means" begin
        # u″ = u + 2u³ has the solution 1/sinh(z), whose neighbours grow like exp(|z|).
        eq = ODE((z, u, p) -> u + 2u^3; order = 2)
        f(z) = (x = big(z); (1 / sinh(x), -cosh(x) / sinh(x)^2))
        wide(x) = Complex(Twofold(real(x)), Twofold(imag(x)))
        germ(z) = (u = f(z); Germ(ComplexF64(z), wide.(u); error = Float64.(1e-31 .* abs.(u))))
        box = Box(-60.0, 60.0, -3.0, 3.0)
        A = Atlas(eq, germ(1.0 + 1im); tol = 1e-12, scale = 1.0, maker = Dispatch(Continuation(PadeKernel(20, 20)), Known(germ)))
        @test iscovered(cover!(A, box))
        @test count(c -> c.provenance.parent == 0, A) > 1 # one germ does not reach exp(60)
        @test all(z -> chordal(big.(homogeneous(A, z)), (f(z)[1], 1)) <= chordal_error_at(A, z) <= 1e-12,
            [complex(x, y) for x in -59.3:4.1:59 for y in (-2.1, 0.3, 1.9)])
        @test all(d -> d.matches, defects(A))
    end
end
