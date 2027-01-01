using Test, PadeTaylor

@testset "Boundary-value Chebyshev charts" begin
    eq = ODE((z, u, p) -> u; order=2)
    s = spine(eq, -2.0 => exp(-2), 2.0 => exp(2); panels=4, degree=12)
    @test s.iterations <= 3
    @test s.residual < 1e-12
    @test s.correction < 1e-13
    @test maximum(z -> abs(s(z) - exp(z)), -2:0.01:2) < 1e-13
    @test all(isapprox.(derivatives(s, -0.5, Val(4)), exp(-0.5); atol=1e-11))
    A = glue!(Atlas(eq; tol=1e-9, germ_tol=1e-10), s)
    @test length(A) == 4
    @test length(nerve(A)) >= 3
    @test all(d -> d.matches, defects(A))
    for c in A
        @test read_domain(c) isa BernsteinEllipse
        @test germ_domain(c) isa BernsteinEllipse
        @test c.germ === nothing
        @test isempty(singularities(c))
        a = c.approximant
        p = errorprofile(a)
        @test radial_error(p, 0.1) >= p(0.1im) >= p(0)
        @test radius_at(p, 1e-9, 1im) ≈ radius_at(p, 1e-9)
        @test radius_at(p, 1e-9, 1) > 1
        for t in (0, -0.6, 0.4+0.01im, -0.8-0.1im)
            z = from_local(c.coordinate, t)
            @test z in c
            @test abs(c(z) - exp(z)) <= 10error_at(c, z)
        end
    end

    # q′(0)=1 and q(1)+q′(1)=sin(1)+cos(1), joined at a complex vertex.
    eq2 = ODE((z, u, p) -> -u; order=2)
    wave = spine(eq2, [0, 0.3+0.4im, 1], Robin(0,1,1), Robin(1,1,sin(1)+cos(1)))
    for z in (0, 0.15+0.2im, 0.3+0.4im, 0.65+0.2im, 1)
        @test wave(z) ≈ sin(z) atol=1e-13
        @test last(derivatives(wave, z, Val(2))) ≈ cos(z) atol=1e-13
    end
    c = makechart(Spine(; degree=8), eq2, (Germ(-1., (-sin(1.), cos(1.))),
                                          Germ(1., (sin(1.), cos(1.)))); tol=1e-12)
    @test last(germ_at(eq2, c, 0).state) ≈ 1 atol=1e-12
    @test any(p -> abs(p.location) < 1e-12, functionzeros(c))
    @test_throws ArgumentError makechart(Spine(), eq2, (Germ(0., (0.,1.)), Germ(1., (1.,0.); sheet=2)))
    @test_throws ArgumentError spine(eq, [0,0], 1, 2)
    @test_throws ArgumentError Robin(0,0,1)
    @test_throws SpineFailure spine(eq, [0,1], 1, 2; tol=1e-22, degree=4, maxdegree=4)

    # A boundary perturbation is attenuated through the two-point problem.
    z = collect(-20.:2:20.)
    s = spine(eq, z, 0., 0.; degree=12, boundary_error=(1e-7, 0.))
    @test s.correction >= 0.99e-7
    @test s.panels[11].profile.correction < 1e-14

    # Discretisation error is visible even if Newton has converged.
    airy = ODE((z, u, p) -> z*u + 2u^3; order=2)
    guess(x) = sqrt(max(0., -x/2))
    q = spine(airy, -20.0 => sqrt(10.), 15.0 => 0.; panels=35, guess, degree=20)
    @test q(0) ≈ 0.36706155154807843 atol=3e-14
    @test q(-10) ≈ 2.235787169446408 atol=3e-14
    setprecision(192) do
        s = spine(ODE((z, u, p) -> p; order=2), BigFloat[-1,0,1],
                  exp(-one(BigFloat)), exp(one(BigFloat)); degree=30, tol=big"1e-40")
        @test abs(s(big"0.125") - exp(big"0.125")) < big"1e-43"
    end
end

@testset "Curves through values at Chebyshev nodes" begin
    # Singular at ±iπ, like the pole curves of the Airy edge
    f(x) = log(1 + exp(x))
    for T in (Float64, BigFloat), n in (24, 60, 100)
        a, b = T(-4), T(5)
        s = ChebyshevSpine(f.(chebyshev_nodes(a, b, n)), a, b; error=8eps(T))
        c = makechart(s; tol=1000error_at(makechart(s; tol=T(1)), (a + b) / 2))
        @test all(x -> abs(c(x) - f(x)) <= error_at(c, x), range(a, b; length=101))
        ρ = c.domain.ρ
        @test all(1:60) do k
            w = 0.99ρ * cispi(T(2k) / 60)
            z = (a + b) / 2 + (b - a) / 4 * (w + inv(w))
            z in c && abs(c(z) - f(z)) <= error_at(c, z)
        end
        T === BigFloat && @test error_at(c, a) < T(10)^(-n / 4)
    end
end
