# Binomial coefficients, logarithm, conjugate roots and entire controls.
@testset "Darboux and abstention" begin
    for α in (-4.0, -3.0, -2.0, -1.0, -0.3, 0.0, 0.2, 0.5, 2.4)
        u = ones(31)
        for k in 1:30
            u[k + 1] = (k - 1 - α) * u[k] / k
        end
        α == 0 && (u[2:end] .= -1 ./ (1:30))
        p = radius(build(TaylorKernel(), LocalJet(u, 1.0, 2.0)))
        @test abs(p.distance - 2) <= p.uncertainty < 1.0e-10
        @test abs(p.exponent - α) <= p.exponent_error < 1.0e-9
        @test p.kind == (α == 0 ? PadeTaylor.Logarithmic : isinteger(α) ? PadeTaylor.Pole : PadeTaylor.Algebraic)
    end
    u = [sin((k + 1) * 0.4) / 2.0^k for k in 0:30]
    pair = radius(build(TaylorKernel(), u))
    @test pair.kind == PadeTaylor.Pole && pair.distance ≈ 2
    @test radius(build(TaylorKernel(), LocalJet(u, 0.0, 3.0))).distance ≈ 6
    t = zeros(31)
    t[2] = 1
    for k in 1:29
        t[k + 2] = sum(t[i + 1] * t[k - i + 1] for i in 0:k) / (k + 1)
    end
    # The odd jet of tan gives an even τ. A terminal zero at odd
    # order does not imply the next (even) coefficient vanishes.
    even = build(TauKernel(SimplePole(-1)), t[1:11])
    @test 0 < abs(even(1.0) - tan(1.0)) < 10errorprofile(even)(1.0)
    @test errorprofile(build(TauKernel(SimplePole(-1)), ones(31)))(0.5) < 100eps()
    r = radius(build(TaylorKernel(), t))
    @test r.kind == PadeTaylor.Pole && abs(r.distance - π / 2) <= r.uncertainty < 1.0e-8
    airy = ones(31)
    airy[3] = 0
    for k in 3:30
        airy[k + 1] = airy[k - 2] / (k * (k - 1))
    end
    for f in (airy, [1 / Float64(factorial(big(i))) for i in 0:30])
        for k in (TaylorKernel(), PadeKernel(15, 15), TauKernel(SimplePole(1)))
            a = build(k, f)
            @test radius(a) isa PadeTaylor.NoSingularity
            @test all(p -> p.spurious || abs(p.location) > radius_at(errorprofile(a), 1.0e-10), singularities(a))
        end
    end
    lac = [ispow2(i) ? 1.0 : 0.0 for i in 0:30]
    @test radius(build(TaylorKernel(), lac)) isa PadeTaylor.UnresolvedRadius
end

# Unit pole, one double pole, and a removable pair separated by δ.
@testset "Laurent data and Froissart warnings" begin
    for k in (PadeKernel(8, 8), TauKernel(DoublePole()))
        a = build(k, LocalJet(collect(1.0:17.0) / 4, -1.0, 2.0))
        @test !isempty(singularities(a))
        p = first(singularities(a))
        @test abs(p.location - 1) < 1.0e-12 && p.multiplicity == 2
        @test !p.spurious && !p.extrapolated && !p.uncertain && p.leading ≈ 1 && abs(p.residue) < 1.0e-12
    end
    a = build(PadeKernel(1, 1), [1.0, 2.0, 2.0])
    @test only(singularities(a)).residue ≈ -2
    @test only(functionzeros(a)).location ≈ -1
    u = [1.0, 2.0^-30, 2.0^-30]
    p = only(singularities(build(PadeKernel(1, 1), u)))
    @test p.spurious && p.small_residue && p.near_zero
    @test abs(p.residue + u[2]) < eps()
    h = build(TauKernel(SimplePole(2)), LocalJet(-ones(13), -1.0, 2.0))
    @test only(singularities(h)).residue ≈ 2
    @test isempty(functionzeros(h))
    @test_throws PadeTaylor.KernelFailure functionzeros(build(TaylorKernel(), zeros(3)))
    a = build(PadeKernel(10, 10), [1.2^k for k in 0:20])
    @test a.n == 1 && a.m == 0
    # The jet of 1/(1-t/3) is rounded, so τ=1-t/3 emerges with a noisy tail.
    @test build(TauKernel(SimplePole(-1)), [3.0^-(k + 1) for k in 0:30]).n == 1
    # Rounded coefficients displace a root. Its uncertainty has to say so.
    for s in (0.3, 0.7, 1.1, 1.9), l in 1:3
        v = [Float64(binomial(big(l - 1 + k), k) * big(s)^k) for k in 0:(2l)]
        p = only(singularities(build(PadeKernel(l, l), v)))
        @test p.multiplicity == l && abs(p.location - 1 / big(s)) <= p.error < 1.0e-7
        @test p.error > 0
    end
    @test a(0.3) ≈ inv(1 - 0.36)
    for k in 2:6
        model = build(PadeKernel(0, k), [Float64(binomial(k - 1 + i, i)) for i in 0:k])
        p = only(singularities(model))
        @test p.multiplicity == k && abs(1 - p.location) < 1.0e-10
        # No coefficient is left to check the approximant with.
        @test p.extrapolated
        @test abs(p.leading - (-1)^k) < 1.0e-10
    end
    # Close roots inside the proposal distance still have resolvable curvature.
    close = functionzeros(build(TaylorKernel(), [1 + 2.0^-18, -2 - 2.0^-18, 1.0]))
    @test length(close) == 2 && all(p -> p.multiplicity == 1, close)
end

@testset "A tolerance equal to the estimate at the centre leaves no disc" begin
    # Up to rounding, the search for the radius starts below its answer. It used to divide the least float for ever.
    for T in (Float64, BigFloat)
        eq = ODE((x, q, p) -> x * q + 2q^3; order = 2)
        A = Atlas(eq, Germ(T(0), (T(1), T(1))); kernel = PadeKernel(20, 20), tol = T(1.0e-12))
        p = PadeTaylor._unscaled(A[1].profile)
        @test iszero(PadeTaylor._level_radius(p, p(zero(T)) * (1 - T(1.0e-6)), T(Inf)))
    end
end
