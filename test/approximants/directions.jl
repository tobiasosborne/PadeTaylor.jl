# oracle: exact exp(t³) has a vanishing coefficient at order N+1.
@testset "Occupied powers" begin
    u = zeros(31)
    for j in 0:10
        u[3j + 1] = inv(Float64(factorial(j)))
    end
    for noise in (0.0, eps())
        f = copy(u)
        for i in 1:30
            f[i + 1] += noise * u[3div(i, 3) + 1]
        end
        a = build(PadeKernel(15, 15), f)
        e = errorprofile(a)
        z = 1.05cis(0.4)
        @test abs(a(z) - exp(z^3)) <= 10e(z)
        @test e.power == 33 && 0 < e.tail
        @test radius(a) isa PadeTaylor.NoSingularity
        @test all(p -> p.unresolved || p.spurious, singularities(a))
        @test 0.5 < radius_at(e, 1.0e-10) < 1.5
        for k in (TaylorKernel(), TauKernel(SimplePole(1)))
            b = build(k, f)
            @test abs(b(z) - exp(z^3)) <= 10errorprofile(b)(z)
        end
    end
end

# oracle: law The order of the adjacent cross difference is exactly m+n+1 when its leading coefficient is nonzero.
@testset "Adjacent numerators" begin
    f = Q[1, 2, -1, 3, 5, -2, 7]
    a, b = build(PadeKernel(3, 3), f), build(PadeKernel(4, 2), f)
    for x in Q[1 // 3, -2 // 5, 2]
        p, q = evalpoly(x, a.p), evalpoly(x, a.q)
        u, v = evalpoly(x, b.p), evalpoly(x, b.q)
        @test p * v - u * q == -a.q[4] * b.p[5] * x^7
    end
end

# oracle: exact The denominator 1-t has a single pole at depth one.
@testset "Disc and connected rays" begin
    p = errorprofile(build(PadeKernel(3, 3), ones(7)))
    @test p(0.95) > p(-0.95)
    @test radial_error(p, 0.95) ≈ p(0.95)
    @test isinf(radial_error(p, 1.1))
    @test 0.9 < radius_at(p, 1.0e-9) < 1
    @test radius_at(p, 1.0e-9, -1) > 1
    @test radius_at(p, 1.0e-9, 1) ≈ radius_at(p, 1.0e-9)
    D = read_domain(p, 1.0e-9)
    @test p(1.05) < 1.0e-9 && 1.05 ∉ D
    @test -1.05 in D
    @test 0.5im in D
    @test_throws ArgumentError radius_at(p, 1.0e-9, 0)
end

# oracle: exact Compare analytic singularity types with isolated poles, cut approximants, and a weak pole supported by the jet.
@testset "Resolved and unresolved features" begin
    f = ones(31)
    for k in 1:30
        f[k + 1] = (k - 1.5) * f[k] / k
    end
    a = build(PadeKernel(15, 15), f)
    @test any(p -> p isa CutFeature, singularities(a))
    @test all(p -> p.unresolved || p.spurious, singularities(a))
    mixed = build(PadeKernel(15, 15), f .+ [1.1^-k for k in 0:30])
    r = radius(mixed)
    @test r isa PadeTaylor.UnresolvedRadius
    @test abs(r.distance - 1) <= r.uncertainty
    lac = radius(build(TaylorKernel(), [ispow2(i) ? 1.0 : 0.0 for i in 0:30]))
    @test lac isa PadeTaylor.UnresolvedRadius && lac.distance > 0 && isfinite(lac.uncertainty)
    for (weight, k) in ((1.0, 4), (1.0e-9, 1))
        v = [Float64(inv(big(factorial(big(i)))) + big(weight) * binomial(i + k - 1, i)) for i in 0:30]
        b = build(PadeKernel(15, 15), v)
        p = argmin(p -> abs(p.location - 1), singularities(b))
        @test !p.spurious && p.multiplicity == k
        @test abs(p.location - 1) <= p.error
    end
    t = zeros(31)
    t[2] = 1
    for k in 1:29
        t[k + 2] = sum(t[j + 1] * t[k - j + 1] for j in 0:k) / (k + 1)
    end
    for (u, d) in ((ones(31), SimplePole(1)), (ones(31), DoublePole()), (t, DoublePole()), (t, SimplePole(1)))
        @test densitycheck(build(TauKernel(d), u)) isa DensityMismatch
    end
end

# oracle: exact The two bordered entries have independently known cross coefficients. The roundoff scale follows from expanding q².
@testset "Bordered solve and noise" begin
    u = Q[1, 2, -1, 3, 5, -2, 7]
    left = build(PadeKernel(2, 4), u)
    middle = build(PadeKernel(3, 3), u)
    right = build(PadeKernel(4, 2), u)
    a = build(PadeKernel(3, 3), Float64.(u))
    c = abs(left.q[5] * middle.p[4]) + abs(right.p[5] * middle.q[4])
    @test a.profile.tail / a.profile.h^7 ≈ Float64(c)
    @test all(isapprox.(a.q[1:4], Float64.(middle.q[1:4])))
    noise = sum(1:6) do i
        abs(sum(middle.q[j + 1] * middle.q[i - j + 1] for j in max(0, i - 3):min(i, 3)) * u[8 - i])
    end
    ws = KernelWorkspace(Float64, 6)
    build!(ws, PadeKernel(3, 3), Float64.(u))
    @test PadeTaylor._spread_noise(ws, 3, 6, 0, eps()) ≈ eps() * Float64(noise)
    v = [Float64(big(10)^i / factorial(big(i))) for i in 0:30]
    v[1] += eps() * v[4]
    t = build(TaylorKernel(), v)
    @test abs(t(0.0) - 1) <= 10errorprofile(t)(0.0)
    @test isinf(radius_at(errorprofile(build(TaylorKernel(), [1.0])), 1.0e-10))
    lac = [ispow2(i) ? 1.0 : 0.0 for i in 0:30]
    @test radius_at(errorprofile(build(TaylorKernel(), lac)), 1.0e-10) < 1
end

# oracle: exact The projection cost covers even a genuine perturbation of a sparse jet.
@testset "Gaps and their uncertainty" begin
    u = zeros(31)
    u[1:3:31] .= [1 / Float64(factorial(k)) for k in 0:10]
    u[2] = 1.0e-10
    a = build(PadeKernel(15, 15), u)
    @test errorprofile(a)(0.1) >= abs(a(0.1) - (exp(0.1^3) + 1.0e-11)) / 2
    lac = [ispow2(i) ? 0.5^i : 0.0 for i in 0:30]
    for i in 0:30
        lac[i + 1] += eps() * maximum(lac[max(1, i - 2):min(31, i + 4)])
    end
    p = errorprofile(build(TaylorKernel(), lac))
    @test 0.5 < radius_at(p, 1.0e-10) < 1.5
    # A two-mode sequence can have a tiny final term. Its following
    # term is recovered exactly by the three-term recurrence.
    s = [cospi(k / 60) for k in 0:30]
    s[end] = eps()
    @test PadeTaylor._two_mode(s, 30, 0, 1, KernelTolerance(Float64)) ≈ abs(cospi(31 / 60))
    g = errorprofile(build(PadeKernel(3, 3), ones(7)))
    @test g(0.95) > 100g(-0.95)
end

# The last coefficients sit just inside the exponent range.
# oracle: law f(λt)λᴴ has the profile E(λt)λᴴ. H is 2 for a double pole density and 0 without one.
@testset "Profiles of steep jets" begin
    v = [Float64(k + 1) * (1 + inv(Float64(k + 2))) for k in 0:30]
    t = 0.4 + 0.3im
    for (k, H, c) in ((TaylorKernel(), 0, 33), (PadeKernel(15, 15), 0, 33), (TauKernel(DoublePole()), 2, 26))
        e = errorprofile(build(k, v))(t)
        for b in (-c, 20, c)
            f = errorprofile(build(k, [ldexp(v[i + 1], b * (i + H)) for i in 0:30]))
            @test f(ldexp(1.0, -b) * t) ≈ ldexp(e, b * H) rtol = 1.0e-9
        end
    end
    # From 2⁻⁶⁶⁰ to 2⁶⁶⁵, the coefficients of q² exceed the range of the data.
    e = errorprofile(build(PadeKernel(15, 15), v))(t)
    f = errorprofile(build(PadeKernel(15, 15), [ldexp(v[i + 1], 44 * (i - 15)) for i in 0:30]))
    @test f(ldexp(1.0, -44) * t) ≈ ldexp(e, -660) rtol = 1.0e-9
end

# The allocation-free sweep over 10⁵ points takes under 0.1 s. The former bound needed over 3·10⁵
# subdivisions per ray here, where the bound below allows 2·10³ evaluations of the profile.
# oracle: independent The endpoint of a ray is compared with a dense sweep of the pointwise profile.
@testset "Rays of a steep denominator" begin
    v = [Float64(inv(factorial(big(k)))) for k in 0:30]
    e = errorprofile(build(TauKernel(SimplePole(1)), v))
    evaluation = minimum(@elapsed(foreach(i -> e(1.0e-5cispi(i / 50)), 1:2000)) for _ in 1:5)
    for w in (1, im, cispi(0.3))
        r = radius_at(e, 1.0e-10, w)
        x = findfirst(i -> e(i * 1.0e-5 * r * w) > 1.0e-10, 1:200_000)
        @test x !== nothing && abs(x - 100_000) <= 1
        @test minimum(@elapsed(radius_at(e, 1.0e-10, w)) for _ in 1:5) <= evaluation
    end
end

# oracle: exact Closed forms with known poles, cuts and lattice, each chosen so that one term of the estimate decides.
@testset "Terms of the estimate that decide" begin
    # exp(t³) with noise off the lattice. The approximant keeps only the powers of t³.
    u = zeros(31)
    u[1:3:31] .= [1 / Float64(factorial(k)) for k in 0:10]
    noisy = [u[i + 1] + (iszero(i) ? 0.0 : eps() * u[3div(i, 3) + 1]) for i in 0:30]
    a = build(PadeKernel(15, 15), noisy)
    @test all(i -> i % 3 == 0 || iszero(a.q[i + 1]), 0:a.n)
    # 1/(1 - 2t cos θ + t²) has a pole pair at angle θ from the ray. q is 1 at both t=0 and t=2.
    θ = 0.01
    e = errorprofile(build(PadeKernel(3, 3), [sin(k * θ) / sin(θ) for k in 1:7]))
    @test e(2.0) <= 1.0e-11 && 2.0 ∉ read_domain(e, 1.0e-11)
    @test radius_at(e, 1.0e-11, 1) < cos(θ)
    # Σ cos(kφ) tᵏ with cos(30φ) = 1e-4: the last ratio understates the next term 5·10⁶ times.
    φ = (big(π) / 2 - big"1e-4") / 30
    b = build(TaylorKernel(), [Float64(cos(k * φ)) for k in 0:30])
    t = big"0.5"
    @test abs(b(0.5) - (1 - t * cos(φ)) / (1 - 2t * cos(φ) + t^2)) <= 10errorprofile(b)(0.5)
    # exp(10t) grows by e¹⁰ before its coefficients decay.
    c = build(TauKernel(SimplePole(1)), [Float64(big(10)^k / factorial(big(k))) for k in 0:30])
    @test all(x -> abs(c(x) - exp(10big(x))) <= 10errorprofile(c)(x), (0.9, 1.2, 1.5))
    lac = [ispow2(i) ? 1.0 : 0.0 for i in 0:30]
    unresolved(R) = radius(build(TaylorKernel(), LocalJet(lac, 0.0, R)))
    @test unresolved(4.0).distance == 4unresolved(1.0).distance
end

# oracle: exact The poles and branch points are those of the closed forms.
@testset "What a feature may claim" begin
    # Double poles at 1 and -1.5 plus exp(t). The jet's own radius test cannot see past the first.
    v = [Float64((k + 1) * (1 + big"-1.5"^-(k + 2)) + 1 / factorial(big(k))) for k in 0:30]
    near, far = filter(p -> !p.spurious && abs(p.location) < 1.6, singularities(build(PadeKernel(15, 15), v)))
    @test !near.unresolved && far.unresolved
    @test abs(near.location - 1) <= near.error && abs(far.location + 1.5) <= far.error
    # Two simple poles closer than one resolution element of the jet, at 1 and 1.02.
    pair = [Float64(1 + big"1.02"^-(k + 1) + 1 / factorial(big(k))) for k in 0:30]
    s = filter(p -> abs(p.location - 1.01) < 0.05, singularities(build(PadeKernel(15, 15), pair)))
    @test length(s) == 2 && all(p -> p.unresolved, s)
    f, g = ones(31), ones(31)
    for k in 1:30
        f[k + 1] = (k - 1.5) * f[k] / k
        g[k + 1] = (k - 4 / 3) * g[k] / k
    end
    # √(1-t), and √(1-t) + ∛(1+t/1.3), where one endpoint of the two is reported.
    two = f .+ [(-1.3)^-k * g[k + 1] for k in 0:30]
    for (jet, ends) in ((f, (1.0,)), (two, (1.0, -1.3)))
        cuts = filter(p -> p isa CutFeature, singularities(build(PadeKernel(15, 15), jet)))
        @test !isempty(cuts)
        @test all(p -> 0 < p.error < 0.25 && minimum(x -> abs(p.location - x), ends) <= p.error, cuts)
    end
end
