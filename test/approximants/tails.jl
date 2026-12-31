using Random
const PT = PadeTaylor

# A log-concave envelope with a contact in every GAP orders lies below the line, and so does its tail (Approximants/Tail.lean).
@testset "The line above the innovations" begin
    rng = MersenneTwister(11)
    y, v = zeros(34), zeros(33)
    for _ in 1:200
        N = rand(rng, 9:30)
        # Slopes decrease, so the envelope is concave. One order in each block of five touches it, and
        # the others fall below by any amount or vanish.
        env = cumsum([0.0; sort(8 .* rand(rng, N + 40) .- 5; rev = true)])
        fill!(v, 0.0)
        gap = rand(rng, 1:PT.GAP)
        for k in 0:N
            v[k + 1] = k % PT.GAP == gap - 1 ? exp2(env[k + 1]) : rand(rng, (0.0, 1.0e-3, 0.9)) * exp2(env[k + 1])
        end
        a, r = PT._forecast!(y, v, N, 0, Float64)
        @test all(l -> exp2(env[N + 2 + l]) <= a * r^l * (1 + 1.0e-5), 0:38)
        # The least line at the centre is the largest chord across it.
        g = PT.GAP
        lo, mid = N - 2g + 1, N - g
        PT._levels!(y, v, lo, N, 0, 0)
        i, j, β = PT._bridge(y, lo, mid, N)
        top = maximum(
            y[p + 1] + (y[q + 1] - y[p + 1]) * (mid + 0.5 - p) / (q - p)
                for p in lo:mid, q in (mid + 1):N if isfinite(y[p + 1]) && isfinite(y[q + 1])
        )
        @test y[i + 1] + β * (mid + 0.5 - i) ≈ top atol = 1.0e-9
        @test all(k -> y[k + 1] <= y[i + 1] + β * (k - i) + 1.0e-9, lo:N)
    end
end

# A polynomial has no tail. A jet with nothing before its last terms, or with a single one, says nothing about the next.
@testset "Ended and unbounded tails" begin
    for k in (TaylorKernel(), PadeKernel(15, 15))
        a = build(k, [1.0; 2.0; 3.0; zeros(28)])
        @test iszero(errorprofile(a).tail)
        @test a(2.0) == 17
    end
    late = [zeros(29); 1.0; 1.0]
    for f in (late, big.(late), [1.0])
        p = errorprofile(build(TaylorKernel(), f))
        @test isinf(p(0.5))
        @test_throws UnboundedTail radius_at(p, 1.0e-8)
        @test_throws UnboundedTail radius_at(p, 1.0e-8, im)
        @test_throws UnboundedTail read_domain(p, 1.0e-8)
    end
    # Rounding in the gaps of a sparse jet does not fill them.
    clean = [ispow2(i) ? 0.5^i : 0.0 for i in 0:30]
    noisy = copy(clean)
    for i in 0:30
        noisy[i + 1] += eps() * maximum(noisy[max(1, i - 2):min(31, i + 4)])
    end
    depth = radius_at(errorprofile(build(TaylorKernel(), clean)), 1.0e-10)
    @test 0.5 < depth < 1.0
    @test radius_at(errorprofile(build(TaylorKernel(), noisy)), 1.0e-10) ≈ depth rtol = 1.0e-3
end

# The error of a normal entry with contact through order k-1 starts with d tᵏ, where d is the residual of
# its denominator at order k. Solve for each entry on its own, in rational arithmetic.
@testset "Innovations of the table" begin
    jets = (
        Q[1 // factorial(big(k)) for k in 0:12], Q[(-1)^k // (k + 1) for k in 0:12],
        Q[binomial(2big(k), k) // big(4)^k for k in 0:12],
    )
    for f in jets, (m, n) in ((6, 6), (6, 5), (5, 6), (8, 3), (3, 8), (9, 1))
        N, o = m + n, m - n
        b = PT._balance(f, N)
        g = [f[k + 1] * (big(2) // 1)^(b * k) for k in 0:(length(f) - 1)]
        ws = KernelWorkspace(Q, N)
        a = build!(ws, PadeKernel(m, n), f[1:(N + 1)])
        best = Inf
        for k in (max(o, -o - 1) + 1):N
            j = (k - 1 - o) ÷ 2
            e = build(PadeKernel(k - 1 - j, j), g[1:k])
            size = Float64(sum(abs, e.q[1:(e.n + 1)]))
            @test size <= PT.SPREAD * best
            best = size
            d = sum(e.q[i + 1] * g[k - i + 1] for i in 0:min(e.n, k))
            @test ws.record[k + 1] ≈ Float64(abs(d)) / size^2 rtol = 1.0e-12
        end
        @test a.defect == 0
        # The pivoted solves give the same record.
        ws = KernelWorkspace(Float64, N)
        build!(ws, PadeKernel(m, n), Float64.(f[1:(N + 1)]))
        PT._record!(ws, m, n)
        r = copy(ws.record)
        PT._solve_record!(ws, m, n, KernelTolerance(Float64))
        @test r[1:(N + 1)] ≈ ws.record[1:(N + 1)] rtol = 1.0e-6
    end
end

# 1/(1-t) + δ/(1-t/x) has a pole of residue about δ, seen by few entries only. An entry which misses it
# has a close pair instead, and its size exceeds that of the entry before.
# Closed forms, and one term of the jet below the threshold of the equations.
@testset "Faint terms" begin
    for δ in (1.0e-6, 1.0e-10), x in (1.5, -1.2, 1.1im)
        v = [1 + big(δ) * big(x)^-k for k in 0:30]
        a = build(PadeKernel(6, 6), (x isa Real ? Float64 : ComplexF64).(v[1:13]))
        e = errorprofile(a)
        X, E = Float64[], Float64[]
        for ρ in (0.2, 0.5, 0.8, 1.3), l in 0:23
            z = ρ * cispi((2l + 1) / 24)
            push!(X, abs(a(z) - (1 / (1 - big(z)) + δ / (1 - big(z) / x))))
            push!(E, e(z))
        end
        @test count(X .<= 10 .* E) >= 0.99 * length(X)
    end
    # The odd term is too small for the equations and belongs to the approximant nevertheless.
    u = zeros(31)
    u[1:3:31] .= [1 / Float64(factorial(k)) for k in 0:10]
    u[2] = 1.0e-14
    a = build(PadeKernel(15, 15), u)
    @test a.p[2] ≈ 1.0e-14 rtol = 1.0e-9
end

# E(λt) of f(t) is E(t) of f(λt), without rounding when λ is a power of two (scale covariance).
@testset "Binary covariance of the estimate" begin
    for T in (Float64, ComplexF64, BigFloat), λ in (big(2.0)^20, big(2.0)^-21)
        w = T <: Complex ? T(1, 2) / 2 : one(T)
        near = T[(k % 3 == 0 ? 1 : 1.0e-6) * w^k / (k + 1) for k in 0:30]
        steep = T[w^k / T(factorial(big(k))) for k in 0:30]
        for f in (near, steep), k in (TaylorKernel(), PadeKernel(6, 6), PadeKernel(15, 15))
            p = errorprofile(build(k, f))
            q = errorprofile(build(k, [f[i + 1] * T(λ)^i for i in 0:30]))
            z = T <: Complex ? 0.25 + 0.125im : 0.25
            @test p(z) == q(z / Float64(λ))
            @test radius_at(p, 1.0e-10) == radius_at(q, 1.0e-10) * λ
            @test (z in read_domain(p, 1.0e-10)) == (z / Float64(λ) in read_domain(q, 1.0e-10))
        end
    end
end

function half_period(C)
    z = big"1.36"
    for _ in 1:8
        u, v = wp_value(z, C)
        z -= v / (6u^2)
    end
    return z
end

# Close to a centre of symmetry most coefficients are small but not zero. Sizes of ε, ε², ... between the large
# ones once looked like the end of the series. ℘ is even about its half period. The tangent is odd about 0.
# Checked against Laurent duplication and exact closed forms.
@testset "Nearly symmetric centres" begin
    C = wp_coefficients()
    h = half_period(C)
    for T in (Float64, BigFloat), ε in (1.0e-3, 1.0e-6, 1.0e-9, 1.0e-12)
        c = h + big(ε)
        wp = LocalJet(T.(wp_jet(c, big(1.0), 30, C)), T(c), one(T))
        s, d = sin(big(ε)), cos(big(ε))
        # The series of s+dt+... and of its derivative.
        num = [(s, d, -s, -d)[k % 4 + 1] / factorial(big(k)) for k in 0:30]
        den = [(d, -s, -d, s)[k % 4 + 1] / factorial(big(k)) for k in 0:30]
        tangent = LocalJet(T.(quotient_series(num, den, 30)))
        for (jet, f, pole, tau) in (
                (wp, t -> first(wp_value(c + t, C)), h - ε, DoublePole()),
                (tangent, t -> tan(t + big(ε)), π / 2 - ε, SimplePole(-1)),
            )
            for k in (TaylorKernel(), PadeKernel(15, 15), TauKernel(tau))
                a = build(k, jet)
                D = read_domain(errorprofile(a), 1.0e-10)
                depth = radius_at(errorprofile(a), 1.0e-10, im)
                # The Taylor tail at this depth is 1e-10 for a double pole.
                @test depth > (k isa TaylorKernel ? 0.38 : 0.7) * pole
                inside = [z for ρ in 0.2:0.2:1.2 for z in ρ * pole .* cispi.((1:2:23) ./ 12) if z in D]
                @test length(inside) >= 12
                @test all(z -> abs(a(a.centre + z) - f(big(z))) <= 1.0e-9, inside)
            end
        end
    end
end

# Poles of the approximant line up along two cuts. Differences of table entries cancel there, their innovations do not.
# Exact closed forms.
@testset "Two cuts and an essential point" begin
    u, v, w = Complex{BigFloat}[1], Complex{BigFloat}[1], [exp(1 / big"1.2")]
    for k in 1:30
        push!(u, u[k] * (k - 1 - big(1) / 2) / k)
        push!(v, v[k] * (k - 1 - big(1) / 3) / k * (-im / big"1.1"))
        # y = exp(1/(c-t)) solves (c-t)²y′ = y.
        c = big"1.2"
        back = k > 1 ? (k - 2) * w[k - 1] : big(0.0)
        push!(w, (w[k] + 2c * (k - 1) * w[k] - back) / (k * c^2))
    end
    cuts(z) = sqrt(1 - z) + cbrt(big(1.0)) * exp(log(1 + im * z / big"1.1") / 3)
    for S in (Float64, BigFloat), (f, F) in ((Complex{S}.(u .+ v), cuts), (S.(w), z -> exp(1 / (big"1.2" - z))))
        a = build(PadeKernel(15, 15), f)
        e = errorprofile(a)
        X, E = Float64[], Float64[]
        for ρ in (0.25, 0.5, 0.75, 0.95, 1.25, 1.5), l in 0:23
            z = big(ρ) * cispi(big(2l + 1) / 24)
            # The slits run outward from 1 and 1.1i. Beyond them the approximant converges elsewhere.
            push!(X, abs(a(Complex{S}(z)) - F(z)))
            push!(E, e(Complex{S}(z)))
        end
        @test count(X .<= 10 .* E) >= 0.99 * length(X)
        # Innovations of the second fall by 2¹⁴ every second order. The line overshoots by up to one step.
        @test sort(E)[72] <= (F === cuts ? 100 : 2^10) * sort(X)[72]
    end
end

# Checked against a dense sweep of the pointwise estimate along the ray.
@testset "The connected read domain" begin
    C = wp_coefficients()
    u = [1.0]
    for k in 1:30
        push!(u, u[k] * (k - 1.5) / k)
    end
    rng = MersenneTwister(5)
    for f in (Float64.(wp_jet(big(1.0), big(1.0), 30, C)), u), tol in (1.0e-6, 1.0e-10)
        e = errorprofile(build(PadeKernel(15, 15), f))
        D = read_domain(e, tol)
        disc = radius_at(e, tol)
        R = [radius_at(e, tol, cispi(2l / 48)) for l in 0:47]
        @test 0.9 * minimum(R) <= disc <= minimum(R) * (1 + 1.0e-12)
        for _ in 1:24
            w = cispi(2rand(rng))
            r = radius_at(e, tol, w)
            sweep = range(0, 1.2r, 2401)
            k = findfirst(x -> e(x * w) > tol, sweep)
            @test k !== nothing && sweep[k - 1] <= r * (1 + 1.0e-12) && r <= sweep[k] * (1 + 1.0e-12)
            @test all(x -> x * r * w in D, (0.5, 0.99, 1 - 1.0e-9))
            @test !any(x -> x * r * w in D, (1 + 1.0e-9, 1.01, 1.2))
        end
        @test (@inferred in(0.7cispi(0.3), D)) isa Bool
        @inferred radius_at(e, tol, im)
        hits(D, z) = @allocated z in D
        hits(D, 1.0cispi(0.3))
        @test all(l -> iszero(hits(D, R[l + 1] * cispi(2l / 48))), 0:47)
    end
end

# The poles of tan are (k+1/2)π, and tan(0.1+t) has them at (k+1/2)π - 0.1.
@testset "Hints and claims" begin
    num = [sinpi(big(k) / 2 + big"0.1" / π) / factorial(big(k)) for k in 0:30]
    den = [cospi(big(k) / 2 + big"0.1" / π) / factorial(big(k)) for k in 0:30]
    f = Float64.(quotient_series(num, den, 30))
    for k in (PadeKernel(15, 15), TauKernel(SimplePole(-1)))
        poles = filter(p -> !p.spurious, singularities(build(k, f)))
        away(p) = abs(p.location - (round(real(p.location + 0.1) / π - 0.5) + 0.5) * π + 0.1)
        near = filter(p -> abs(p.location) < 2, poles)
        @test length(near) == 2 && all(p -> !p.extrapolated && !p.uncertain, near)
        @test all(p -> p.uncertain || p.extrapolated || p isa CutFeature || away(p) <= p.error, poles)
        # The poles lie on one ray. A row of poles is not a cut, unless the model cannot locate them.
        @test all(p -> !(p isa CutFeature) || p.extrapolated && abs(p.location) > 4, poles)
        # The estimate reaches neither the fifth pole nor beyond.
        far = filter(p -> abs(p.location) > 7, poles)
        @test !isempty(far) && all(p -> p.extrapolated, far)
    end
end

# A jet whose recurrence divides by a faint discrepancy makes the estimate solve every entry afresh.
# The allocation contract covers the rare branch.
@testset "Repaired record" begin
    ws = KernelWorkspace(Float64, 30)
    k = PadeKernel(15, 15)
    f = Float64.(wp_jet(half_period(wp_coefficients()) + big"1e-6", big(1.0), 30, wp_coefficients()))
    fill!(ws.sound, NaN)
    build!(ws, k, f)
    @test !isnan(ws.sound[1])
    spent(ws, k, f) = @allocated build!(ws, k, f)
    spent(ws, k, f)
    @test iszero(spent(ws, k, f))
end

# A share of covered points, and a summary for the estimate of [15/15] on circles.
function covered(f, F, depths; n = 12)
    a = build(PadeKernel(15, 15), f)
    e = errorprofile(a)
    S = real(eltype(f))
    points = [S(ρ) * cispi(S(2l + 1) / n) for ρ in depths for l in 0:(n - 1)]
    return count(z -> abs(a(z) - F(z)) <= 10e(z), points) / length(points)
end

# Entries of the table with a spurious pair must neither count as progress nor hide the residuals known before.
# Checked against the series of order 120 and exact closed forms.
@testset "Spurious pairs in the table" begin
    u = zeros(BigFloat, 121)
    u[1] = big"1e-6"
    for k in 0:118
        u[k + 3] = (6sum(u[j + 1] * u[k - j + 1] for j in 0:k) + (k == 1)) / ((k + 1) * (k + 2))
    end
    @test covered(u[1:31], z -> evalpoly(z, u), (0.3, 0.6, 0.9)) == 1
    c = big"1e-5"
    s = sincos(c)
    h = (sinh(c), cosh(c))
    den = [(h[2 - k % 2] + (s[2], -s[1], -s[2], s[1])[k % 4 + 1]) / factorial(big(k)) for k in 0:30]
    v = quotient_series([1; zeros(BigFloat, 30)], den, 30)
    @test covered(v, z -> 1 / (cosh(c + z) + cos(c + z)), (0.3, 0.6, 0.9, 1.2, 1.5)) >= 0.99
end

# A cut makes the Padé equations ill conditioned, so rounding of the jet decides.
@testset "Rounding along a cut" begin
    rng = MersenneTwister(4)
    points = [ρ * cispi((2l + 1) / 12) for ρ in 0.1:0.2:1.5 for l in 0:11]
    exact = [-log(1 - big(z)) for z in points]
    for _ in 1:40
        a = build(PadeKernel(15, 15), [k == 0 ? 0.0 : (1 + 2eps() * (2rand(rng) - 1)) / k for k in 0:30])
        e = errorprofile(a)
        @test count(i -> abs(a(points[i]) - exact[i]) <= 10e(points[i]), eachindex(points)) >= 0.99 * length(points)
    end
end

# Checked against a dense sweep of the pointwise estimate along the ray.
@testset "Spikes and dips along a ray" begin
    # Poles P with coefficients C and order l, tolerance, direction. The estimate rises above the tolerance
    # near a pole beside the ray, within one cell. In the last case it approaches the tolerance from below.
    cases = (
        ([0.3 + 1.09im, 1.21 + 0.36im], [-0.3 + 0.1im, -0.0007 - 0.0007im], 2, 20, 5.0e-6, 0.087),
        ([0.46 - 1.14im, 0.89 + 1.02im], [0.002 - 0.0001im, 0.1 - 0.2im], 2, 30, 3.0e-8, 0.263),
        ([-0.8 + 1.33im, 1.13im, -0.09 - 0.72im, 0.91 + 1.2im], [0.9 - 0.04im, -0.0007 - 0.006im, 0.8 - 0.4im, -0.009 + 0.009im], 1, 20, 2.0e-13, 0.928),
        ([-1.45 + 0.41im], [0.003 + 0.005im], 2, 20, 1.0e-13, 1.752),
        ([-0.99 - 0.03im], [-0.2 + 0.08im], 1, 20, 1.0e-12, 0.663),
    )
    for (P, C, l, N, tol, angle) in cases
        w = cispi(angle)
        f = [ComplexF64(sum(@. C * (l == 2 ? k + 1 : 1) * P^-(k + l)) + 0.3^k / factorial(big(k))) for k in 0:N]
        e = errorprofile(build(PadeKernel(N ÷ 2, N ÷ 2), f))
        D = read_domain(e, tol)
        r = radius_at(e, tol, w)
        sweep = range(0, 1.6r, 4001)
        k = findfirst(x -> e(x * w) > tol, sweep)
        @test sweep[k - 1] <= r * (1 + 1.0e-12) && r <= sweep[k] * (1 + 1.0e-12)
        @test all(x -> (x * w in D) == (x < r), sweep[2:10:end])
    end
end

# The tolerance lies just below a local maximum of the estimate, which the march must not step over. For tau
# rounding makes these humps, so the growth of the rounding terms decides.
# Checked against a dense sweep of the pointwise estimate along the ray.
@testset "Humps along a ray" begin
    rng = MersenneTwister(1)
    beyond, rays = 0, 0
    for _ in 1:300
        l = rand(rng, 1:2)
        P = [(0.5 + 1.2rand(rng)) * cispi(2rand(rng)) for _ in 1:rand(rng, 1:5)]
        f = ComplexF64[sum((l == 2 ? k + 1 : -1) * p^-(k + l) for p in P) for k in 0:30]
        for k in (PadeKernel(15, 15), TauKernel(l == 2 ? DoublePole() : SimplePole(1)))
            e, w = errorprofile(build(k, f)), cispi(2rand(rng))
            depths = 0.3:0.005:1.6
            E = [e(x * w) for x in depths]
            i = findfirst(i -> E[i - 1] < E[i] > E[i + 1], 2:(length(E) - 1))
            (i === nothing || e(0.0) > 0.98E[i + 1]) && continue
            rays += 1
            beyond += radius_at(e, 0.98E[i + 1], w) > depths[i + 1]
        end
    end
    @test rays > 50
    @test beyond == 0
end

# Two to six poles of the same order. A double pole which the table cannot resolve looks like a simple one, and
# rounding of the jet moves the far zeros of τ.
# The locations are exact.
@testset "Located poles are where they are said to be" begin
    rng = MersenneTwister(21)
    located, wrong = zeros(Int, 2), zeros(Int, 2)
    for _ in 1:120
        P = [(0.6 + rand(rng)) * cispi(2rand(rng)) for _ in 1:rand(rng, 2:6)]
        A, g = randn(rng, length(P)), rand(rng)
        for (i, k) in pairs((PadeKernel(15, 15), TauKernel(DoublePole())))
            f = [
                sum((i == 1 ? A[m] : 1) * (j + 1) * P[m]^-(j + 2) for m in eachindex(P)) +
                    (i == 1 ? g * 3.0^j / Float64(factorial(big(j))) : 0) for j in 0:30
            ]
            for p in singularities(build(k, f))
                PT._trusted(p) || continue
                located[i] += 1
                wrong[i] += minimum(abs, P .- p.location) > p.error
            end
        end
    end
    @test all(located .> 250)
    @test all(wrong .<= 0.01 .* located)
end

# Reproduced open defects in errorprofile / read_domain (recorded as @test_broken).
@testset "Open kernel tail and denoise defects" begin
    # Nearly symmetric jet with stride 6 > GAP = 5: bridge fits the weak lane and understates by ~3.6e9.
    let N = 35, ε = 1.0e-5
        f = [k % 6 == 0 ? 1.0 : (k % 6 == 1 ? ε : 0.0) for k in 0:N]
        a = build(TaylorKernel(), f)
        z = 0.7 * cispi(0.13)
        @test_broken abs(a(z) - (1 + ε * z) / (1 - z^6)) <= 10 * errorprofile(a)(z)
    end
    # Conjugate pole pair dipping near a node at the end of the jet: Taylor profile understates by ~248x.
    let θ = π / 100, N = 99
        f = [sin((k + 1) * θ) / sin(θ) for k in 0:N]
        a = build(TaylorKernel(), f)
        z = 0.99 * cis(θ)
        @test_broken abs(a(z) - inv(1 - 2 * cos(θ) * z + z^2)) <= 10 * errorprofile(a)(z)
    end
    # _denoise! zeroes a faint 1e-14 pole lane (<= 1024*eps), leaving tail = 0 and a false read inside read_domain.
    let N = 30
        f = [(iseven(k) ? 1.0 : 0.0) + (isodd(k) ? 1.0e-14 * 1.01^(k - 1) : 0.0) for k in 0:N]
        a = build(PadeKernel(15, 15), f)
        e = errorprofile(a)
        D = read_domain(e, 1.0e-10)
        z = 1 / 1.01 - 1.0e-9
        err = abs(a(z) - (inv(1 - z^2) + 1.0e-14 * z / (1 - (1.01 * z)^2)))
        @test_broken !(z in D) || err <= 1.0e-9
        @test_broken err <= 10 * e(z)
    end
end
