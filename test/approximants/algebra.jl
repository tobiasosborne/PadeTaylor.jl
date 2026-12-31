function quotient_series(p, q, n)
    v = zeros(eltype(p), n + 1)
    for k in 0:n
        v[k + 1] = k < length(p) ? p[k + 1] : zero(eltype(v))
        for j in 1:min(k, length(q) - 1)
            v[k + 1] -= q[j + 1] * v[k - j + 1]
        end
        v[k + 1] /= q[1]
    end
    return v
end

# oracle: exact Polynomial long division is independent of the convolution solver.
function gcd_degree(p, q)
    while !isempty(q)
        while length(p) >= length(q)
            j = length(p) - length(q)
            c = last(p) / last(q)
            for i in eachindex(q)
                p[i + j] -= c * q[i]
            end
            while !isempty(p) && iszero(last(p))
                pop!(p)
            end
        end
        p, q = q, p
    end
    return length(p) - 1
end

# oracle: law Frobenius contact, including defective indices and zero coefficients.
@testset "All table entries" begin
    ws = KernelWorkspace(Q, 10)
    for f in (Q[0, 0, 1, 2, -3, 0, 2, 1, -1, 2, 1], Q[1, 0, 1, 0, 2, 0, 6, 0, 24, 0, 120], zeros(Q, 11)),
            m in 0:10,n in 0:(10 - m)
        a = build!(ws, PadeKernel(m, n), f)
        p, q = a.p[1:(a.m + 1)], a.q[1:(a.n + 1)]
        @test a.m <= m && a.n <= n && isone(first(q))
        @test gcd_degree(copy(p), copy(q)) == 0
        @test quotient_series(p, q, m + n - a.defect) == f[1:(m + n + 1 - a.defect)]
        if a.defect > 0
            @test last(quotient_series(p, q, m + n + 1 - a.defect)) != f[m + n + 2 - a.defect]
        end
    end
    for d in 1:4, n in d:5, m in 0:5
        a = build!(ws, PadeKernel(m, n), Q[binomial(k + d - 1, k) for k in 0:10])
        @test a.m == 0 && a.n == d && a(Q(1 // 3)) == (Q(3 // 2))^d
    end
end

# oracle: exact τ=(1+t) and τ=1-t^2 with w(0)=0 respectively.
@testset "Density signs, scaling and physical derivatives" begin
    a = build(TauKernel(SimplePole(-3)), LocalJet(Q[-(-1)^k for k in 0:8], Q(4), Q(3)))
    @test a.q[1:10] == Q[1, 1, 0, 0, 0, 0, 0, 0, 0, 0]
    @test derivatives(a, Q(2), Val(4)) == (-3, 3, -6, 18)
    b = build(TauKernel(DoublePole()), LocalJet(Q[iseven(i) ? (i + 1) // 2 : 0 for i in 0:10], Q(-1), Q(2)))
    @test b.q[1:13] == Q[1, 0, -1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0]
    @test derivatives(b, Q(0), Val(3)) == (1 + 1 // 9, 2 - 2 // 27, 6 + 6 // 81)
    p = build(PadeKernel(2, 2), LocalJet(Q[1, 1, 1, 1, 1], Q(3), Q(2)))
    @test derivatives(p, Q(4), Val(5)) == (2, 2, 4, 12, 48)
    @test_throws PadeTaylor.KernelFailure p(Q(5))
    @test_throws ArgumentError build(PadeKernel(2, 2), Q[1, 2])
    @test_throws ArgumentError LocalJet(Q[1], 0, -1)
    @test_throws ArgumentError SimplePole(0)
    @test_throws PadeTaylor.KernelFailure build(TaylorKernel(), [Inf, 1.0])
    wrong = build(TauKernel(SimplePole(1)), ones(31))
    @test densitycheck(wrong) isa DensityMismatch
    @test_throws DensityMismatch wrong(1.25)
    @test densitycheck(build(TauKernel(SimplePole(-1)), ones(31))) isa PadeTaylor.DecayObserved
    @test densitycheck(build(TauKernel(DoublePole()), ones(31))) isa DensityMismatch
    # τ=1-t^3, E=1+2t. D³ log τ has order t^(3k-3) from -t^(3k)/k.
    u = zeros(Q, 13)
    u[1], u[2] = 1, 2
    for i in 1:5
        u[3i - 2] -= 3 * (3i - 1) * (3i - 2) // 4
    end
    k = TauKernel(LogDensity(Val(3), 2, (1, 2)))
    h = build(k, LocalJet(u, 1, 2))
    @test h.q[1:16] == Q[1, 0, 0, -1, zeros(Int, 12)...]
    @test derivatives(h, Q(1), Val(4)) == (-1 // 2, 1, 0, -45 // 4)
    @test_throws ArgumentError build!(KernelWorkspace(Q, 12), k, u)
    f = ClosedForm((sin, cos, x -> -sin(x)))
    @test derivatives(f, 1.0, Val(3)) == (sin(1.0), cos(1.0), -sin(1.0))
    @test f(1.0) == sin(1.0) && isinf(radius_at(errorprofile(f), 0))
end

# Compiling real, complex and exact instances together can exceed five seconds.
# Separate arithmetic would miss changes of dispatch between those fields.
# oracle: law Variable pullback f(λt), then rescale the physical coordinates and units.
@testset "Binary pullbacks" begin
    for T in (Q, Float64, ComplexF64)
        f = T[1, 3, 7, 5, 0, 2, 1, -2, 4, 0, 1, 1, -1]
        for k in (TaylorKernel(), PadeKernel(6, 6), TauKernel(DoublePole()), TauKernel(SimplePole(-2)))
            jet = LocalJet(f, T(1), real(T)(2))
            a = build(k, jet)
            λ = real(T)(8)
            b = build(k, LocalJet([f[i + 1] * λ^i for i in 0:12], jet.centre, λ * jet.scale))
            @test derivatives(a, T(5 // 4), Val(3)) == derivatives(b, T(5 // 4), Val(3))
            @test errorprofile(a)(0.25) == errorprofile(b)(0.25 / λ)
            @test b.q[1:(b.n + 1)] == [a.q[i + 1] * λ^i for i in 0:a.n]
            if !(k isa TaylorKernel) && T === Float64
                @test getproperty.(singularities(a), :location) == getproperty.(singularities(b), :location)
            end
        end
    end
end
