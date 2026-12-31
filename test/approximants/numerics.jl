function hot(ws, k, f, z)
    a = @inferred build!(ws, k, f)
    @inferred a(z)
    @inferred derivatives(a, z, Val(3))
    p = @inferred errorprofile(a)
    return (
        @allocated(build!(ws, k, f)), @allocated(a(z)), @allocated(derivatives(a, z, Val(3))),
        @allocated(p(abs(z))), @allocated(evaluation_error(a, z)),
    )
end

# oracle: law Workspace ownership and the allocation contract on all hot paths.
@testset "Workspace and profile" begin
    for T in (Float64, ComplexF64)
        ws = KernelWorkspace(T, 30)
        v = T[inv(Float64(factorial(big(i)))) for i in 0:30]
        for k in (TaylorKernel(), PadeKernel(15, 15), TauKernel(DoublePole()), TauKernel(SimplePole(-1)))
            hot(ws, k, v, T(0.25))
            @test hot(ws, k, v, T(0.25)) == (0, 0, 0, 0, 0)
            a = build!(ws, k, v)
            p = errorprofile(a)
            @test issorted(p.(0.0:0.05:2.0))
            depth = radius_at(p, 1.0e-10)
            @test p(depth) <= 1.0e-10 < p(nextfloat(depth))
            @test radius_at(p, 1.0e-12) <= depth
            @test_throws PadeTaylor.KernelFailure radius_at(p, 0)
        end
    end
end

# oracle: independent Laurent duplication and high-precision polynomial evaluation.
@testset "Weierstrass circle and honesty slice" begin
    C = wp_coefficients()
    v = Float64.(wp_jet(big(1.0), big(1.0), 30, C))
    for k in (TaylorKernel(), PadeKernel(15, 15), TauKernel(DoublePole()))
        a = build(k, LocalJet(v, 1.0, 1.0))
        r = radius(a)
        @test r.kind == PadeTaylor.Pole && abs(r.distance - 1) < r.uncertainty < 1.0e-3
        @test abs(r.exponent + 2) <= r.exponent_error < 1.0e-2
        if !(k isa TaylorKernel)
            pole = first(singularities(a))
            @test !pole.spurious && !pole.unresolved && pole.multiplicity == 2
            @test abs(pole.location) < (k isa TauKernel ? 1.0e-14 : 1.0e-10)
        end
        bounded = 0
        err, estimate = Float64[], Float64[]
        for ρ in (0.25, 0.5, 0.75, 1.0, 1.25, 1.5),i in 0:11
            z = 1 + ρ * cispi((2i + 1) / 12)
            y = first(wp_value(big(z), C))
            w = a(z)
            @test abs(w - a(big(z))) <= evaluation_error(a, z)
            x = abs(w - y)
            rel = x / max(1, min(abs(w), abs(y)))
            if k isa TauKernel && ρ in (1.0, 1.25)
                @test rel < (ρ == 1 ? 1.0e-13 : 1.0e-11)
            elseif k isa PadeKernel && ρ == 1
                @test rel < 1.0e-11
            end
            e = errorprofile(a)(ρ)
            push!(err, x)
            push!(estimate, e)
            bounded += x <= 10e
        end
        @test bounded >= ceil(Int, 0.99 * length(err))
        @test sort(estimate)[36] <= 100sort(err)[36]
    end
end

# oracle: independent High-precision evaluation of the same polynomials near a cut.
@testset "Cancellation near a slit" begin
    u = ones(31)
    for k in 1:30
        u[k + 1] = (k - 1.5) * u[k] / k
    end
    a = build(PadeKernel(15, 15), u)
    z = 0.8cispi(1 / 24)
    @test abs(a(z) - a(big(z))) < 4eps()
    @test abs(a(z) - sqrt(1 - big(z))) < 10errorprofile(a)(0.9)
    @test first(derivatives(a, z, Val(2))) ≈ a(z)
end
