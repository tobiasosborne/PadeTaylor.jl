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

# Workspace ownership and the allocation contract on all hot paths.
@testset "Workspace and profile" begin
    for T in (Float64, ComplexF64)
        ws = KernelWorkspace(T, 30)
        v = T[inv(Float64(factorial(big(i)))) for i in 0:30]
        for k in (TaylorKernel(), PadeKernel(15, 15), TauKernel(DoublePole()), TauKernel(SimplePole(-1)))
            hot(ws, k, v, T(0.25))
            @test hot(ws, k, v, T(0.25)) == (0, 0, 0, 0, 0)
            a = build!(ws, k, v)
            p = errorprofile(a)
            @test issorted([radial_error(p, r) for r in (0.0, 0.5, 1.0, 2.0)])
            depth = radius_at(p, 1.0e-10)
            @test radial_error(p, depth) <= 1.0e-10 < radial_error(p, nextfloat(depth))
            @test radius_at(p, 1.0e-12) <= depth
            @test_throws PadeTaylor.KernelFailure radius_at(p, 0)
        end
    end
end

# Checked against Laurent duplication and high-precision polynomial evaluation.
@testset "Weierstrass circle and error estimates" begin
    C = wp_coefficients()
    v = Float64.(wp_jet(big(1.0), big(1.0), 30, C))
    c = 0.6
    close = build(TauKernel(DoublePole()), LocalJet(Float64.(wp_jet(big(c), big(c), 30, C)), c, c))
    @test radius(close).exponent ≈ -2 && !close.suspect
    for k in (TaylorKernel(), PadeKernel(15, 15), TauKernel(DoublePole()))
        a = build(k, LocalJet(v, 1.0, 1.0))
        r = radius(a)
        @test r.kind == PadeTaylor.Pole && abs(r.distance - 1) < r.uncertainty < 1.0e-3
        @test abs(r.exponent + 2) <= r.exponent_error < 1.0e-2
        if !(k isa TaylorKernel)
            pole = first(singularities(a))
            @test !pole.spurious && !pole.extrapolated && !pole.uncertain && pole.multiplicity == 2
            @test abs(pole.location) < (k isa TauKernel ? 1.0e-14 : 1.0e-10)
            @test abs(pole.location) <= pole.error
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
            e = errorprofile(a)(z - 1)
            push!(err, x)
            push!(estimate, e)
            bounded += x <= 10e
        end
        @test bounded >= ceil(Int, 0.99 * length(err))
        @test sort(estimate)[36] <= 100sort(err)[36]
    end
end

# At a complex centre the pole is at no representable t, and the nearest lattice
# point is not the only one in sight. The circle test above has t=-1 exactly.
# Checked against Laurent duplication at generic complex centres.
@testset "Weierstrass at generic centres" begin
    C = wp_coefficients()
    for c in (0.7 + 0.4im, 1.0 - 0.45im, 1.1 + 0.5im)
        R = abs(c)
        a = build(TauKernel(DoublePole()), LocalJet(ComplexF64.(wp_jet(big(c), big(R), 30, C)), c, R))
        for (ρ, tol) in ((1.0, 1.0e-13), (1.25, 1.0e-11)), i in 0:11
            z = c + R * ρ * cispi((2i + 1) / 12)
            w, y = a(z), first(wp_value(big(z), C))
            @test abs(w - y) <= tol * max(1, min(abs(w), abs(y)))
        end
        pole = argmin(p -> abs(p.location), singularities(a))
        @test pole.multiplicity == 2 && abs(pole.location) < 1.0e-14
    end
    # Here the neighbour [12/10] carries the truncation estimate.
    a = build(PadeKernel(11, 11), LocalJet(Float64.(wp_jet(big(0.6), big(0.6), 22, C)), 0.6, 0.6))
    e = errorprofile(a)
    covered = [
        abs(a(z) - first(wp_value(big(z), C))) <= 10e((z - 0.6) / 0.6)
            for l in 1:12 for z in (0.6 + 0.6 * l / 8 * cispi((2i + 1) / 12) for i in 0:11)
    ]
    @test count(covered) >= 0.99 * length(covered)
end

# Checked against high-precision evaluation of the same polynomials near a cut.
@testset "Cancellation near a slit" begin
    u = ones(31)
    for k in 1:30
        u[k + 1] = (k - 1.5) * u[k] / k
    end
    a = build(PadeKernel(15, 15), u)
    z = 0.8cispi(1 / 24)
    @test abs(a(z) - a(big(z))) < 4eps()
    @test abs(a(z) - sqrt(1 - big(z))) < 10errorprofile(a)(z)
    @test first(derivatives(a, z, Val(2))) ≈ a(z)
end

# A failed build must not reach the next one: the blocks of the elimination read past its last column.
@testset "A workspace with NaN left in it" begin
    v = [inv(Float64(factorial(big(i)))) for i in 0:26]
    for n in 4:13
        k = PadeKernel(n, n)
        ws = KernelWorkspace(Float64, 26)
        foreach(x -> fill!(x, NaN), (ws.columns, ws.witness, ws.p, ws.q, ws.data, ws.w, ws.spare, ws.sound, ws.reversed))
        a, b = build(k, v), build!(ws, k, v)
        @test (a.n, a.p[1:(a.m + 1)], a.q[1:(a.n + 1)]) == (b.n, b.p[1:(b.m + 1)], b.q[1:(b.n + 1)])
    end
end
