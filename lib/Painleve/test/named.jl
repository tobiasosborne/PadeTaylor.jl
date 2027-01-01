# Tests of src/named.jl and src/airy_edge.jl.

import Nemo

@testset "The tritronquée by name" begin
    A = pi_tritronquee()
    @test iscovered(cover!(A, Box(-6.0, 1.0, -3.0, 3.0)))
    ps = sort(filter(p -> abs(imag(p.location)) < 1e-6, poles(A)); by = p -> -real(p.location))
    # The first pole, from Joshi and Kitaev
    @test real(ps[1].location) ≈ -2.3841687695688166 atol = 1e-13
end

@testset "Solutions of Painlevé II from their Airy tails" begin
    # Hastings–McLeod at the origin (Prähofer and Spohn)
    A = pii_airy(1)
    @test iscovered(cover!(A, Segment(center(A[1]), complex(-2.0))))
    @test A(0.0) ≈ 0.367061551548078427747792113175610961512 atol = 1e-12
    A = airy_edge(0)
    @test iscovered(cover!(A, Segment(center(A[1]), complex(-10.0))))
    @test maximum(p -> abs(abs(p.residue) - 1), poles(A)) < 1e-10
end

@testset "Hastings–McLeod and Ablowitz–Segur in the plane" begin
    A = hastings_mcleod()
    @test iscovered(cover!(A, Box(-9.0, 9.0, -9.0, 9.0)))
    @test abs(A(0.0) - 0.367061551548078427747792113175610961512) <= error_at(A, 0.0) < 1e-12
    @test all(d -> d.matches, defects(A))
    # No poles on the line or outside π/3 < |arg x| < 2π/3, and the symmetry of a real solution
    ps = poles(A)
    @test length(ps) > 20 && all(p -> 1 / 3 < abs(angle(p.location)) / π < 2 / 3, ps)
    @test all(z -> abs(A(conj(z)) - conj(A(z))) <= error_at(A, z) + error_at(A, conj(z)), (3.0 + 2im, -7.5 + 1im, 1.0 + 4im))
    # On both sides the series of the two conditions answer out to infinity.
    @test abs(A(-1e4) - sqrt(5e3)) < 1e-9 && abs(A(50.0)) < 1e-12
    @test_throws ArgumentError ablowitz_segur(1)
    B = ablowitz_segur(0.5)
    @test iscovered(cover!(B, Box(-9.0, 9.0, -9.0, 9.0)))
    @test all(d -> d.matches, defects(B)) && all(p -> abs(imag(p.location)) > 0.5, poles(B))
    # k = 1/2 and -1/2 are mirror images.
    C = ablowitz_segur(-0.5)
    cover!(C, Box(-4.0, 4.0, -4.0, 4.0))
    @test all(z -> abs(B(z) + C(z)) <= error_at(B, z) + error_at(C, z), (-3.5 + 0im, 1.0 + 2im, -2.0 - 3im))
end

@testset "A tronquée of Painlevé I" begin
    s = 0.3 + 0.5im
    A = pi_tronquee(s)
    @test iscovered(cover!(A, Box(-8.0, 8.0, -8.0, 8.0)))
    @test all(d -> d.matches, defects(A))
    ps = poles(A)
    @test length(ps) > 20 && all(p -> abs(angle(p.location)) > 2π / 5, ps)
    @test all(z -> abs(A(conj(z)) - conj(A(z))) <= error_at(A, z) + error_at(A, conj(z)), (2.0 + 2im, 5.0 + 1im))
    # Its Stokes multipliers, from germs in the pole field. `stokes` is for u″ = 6u² + z.
    for z in (-5.0 + 1im, 1.0 - 6im)
        g = germ_at(A.problem, argmin(c -> c.domain isa Disc ? abs(center(c) - z) : Inf, A.charts), z)
        u, v = map(x -> complex(big(real(x)), big(imag(x))), g.state)
        d = stokes(PI(), -big(z), (u, -v); bits = 128)
        @test all(((k, x),) -> abs(ComplexF64(BigFloat(Nemo.midpoint(real(d[k]))), BigFloat(Nemo.midpoint(imag(d[k])))) - x) < 1e-15, ((1, 0), (5, s)))
    end
end

@testset "The list of names" begin
    t = named_solutions()
    # Every name on the list exists, is exported and has a docstring.
    for (call, _, _) in t
        name = Symbol(first(split(call, "(")))
        @test name in names(Painleve) && haskey(Base.Docs.meta(Painleve), Base.Docs.Binding(Painleve, name))
    end
    @test occursin("hastings_mcleod()", sprint(show, MIME("text/plain"), t))
end

@testset "Pole curves of the Airy edge" begin
    setprecision(BigFloat, 320) do
        curves = airy_edge_curves(-1, 1, 2; nodes = 16, tol = 1e-12)
        E = big(1) / 3
        ps = airy_edge_poles(E, 2)
        for (c, p) in zip(curves, ps)
            @test p.error < 1e-40 && abs(imag(p.location)) <= p.error
            @test abs(c(E) - real(p.location)) <= error_at(c, E) < 1e-9
        end
        # Far down, where the solution stays with Hastings–McLeod for long
        @test real(only(airy_edge_poles(-32, 1)).location) ≈ -11.3242338905 atol = 1e-9
    end
end

# A spurious pole of the first Padé approximant, next to the germ, stopped growth at each of these in Float64.
@testset "The Airy edge in Float64 at E = $E" for E in (-1.5, 3.5, 6.25)
    ps = airy_edge_poles(E, 60; T = Float64)
    exact = setprecision(() -> airy_edge_poles(E, 60), BigFloat, 320)
    @test length(ps) == 60 && issorted(ps; by = p -> -real(p.location))
    @test all(((p, q),) -> abs(p.location - q.location) <= p.error + q.error && p.error < 1e-11, zip(ps, exact))
end
