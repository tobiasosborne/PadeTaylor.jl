# Tests of src/named.jl and src/airy_edge.jl.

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
