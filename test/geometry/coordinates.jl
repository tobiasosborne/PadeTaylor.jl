# Coordinates: maps, inverses, derivatives, and what they do to discs. In exact arithmetic.

module CoordinateTests

using PadeTaylor, Random, Test
using PadeTaylor: Root
using ..Families: Families, Q, q, disc

number(rng) = complex(q(rand(rng, -20:20) // rand(rng, 1:9)), q(rand(rng, -20:20) // rand(rng, 1:9)))
nonzero(rng) = (z = number(rng); iszero(z) ? nonzero(rng) : z)
affine(rng) = Affine(number(rng), rand(rng, Bool) ? nonzero(rng) : abs(real(nonzero(rng))) + 1 // 7)
"Affine maps and inversions composed at random; all are Möbius maps."
function coordinates(rng)
    k = rand(rng, 1:8)
    k == 1 && return affine(rng)
    k == 2 && return Inversion()
    k == 3 && return affine(rng) ∘ Inversion()
    k == 4 && return Inversion() ∘ affine(rng)
    k == 5 && return affine(rng) ∘ Inversion() ∘ affine(rng)
    k == 6 && return inv(affine(rng) ∘ Inversion())
    k == 7 && return affine(rng) ∘ affine(rng)
    return Inversion() ∘ affine(rng) ∘ Inversion()
end
"`φ(z)`, or `nothing` at a singular point."
value(φ, z) = try
    φ(z)
catch err
    err isa CoordinateSingularity || rethrow()
    nothing
end

@testset "Inverses and derivatives" begin
    rng = Xoshiro(1)
    for _ in 1:200
        φ, z, w = coordinates(rng), number(rng), number(rng)
        s, t = value(φ, z), value(φ, w)
        (s === nothing || t === nothing) && continue
        @test from_local(φ, s) == z && inv(φ)(s) == z
        # Möbius maps satisfy (φ(z) - φ(w))² = φ'(z) φ'(w) (z - w)².
        @test (s - t)^2 == local_derivative(φ, z) * local_derivative(φ, w) * (z - w)^2
        # That leaves the sign and a common factor; a difference quotient does not.
        h = q(1 // big(10)^12)
        u = value(φ, z + h)
        u === nothing || @test abs(ComplexF64((u - s) / h - local_derivative(φ, z))) <= 1.0e-6 * (1 + abs(ComplexF64(s)))^3
        @test abs2(φ(z)) ≈ depth(φ, z)^2
        ψ = affine(rng)
        @test (ψ ∘ φ)(z) == ψ(φ(z))
        @test local_derivative(ψ ∘ φ, z) == local_derivative(ψ, s) * local_derivative(φ, z)
    end
end

@testset "Preimages of discs, half planes and exteriors" begin
    rng = Xoshiro(2)
    kinds = Set{Any}()
    regions(rng) = (
        disc(number(rng), abs(real(nonzero(rng))) + 1 // 3), disc(3 + 4im, 25),
        HalfPlane(nonzero(rng), real(number(rng))), HalfPlane(nonzero(rng), q(0)),
        DiscExterior(number(rng), Root(q(rand(rng, 1:9)))), DiscExterior(q(1) + 0im, Root(q(1))),
    )
    for _ in 1:60, region in regions(rng)
        φ = coordinates(rng)
        S = preimage(φ, region)
        push!(kinds, (nameof(typeof(region)), nameof(typeof(S))))
        for _ in 1:8
            z = number(rng)
            t = value(φ, z)
            t === nothing || @test (z in S) == (t in region)
        end
    end
    @test length(kinds) == 9 # every kind of region from every other
end

@testset "Charts at infinity" begin
    φ = Affine(q(0), q(1 // 2)) ∘ Inversion()
    @test natural_domain(φ) == DiscExterior(q(0) + 0im, q(2)) || 3 in natural_domain(φ)
    @test !(2 in natural_domain(φ)) && !(0 in natural_domain(φ)) && 2 + 1 // 10^9 in natural_domain(φ)
    @test natural_domain(Affine(q(2) + 1im, q(3))) isa Disc && 5 + 1im - 1 // 10^9 in natural_domain(Affine(q(2) + 1im, q(3)))
    @test Inversion() ∘ Inversion() isa Affine
    @test_throws CoordinateSingularity to_local(Inversion(), 0.0)
    @test_throws CoordinateSingularity φ(q(0))
    @test_throws InvalidDomain Affine(0.0, 0.0)
    @test_throws InvalidDomain Affine(0.0, -1.0)
    @test_throws InvalidDomain Affine(big(10)^400, 1.0)
    @test_throws InvalidDomain Affine(0.0, big(10)^400)
    @test_throws InvalidDomain HalfPlane(1.0, big(10)^400)
    @test_throws InvalidDomain HalfPlane(big(10)^400, 1.0)
    @test !(Inf in HalfPlane(1.0, 0.0)) && !(NaN in HalfPlane(1.0, 0.0)) && !(complex(0.0, NaN) in HalfPlane(1.0, 0.0))
    # The depth of a chart competes with that of others: 1 at the edge, 0 at infinity.
    @test depth(φ, 2) == 1 && depth(φ, 1.0e300) < 1.0e-299
end

end # module
