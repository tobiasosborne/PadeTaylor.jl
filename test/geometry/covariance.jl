# No length scale and no preferred origin: answers move with the data.

module CovarianceTests

# Runs once: optimizing takes longer than it saves.
Base.Experimental.@compiler_options optimize = 0

using PadeTaylor, Random, Test
using PadeTaylor: Root
using ..Families: Families, Q, RootDisc, image, q, veiled

# oracle: law Lean: cover_similarity, gain_similarity, isOwner_similarity
@testset "z ↦ λz + μ with rational complex λ" begin
    n = 72
    bad = fill("", n)
    Threads.@threads for i in 1:n
        rng = Xoshiro(100 + i)
        k = mod1(i, 9)
        T, ds = Families.lattice(rng, k)
        number() = q(rand(rng, 1:99) // rand(rng, 1:99)) * Q(10)^rand(rng, -40:40)
        # A turned box is no box, so a box is only stretched.
        λ = k == 1 ? number() : complex(number(), rand(rng, (-1, 1)) * number())
        μ = complex(number(), -number())
        S, es = image(T, λ, μ), RootDisc[image(d, λ, μ) for d in ds]
        iscovered(veiled(T), ds) == iscovered(veiled(S), es) || (bad[i] = "cover")
        d = Families.disc(Families.latticepoint(rng, 4), rand(rng, 1:4))
        extends(Cover(veiled(T), ds), d) == extends(Cover(veiled(S), es), image(d, λ, μ)) || (bad[i] = "gain")
        a, b = DiscIndex(ds), DiscIndex(es)
        for _ in 1:5
            z = Families.latticepoint(rng, 5)
            containing(a, z) == containing(b, λ * z + μ) && tryowner(a, z) == tryowner(b, λ * z + μ) || (bad[i] = "owner")
            (z in T) == (λ * z + μ in S) || (bad[i] = "membership")
        end
    end
    @test filter(!isempty, bad) == String[]
end

"Everything the package says about a configuration, as numbers that can be compared bit by bit."
function profile(@nospecialize(T), ds, zs, s)
    a = coverage(veiled(T), ds)
    index = DiscIndex(ds)
    found = a isa Covered ? ComplexF64[] : vcat([a.witness.value / s], [p.value / s for r in a.arcs for p in (r.from, r.to)])
    return (
        a isa Covered, found, [something(tryowner(index, z), 0) for z in zs], [containing(index, z) for z in zs],
        [touching(index, d) for d in ds], [signeddistance(T, z) / s for z in zs],
        T isa Union{Segment, Polyline} ? Float64[] : [depth(T, z) for z in zs],
    )
end

# oracle: exact
@testset "Powers of two change no bit" begin
    n = 36
    same = trues(n)
    out = Vector{Bool}(undef, n)
    Threads.@threads for i in 1:n
        rng = Xoshiro(200 + i)
        T, ds = Families.generic(rng, mod1(i, 9))
        zs = [d.center + d.radius * Families.gauss(rng) / 2 for d in ds]
        here = profile(T, ds, zs, 1.0)
        # 2^498 is about 1e150; its square is still a Float64, its cube is not.
        out[i] = all((2.0^498, 2.0^-498)) do s
            isequal(profile(image(T, s, 0.0im), [image(d, s, 0.0im) for d in ds], s .* zs, s), here)
        end
    end
    @test all(out)
end

# oracle: exact
@testset "Scales of 1e150 and 1e-150" begin
    results = Vector{Bool}(undef, 27)
    Threads.@threads for i in 1:27
        rng = Xoshiro(300 + i)
        T, ds = Families.generic(rng, mod1(i, 9))
        results[i] = all((1.0e150, 1.0e-150)) do s
            S, es = image(T, s, 0.0im), [image(d, s, 0.0im) for d in ds]
            iscovered(veiled(S), es) == iscovered(veiled(Families.exactly(S)), Families.exactly.(es))
        end
    end
    @test all(results)
end

end # module
