# Integer weights beyond `Int64`, and exponents beyond those of the number type.
module JetRange

# Glue code runs once, so it is interpreted and not compiled.
Base.Experimental.@compiler_options compile = min optimize = 0 infer = false

using PadeTaylor, Test
using ..Numbers

const Q = Rational{BigInt}
both(f; order) = (ODE(f; order), ODE(Opaque(f); order))

# oracle: exact closed forms. (k+1)⋯(k+d) exceeds an `Int64` from d = 21, and from k = 63 for d = 10
@testset "Integer weights" begin
    for d in (1, 2, 20, 21, 22, 30), p in both((z, u...) -> 1; order = d)
        @test jet(p, Q(0), ntuple(_ -> Q(0), d), Q(1), d + 2) == Series([k == d ? 1 // factorial(big(d)) : Q(0) for k in 0:(d + 2)])
    end
    exponential(n) = Series([1 // factorial(big(k)) for k in 0:n])
    for d in (1, 10, 21, 30)
        tape, opaque = both((z, u...) -> u[1]; order = d)
        @test jet(tape, Q(0), ntuple(_ -> Q(1), d), Q(1), 200) == exponential(200)
        @test jet(opaque, Q(0), ntuple(_ -> Q(1), d), Q(1), 40) == exponential(40)
        # the Taylor coefficients of the state, and the last derivative as an argument
        @test jet(tape, Q(0), TaylorState(ntuple(j -> 1 // factorial(big(j - 1)), d)), Q(1), 40) == exponential(40)
        @test jet(ODE((z, u...) -> u[end]; order = d), Q(0), ntuple(_ -> Q(1), d), Q(1), 40) == exponential(40)
    end
    @test jet(ODE((z, u) -> exp(z); order = 1), Q(0), Q(1), Q(1), 200) == exponential(200)
    for r in (2^40 + 1 // 3, -2^62 + 1 // 2, 2^62, typemax(Int), typemin(Int)), p in both((z, u) -> (1 + z)^r; order = 1)
        @test jet(p, Q(0), Q(0), Q(1), 30) == Series([k == 0 ? Q(0) : binom(Q(r), k - 1) / k for k in 0:30])
    end
    # the same weights in floating point
    @test jet(ODE((z, u...) -> 1; order = 30), 0.0, ntuple(_ -> 0.0, 30), 1.0, 30)[30] ≈ 1 / factorial(big(30))
end

# oracle: exact powers of two, whose exponents add up to a small number and pass far outside the range
@testset "Results in range, steps out of range: $T" for T in (Float64, ComplexF64, Float32, Float16)
    for (e, n) in ((1, 64), (1, 512), (1, 10^4), (-1, 10^4), (7, 1500), (-9, 1111), (1, 1 << 41), (-1, 1 << 41))
        u, v = T(2)^e, T(2)^-e
        power(a, b) = a^n * b^(n - 1)
        for p in both((z, a, b) -> power(a, b); order = 2)
            @test jet(p, zero(T), (u, v), 1.0f0, 2) == Series([u, v, u / 2])
        end
        for f in ((z, a) -> (power(a[1], a[2]), 0), Opaque((z, a) -> (power(a[1], a[2]), 0)))
            U = jet(System(f, 2), zero(T), (u, v), 1.0f0, 1)
            @test U[1] == Series([u, u]) && U[2] == Series([v, 0])
        end
    end
end

# oracle: exact the scaling u ↦ a u, z ↦ z a^{-63} of u′ = u⁶⁴, and independent 256-bit arithmetic
@testset "Degree 64 to order 60" begin
    for p in both((z, u) -> u^64; order = 1)
        U = jet(p, 0.0, 1.0, 1 / 128, 60)
        wide = jet(p, big(0.0), big(1.0), big(1) / 128, 60)
        @test all(k -> isapprox(U[k], wide[k]; rtol = 1.0e-12), 0:60)
        for j in (-7, 7) # scales near 1e∓133
            @test jet(p, 0.0, 2.0^j, 2.0^(-63j) / 128, 60) == Series([2.0^j * U[k] for k in 0:60])
        end
        for R in (1.0e150, 1.0e-150) # u = a(1 - 63 a⁶³ z)^(-1/63) with a⁶³ = 1/(63 R)
            a = Float64((big(63) * R)^(-big(1) / 63))
            V, W = jet(p, 0.0, a, R, 60), jet(p, big(0.0), big(a), big(R), 60)
            @test all(k -> isapprox(V[k], W[k]; rtol = 1.0e-12), 0:60)
        end
    end
end

# oracle: exact the largest exponent of a `BigFloat` is about 2^62
@testset "Out of the range of BigFloat" begin
    for p in both((z, a, b) -> a^(1 << 62) * b^((1 << 62) - 1); order = 2)
        @test_throws AnalysisError jet(p, 0.0, (4.0, 0.25), 1.0, 2)
    end
end

end
