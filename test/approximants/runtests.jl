module KernelTests
using Test, PadeTaylor
const Q = Rational{BigInt}

include("algebra.jl")
include("weierstrass.jl")

# oracle: exact rational pairs, including common factors, zeros and polynomials
@testset "Padé blocks" begin
    for T in (Q, Complex{Q})
        ws = KernelWorkspace(T, 8)
        phase = T <: Real ? one(T) : T(im)
        for (i, j, l, b, c) in ((0, 0, 0, 0, 1), (1, 1, 1, 1, 1), (0, -1, 1, 1, 0), (1, 0, 0, 0, -1), (1, 0, -1, 1, 0), (1, -1, 1, 0, 0))
            p = T[i, j * phase, l]
            q = T[1, b * phase, c]
            f = quotient_series(p, q, 9)
            μ = !iszero(l) ? 2 : !iszero(j) ? 1 : 0
            ν = !iszero(c) ? 2 : !iszero(b) ? 1 : 0
            for (m, n) in ((μ, ν), (4, ν), (μ, 4), (4, 4))
                a = build!(ws, PadeKernel(m, n), f)
                @test a.defect == 0 && a.q[1] == 1
                @test quotient_series(a.p[1:(a.m + 1)], a.q[1:(a.n + 1)], 9) == f
                @test a.m <= μ && a.n <= ν
                @test gcd_degree(a.p[1:(a.m + 1)], a.q[1:(a.n + 1)]) == 0
            end
        end
    end
    a = build(PadeKernel(0, 1), Q[0, 1])
    @test a.defect == 1 && a(0) == 0
end

include("diagnostics.jl")
include("numerics.jl")
include("directions.jl")
include("tails.jl")
end
