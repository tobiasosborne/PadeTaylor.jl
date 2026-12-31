using Test, PadeTaylor
const Q = Rational{BigInt}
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
# oracle: exact rational pairs, including common factors, zeros and polynomials
@testset "Padé blocks" begin
    for T in (Q, Complex{Q})
        ws = KernelWorkspace(T, 8)
        phase = T <: Real ? one(T) : T(im)
        for i in -1:1, j in -1:1, l in -1:1, b in -1:1, c in -1:1
            p = T[i, j * phase, l]
            q = T[1, b * phase, c]
            f = quotient_series(p, q, 9)
            μ = !iszero(l) ? 2 : !iszero(j) ? 1 : 0
            ν = !iszero(c) ? 2 : !iszero(b) ? 1 : 0
            for m in μ:4, n in ν:4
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
