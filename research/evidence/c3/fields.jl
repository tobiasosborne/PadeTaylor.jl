using PadeTaylor

# oracle: law. Scale the base and value units together. Binary64 must
# agree even on signed zeros. Root locations use floating arithmetic
# in every coefficient field.
function units(T, k)
    S = real(T)
    v = T.(1:17)
    j = LocalJet(v, one(T), one(S))
    a = build(k, j)
    x = T(5 // 4)
    h = derivatives(a, x, Val(3))
    for λ in (S(1 // 16), S(16))
        b = build(k, LocalJet(v ./ λ^2, λ * j.centre, λ * j.scale))
        g = derivatives(b, x * λ, Val(3))
        @assert isequal(h, ntuple(i -> g[i] * λ^(i + 1), Val(3)))
        @assert isequal(errorprofile(a)(1 // 4), λ^2 * errorprofile(b)(1 // 4))
        if !(k isa TaylorKernel)
            p, q = first(singularities(a)), first(singularities(b))
            @assert isequal(λ * p.location, q.location)
            @assert p.multiplicity == q.multiplicity == 2
        end
    end
    return
end

# oracle: exact. τ=1-t^3, E=1+2t, R=2, κ=2. At z=1 the
# first nonconstant contribution from D³ log τ is -15t^3.
function density(T)
    u = zeros(T, 13)
    u[1], u[2] = 1, 2
    for i in 1:5
        u[3i - 2] -= 3 * (3i - 1) * (3i - 2) // 4
    end
    k = TauKernel(LogDensity(Val(3), 2, (1, 2)))
    ws = KernelWorkspace(T, 13)
    j = LocalJet(u, one(T), real(T)(2))
    a = build!(ws, k, j)
    @assert derivatives(a, T(1), Val(4)) == (-1 // 2, 1, 0, -45 // 4)
    poles = singularities(a)
    @assert length(poles) == 3 && all(p -> p.multiplicity == 3 && p.leading == 4, poles)
    @assert sum(x -> x.multiplicity, functionzeros(a)) == 10
    evaluation_error(a, T(1))
    return if isbitstype(T)
        @assert iszero(@allocated build!(ws, k, j))
        @assert iszero(@allocated derivatives(a, T(1), Val(4)))
        @assert iszero(@allocated evaluation_error(a, T(1)))
    end
end

function check()
    Q = Rational{BigInt}
    for T in (Float64, ComplexF64, BigFloat, Complex{BigFloat}, Q, Complex{Q})
        for k in (TaylorKernel(), PadeKernel(8, 8), TauKernel(DoublePole()))
            units(T, k)
        end
        density(T)
        println(T, " two binary unit changes × three kernels and third log derivative passed")
    end
    return
end
setprecision(check, 256)
