using PadeTaylor
include(joinpath(@__DIR__, "../research/evidence/c3/performance.jl"))

function coefficients()
    return Float64.(wp_jet(big(1.0), big(1.0), 30, wp_coefficients()))
end

# Feed the previous result back through a small translation of the jet
# along its derivative. Both implementations see the same family of
# well-conditioned normal entries. Input preparation is outside the floor.
@inline function translated!(f, u, seed)
    x = seed * eps(Float64)
    @inbounds for i in 1:30
        f[i] = muladd(i * x, u[i + 1], u[i])
    end
    f[31] = u[31] * (1 + x)
    return f
end

function normal_work()
    return Work(
        """
        Use the cheapest stable normal-entry reference in the comparison,
        a single pivoted solve with one right-hand side. With d rows left
        below a pivot there are d divisions and d(d+1) fused updates.
        Back substitution adds 15 divisions and sum(1:14) fused updates.
        Numerator convolution adds sum(1:15) fused updates with q₀=1.
        The diagonal path has 14 division/update pairs, then the final
        division and 14 successive back-substitution update/division pairs.
        The numerator waits for one final product with q₁. Count no swaps,
        loads, jet preparation, profiles or extra right-hand sides. This is
        an arithmetic floor relative to pivoted elimination, not a proof
        of complexity for arbitrary structured algorithms.
        """;
        chain = (div = 29, fma = 29), total = (div = 120, fma = 1345)
    )
end
