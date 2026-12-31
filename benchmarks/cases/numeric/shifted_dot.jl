"The sum of `(left[i] + shift) * right[i]` over 1024 terms."
struct ShiftedDot
    left::Vector{Float64}
    right::Vector{Float64}
end

@inline function (kernel::ShiftedDot)(shift)
    acc = 0.0
    @inbounds @simd for index in eachindex(kernel.left, kernel.right)
        acc = muladd(kernel.left[index] + shift, kernel.right[index], acc)
    end
    return acc
end

work = Work(
    """
    Every term needs its own addition and multiplication, and the terms have to be
    summed. A multiply-add does the last two in one operation, which leaves 1024 of
    each kind. The result waits for one addition, one multiply-add, and a summation
    tree of depth log2(1024) = 10. Loads are not counted.
    """;
    chain = (add = 11, fma = 1), total = (add = 1024, fma = 1024),
)
BenchmarkCase("shifted_dot1024", ShiftedDot(fill(0.125, 1024), fill(inv(2048.0), 1024)), work, 0.125)
