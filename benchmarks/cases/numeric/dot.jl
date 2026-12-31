struct Dot64
    left::Vector{Float64}
    right::Vector{Float64}
end

"""
Accumulate a 64-term dot product starting with a scalar seed. Each of the 64
multiply-adds consumes the preceding accumulator, with reassociation disabled.
The floor is 64 times the calibrated dependent Float64 multiply-add latency.
Vector loads and loop control are extra work.
"""
@inline function (kernel::Dot64)(seed)
    acc = seed
    @inbounds for index in eachindex(kernel.left, kernel.right)
        acc = muladd(kernel.left[index], kernel.right[index], acc)
    end
    return acc
end

@inline dot_muladd(x) = muladd(x, 0.99999, 0.000001)

BenchmarkCase("dot64", Dot64(fill(0.125, 64), fill(0.0625, 64)), dot_muladd, 64, 0.125)
