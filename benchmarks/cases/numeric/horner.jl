struct Horner30
    coefficients::NTuple{31, Float64}
end

"""
Evaluate a degree-30 polynomial with Horner's rule. Each of the 30 stages must
consume the accumulator produced by the previous stage. For this sequential
algorithm the floor is 30 times the measured latency of a dependent Float64
multiply-add. Tuple access, loop control and call setup add overhead.
"""
@inline function (kernel::Horner30)(x)
    coefficients = kernel.coefficients
    acc = coefficients[31]
    @inbounds for index in 30:-1:1
        acc = muladd(x, acc, coefficients[index])
    end
    return acc
end

@inline dependent_muladd(x) = muladd(x, 0.99999, 0.000001)

BenchmarkCase("horner30", Horner30(ntuple(i -> inv(16.0 + i), 31)), dependent_muladd, 30, 0.125)
