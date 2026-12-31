"A degree-30 polynomial by Horner's rule."
struct Horner30
    coefficients::NTuple{31, Float64}
end

@inline function (kernel::Horner30)(x)
    coefficients = kernel.coefficients
    acc = coefficients[31]
    @inbounds for index in 30:-1:1
        acc = muladd(x, acc, coefficients[index])
    end
    return acc
end

work = Work(
    """
    Horner's rule is the task here. Its 30 multiply-adds each need the previous
    accumulator. Estrin's scheme has a shorter chain and more operations, so this is
    a floor for the rule and not for evaluating a polynomial.
    """;
    chain = (fma = 30,), total = (fma = 30,),
)
BenchmarkCase("horner30", Horner30(ntuple(i -> inv(16.0 + i), 31)), work, 0.125)
