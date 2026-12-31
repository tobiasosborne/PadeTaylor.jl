include(joinpath(@__DIR__, "../../kernel_inputs.jl"))

struct Read15{A}
    model::A
end
@inline (c::Read15)(x) = c.model(x / 8)
work = Work(
    """
    Two independent degree-15 Horner chains need 30 fused multiply-adds.
    The longer chain has 15, after which the quotient needs one division.
    Neither the feedback scaling nor the local coordinate is charged.
    """;
    chain = (fma = 15, div = 1), total = (fma = 30, div = 1)
)
BenchmarkCase("pade_read15", Read15(build(PadeKernel(15, 15), coefficients())), work, 1.0)
