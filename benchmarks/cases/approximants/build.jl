include(joinpath(@__DIR__, "../../kernel_inputs.jl"))

struct Build15
    ws::KernelWorkspace{Float64, Float64}
    input::Vector{Float64}
    f::Vector{Float64}
end

@inline function (c::Build15)(x)
    a = build!(c.ws, PadeKernel(15, 15), translated!(c.f, c.input, x))
    return a.p[1] + a.q[16]
end

BenchmarkCase("pade_build15", Build15(KernelWorkspace(Float64, 30), coefficients(), zeros(31)), normal_work(), 1.0)
