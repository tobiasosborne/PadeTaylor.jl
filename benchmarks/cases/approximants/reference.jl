include(joinpath(@__DIR__, "../../kernel_inputs.jl"))

struct Bare15
    A::Matrix{Float64}
    input::Vector{Float64}
    f::Vector{Float64}
    p::Vector{Float64}
    q::Vector{Float64}
end

@inline (c::Bare15)(x) = bare!(c.A, c.p, c.q, translated!(c.f, c.input, x))
kernel = Bare15(zeros(16, 15), coefficients(), zeros(31), zeros(16), zeros(16))
kernel(1.0)
@assert maximum(i -> abs(sum(kernel.q[l + 1] * kernel.f[i - l + 1] for l in 0:15)), 16:30) < 16eps() * maximum(abs, kernel.f) * sum(abs, kernel.q)
BenchmarkCase("pade_lu15", kernel, normal_work(), 1.0)
