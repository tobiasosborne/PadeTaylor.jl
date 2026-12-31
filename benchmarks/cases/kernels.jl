module KernelBenchmark

    include(joinpath(@__DIR__, "../../research/evidence/c3/performance.jl"))

    function read_case()
        f = Float64.(wp_jet(big(1.0), big(1.0), 30, wp_coefficients()))
        b, e = floor_costs()
        t, _, v = costs(KernelWorkspace(Float64, 30), PadeKernel(15, 15), f, ntuple(_ -> zeros(32), 4))
        println("  Padé build including profile ", fmt(t), " ns, arithmetic floor ", fmt(b), " ns, ratio ", fmt(t / b))
        return v, e
    end

end

report_benchmark("Padé [15/15] serial read, Float64", KernelBenchmark.read_case()..., 3.0)
