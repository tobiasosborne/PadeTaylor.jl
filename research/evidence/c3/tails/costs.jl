# Cost of the read domain in units of one read of the model, at tolerance 1e-10.
# Usage: scripts/cap julia --project=. research/evidence/c3/tails/costs.jl
using PadeTaylor
function cost(f, x...)
    f(x...)
    return minimum(1:60) do _
        t = time_ns()
        for _ in 1:40
            f(x...)
        end
        (time_ns() - t) / 40
    end
end
power(k, a) = [prod(((j - 1 - a) / j for j in 1:i); init = 1.0) for i in 0:k]
poles(P, C) = [ComplexF64(sum(c * (k + 1) * p^-(k + 2) for (p, c) in zip(P, C)) + 1 / factorial(big(k))) for k in 0:30]
four = poles([1.3cispi(0.2), 1.6cispi(1.1), 2.1cispi(1.6), 2.4cispi(0.7)], [1, 0.7, 1, 1])
include(joinpath(@__DIR__, "../../../../benchmarks/kernel_inputs.jl"))
println("jet kernel | read (ns) | disc (reads) | in: median and largest over 97 directions at the edge (reads)")
for (name, f) in (("wp", coefficients()), ("four_poles", four), ("cut", power(30, 0.5)), ("complex_cut", ComplexF64.(power(30, 0.5) .* cispi.((0:30) ./ 5))))
    for k in (TaylorKernel(), PadeKernel(15, 15), TauKernel(DoublePole()))
        k isa TauKernel && endswith(name, "cut") && continue
        a = build(k, f)
        e = errorprofile(a)
        D = read_domain(e, 1.0e-10)
        read = cost(a, 0.3 + 0.2im)
        edge = map(0:96) do l
            w = cispi(2l / 97)
            cost(in, 0.999999 * radius_at(e, 1.0e-10, w) * w, D) / read
        end
        println(join((name, nameof(typeof(k)), "|", round(read; digits = 1), "|", round(cost(radius_at, e, 1.0e-10) / read; digits = 1), "|", round(sort(edge)[49]; digits = 1), round(maximum(edge); digits = 1)), " "))
    end
end
