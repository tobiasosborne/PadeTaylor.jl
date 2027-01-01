# film/data/chart.bin: the package's own chart about 0 from the jet of the tritronquée there (film/data/taylor.json), in the format of plane.bin
#
#     scripts/cap julia --project=. film/chart.jl
using PadeTaylor, Printf
equation = ODE((z, u, p) -> 6u^2 - z; order=2)
text = read(joinpath(@__DIR__, "data", "taylor.json"), String)
jet = parse.(Float64, split(match(r"\[(.*)\]", text)[1], ","))
A = Atlas(equation, Germ(0.0im, ComplexF64.((jet[1], jet[2]))); tol=1e-6, kernel=PadeKernel(24, 24))
d, a = A.index.discs[1], A[A.ids[1]].approximant
v = Float32[1, real(d.center), imag(d.center), d.radius, real(a.centre), imag(a.centre), a.scale, a.m, a.n, 0, 0]
for c in (view(a.p, 1:(a.m + 1)), view(a.q, 1:(a.n + 1))), x in c
    push!(v, real(x), imag(x))
end
write(joinpath(@__DIR__, "data", "chart.bin"), v)
@printf("the chart about %s: Padé [%d/%d], read radius %.3f; %d poles, the first at %s\n", d.center, a.m, a.n, d.radius, length(poles(A)), first(poles(A)).location)
