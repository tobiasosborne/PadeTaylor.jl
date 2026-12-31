# julia --project=. examples/moment_pade.jl
using PadeTaylor
λ = BigInt[8, 3, 3, 1, 1, 1] .// 17
moments = [sum(λ .^ k) for k in 1:6]
data = moment_problem(moments)
a = build(PadeKernel(2, 3), data)
println("Six exact power sums give the [2/3] Padé approximation.")
for x in unique(λ)
    z = -inv(x)
    q = a.q[1:a.n+1]
    @assert iszero(evalpoly(z, q))
    residue = evalpoly(z, a.p[1:a.m+1]) / evalpoly(z, (1:a.n) .* q[2:end])
    println("pole ", z, "  residue ", residue, "  copies in the input ", count(==(x), λ))
    @assert residue == count(==(x), λ)
end
