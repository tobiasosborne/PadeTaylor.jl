# Allocations of the kernels in BigFloat.
#
#     scripts/cap julia --project research/evidence/c1c2/bigfloat.jl
#
# A BigFloat lives on the heap, so each new value costs an object. The sums of
# products run in one accumulator through MPFR's fused multiply-add, so their
# count does not depend on the order. The generic loop allocates two per term.
using PadeTaylor
const PT = PadeTaylor

generic(a, b, k) = (s = a[1] * b[k + 1]; for j in 1:k; s = s + a[j + 1] * b[k - j + 1]; end; s)
a = [1 / big(k + 1) for k in 0:200]
c = a .+ im
count(f, v, k) = (f(v, v, k); @allocations f(v, v, k))
kernels = (
    "generic product" => generic, "mulcoeff" => PT.mulcoeff, "sqrcoeff" => (a, _, k) -> PT.sqrcoeff(a, k),
    "divcoeff" => (a, b, k) -> PT.divcoeff(a, b, a, k), "chaincoeff" => PT.chaincoeff,
    "sqrtcoeff" => (a, b, k) -> PT.sqrtcoeff(a, b, k), "powcoeff" => (a, b, k) -> PT.powcoeff(a, b, big(0.3), k),
)
println("allocations per coefficient at order 10, 50 and 200")
for (name, f) in kernels
    println(rpad(name, 18), "BigFloat ", [count(f, a, k) for k in (10, 50, 200)], "   Complex{BigFloat} ", [count(f, c, k) for k in (10, 50, 200)])
end
