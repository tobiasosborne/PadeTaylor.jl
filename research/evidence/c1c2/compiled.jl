# Code compiled for an equation, on every equation of the suite: it allocates
# nothing and gives the bits of the walk over the list of operations. The suite
# does this for four equations only, because each takes seconds to compile.
#
#     scripts/cap julia --project=. research/evidence/c1c2/compiled.jl

using PadeTaylor
include("../../../test/jets/equations.jl")
using .Equations

bytes(ws, z, state, R) = @allocated jet!(ws, z, state, R)

for T in (Float64, ComplexF64), c in cases
    germ = T(c.centre), map(T, Tuple(c.state))
    for n in (5, 30, 60)
        ws = JetWorkspace(problem(c), T, n)
        bytes(ws, germ..., 0.25)
        allocated = bytes(ws, germ..., 0.25)
        same = all(map((a, b) -> all(a[k] === b[k] for k in 0:n), rows(jet!(ws, germ..., 0.25)), rows(jet(problem(c), germ..., 0.25, n))))
        println(rpad(c.name, 18), rpad(T, 12), "order ", lpad(n, 2), "  bytes ", allocated, "  same bits ", same)
        allocated == 0 && same || error("not met")
    end
end
