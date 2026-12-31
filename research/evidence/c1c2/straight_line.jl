# What the recurrence of the Painlevé I jet costs without control flow.
#
#     scripts/cap julia --project=. research/evidence/c1c2/straight_line.jl
#
# U[k+2] = w[k] (Σ' U[j] U[k-j] + z[k]/12) for k = 0, …, 28, where Σ' is the sum
# folded in half, written out as scalar code for order 30.

using PadeTaylor
const PT = PadeTaylor

@generated function straight_line!(u, w, z, ::Val{n}) where {n}
    code = Expr(:block)
    entry(j) = :(@inbounds u[$(j + 1)])
    for k in 0:(n - 2)
        push!(code.args, iseven(k) ? :(s = 0.5 * $(entry(k ÷ 2)) * $(entry(k ÷ 2))) : :(s = 0.0))
        for j in ((k + 1) ÷ 2 - 1):-1:0 # the newest coefficient last
            push!(code.args, :(s = muladd($(entry(j)), $(entry(k - j)), s)))
        end
        k <= 1 && push!(code.args, :(s += z[$(k + 1)]))
        push!(code.args, :(@inbounds u[$(k + 3)] = s * w[$(k + 1)]))
    end
    push!(code.args, :(return nothing))
    return code
end

"The least time per call, in ns, over many short batches."
function best(f::F) where {F}
    t = typemax(UInt64)
    for _ in 1:50_000
        start = time_ns()
        for _ in 1:100
            f()
        end
        t = min(t, time_ns() - start)
    end
    return t / 100
end

function main()
    c, R, state = 0.3, 0.6, (0.7, -0.4)
    ws = JetWorkspace(ODE((z, u, du) -> 6u^2 + z; order = 2), Float64, 30)
    reference = collect(jet!(ws, c, state, R))
    u = zeros(31)
    u[1], u[2] = state[1], R * state[2]
    weights, z = [12R^2 / ((k + 1) * (k + 2)) for k in 0:28], (c / 12, R / 12)
    straight_line!(u, weights, z, Val(30))
    println("largest difference:   ", maximum(abs, u - reference))
    println("straight-line code:   ", best(() -> straight_line!(u, weights, z, Val(30))), " ns")
    w, tape = ws.buffers, ws.problem.rhs.tape
    p = PT.locate(w, tape, c, R)
    println("the recurrence, run!: ", best(() -> PT.run!(w, tape, PT.rates(w, PT.shape(tape), PT.outputs(tape), p))), " ns")
    println("the whole jet, jet!:  ", best(() -> jet!(ws, c, state, R)), " ns")
    return
end
main()
