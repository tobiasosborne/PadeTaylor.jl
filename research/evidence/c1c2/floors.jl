# Where the time of the order-30 jet of Painlevé I in Float64 goes.
#
#     scripts/cap julia --project=. research/evidence/c1c2/floors.jl
#
# The floor that the gate enforces is derived in `benchmarks/cases/jets/painleve1.jl`.
# This script is a diagnosis. It prints weaker bounds and one stronger number,
# which is not a bound for the problem but for this implementation: its critical
# path. The jet is run on numbers that carry the time at which they become
# available, where every operation finishes one latency after its last operand.
#
# The cycle counts assume two fused operations, two loads and one store per cycle
# (Zen 2). The clock comes from the measured latency of a sum, 3 cycles there.

module JetBenchmark

    using PadeTaylor
    const PT = PadeTaylor

    # Batches of about 10 µs over about a second: short enough to fall between
    # interruptions by other processes, long enough for the clock.
    "The least time per call, in ns, over many short batches."
    function best(f::F; batch = 50, repeats = 100_000) where {F}
        t = typemax(UInt64)
        for _ in 1:repeats
            start = time_ns()
            for _ in 1:batch
                f()
            end
            t = min(t, time_ns() - start)
        end
        return t / batch
    end

    # Latency of x ← op(x): a chain that the compiler cannot shorten.
    function chain(op::F, x::Float64, y::Float64) where {F}
        for _ in 1:1000
            x = op(x, y)
        end
        return x
    end
    const SINK = Ref(1.0)
    const UNIT = Ref(1.0) # read at run time, so that the compiler does not know it is one
    latency(op::F) where {F} = best(() -> (SINK[] = chain(op, SINK[], UNIT[])); batch = 1, repeats = 20_000) / 1000

    const FMA = latency((x, y) -> muladd(x, y, 0.25))
    const ADD = latency((x, y) -> x + y)
    const MUL = latency((x, y) -> x * y)

    "A number that knows only when it is ready."
    struct Ready <: Number
        ns::Float64
    end
    Ready(x::Ready) = x
    Base.:+(a::Ready, b::Ready) = Ready(max(a.ns, b.ns) + ADD)
    Base.:*(a::Ready, b::Ready) = Ready(max(a.ns, b.ns) + MUL)
    Base.muladd(a::Ready, b::Ready, c::Ready) = Ready(max(a.ns, b.ns, c.ns) + FMA)
    Base.:/(a::Ready, ::Ready) = a # only in weights, which are ready beforehand
    Base.:/(a::Ready, ::Integer) = a
    Base.inv(a::Ready) = a
    Base.iszero(::Ready) = false
    Base.zero(::Type{Ready}) = Ready(0.0)
    Base.one(::Type{Ready}) = Ready(0.0)
    Base.zero(::Ready) = Ready(0.0)
    Base.one(::Ready) = Ready(0.0)
    Base.convert(::Type{Ready}, ::Real) = Ready(0.0)
    Base.promote_rule(::Type{Ready}, ::Type{<:Real}) = Ready
    Base.:*(::Integer, b::Ready) = Ready(b.ns + MUL)
    # The summation order of machine numbers.
    function PT.conv(a::AbstractVector{Ready}, i::Int, b::AbstractVector{Ready}, j::Int, n::Int)
        n == 1 && return a[i] * b[j]
        s = n > 2 ? PT.machine_sum(a, i + 1, b, j - 1, n - 2) : Ready(0.0)
        return muladd(a[i], b[j], muladd(a[i + n - 1], b[j - n + 1], s))
    end

    const painleve1 = ODE((z, u, du) -> 6u^2 + z; order = 2)

    function critical_path(n)
        ws = JetWorkspace(painleve1, Ready, n)
        ws.checked[] = true # a clock has no values to compare
        return maximum(x -> x.ns, jet!(ws, 0, (0, 1), 1))
    end

    function measured(n)
        ws = JetWorkspace(painleve1, Float64, n)
        jet!(ws, 0.3, (0.7, -0.4), 0.6)
        return best(() -> jet!(ws, 0.3, (0.7, -0.4), 0.6))
    end

end

using PadeTaylor
const PT = PadeTaylor
const JB = JetBenchmark
const cycle = JB.ADD / 3
const c = PT.jet_cost(JB.painleve1, 30)
fused = c.products + c.scalings # every sum rides on a product
loads = sum(2 * (k ÷ 2 + 1) for k in 1:28) # two operands per product of the square
measured = JB.measured(30)
println("latencies in ns: fused ", JB.FMA, ", sum ", JB.ADD, ", product ", JB.MUL)
println("operations of orders 1 to 28: ", c)
println("measured: ", measured, " ns")
for (name, cycles) in (
        "arithmetic, 4 lanes" => fused / 8, "loads of the square, 4 lanes" => loads / 8,
        "arithmetic, scalar" => fused / 2, "loads of the square, scalar" => loads / 2,
        "critical path of the code" => JB.critical_path(30) / cycle,
    )
    println(rpad(name, 32), lpad(round(cycles; digits = 1), 8), " cycles ", lpad(round(cycles * cycle; digits = 1), 7), " ns   measured / this = ", round(measured / (cycles * cycle); digits = 2))
end

# The parts of the jet, each timed alone.
const ws = JetWorkspace(JB.painleve1, Float64, 30)
const w = ws.buffers
const tape = JB.painleve1.rhs.tape
const state = (0.7, -0.4)
jet!(ws, 0.3, state, 0.6)
const p = PT.locate(w, tape, 0.3, 0.6)
const shape = PT.shape(tape)
for (name, f) in (
        "germ" => () -> PT.set_lead!(w, shape, state, false, p), "units" => () -> PT.balance!(w, tape, p),
        "recurrence" => () -> PT.run!(w, tape, PT.rates(w, PT.shape(tape), PT.outputs(tape), p)), "result" => () -> PT.output!(w, shape, p),
    )
    println(rpad(name, 12), round(JB.best(f); digits = 1), " ns")
end
const complex_ws = JetWorkspace(JB.painleve1, ComplexF64, 30)
const complex_state = (0.7 + 0im, -0.4im)
jet!(complex_ws, 0.3 + 0im, complex_state, 0.6)
println("the same jet in ComplexF64: ", JB.best(() -> jet!(complex_ws, 0.3 + 0im, complex_state, 0.6)), " ns")
