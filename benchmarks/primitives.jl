"""
Costs of the primitive Float64 operations on this machine. This is the only place
where a floor gets its nanoseconds. A benchmark case supplies operation counts and
nothing else, so a case cannot buy a low ratio with a slow primitive. Review a
change to this file as a change to every floor.
"""
module Primitives

using Random: Xoshiro, randperm

const Lanes{W} = NTuple{W, VecElement{Float64}}
const WIDTHS = (4, 8)

lanes(::Val{W}, x) where {W} = ntuple(_ -> VecElement(x), Val(W))

# Each step maps x to a stable value near 1. The constants arrive at run time, so
# the compiler can neither fold a step nor merge two of them.
@inline step(::Val{:add}, x::Float64, a, b) = x + b
@inline step(::Val{:mul}, x::Float64, a, b) = x * a
@inline step(::Val{:fma}, x::Float64, a, b) = muladd(x, a, b)
@inline step(::Val{:div}, x::Float64, a, b) = a / x
@inline step(::Val{:sqrt}, x::Float64, a, b) = sqrt(x)
for W in WIDTHS
    V = "<$W x double>"
    binary(name) = "%3 = $name $V %0, %1\nret $V %3"
    @eval begin
        @inline step(::Val{:add}, x::Lanes{$W}, a, b) =
            Base.llvmcall($(binary("fadd")), Lanes{$W}, Tuple{Lanes{$W}, Lanes{$W}}, x, b)
        @inline step(::Val{:mul}, x::Lanes{$W}, a, b) =
            Base.llvmcall($(binary("fmul")), Lanes{$W}, Tuple{Lanes{$W}, Lanes{$W}}, x, a)
        @inline step(::Val{:fma}, x::Lanes{$W}, a, b) =
            ccall($("llvm.fmuladd.v$(W)f64"), llvmcall, Lanes{$W}, (Lanes{$W}, Lanes{$W}, Lanes{$W}), x, a, b)
        @inline step(::Val{:div}, x::Lanes{$W}, a, b) =
            Base.llvmcall($(binary("fdiv")), Lanes{$W}, Tuple{Lanes{$W}, Lanes{$W}}, a, x)
        @inline step(::Val{:sqrt}, x::Lanes{$W}, a, b) =
            ccall($("llvm.sqrt.v$(W)f64"), llvmcall, Lanes{$W}, (Lanes{$W},), x)
    end
end

const OPERATIONS = (:add, :mul, :fma, :div, :sqrt)
constants(op) = op === Val(:fma) ? (0.5, 0.5) : (1.0, 0.0)

@noinline function chain(op, x, a, b, steps)
    for _ in 1:steps
        x = step(op, x, a, b)
    end
    return x
end

@inline advance(op, xs, a, b) = map(x -> step(op, x, a, b), xs)

# Independent chains keep every execution port busy. The registers hold them all.
@noinline function chains(op, xs, a, b, steps)
    for _ in 1:steps
        xs = advance(op, xs, a, b)
    end
    return xs
end

# The timed methods take the operation as a type. A dynamic dispatch between the
# two clock readings would add about 1 μs and inflate every floor.
function time_chain(op::Val, steps)
    a, b = constants(op)
    start = time_ns()
    x = chain(op, 1.0, a, b, steps)
    elapsed = time_ns() - start
    isfinite(x) || error("The $op calibration left the finite range.")
    return elapsed / steps
end

function time_chains(op::Val, width::Val{W}, count::Val{K}, steps) where {W, K}
    a, b = map(x -> lanes(width, x), constants(op))
    xs = ntuple(_ -> lanes(width, 1.0), count)
    start = time_ns()
    xs = chains(op, xs, a, b, steps)
    elapsed = time_ns() - start
    isfinite(xs[1][1].value) || error("The $op calibration left the finite range.")
    return elapsed / (steps * W * K)
end

"Nanoseconds per operation when each one needs the previous result."
latency(op::Symbol; steps = 8192) = time_chain(Val(op), steps)

const LINE = 64 # bytes that move together

# One cycle through all lines of the memory in random order, so that neither the
# prefetcher nor the line of the last load helps, and `reach` bytes stay in use.
struct Chase
    next::Vector{Int}
    at::Base.RefValue{Int}
end
function Chase(reach::Int)
    lines = max(cld(reach, LINE), 2)
    order = randperm(Xoshiro(lines), lines)
    next = zeros(Int, (LINE ÷ sizeof(Int)) * lines)
    place(k) = (LINE ÷ sizeof(Int)) * (order[mod1(k, lines)] - 1) + 1
    foreach(k -> next[place(k)] = place(k + 1), 1:lines)
    return Chase(next, Ref(1))
end

@noinline function follow(next, at, steps)
    for _ in 1:steps
        at = @inbounds next[at]
    end
    return at
end

# As many lines as a private cache of 512 KB holds.
const PRIVATE_LINES = 8192

"""
Nanoseconds per load when the address of each one is the result of the one before,
and lines are drawn from the memory of the chase without order. It goes on where the
last call stopped: a large memory is not in the cache because it was timed before.
What fits in the private caches is brought back into them before the clock starts.
"""
function latency(chase::Chase; steps = 1024)
    lines = length(chase.next) ÷ (LINE ÷ sizeof(Int))
    chase.at[] = follow(chase.next, chase.at[], min(PRIVATE_LINES, lines))
    start = time_ns()
    at = follow(chase.next, chase.at[], steps)
    elapsed = time_ns() - start
    chase.at[] = at
    return elapsed / steps
end

"Nanoseconds per scalar operation when all are independent, at the best SIMD width."
throughput(op::Symbol; steps = 2048) =
    minimum(time_chains(Val(op), width, count, steps) for width in Val.(WIDTHS), count in Val.((4, 12)))

end
