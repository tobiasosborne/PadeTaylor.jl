module Benchmarks

using Printf
using Test

include("primitives.jl")
using .Primitives: OPERATIONS, Chase, latency, throughput

"""
    Work(derivation; chain, total, loads = 0, reach = 0)

A lower bound on one kernel call, as integer counts of Float64 `add`, `mul`,
`fma`, `div` and `sqrt`. `total` counts every scalar operation the result needs.
`chain` counts the operations on the longest path from the argument to the result,
where each one needs the previous result. The kernel cannot finish before the
chain has run at full latency, nor before the ports have served the total at full
SIMD throughput, so the floor is the larger of the two times:

    max(Σ chain[op] × latency(op) + loads × latency(reach), maximum total[op] × throughput(op))

`loads` counts the loads on that same path whose address depends on the argument, and
which cannot be known before. `reach` is the number of bytes they are spread over: the
least that has to be kept to answer every argument, not what the code keeps. A load costs
what a pointer chase through `reach` bytes costs, whichever cache that hits.

`derivation` says why no algorithm for the same task needs less. Count what the
task needs, not what the code does. A reviewer checks it.
"""
struct Work
    derivation::String
    chain::Dict{Symbol, Int}
    total::Dict{Symbol, Int}
    loads::Int
    reach::Int
    function Work(derivation; chain, total, loads = 0, reach = 0)
        isempty(strip(derivation)) && throw(ArgumentError("Derive the operation counts in words."))
        chain, total = Dict{Symbol, Int}(pairs(chain)), Dict{Symbol, Int}(pairs(total))
        for (op, count) in [collect(chain); collect(total)]
            op in OPERATIONS || throw(ArgumentError("Unknown operation $op. Use one of $OPERATIONS."))
            count > 0 || throw(ArgumentError("The count of $op has to be positive."))
        end
        isempty(total) && throw(ArgumentError("Count the operations in total."))
        for (op, count) in chain
            count <= get(total, op, 0) ||
                throw(ArgumentError("The chain has more $op operations than the total."))
        end
        loads >= 0 && (loads == 0) == (reach == 0) && reach >= 0 ||
            throw(ArgumentError("Give both the dependent loads and the bytes they reach, or neither."))
        return new(derivation, chain, total, loads, reach)
    end
end

"""
    BenchmarkCase(name, kernel, work, seed)

Return one from a file below `benchmarks/cases/`. The kernel maps a value of the
type of `seed` to another one. Each timed call gets the previous result, and all of
its work has to depend on that argument, or the compiler moves it out of the loop.
"""
struct BenchmarkCase{Kernel, Seed}
    name::String
    kernel::Kernel
    work::Work
    seed::Seed
end

const SAMPLES = 200
# A short batch often fits between two interruptions, and is still long for the timer.
const BATCH_NS = 10_000
# A lower bound cannot be beaten. The allowance is for timer noise only.
const BEATEN = 0.9

@noinline function repeated(kernel, seed, calls)
    for _ in 1:calls
        seed = kernel(seed)
    end
    return seed
end

function sample_kernel(kernel, seed, calls)
    start = time_ns()
    result = repeated(kernel, seed, calls)
    elapsed = time_ns() - start
    isfinite(result) || error("The benchmark state became nonfinite. Choose a stable seed and inputs.")
    return elapsed / calls
end

"""
Run the kernel for 0.1 ms. An idle core clocks down, and other processes empty the caches
during a pause, so whatever is timed first after it looks slow.
"""
function wake(kernel, seed, calls)
    start = time_ns()
    while time_ns() - start < 100_000
        seed = repeated(kernel, seed, calls)
    end
    return seed
end

allocated_bytes(kernel, seed) = @allocated kernel(seed)

function measure(case::BenchmarkCase)
    (; kernel, work, seed) = case
    inferred = try
        @inferred kernel(seed)
        true
    catch err
        showerror(stderr, err)
        println(stderr)
        false
    end
    # Compile and warm everything, and size the batch.
    foreach(latency, keys(work.chain))
    foreach(throughput, keys(work.total))
    chase = Chase(work.reach)
    latency(chase)
    sample_kernel(kernel, seed, 1)
    calls = max(1, round(Int, BATCH_NS / max(1, sample_kernel(kernel, seed, 1000))))
    # Interference only ever adds time, so the minimum converges on the true cost.
    # Samples are spread out, so one busy moment cannot cover all of them, and each
    # cost has its own minimum, so a slow calibration cannot buy a lower ratio.
    serial = Dict(op => Inf for op in keys(work.chain))
    parallel = Dict(op => Inf for op in keys(work.total))
    load = work.loads == 0 ? 0.0 : Inf
    measured = Inf
    for _ in 1:SAMPLES
        sleep(0.001)
        wake(kernel, seed, calls)
        elapsed = sample_kernel(kernel, seed, calls)
        measured = min(measured, elapsed)
        for op in keys(serial)
            serial[op] = min(serial[op], latency(op))
        end
        load = min(load, latency(chase))
        for op in keys(parallel)
            parallel[op] = min(parallel[op], throughput(op))
        end
    end
    if get(ENV, "PT_BENCHMARK_TRACE", "") == "1"
        println(case.name, " calls ", calls, " chain ns ", serial, " ports ns ", parallel, " load ns ", load)
    end
    chain_time = sum(count * serial[op] for (op, count) in work.chain; init = work.loads * load)
    port_time = maximum(count * parallel[op] for (op, count) in work.total)
    floor_time = max(chain_time, port_time)
    all(isfinite, (floor_time, measured)) && min(floor_time, measured) > 0 ||
        error("Unable to time $(case.name).")
    allocated_bytes(kernel, seed)
    allocated = allocated_bytes(kernel, seed)
    bound = chain_time >= port_time ? "chain" : "ports"
    return (; floor_time, bound, measured, ratio = measured / floor_time, allocated, inferred)
end

"Load a case in its own module, so that cases cannot redefine the harness or each other."
function load_case(path)
    sandbox = Core.eval(@__MODULE__, :(module $(gensym(:CaseFile)) end))
    for name in (:BenchmarkCase, :Work)
        Core.eval(sandbox, :(const $name = $(getfield(@__MODULE__, name))))
    end
    return Base.include(sandbox, path)::BenchmarkCase
end

function run_benchmarks(directory, metrics, emit)
    cases = [
        load_case(joinpath(path, file)) for (path, _, files) in walkdir(directory)
            for file in sort(files) if endswith(file, ".jl")
    ]
    isempty(cases) && error("Register at least one benchmark case.")
    println("Case | Floor (ns) | Bound | Measured (ns) | × floor | Limit | Bytes | Inferred")
    found = Set{String}()
    passed = true
    for case in sort!(cases; by = case -> case.name)
        occursin(r"^[a-z][a-z0-9_]*$", case.name) || error("Invalid benchmark name $(case.name).")
        metric = "benchmark_" * case.name
        metric in found && error("Duplicate benchmark $(case.name).")
        push!(found, metric)
        haskey(metrics, metric) || error("Add the maximum for $metric to quality/ratchet.toml.")
        limit = metrics[metric]["value"]
        data = Base.invokelatest(measure, case)
        @printf(
            "%s | %.3f | %s | %.3f | %.3f× | %.3f× | %d | %s\n", case.name, data.floor_time,
            data.bound, data.measured, data.ratio, limit, data.allocated, string(data.inferred)
        )
        emit("metric", metric, data.ratio)
        data.ratio <= limit || println(metric, " exceeded its ratchet limit.")
        data.ratio >= BEATEN || println(metric, " beats its floor, so the counts are wrong or the work was optimized away.")
        passed &= BEATEN <= data.ratio <= limit && data.allocated == 0 && data.inferred
    end
    missing = setdiff(filter(name -> startswith(name, "benchmark_"), collect(keys(metrics))), found)
    isempty(missing) || println("Benchmark registrations missing for ", join(sort(missing), ", "))
    return passed && isempty(missing)
end

end
