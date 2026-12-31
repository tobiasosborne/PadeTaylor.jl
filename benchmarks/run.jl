using Printf
using TOML
using Test

"""
    BenchmarkCase(name, kernel, primitive, operations, seed)

Register a case by returning it from a file in `benchmarks/cases/`. Document the
floor derivation on the kernel. A timed call depends on the previous call's
result, so the floor is `operations` times the calibrated latency of
`primitive`. Both callables accept and return the type of `seed`.
"""
struct BenchmarkCase{Kernel, Primitive, Seed}
    name::String
    kernel::Kernel
    primitive::Primitive
    operations::Int
    seed::Seed
end

const BENCHMARK_SAMPLES = 9
const BENCHMARK_BATCH = 2048

@noinline function benchmark_chain(kernel, seed, calls)
    for _ in 1:calls
        seed = kernel(seed)
    end
    return seed
end

function benchmark_sample(kernel, seed, calls)
    start = time_ns()
    result = benchmark_chain(kernel, seed, calls)
    elapsed = time_ns() - start
    isfinite(result) || error("Benchmark state became nonfinite. Choose a stable seed and inputs.")
    return Float64(elapsed)
end

function measure_case(case::BenchmarkCase)
    (; kernel, primitive, seed, operations) = case
    operations > 0 || throw(ArgumentError("Document a positive primitive operation count for $(case.name)."))
    calls = BENCHMARK_BATCH
    inferred = try
        @inferred kernel(seed)
        true
    catch err
        showerror(stderr, err)
        println(stderr)
        false
    end
    primitive_calls = Base.checked_mul(calls, operations)
    benchmark_sample(kernel, seed, calls)
    benchmark_sample(primitive, seed, primitive_calls)
    output = Ref(seed)
    allocated = @allocated (output[] = kernel(seed))
    isfinite(output[]) || error("Benchmark state became nonfinite.")
    samples = map(1:BENCHMARK_SAMPLES) do sample
        floor_time = benchmark_sample(primitive, seed, primitive_calls) / calls
        measured = benchmark_sample(kernel, seed, calls) / calls
        return (; floor_time, measured)
    end
    # Select a low kernel measurement. A slow calibration sample must not buy
    # a lower ratio, so use the fastest primitive calibration independently.
    floor_time = minimum(sample -> sample.floor_time, samples)
    measured = minimum(sample -> sample.measured, samples)
    ratio = measured / floor_time
    all(isfinite, (floor_time, measured, ratio)) && min(floor_time, measured) > 0 ||
        error("Unable to time $(case.name). Increase the batch size.")
    if get(ENV, "PT_BENCHMARK_TRACE", "") == "1"
        println(case.name, " calibration ns ", [sample.floor_time for sample in samples])
        println(case.name, " kernel ns ", [sample.measured for sample in samples])
    end
    return (; floor_time, measured, ratio, allocated, inferred)
end

function run_benchmarks(directory, metrics, emit)
    cases = BenchmarkCase[]
    for (path, _, files) in walkdir(directory)
        for file in sort(files)
            endswith(file, ".jl") || continue
            push!(cases, Base.include(@__MODULE__, joinpath(path, file))::BenchmarkCase)
        end
    end
    isempty(cases) && error("Register at least one benchmark case.")
    println("Case | Floor (ns) | Measured (ns) | × floor | Limit | Bytes | Inferred")
    found = Set{String}()
    passed = true
    for case in sort!(cases; by = case -> case.name)
        occursin(r"^[a-z][a-z0-9_]*$", case.name) || error("Invalid benchmark name $(case.name).")
        metric = "benchmark_" * case.name
        metric in found && error("Duplicate benchmark $(case.name).")
        push!(found, metric)
        haskey(metrics, metric) || error("Add the maximum for $metric to quality/ratchet.toml.")
        limit = metrics[metric]["value"]
        data = Base.invokelatest(measure_case, case)
        @printf(
            "%s | %.3f | %.3f | %.3f× | %.3f× | %d | %s\n",
            case.name, data.floor_time, data.measured, data.ratio, limit, data.allocated, string(data.inferred)
        )
        emit("metric", metric, data.ratio)
        if data.ratio > limit
            println(metric, " exceeded its ratchet limit.")
        end
        passed &= data.ratio <= limit && data.allocated == 0 && data.inferred
    end
    missing = setdiff(filter(name -> startswith(name, "benchmark_"), collect(keys(metrics))), found)
    isempty(missing) || println("Benchmark registrations missing for ", join(sort(missing), ", "))
    return passed && isempty(missing)
end
