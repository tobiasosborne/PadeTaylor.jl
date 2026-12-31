using PadeTaylor

"""
    report_benchmark(name, measured_ns, floor_ns, maximum_ratio)

Report the ratio of a warmed measurement to its derived floor. Keep the floor
derivation and the measurement procedure with the case calling this function.
"""
function report_benchmark(name, measured_ns, floor_ns, maximum_ratio)
    all(x -> isfinite(x) && x > 0, (measured_ns, floor_ns, maximum_ratio)) ||
        throw(ArgumentError("Use finite, positive timings and a positive ratio limit for $name."))
    ratio = measured_ns / floor_ns
    println(name, ": ", measured_ns, " ns / ", floor_ns, " ns = ", round(ratio; digits = 3), "×")
    return ratio <= maximum_ratio
end

# Each capability can register a file ending in `.jl` in cases/. Every case
# returns the result of report_benchmark, or combines several results with &.
cases = joinpath(@__DIR__, "cases")
files = isdir(cases) ? sort(filter(name -> endswith(name, ".jl"), readdir(cases; join = true))) : String[]
println("Benchmark cases discovered: ", length(files))
passed = true
for file in files
    global passed &= include(file)::Bool
end
passed || error("A benchmark exceeded its ratio limit. See the timings above.")
