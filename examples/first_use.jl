# A Painlevé transcendent as a stranger meets it: a fresh Julia session, `using Painleve`, a name, a number.
#
#     julia --project=lib/Painleve examples/first_use.jl [first] [reads] [anywhere]
#
# first     the time from a fresh process to the first value, for one solution of each kind. Each is asked twice: in the first session ever,
#           and in the next one, which finds the table of the first on the disk.
# reads     the time of a read on the real line, with besselj and airyai from SpecialFunctions as the yardstick
# anywhere  values from -∞ to ∞ and next to the fixed singularities, each against an independent law or closed form
#
# The times are honest only if the packages are precompiled with their workloads, as they are for a user (`scripts/cap` turns this off; set
# PADETAYLOR_WORKLOAD=1).

using Printf

const SOLUTIONS = [
    ("Hastings–McLeod", "hastings_mcleod()", "-3.2"),
    ("P I tritronquée", "pi_tritronquee()", "-3.2"),
    ("Ablowitz–Segur", "ablowitz_segur(0.3)", "-3.2"),
    ("P II tronquée", "pii_tronquee(1//5, 0.4)", "-3.2"),
    ("P IV tronquée", "piv_tronquee(1//4, -1//3, 0.1)", "1.2"),
    ("P II rational", "pii_rational(4)", "-3.2"),
    ("P I from data", "painleve(PI(), 0, (0.1, 0.2))", "1.2"),
    ("P II from data", "painleve(PII(1//7), 0, (0.1, 0.2))", "1.2"),
    ("P III from data", "painleve(PIII(1.1, 0.2, 0.3, -1), 1, (0.4, 0.2))", "1.2"),
    ("P IV from data", "painleve(PIV(0.3, -0.5), 0, (0.4, 0.2))", "1.2"),
    ("P V from data", "painleve(PV(1.1, 0.2, 0.3, -1), 1, (0.4, 0.2))", "1.2"),
    ("P VI from data", "painleve(PVI(1.1, 0.2, 0.3, -1), 0.5, (0.4, 0.2))", "0.6")]

function first_use()
    dir = mktempdir()
    run_one(code) = begin
        cmd = addenv(`$(Base.julia_cmd()) --startup-file=no --project=$(Base.active_project()) -e $code`, "PAINLEVE_STORE" => dir)
        parse.(Float64, split(readchomp(pipeline(cmd; stderr = devnull))))
    end
    load = "t0 = time_ns(); using Painleve; t1 = time_ns();"
    run_one("$load print((t1 - t0) / 1e9)")
    println("Seconds in a fresh process, `using Painleve` and then the first value\n")
    println("                                 first session      later session")
    println("solution             using     real    complex    real    complex   value")
    for (name, f, x) in SOLUTIONS
        code = "$load u = $f; a = u($x); t2 = time_ns(); u($x + 0.5im); t3 = time_ns(); print((t1 - t0) / 1e9, ' ', (t2 - t1) / 1e9, ' ', (t3 - t2) / 1e9, ' ', a)"
        a, b = run_one(code), run_one(code)
        a[4] === b[4] || error("$f: $(a[4]) and then $(b[4])")
        @printf("%-18s %7.2f  %7.2f  %7.2f  %7.3f  %7.2f   u(%s) = %.16g\n", name, b[1], a[2], a[3], b[2], b[3], x, a[4])
    end
end

if !isempty(filter(!=("first"), ARGS)) || isempty(ARGS)
    using Painleve
    using SpecialFunctions: besselj, airyai
end

# ns per read of f over xs, the least of some repetitions
function cost(f::F, xs) where {F}
    sum_over(f, xs) = (s = 0.0; for x in xs; s += f(x); end; s)
    sum_over(f, xs)
    return minimum(_ -> (@elapsed sum_over(f, xs)) / length(xs) * 1e9, 1:5)
end
function reads()
    n = 10^6
    println("\nNanoseconds per read on the real line, one task, $n points\n")
    println("function                          interval    at random    on a grid    u′ at random   with its error")
    report(name, f, d, e, a, b) = begin
        r, g = a .+ (b - a) .* rand(n), collect(range(a, b, n))
        @printf("%-30s %5g..%-5g %9.1f %12.1f %14s %15s\n", name, a, b, cost(f, r), cost(f, g), isnothing(d) ? "" : @sprintf("%.1f", cost(d, r)), isnothing(e) ? "" : @sprintf("%.1f", cost(e, r)))
    end
    report("besselj(0, x)", x -> besselj(0, x), x -> -besselj(1, x), nothing, 0.1, 10.0)
    report("besselj(1/3, x)", x -> besselj(1 / 3, x), nothing, nothing, 0.1, 10.0)
    report("airyai(x)", airyai, nothing, nothing, -10.0, 10.0)
    for (u, a, b) in ((hastings_mcleod(), -10.0, 10.0), (ablowitz_segur(0.3), -10.0, 10.0), (pi_tritronquee(), -10.0, 10.0), (painleve(PII(1 // 7), 0, (0.1, 0.2)), -10.0, 10.0),
                      (painleve(PIII(1.1, 0.2, 0.3, -1), 1, (0.4, 0.2)), 0.1, 10.0), (painleve(PVI(1.1, 0.2, 0.3, -1), 0.5, (0.4, 0.2)), 0.05, 0.95), (hastings_mcleod(), -1e4, -1e3))
        u(a), u(b)
        name = sprint(show, u)
        report(first(name, 30), u, u', x -> sum(value_and_error(u, x)), a, b)
    end
    u = hastings_mcleod()
    xs = -10 .+ 20 .* rand(10^7)
    read(u, xs)
    @printf("\nread(hastings_mcleod(), xs) for 10^7 random points in %d tasks: %.3f s\n", Threads.nthreads(), minimum(_ -> (@elapsed read(u, xs)), 1:3))
end
isempty(ARGS) || "first" in ARGS ? first_use() : nothing
isempty(ARGS) || "reads" in ARGS ? reads() : nothing
