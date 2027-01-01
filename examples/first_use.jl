# A Painlevé transcendent as a stranger meets it: a fresh Julia session, `using Painleve`, a name, a number.
#
#     julia --project=lib/Painleve examples/first_use.jl [first] [reads] [anywhere]
#
# first     the time from a fresh process to the first value, for one solution of each kind. Each is asked twice: in the first session ever,
#           and in the next one, which finds the table of the first on the disk.
# reads     the time of a read on the real line, with besselj and airyai from SpecialFunctions as the yardstick
# anywhere  values from -∞ to ∞ and next to the fixed singularities, each against a law or closed form that the library does not use for it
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
    get(ENV, "PADETAYLOR_WORKLOAD", "1") == "0" && println("PADETAYLOR_WORKLOAD=0: the packages are compiled without their workloads. These are not the times of a user, who waits for a fraction of this, and so here are only two solutions.\n")
    println("                                 first session      later session")
    println("solution             using     real    complex    real    complex   value")
    for (name, f, x) in (get(ENV, "PADETAYLOR_WORKLOAD", "1") == "0" ? SOLUTIONS[[1, 9]] : SOLUTIONS)
        code = "$load u = $f; a = u($x); t2 = time_ns(); u($x + 0.5im); t3 = time_ns(); print((t1 - t0) / 1e9, ' ', (t2 - t1) / 1e9, ' ', (t3 - t2) / 1e9, ' ', a)"
        a, b = run_one(code), run_one(code)
        a[4] === b[4] || error("$f: $(a[4]) and then $(b[4])")
        @printf("%-18s %7.2f  %7.2f  %7.2f  %7.3f  %7.2f   u(%s) = %.16g\n", name, b[1], a[2], a[3], b[2], b[3], x, a[4])
    end
end

if !isempty(filter(!=("first"), ARGS)) || isempty(ARGS)
    using Painleve, PadeTaylor
    # A dependency of PadeTaylor, and so in the manifest, but not one that this project may load by name
    const SF = Base.require(Base.PkgId(Base.UUID("276daf66-3868-5448-9aa4-cd146d93841b"), "SpecialFunctions"))
    const besselj, airyai, loggamma = SF.besselj, SF.airyai, SF.loggamma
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
# The first terms at infinity, from the equations by hand, and what they leave out
edge_left(x) = (v = sqrt(-x / 2) * (1 + 1 / 8x^3 - 73 / 128x^6); (v, 200abs(v) / abs(x)^9))
sheet(x) = (-sqrt(x / 6) - 1 / 48x^2, 1 / abs(x)^4)
# Ablowitz and Segur 1977, Deift and Zhou 1995: q = d |x|^(-1/4) cos(2/3 |x|^(3/2) - 3/4 d² log|x| + φ) + O(1/|x|)
function waves(k, x)
    d² = -log(1 - k^2) / π
    φ = -1.5d² * log(2) + imag(loggamma(1 + im * d² / 2)) - π / 4
    r = -x
    return sqrt(d²) / r^(1 / 4) * cos(Float64(2big(r)^(3 // 2) / 3 % (2big(π))) - 0.75d² * log(r) + φ), 1 / r
end
function anywhere()
    println("\nAny argument, each value with its stated error and a check of another origin\n")
    println("solution                       x            u(x)                 stated    off by   the check is good to")
    ok = true
    row(name, u, x, (w, δ)) = begin
        v, e = value_and_error(u, x)
        good = abs(v - w) <= e + δ + 4eps(abs(w))
        ok &= good
        @printf("%-26s %9.3g  %24.16g  %7.0e   %7.0e   %7.0e%s\n", name, x, v, e, abs(v - w), δ, good ? "" : "   WRONG")
    end
    q = hastings_mcleod()
    for x in (-1e6, -100.0)
        row("Hastings–McLeod", q, x, edge_left(x))
    end
    for x in (20.0, 60.0)
        row("Hastings–McLeod", q, x, (airyai(x), 1e-13airyai(x)))
    end
    row("Hastings–McLeod", q, 1e6, (0.0, 0.0))
    for x in (-1e6, -1e4)
        row("Ablowitz–Segur, k = 0.5", ablowitz_segur(0.5), x, waves(0.5, x))
    end
    for x in (100.0, 1e8)
        row("P I tritronquée", pi_tritronquee(), x, sheet(x))
    end
    # Solutions from data: the law against the charts, which know nothing of it. A complex argument reads them.
    for (e, z, s, y) in ((PI(), 0, (0.1, 0.2), -150.0), (PII(1 // 7), 0, (0.1, 0.2), -120.0), (PIII(0.1, 0.2, -1, 1), 1, (0.7, 0.2), 400.0),
                         (PIV(0.3, -0.5), 0, (0.4, 0.2), 40.0), (PV(-0.1, 0.2, 0.3, -0.5), 1, (-0.4, 0.2), 500.0))
        u = painleve(e, z, s)
        u(1e5sign(y)) # finds the law
        row(first(string(u), 26), u, y, (real(u(complex(y))), error_at(u, complex(y))))
    end
    u = painleve(PVI(1.1, 0.2, 0.3, -1), 0.5, (0.4, 0.2))
    for (x, y) in ((1e-3, 1e-10), (1 - 1e-3, 1 - 1e-10), (0.99, 1 - 1e-6))
        w = painleve(PVI(1.1, 0.2, 0.3, -1), x, (u(x), u'(x))) # the same solution, started next to the singular point
        row("P VI from data", u, y, (w(y), error_at(w, y) + 1e-8abs(w(y))))
    end
    u = painleve(PVI(1.1, 0.2, 0.3, -1), 2.0, (1.4, 0.2))
    w = painleve(PVI(1.1, 0.2, 0.3, -1), 50.0, (u(50.0), u'(50.0)))
    for y in (1e4, 1e9)
        row("P VI from data", u, y, (w(y), error_at(w, y) + 1e-8abs(w(y))))
    end
    # Rational solutions, started from two numbers
    for (r, name, xs) in ((piii_rational(2, 1 // 3), "P III, rational", (0.1, 5.0)), (pvi_rational(3, 1 // 3, 1 // 5), "P VI, rational", (0.05, 0.95)))
        for x in xs
            e = Equation{x isa Real && startswith(name, "P III") ? 3 : 6}(parameters(equation(r)))
            z = startswith(name, "P III") ? 1.0 : 0.5
            row("$name, from data", painleve(e, z, (big(r(z)), big(r'(z)))), x, (r(x), 1e-8abs(r(x))))
        end
    end
    println("\nWhere there is no answer:")
    for f in (() -> painleve(PI(), 0, (0.1, 0.2))(1e5), () -> painleve(PIII(1, 1, 1, -1), 1, (0.4, 0.2))(-2.0))
        try
            f()
            ok = false
        catch err
            println("  ", sprint(showerror, err))
        end
    end
    return ok
end
isempty(ARGS) || "first" in ARGS ? first_use() : nothing
isempty(ARGS) || "reads" in ARGS ? reads() : nothing
isempty(ARGS) || "anywhere" in ARGS ? (anywhere() || exit(1)) : nothing
