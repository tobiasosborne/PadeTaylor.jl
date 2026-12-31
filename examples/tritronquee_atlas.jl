# Targets M2 and S2: the tritronquée solution of Painlevé I, u″ = 6u² - z with u ~ -√(z/6), from the equation and this
# condition alone. The formal series gives the charts of the pole-free sector |arg z| < 4π/5 out to infinity and
# the first germ, and continuation gives the rest.
#
#     PT_CAP_THREADS=32 scripts/cap julia --gcthreads=16 --project=. examples/tritronquee_atlas.jl [half width] [bits] [degree] [tolerance]
#
# The defaults are `100 53 24 1e-13`. In 256 bits, `24 256 32 1e-34`. The oracle has its own series with proved bounds,
# its own integration to the origin and an entire τ function (examples/oracles/tritronquee.jl).
using PadeTaylor, Printf
include("oracles/tritronquee.jl")

from_series(c) = c.approximant isa PadeTaylor.AsymptoticSum
exactly(z) = Rational{BigInt}(real(z)) + im * Rational{BigInt}(imag(z))
# The oracle's series with as few terms as give the error
function proved(z, error)
    for n in (5, 10, 20, 40, 60, 80)
        try
            s = TritronqueeOracle.asymptotic(z, n)
            s.error < error && return s
        catch err
            err isa DomainError || rethrow()
        end
    end
    return nothing
end
ratio(d) = Float64(d.defect / d.error)

function run(L, T; degree, tol, radius=8)
    equation = ODE((z, u, p) -> 6u^2 - z; order=2)
    tm = @elapsed m = Asymptotic(equation, -1 / sqrt(6), 1 // 2; digits=ceil(Int, -2.3log10(tol)) + 10)
    cover!(Atlas(m; T, tol=T(tol), kernel=PadeKernel(degree, degree)), Box(-T(2), T(2), -T(2), T(2))) # compile
    box = Box(-T(L), T(L), -T(L), T(L))
    GC.gc()
    ta = @elapsed A = Atlas(m; T, tol=T(tol), kernel=PadeKernel(degree, degree))
    seed = Float64(real(center(first(A))))
    chain = length(A) - 1
    t = @elapsed report = cover!(A, box; maxcharts=10^7)
    tp = @elapsed ps = poles(A)
    @printf("\nTritronquée on %g × %g, %s, Padé [%d/%d], tol %.0e, germ tol %.0e, %d threads\n", 2L, 2L, T, degree, degree, tol,
        A.germ_tol, Threads.nthreads())
    @printf("  %d terms of the series in %.1f s; the first germ at z = %.1f, and %d charts from there to the origin in %.1f s\n",
        length(m.coefficients), tm, seed, chain, ta)
    @printf("  %s with %d charts in %.1f s: %d by continuation, %d from the series; %d were built and not used\n",
        report.reason, length(A), t, count(!from_series, A), count(from_series, A), report.rejected)
    q = filter(p -> p.location in box, ps)
    @printf("  %d poles in the box, found in %.1f s; stated error of a position at most %.1e\n", length(q), tp,
        maximum(p -> p.error, q; init=0.0))
    flush(stdout)

    bits = 2precision(T) + 60
    setprecision(BigFloat, max(precision(BigFloat), bits)) do
        ref = TritronqueeOracle.reference(; bits, radius)
        r = 0.99radius
        zs = [Complex{T}(z) for z in (complex(x, y) for x in -r:0.37:r for y in -r:0.37:r) if abs(z) < r]
        filter!(z -> z in A, zs)
        truth = fetch.([Threads.@spawn(ref(big(z))) for z in zs])
        d = [Float64(chordal(big.(homogeneous(A, z)), u)) for (z, u) in zip(zs, truth)]
        e = [Float64(chordal_error_at(A, z, one(T))) for z in zs]
        @printf("  %d reads on |z| < %.1f against the reference: at most %.1e apart on the sphere, true/stated at most %.2f\n",
            length(zs), r, maximum(d), maximum(d ./ e))
        for p in TritronqueeOracle.published_poles()
            real(p) > -L || continue
            exact = TritronqueeOracle.pole(ref, p)
            c = argmin(x -> abs(x.location - exact), ps)
            @printf("  pole at %.6f%+.6fi: %.1e from the reference (stated %.1e), %.1e from the published value\n", real(exact), imag(exact),
                abs(c.location - exact), c.error, abs(c.location - p))
        end
        # The proved bounds of the oracle's own series, all over the pole-free sector
        worst, at_most, n = 0.0, 0.0, 0
        for θ in -0.78:0.06:0.78, ρ in (0.3, 0.6, 1.0, 1e2, 1e6)
            x = ComplexF64(ρ * max(L, 30) * cispi(θ))
            z = Complex{T}(x)
            z in A || continue
            stated = Float64(chordal_error_at(A, z, one(T)))
            s = proved(exactly(x), stated / 10)
            isnothing(s) && continue
            d = Float64(chordal(big.(homogeneous(A, z)), s.value))
            worst, at_most, n = max(worst, d), max(at_most, d / stated), n + 1
        end
        @printf("  %d reads in the pole-free sector out to |z| = %.0e against proved bounds: at most %.1e, true/stated at most %.2f\n",
            n, 1e6 * max(L, 30), worst, at_most)
    end
    ds = defects(A)
    mixed = filter(d -> from_series(A[d.i]) != from_series(A[d.j]), ds)
    for (name, v) in (("overlaps", ds), ("overlaps of a series chart with a continued one", mixed))
        @printf("  %d %s: largest defect %.1e, defect/stated at most %.2f, %d above 1\n", length(v), name,
            maximum(d -> Float64(d.defect), v), maximum(ratio, v), count(d -> !d.matches, v))
    end
    # How far each maker reaches in the direction where neighbours diverge fastest, in units of t
    reach = PadeTaylor._reach(m, Float64(tol))
    grown = maximum(c -> from_series(c) ? 0.0 : Float64(abs(imag(PadeTaylor._boutroux(m, center(c)).t))), A)
    @printf("  the series meets the tolerance from |Im t| = %.1f, and the centres of continued charts reach %.1f\n", reach, grown)
    return A
end

function main(args)
    arg(k, default) = length(args) >= k ? args[k] : default
    L, bits, degree, tol = parse(Float64, arg(1, "100")), parse(Int, arg(2, "53")), parse(Int, arg(3, "24")), parse(Float64, arg(4, "1e-13"))
    bits == 53 && return run(L, Float64; degree, tol)
    setprecision(() -> run(L, BigFloat; degree, tol), BigFloat, bits)
    return
end
abspath(PROGRAM_FILE) == @__FILE__() && main(ARGS)
