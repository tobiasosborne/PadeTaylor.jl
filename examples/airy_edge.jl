# Target S1: the Airy edge. For q″ = xq + 2q³ with q ~ √(1 + e^E) Ai(x) at +∞, the real poles x_1 > x_2 > … of q_E as curves in
# the (E, x) plane, checked against the zeros of det(I - (1 + e^E) K_s) for the Airy kernel K on (s, ∞): x_j is where the j-th
# occupation λ_j(s) of the edge passes 1/(1 + e^E), so that E is the entanglement energy of level j at the cut x_j.
#
#     PT_CAP_THREADS=32 scripts/cap julia --project=lib/Spectra examples/airy_edge.jl [poles] [from E] [to E] [proofs]
#
# The defaults are `100 -8 8 100`. The full run, `1000 -8 8 300`, takes half an hour on 32 threads. Each thread becomes a
# process, because an atlas in BigFloat makes much garbage and threads wait for each other's.
using Distributed
addprocs(Threads.nthreads(); exeflags=["--threads=1", "--gcthreads=1", "--heap-size-hint=1G"])
@everywhere using PadeTaylor, Painleve, Spectra, Arblib, Printf
@everywhere using Arblib: Arb, Acb
@everywhere setprecision(BigFloat, 320)

# --- The determinant side. It gets a number to start from, and nothing else from the atlas.
# Gauss points for the Airy functions between s and s + span, which oscillate with frequency at most √|s| each
@everywhere points(s, span, margin=60) = ceil(Int, 0.88sqrt(abs(Float64(real(s)))) * span / 2) + margin
# The zero of the determinant next to x, by Newton's method
@everywhere function zero_near(E, x; steps=1, bits=128, more=1.0)
    setprecision(Arb, bits) do
        span = 18 - Float64(real(x))
        z = airy_crossing(E, x; rule=AiryRule(ceil(Int, more * points(x, span))), span, steps)
        return z isa Arb ? BigFloat(z) : Complex{BigFloat}(z)
    end
end
# A proof in ball arithmetic that λ_j passes 1/(1 + e^E) within r of x, and that no other level does
@everywhere proved(E, x, r, j) = setprecision(Arb, 192) do
    try
        enclose_crossing(E, x; radius=r, n=ceil(Int, 1.05sqrt(abs(x)) * (20 - x) / 2) + 60, endpoint=20).level == j
    catch
        false
    end
end

# The law of the far poles, from the connection formula of q_E (DLMF 32.11(iii) continued to amplitudes above 1)
function law(E, j)
    argΓ = Float64(imag(Arblib.lgamma!(Acb(), Acb(0.5, E / 2π))))
    phase(y) = 2y^1.5 / 3 + 3E / 4π * log(y) + 3E / 2π * log(2) - argΓ + π / 2 - j * π
    y = cbrt((1.5π * j)^2)
    for _ in 1:50
        y -= phase(y) / (sqrt(y) + 3E / (4π * y))
    end
    return -y
end

function one_atlas(E, N)
    t = @elapsed A = airy_edge(E; T=BigFloat)
    start, seed = real(center(first(A))), pii_airy_tail(sqrt(1 + exp(big(E))); rtol=1e-50).z
    left = -big(cbrt((1.5π * (N + 5))^2))
    t += @elapsed report = cover!(A, Segment(complex(start), complex(left)); maxcharts=10^6, tasks=1)
    tp = @elapsed ps = filter(p -> real(p.location) > left, poles(A; tasks=1))
    @printf("One atlas, E = %g: from the tail at x = %.1f to x = %.1f, %s with %d charts in %.1f s on one core, poles in %.1f s\n",
        E, seed, left, report.reason, length(A), t, tp)
    @printf("  %d poles, where (2/3π)|x|^(3/2) = %.1f. Largest |Im x| %.0e, largest | |residue| - 1 | %.0e, stated errors at most %.0e\n",
        length(ps), 2 / 3π * abs(left)^1.5, maximum(p -> abs(imag(p.location)), ps), maximum(p -> abs(abs(p.residue) - 1), ps),
        maximum(p -> p.error, ps))
    flush(stdout)
end

function check(curves, E, js, what)
    read = [curves[j](big(E)) for j in js]
    stated = [error_at(curves[j], big(E)) for j in js]
    t = @elapsed zeros = pmap(x -> zero_near(E, x), read)
    d = abs.(read .- zeros)
    some = 1:max(1, length(js) ÷ 20):length(js)
    own = maximum(abs, pmap(i -> zero_near(E, read[i]; more=1.1), some) .- zeros[some])
    @printf("  E = %6g, %s: %d poles from x = %.2f to %.2f, largest distance %.1e (relative %.1e), true/stated at most %.2f, in %.0f s\n",
        E, what, length(js), read[1], read[end], maximum(d), maximum(d ./ abs.(zeros)), maximum(d ./ stated), t)
    @printf("      the determinant's zeros move by at most %.0e with a tenth more points (%d of them tried)\n", own, length(some))
    flush(stdout)
end

function main(N=100, a=-8.0, b=8.0, proofs=100)
    one_atlas(1, N)
    t = @elapsed curves = airy_edge_curves(a, b, N; map=pmap)
    @everywhere GC.gc()
    n = length(first(curves).approximant.coefficients)
    middle = big(a + b) / 2
    @printf("\n%d curves x_j(E) on %g ≤ E ≤ %g from %d atlases in %.0f s on %d processes: %d poles\n", N, a, b, n, t, nworkers(), n * N)
    @printf("  stated error of a read at real E at most %.1e, reads to %.0e go out to |Im E| = %.2f at E = %g (singular at iπ)\n",
        maximum(c -> error_at(c, big(b)), curves), 1e-10,
        minimum(c -> Float64(PadeTaylor.radius_at(c.approximant.profile, big(1e-10)) * c.approximant.scale), curves), middle)
    println("       E ", join((@sprintf("%14s", "x_$j") for j in (1, 2, 10, N ÷ 2, N))))
    for E in range(a, b; length=5)
        println(@sprintf("  %6g ", E), join((@sprintf("%14.8f", curves[j](big(E))) for j in (1, 2, 10, N ÷ 2, N))))
    end
    flush(stdout)

    println("\nAgainst the zeros of the Fredholm determinant, at energies that are not nodes")
    check(curves, 1, 1:N, "every pole")
    check(curves, a + 0.07, 1:max(1, N ÷ 50):N, "a sample")
    check(curves, b - 0.07, 1:max(1, N ÷ 50):N, "a sample")
    E = complex(1.0, 1.0)
    d = [(z = curves[j](big(E)); (abs(z - zero_near(E, z; steps=2)), error_at(curves[j], big(E)))) for j in (1, 3, 10, 30)]
    @printf("  E = 1 + i, poles 1, 3, 10 and 30, off the real axis: largest distance %.1e, true/stated at most %.2f\n",
        maximum(first, d), maximum(x -> x[1] / x[2], d))
    k = min(proofs, N)
    t = @elapsed ok = pmap(j -> proved(1, curves[j](big(1)), error_at(curves[j], big(1)), j), k:-1:1)
    @printf("  E = 1, proofs in ball arithmetic: for %d of poles 1 to %d, exactly one level passes within the stated error of the read, and it is level j; %.0f s\n",
        count(ok), k, t)
    exact = airy_edge_poles(1, k)
    ok = pmap(j -> proved(1, real(exact[j].location), exact[j].error, j), k:-1:1)
    @printf("  the same for the poles of the atlas at E = 1 itself, whose stated errors are at most %.0e: %d of %d\n",
        maximum(p -> p.error, exact), count(ok), k)
    flush(stdout)

    println("\nThe law of the far poles, (2/3)|x|^(3/2) + (3E/4π) log|x| + (3E/2π) log 2 - arg Γ(1/2 + iE/2π) + π/2 = jπ")
    for E in (a, 1.0, b)
        println(@sprintf("  E = %4g, distance from the curve:", E),
            join((@sprintf("  x_%d %.0e", j, abs(law(E, j) - curves[j](big(E)))) for j in unique((10, 30, 100, 300, N)) if 10 <= j <= N)))
    end

    println("\nTowards the ends, x_1 against (3E/4)^(2/3) for E → ∞ and -(3|E|/2√2)^(2/3) for E → -∞")
    ends = pmap(E -> real(airy_edge_poles(E, 1)[1].location), [-64, -32, -16, 16, 32, 64])
    for (E, x) in zip([-64, -32, -16, 16, 32, 64], ends)
        l = E > 0 ? cbrt((3E / 4)^2) : -cbrt((3E / sqrt(8))^2)
        @printf("  E = %4d: x_1 = %.10f, the law %.4f, ratio %.4f\n", E, x, l, x / l)
    end
end
isempty(ARGS) ? main() : main(parse(Int, ARGS[1]), parse(Float64, ARGS[2]), parse(Float64, ARGS[3]), parse(Int, ARGS[4]))
