# Target M1 in the plane: the Hastings–McLeod solution of q″ = xq + 2q³ and the Ablowitz–Segur solution with k = 1/2, from the
# conditions that define them, checked against the Fredholm determinant F(s) = det(1 - k² K) of the Airy kernel on (s, ∞) at
# complex s, which knows nothing of any differential equation: q² = -(log F)″, and the poles of q are the zeros of F.
#
#     PT_CAP_THREADS=32 scripts/cap julia --gcthreads=8 --project=lib/Painleve examples/painleve_ii_plane.jl [half width] [bits]
#
# The defaults are `20 53`. In 256 bits, `10 256`.
using PadeTaylor, Painleve, Printf
include("oracles/airy_fredholm.jl")
from_series(c) = c.approximant isa PadeTaylor.AsymptoticSum
pair(x) = (x, one(x))

function check(name, k, build, L, T)
    cover!(build(), Box(-one(T), one(T), -one(T), one(T))) # compile
    t0 = @elapsed A = build()
    t = @elapsed r = cover!(A, Box(-T(L), T(L), -T(L), T(L)); maxcharts=10^7)
    tp = @elapsed ps = poles(A)
    inside(p, l) = abs(real(p.location)) <= l && abs(imag(p.location)) <= l
    @printf("%s on %g × %g, %s: %s with %d charts, %d of them from series, in %.1f s, after %.1f s for the germ at 0, on %d threads\n", name, 2L, 2L, T,
        r.reason, length(A), count(from_series, A), t, t0, Threads.nthreads())
    far = filter(p -> inside(p, L), ps)
    @printf("  %d poles, found in %.1f s, stated error of a position at most %.1e, ||residue| - 1| at most %.1e\n", length(far), tp,
        maximum(p -> p.error, far), maximum(p -> abs(abs(p.residue) - 1), far))
    ds = defects(A)
    @printf("  %d overlaps of charts, largest defect/stated %.2f\n", length(ds), maximum(x -> Float64(x.defect / x.error), ds))
    flush(stdout)

    # The determinant, for |x| < 8 and in the upper half-plane, since q is real on the real line
    F(z; bits=T === Float64 ? 160 : 256) = setprecision(() -> airy_fredholm(complex(big(z)); kappa=k), BigFloat, bits)
    zs = [Complex{T}(8 * sqrt(j / 48) * cispi(mod(j * 0.6180339887498949, 1))) for j in 1:48]
    near = filter(p -> abs(p.location) < 9 && imag(p.location) > 0, ps)
    s = @elapsed begin
        reads = [Threads.@spawn(begin
            f = F(z)
            u, v = derivatives(A, z, Val(2))
            d = Float64(chordal(big.(homogeneous(A, z)), pair(f.q)))
            # The logarithmic derivative of F is q′² - xq² - q⁴.
            h = v^2 - z * u^2 - u^4
            (d, d / Float64(chordal_error_at(A, z)), Float64(abs(h - f.dlogF) / (1 + abs(f.dlogF))))
        end) for z in zs]
        steps = [Threads.@spawn(Float64(abs(inv(F(p.location).dlogF)))) for p in near] # Newton's step to the zero of F
        # The number of zeros in the rectangle |Re x| < 7, 0 < Im x < 7: the winding of F in steps of 1/8. The trapezoidal rule for
        # the logarithmic derivative picks the branch of each step of log F, and `slack` is the largest rest it leaves (π is too much).
        corners = [-7.0, 7.0, 7.0 + 7im, -7.0 + 7im, -7.0]
        path = [a + (b - a) * j / n for (a, b) in zip(corners[1:4], corners[2:5]) for n in (8Int(abs(b - a)),) for j in 0:n-1]
        walk = fetch.([Threads.@spawn(F(z; bits=128)) for z in path])
        steps_of_log = map(eachindex(path)) do j
            l = mod1(j + 1, length(path))
            guess = Float64(imag((path[l] - path[j]) * (walk[j].dlogF + walk[l].dlogF) / 2))
            rest = rem2pi(Float64(angle(walk[l].F2 / walk[j].F2)) - guess, RoundNearest)
            (guess + rest, abs(rest))
        end
        winding, slack = sum(first, steps_of_log) / 2π, maximum(last, steps_of_log)
        rs, ss = fetch.(reads), fetch.(steps)
    end
    @printf("  against the Airy determinant (%.0f s):\n", s)
    @printf("    %d reads on |x| < 8: at most %.1e apart on the sphere, true/stated %.2f; q′² - xq² - q⁴ to %.1e\n", length(rs),
        maximum(first, rs), maximum(x -> x[2], rs), maximum(last, rs))
    @printf("    %d poles with |x| < 9, Im x > 0: position error at most %.1e, true/stated %.2f\n", length(near), maximum(ss),
        maximum(ss ./ [Float64(p.error) for p in near]))
    @printf("    poles in the rectangle |Re x| < 7, 0 < Im x < 7: %d, and by the winding of the determinant %.6f (rest of a step at most %.2f)\n",
        count(p -> abs(real(p.location)) < 7 && 0 < imag(p.location) < 7, ps), winding, slack)
    flush(stdout)
end

function main(L=20, bits=53)
    T = bits == 53 ? Float64 : BigFloat
    setprecision(BigFloat, max(bits, 256)) do
        check("Hastings–McLeod", 1, () -> hastings_mcleod(; T), L, T)
        check("Ablowitz–Segur, k = 1/2,", big(1) / 2, () -> ablowitz_segur(1 / 2; T), L, T)
    end
end
abspath(PROGRAM_FILE) == @__FILE__() && main(parse.(Int, ARGS)...)
