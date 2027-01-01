# The tronquée solutions of Painlevé I in the plane: u″ = 6u² - z with u ~ +√(z/6) as z → +∞, a family with one parameter, from that
# condition and the parameter alone. The parameter is the Stokes multiplier of the linear problem, so the check is to
# compute all five multipliers again, in ball arithmetic, from germs of the atlas all over the pole field. That computation knows
# nothing of the series, of the growth or of the other germs. The first has to be 0 and the
# last s.
#
#     PT_CAP_THREADS=32 scripts/cap julia --gcthreads=8 --project=lib/Painleve examples/pi_tronquee.jl [half width] [bits]
#
# The defaults are `20 53`.
using PadeTaylor, Painleve, Printf
import Nemo
from_series(c) = c.approximant isa PadeTaylor.AsymptoticSum

function check(s, L, T)
    t0 = @elapsed A = pi_tronquee(s; T)
    box = Box(-T(L), T(L), -T(L), T(L))
    t = @elapsed r = cover!(A, box; maxcharts=10^7)
    ps = filter(p -> p.location in box, poles(A))
    ds = defects(A)
    @printf("s = %s on %g × %g, %s: %s with %d charts, %d of them from series, in %.1f s, after %.1f s for the germ at 0\n", s, 2L, 2L, T,
        r.reason, length(A), count(from_series, A), t, t0)
    @printf("  %d double poles, stated error of a position at most %.1e; %d overlaps of charts, largest defect/stated %.2f\n", length(ps),
        maximum(p -> Float64(p.error), ps), length(ds), maximum(x -> Float64(x.defect / x.error), ds))
    sector = filter(p -> abs(angle(p.location)) < 2π / 5, ps)
    @printf("  %d poles with |arg z| < 2π/5, the farthest at |z| = %.2f\n", length(sector), maximum(p -> Float64(abs(p.location)), sector; init=0.0))
    flush(stdout)
    # Multipliers from germs of the atlas with |z| ≤ 12 in all directions
    zs = [complex(T(1 + 11k / 12), zero(T)) * cispi(T(k) * T(0.7639320225002103)) for k in 0:12]
    rows = fetch.([Threads.@spawn(begin
        c = argmax(c -> c.domain isa Disc ? Float64(c.domain.radius - abs(z - center(c))) : -Inf, A.charts)
        w = center(c)
        g = germ_at(A.problem, c, w)
        e = [sqrt(sum(abs2, r)) for r in eachrow(g.error)]
        # `stokes` is for u″ = 6u² + z.
        u, v = map(x -> complex(big(real(x)), big(imag(x))), g.state)
        d = stokes(PI(), -big(w), (u, -v); bits=192)
        number(x) = complex(BigFloat(Nemo.midpoint(real(x))), BigFloat(Nemo.midpoint(imag(x))))
        want = (0, nothing, nothing, nothing, s)
        (w, Float64(maximum(e)), [Float64(abs(number(d[k]) - want[k])) for k in (1, 5)])
    end) for z in zs])
    for (w, e, d) in rows
        @printf("    germ at %6.2f%+6.2fi, stated error %.0e: multipliers 0 and s to %.0e and %.0e\n", real(w), imag(w), e, d...)
    end
    flush(stdout)
end

function main(L=20, bits=53)
    T = bits == 53 ? Float64 : BigFloat
    setprecision(BigFloat, max(bits, 256)) do
        for s in (0.5im, 0.5im + 0.3, 2.0 - 1.0im)
            check(s, L, T)
        end
    end
end
abspath(PROGRAM_FILE) == @__FILE__() && main(parse.(Int, ARGS)...)
