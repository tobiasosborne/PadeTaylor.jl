# The tronquée solutions of Painlevé I, II and IV in the plane, each from its power at infinity and one parameter, checked against
# their Stokes multipliers. Those follow from the condition and the parameter by matching: the multiplier itself for P I, the Airy tail for P II on the
# right, `pii_left_stokes` on the left, and `piv_tronquee_products` for P IV with u ~ -2z. For the two other kinds of P IV only one or two products are
# known, and the rest have to be the same wherever they are computed. `stokes` computes all of them by solving the linear problem in ball
# arithmetic, from germs of the atlas all over the plane. It knows nothing of the series, of the growth or of the other germs.
#
#     PT_CAP_THREADS=32 scripts/cap julia --gcthreads=8 --project=lib/Painleve examples/tronquees.jl [half width] [bits] [case numbers]
#
# The defaults are `20 53` and all cases. P IV takes half of the half width.
using PadeTaylor, Painleve, Printf
import Nemo
from_series(c) = c.approximant isa PadeTaylor.AsymptoticSum
number(x) = complex(BigFloat(Nemo.midpoint(real(x))), BigFloat(Nemo.midpoint(imag(x))))
exact(x) = complex(big(real(x)), big(imag(x)))

# The multipliers, or for P IV their invariant products. `stokes` is for u″ = 6u² + z, and the atlas of P I for 6u² - z.
multipliers(::Equation{1}, z, (u, v)) = number.(stokes(PI(), -z, (u, -v); bits=192))
multipliers(e::Equation{2}, z, s) = number.(stokes(e, z, s; bits=192))
multipliers(e::Equation{4}, z, s) = number.(stokes(e, z, s; bits=192).products)

const a = big(1) / 3
const CASES = (
    ("P I, s = i/2", PI(), T -> pi_tronquee(im / 2; T), (0, nothing, nothing, nothing, im / 2), 2π / 5, 1),
    ("P I, s = i/2 + 0.3", PI(), T -> pi_tronquee(3 // 10 + 1 // 2 * im; T), (0, nothing, nothing, nothing, big(im) / 2 + big(3) / 10), 2π / 5, 1),
    ("P I, s = 2 - i", PI(), T -> pi_tronquee(2 - im; T), (0, nothing, nothing, nothing, 2 - im), 2π / 5, 1),
    ("P II(1/3), k = 7/10", PII(a), T -> pii_tronquee(a, 7 // 10; T), (-big(7) / 10 + im * sinpi(a), big(7) / 10 + im * sinpi(a), 0), π / 3, 1),
    ("P II(1/3), k = 3 + i", PII(a), T -> pii_tronquee(a, 3 + im; T), (-3 - im + im * sinpi(a), 3 + im + im * sinpi(a), 0), π / 3, 1),
    ("P II(1/3), left, h = 1/5", PII(a), T -> pii_tronquee_left(a, 1 // 5; T), number.(pii_left_stokes(1 // 3, 1 // 5)), π / 3, -1),
    ("P IV(1/3, -2/9), u ~ -2z", PIV(1 // 3, -2 // 9), T -> piv_tronquee(1 // 3, -2 // 9, 1 // 5; T), number.(piv_tronquee_products(1 // 3, -2 // 9, 1 // 5)), π / 4, 1),
    ("P IV(1/3, -2/9), u ~ -2z/3", PIV(1 // 3, -2 // 9), T -> piv_tronquee(1 // 3, -2 // 9, 1 // 5; c=-2 // 3, T), (nothing, nothing, -1, nothing), π / 4, cispi(1 / 4)),
    ("P IV(1/3, -2/9), u ~ 1/3z", PIV(1 // 3, -2 // 9), T -> piv_tronquee(1 // 3, -2 // 9, 1 // 5; c=1 // 3, power=-1, T), (nothing, -2, -2, nothing), π / 4, 1))

function check(name, e, build, law, opening, ray, L, T)
    L = e isa Equation{4} ? L / 2 : L
    t0 = @elapsed A = build(T)
    box = Box(-T(L), T(L), -T(L), T(L))
    t = @elapsed r = cover!(A, box; maxcharts=10^6)
    ps = filter(p -> p.location in box, poles(A))
    ds = defects(A)
    @printf("%s on %g × %g, %s: %s with %d charts, %d of them from series, in %.1f s, after %.1f s for the germ\n", name, 2L, 2L, T,
        r.reason, length(A), count(from_series, A), t, t0)
    inner = [Float64(abs(p.location)) for p in ps if abs(angle(ComplexF64(p.location / ray))) < opening]
    @printf("  %d poles, stated error of a position at most %.1e, %d of them in the sector of the series, the farthest at %.1f; %d overlaps, largest defect/stated %.2f\n",
        length(ps), maximum(p -> Float64(p.error), ps; init=0.0), length(inner), maximum(inner; init=0.0), length(ds), maximum(x -> Float64(x.defect / x.error), ds))
    flush(stdout)
    zs = [L * 0.6 * sqrt(k / 12) * cispi(k * 0.7639320225002103) for k in 1:12]
    rows = fetch.([Threads.@spawn(begin
        c = argmax(c -> c.domain isa Disc ? Float64(c.domain.radius - abs(z - center(c))) : -Inf, A.charts)
        g = germ_at(A.problem, c, center(c))
        multipliers(e, exact(g.z), exact.(Tuple(g.state)))
    end) for z in zs])
    mean = reduce(.+, rows) ./ length(rows)
    for (k, want) in enumerate(law)
        if isnothing(want)
            @printf("    multiplier %d is the same at all germs to %.0e: %s\n", k, maximum(d -> Float64(abs(d[k] - mean[k])), rows), string(round(ComplexF64(mean[k]); digits=12)))
        else
            @printf("    multiplier %d has to be %s, largest deviation %.0e\n", k, string(round(ComplexF64(want); digits=12)), maximum(d -> Float64(abs(d[k] - want)), rows))
        end
    end
    flush(stdout)
end

function main(L=20, bits=53, cases...)
    T = bits == 53 ? Float64 : BigFloat
    setprecision(BigFloat, max(bits, 256)) do
        for (i, x) in enumerate(CASES)
            (isempty(cases) || i in cases) && check(x..., L, T)
        end
    end
end
abspath(PROGRAM_FILE) == @__FILE__() && main(parse.(Int, ARGS)...)
