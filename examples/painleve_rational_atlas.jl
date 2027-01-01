# Target L2: the pole fields of rational solutions of P II to P VI, grown as atlases from one germ and
# checked against the roots of the exact polynomials.
#
#     scripts/cap julia --project=lib/Painleve examples/painleve_rational_atlas.jl [case numbers]
#
# P III, P V and P VI are solved in the coordinate ζ that opens their fixed singularities. There a
# rational solution is periodic and has infinitely many poles.
using PadeTaylor, Painleve, Printf
import Nemo

big_midpoint(z) = complex(BigFloat(Nemo.midpoint(real(z))), BigFloat(Nemo.midpoint(imag(z))))
twofold(z) = Complex(Twofold(real(z)), Twofold(imag(z)))

# The exact solution and its derivative in ζ, in BigFloat.
struct RationalOracle{C}
    parts::NTuple{4,Vector{BigFloat}} # numerator and denominator of u and du/dz
    coordinate::C
end
function RationalOracle(solution, c)
    coefficients(p) = [BigFloat(BigInt(numerator(x)) // BigInt(denominator(x))) for x in (Nemo.coeff(p, k) for k in 0:Nemo.degree(p))]
    f = solution.value
    df = Nemo.derivative(f)
    return RationalOracle(map(coefficients, (numerator(f), denominator(f), numerator(df), denominator(df))), c)
end
pair(w::RationalOracle, ζ) = (z = position(w.coordinate, big(ζ)); (evalpoly(z, w.parts[1]), evalpoly(z, w.parts[2])))
function state(w::RationalOracle, ζ)
    z = position(w.coordinate, big(ζ))
    a, b, c, d = map(p -> evalpoly(z, p), w.parts)
    return a / b, c / d * speed(w.coordinate, z)
end

# Poles in ζ, with the translates by the period 2πi.
function poles_in(solution, c, box)
    out = @NamedTuple{location::Complex{BigFloat}, residue::Complex{BigFloat}}[]
    for p in rational_poles(solution), k in (c isa Direct ? (0:0) : (-1:1))
        z = big_midpoint(p.position)
        ζ = (c isa Direct ? z : c isa Exponential ? log(z) : log(z / (1 - z))) + 2big(π) * im * k
        ComplexF64(ζ) in box && push!(out, (location=ζ, residue=big_midpoint(p.residue) / speed(c, z)))
    end
    return out
end

points(b, n) = [complex(b.x0 + (b.x1 - b.x0) * mod(k * 0.7548776662466927, 1), b.y0 + (b.y1 - b.y0) * mod(k * 0.5698402909980532, 1)) for k in 1:n]

# Start where the state is moderate and clear of the values at which the equation is singular.
function start(w, box)
    return argmin(points(box, 300)) do ζ
        u, v = ComplexF64.(state(w, ζ))
        abs(u) + abs(v) + inv(abs(u)) + inv(abs(u - 1)) + inv(abs(u - ComplexF64(position(w.coordinate, ζ))))
    end
end

# The neighbours of these solutions leave them like exp(10|Δζ|) in places, which multiplies the terms
# that a chart omits. So a germ is passed on only where those are below 1e-24, eleven orders
# below the read tolerance. It has 32 digits.
function verify(name, equation, solution, box, c=Direct(); tol=1e-13, germ_tol=1e-24, kernel=PadeKernel(22, 22))
    w = RationalOracle(solution, c)
    exact = poles_in(solution, c, box)
    z₀ = start(w, box)
    # The germ is rounded to 32 digits, since the neighbours of a rational solution leave it.
    seed = Germ(z₀, twofold.(state(w, z₀)))
    eq = ODE(c isa Direct ? equation(solution.parameters...) : equation(solution.parameters...; coordinate=c))
    A = Atlas(eq, seed; kernel, tol, germ_tol, scale=1.0)
    t = @elapsed report = cover!(A, box; maxcharts=4000)
    found = filter(p -> p.location in box, poles(A))
    nearest = [argmin(j -> abs(p.location - exact[j].location), eachindex(exact)) for p in found]
    e = [Float64(abs(p.location - exact[j].location)) for (p, j) in zip(found, nearest)]
    residue = [Float64(abs(p.residue - exact[j].residue)) for (p, j) in zip(found, nearest)]
    honest = count(((p, x),) -> x > p.error, zip(found, e))
    zs = filter(in(A), points(box, 1000))
    d = [Float64(chordal(big.(homogeneous(A, z)), pair(w, z))) for z in zs]
    r = maximum(d ./ chordal_error_at.(Ref(A), zs))
    absent = length(exact) - length(unique(nearest[e .< 1e-6]))
    ds = defects(A)
    @printf("%-22s %s, %4d charts, %5.1f s | poles %d of %d, extra %d | position error %.1e, above its estimate %d | residue error %.1e | reads %.1e, true/stated %.2f | %d defects, %d above 1\n",
        name, report.reason, length(A), t, length(exact) - absent, length(exact), length(found) - length(exact) + absent,
        maximum(e; init=0.0), honest, maximum(residue; init=0.0), maximum(d), r, length(ds), count(d -> !d.matches, ds))
    return report.covered && absent == 0 && length(found) == length(exact) && maximum(e) < 1e-12
end

const CASES = (
    ("P II n=10", PII, () -> rational_pii(10), Box(-10, 6, -9, 9), Direct()),
    ("P III n=6", PIII, () -> rational_piii(6, 3 // 7), Box(-5, 2, -3.5, 3.5), Exponential()),
    ("P IV Hermite (5,5)", PIV, () -> rational_piv_hermite(5, 5), Box(-3, 3, -3, 3), Direct()),
    ("P IV Okamoto n=4", PIV, () -> rational_piv_okamoto(4), Box(-3, 3, -5.5, 5.5), Direct()),
    ("P V n=6", PV, () -> rational_pv(6, 3 // 7), Box(-1, 2.3, -3.5, 3.5), Exponential()),
    ("P VI n=10", PVI, () -> rational_pvi(10), Box(-5, 5, -2, 2), Logistic()),
)
function main(args)
    results = setprecision(BigFloat, 256) do
        [verify(n, eq, s(), b, c) for (i, (n, eq, s, b, c)) in pairs(CASES) if isempty(args) || string(i) in args]
    end
    all(results) || error("Some pole fields are incomplete.")
    return
end
abspath(PROGRAM_FILE) == @__FILE__() && main(ARGS)
